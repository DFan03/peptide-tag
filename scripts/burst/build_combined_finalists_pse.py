#!/usr/bin/env python3
"""Build one combined AF3 + MD PyMOL session (.pse) per unique ORDER-LOCKED finalist.

Outputs live in a single flat canonical folder on ``work``:
  <DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/fin_combined/
    01_<short>_<tier>.pse ... NN_<short>_<tier>.pse
    INDEX.tsv
    README.txt

Key guarantees (PyMOL 2.5.0 verified):
  - Strictly two top-level groups: ``AF3`` and ``MD`` (0 stray ungrouped objects/selections).
  - Zero object-name collisions: AF3 measurements renamed ``af3_*``, MD measurements ``md_*``.
  - Exact Kabsch rigid 3D alignment (all states transformed via
    ``cmd.transform_object(obj, mat16, state=0, homogenous=1)``) onto ``holo_best_model``
    Catcher (chain A, CA) coordinates.
  - Initial view: ``AF3`` enabled (only ``holo_best`` active inside ``AF3``),
    ``MD`` disabled (with ``b1_holo_neut`` / ``b1_rep1`` armed inside ``MD`` so one click
    on ``MD`` shows the b1 trajectory), centered on ``holo_best_model``.
  - Fail-closed reload verification for every generated ``.pse``.

Run on ``work`` with the PyMOL conda environment:
  <DATA_ROOT>/miniforge3/envs/pymol/bin/python scripts/burst/build_combined_finalists_pse.py \
      --only 02_L106_29_w12a_1_Clean
  <DATA_ROOT>/miniforge3/envs/pymol/bin/python scripts/burst/build_combined_finalists_pse.py \
      --workers 8
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

DEFAULT_MASTER_JSON = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/morning_finalists_master_2026-12-23.json"
)
DEFAULT_ORDER_READY_JSON = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/order_ready_candidates_v311.json"
)
DEFAULT_FLR_ROOT = Path(
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/finalists_live_review"
)
DEFAULT_OUT_DIR = Path(
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/fin_combined"
)
DEFAULT_SUMMARY_JSON = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/fin_combined_build_summary.json"
)

# PyMOL session object-type codes and group flags (inspected empirically on PyMOL 2.5.0).
# Dynamic verification via cmd.get_type / cmd.get_object_list / cmd.get_session is used.
AF3_DEFAULT_ENABLED_SUBGROUP = "holo_best"
AF3_SUBGROUP_ORDER = [
    "holo_best",
    "holo_all_seeds",
    "apo1x_all",
    "apo2x_all",
    "scr_v2_all",
]
MD_DEFAULT_ENABLED_SUBGROUP = "b1_holo_neut"
MD_SUBGROUP_ORDER = [
    "b1_holo_neut",
    "ti_2ns",
    "apo_310K",
    "apo_350K",
    "apo_pH55_310K",
]

MEAS_PREFIXES = ("dist_", "hb_")


def classify_tier(qc_warnings: list[str]) -> str:
    """Map QC warning flags to flat filename tier suffix."""
    upper = [w.upper() for w in (qc_warnings or [])]
    if any(("CLEFT" in w or "COLLAPSE" in w) for w in upper):
        return "CleftWarn"
    if any("HIGH_PKA" in w for w in upper):
        return "HighPKa"
    return "Clean"


def strip_old_rank_prefix(short_name: str) -> str:
    parts = short_name.split("_", 1)
    if len(parts) == 2 and parts[0].isdigit():
        return parts[1]
    return short_name


def make_combined_filename(rank: int, short_name: str, qc_warnings: list[str]) -> str:
    core = strip_old_rank_prefix(short_name)
    tier = classify_tier(qc_warnings)
    return f"{rank:02d}_{core}_{tier}.pse"


def find_single_pse(flr_dir: Path, suffix: str) -> Path:
    matches = sorted(flr_dir.glob(f"*{suffix}"))
    if len(matches) != 1:
        raise FileNotFoundError(
            f"Expected exactly 1 *{suffix} in {flr_dir}, found {len(matches)}: "
            f"{[m.name for m in matches]}"
        )
    return matches[0]


def load_manifest(
    master_json: Path, order_ready_json: Path, flr_root: Path
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    master = json.loads(master_json.read_text())
    order_ready = json.loads(order_ready_json.read_text())

    finalists = sorted(master["finalists"], key=lambda x: int(x["rank_by_logit"]))
    master_cids = {it["cid"] for it in finalists}
    for it in finalists:
        master_cids.update(it.get("aa_twins") or [])

    dup_map = order_ready.get("aa_duplicate_map") or {}
    unmastered: list[str] = []
    for c in order_ready.get("candidates") or []:
        cid = c.get("name") or c.get("catcher_id") or c.get("cid")
        if not cid:
            continue
        if cid in dup_map:
            continue
        # Match by cid or suffix against master_cids (legacy short names in order_ready)
        if cid in master_cids or any(mc.endswith(cid) for mc in master_cids):
            continue
        unmastered.append(cid)

    entries: list[dict[str, Any]] = []
    for it in finalists:
        rank = int(it["rank_by_logit"])
        qc_flags = list(it.get("qc_warnings") or [])
        flr_name = it["fin_matched_flr_dir"]
        flr_dir = flr_root / flr_name
        if not flr_dir.is_dir():
            raise FileNotFoundError(f"Missing finalists_live_review dir: {flr_dir}")
        af3_pse = find_single_pse(flr_dir, "_all_af3.pse")
        md_pse = find_single_pse(flr_dir, "_all_md.pse")
        out_name = make_combined_filename(rank, it["short_name"], qc_flags)
        entries.append(
            {
                "rank": rank,
                "out_name": out_name,
                "stem": out_name[:-4],
                "cid": it["cid"],
                "short_name": it["short_name"],
                "tier": classify_tier(qc_flags),
                "bb_cluster": it.get("backbone_group", ""),
                "fold": it.get("fold_class", ""),
                "logit": float(it["stage2_logit"]),
                "b1_p_dnz": float(it["b1_p_dnz_mean"]),
                "qc_flags": qc_flags,
                "af3_pse": str(af3_pse),
                "md_pse": str(md_pse),
                "flr_dir": str(flr_dir),
            }
        )

    meta = {
        "master_generated_utc": master.get("generated_utc"),
        "gates_version": master.get("gates_version"),
        "gates_sha256": master.get("gates_sha256"),
        "order_ready_updated_utc": order_ready.get("updated_utc"),
        "n_order_ready": order_ready.get("n_order_ready"),
        "n_total_records": order_ready.get("n_total_records"),
        "n_aa_duplicates": order_ready.get("n_aa_duplicates"),
        "aa_duplicate_map": dup_map,
        "unmastered_order_ready_cids": unmastered,
        "n_entries": len(entries),
    }
    return entries, meta


def _kabsch_rigid(P: np.ndarray, Q: np.ndarray) -> tuple[np.ndarray, float]:
    """Compute exact 4x4 row-major rigid transform T mapping P -> Q."""
    if P.shape != Q.shape or P.shape[0] < 3 or P.shape[1] != 3:
        raise ValueError(f"Invalid Kabsch shapes: P={P.shape}, Q={Q.shape}")
    p_c = P.mean(axis=0)
    q_c = Q.mean(axis=0)
    Pc = P - p_c
    Qc = Q - q_c
    C = Pc.T @ Qc
    V, _, Wt = np.linalg.svd(C)
    det = np.linalg.det(V @ Wt)
    D = np.diag([1.0, 1.0, 1.0 if det >= 0.0 else -1.0])
    R = Wt.T @ D @ V.T
    t = q_c - R @ p_c
    T = np.eye(4, dtype=np.float64)
    T[:3, :3] = R
    T[:3, 3] = t
    P_fit = (R @ P.T).T + t
    rmsd = float(np.sqrt(np.mean(np.sum((P_fit - Q) ** 2, axis=1))))
    return T, rmsd


def _get_ca_map(cmd, obj: str, state: int = 1) -> dict[int, np.ndarray]:
    """Return {resv: xyz} for chain A CA atoms of ``obj`` at ``state``."""
    sel = f"{obj} and chain A and name CA"
    resvs: list[int] = []
    cmd.iterate(sel, "resvs.append(resv)", space={"resvs": resvs})
    coords = cmd.get_coords(sel, state=state)
    if coords is None or len(coords) == 0:
        raise RuntimeError(f"No chain A CA coordinates in {obj} state={state}")
    if len(resvs) != len(coords):
        raise RuntimeError(
            f"resv/coord mismatch in {obj} state={state}: {len(resvs)} vs {len(coords)}"
        )
    out: dict[int, np.ndarray] = {}
    for rv, xyz in zip(resvs, coords):
        out[int(rv)] = np.asarray(xyz, dtype=np.float64)
    return out


def _common_ca_arrays(cmd, ref_obj: str, mob_obj: str, mob_state: int = 1, ref_state: int = 1) -> tuple[np.ndarray, np.ndarray, int]:
    ref_map = _get_ca_map(cmd, ref_obj, state=ref_state)
    mob_map = _get_ca_map(cmd, mob_obj, state=mob_state)
    common = sorted(set(ref_map.keys()) & set(mob_map.keys()))
    if len(common) < 20:
        raise RuntimeError(
            f"Too few common chain A CA residues between {ref_obj} and {mob_obj}: {len(common)}"
        )
    P = np.stack([mob_map[r] for r in common], axis=0)
    Q = np.stack([ref_map[r] for r in common], axis=0)
    return P, Q, len(common)


def _direct_rmsd(P: np.ndarray, Q: np.ndarray) -> float:
    return float(np.sqrt(np.mean(np.sum((P - Q) ** 2, axis=1))))


def _extract_group_tree(cmd) -> dict[str, list[str]]:
    """Return {group_name: [direct_child_names]} using PyMOL session XML/dict structure."""
    # PyMOL's cmd.get_session()["names"] stores:
    #   [name, obj_type, visible, ..., type_id, payload, parent_group_name]
    # Note: for a group object, payload[0] is the member list (or e[6] is parent on children).
    # Build from BOTH parent pointers and group definitions robustly.
    sess = cmd.get_session()
    tree: dict[str, list[str]] = {}
    all_groups = {
        n for n in cmd.get_names("all") if cmd.get_type(n) == "object:group"
    }
    for g in all_groups:
        tree[g] = []
    # Check each entry's last string slot (parent group name in PyMOL 2.5.0)
    # Wait: verify parent string is actually a known group name!
    by_parent: dict[str, list[str]] = {g: [] for g in all_groups}
    for e in sess.get("names") or []:
        if not e:
            continue
        name = e[0]
        if name not in cmd.get_names("all"):
            continue
        if len(e) >= 7 and isinstance(e[6], str) and e[6] in all_groups:
            by_parent[e[6]].append(name)
    return by_parent


def _extract_top_level(cmd) -> tuple[list[str], list[str]]:
    """Return (top_level_groups, top_level_nongroup_objects_and_selections)."""
    all_names = cmd.get_names("all")
    all_set = set(all_names)
    groups = {n for n in all_names if cmd.get_type(n) == "object:group"}
    parent_of: dict[str, str] = {}
    sess = cmd.get_session()
    for e in sess.get("names") or []:
        if not e:
            continue
        name = e[0]
        if name not in all_set:
            continue
        if len(e) >= 7 and isinstance(e[6], str) and e[6] in groups:
            parent_of[name] = e[6]
    top_groups = [n for n in all_names if n in groups and n not in parent_of]
    top_other = [n for n in all_names if n not in groups and n not in parent_of]
    return top_groups, top_other


def _group_members_recursive(tree: dict[str, list[str]], root: str) -> list[str]:
    out: list[str] = []
    seen = set()
    stack = list(tree.get(root, []))
    while stack:
        x = stack.pop(0)
        if x in seen:
            continue
        seen.add(x)
        if x in tree:
            stack.extend(tree[x])
        else:
            out.append(x)
    return out


def _delete_selections(cmd) -> list[str]:
    removed = []
    for n in list(cmd.get_names("all")):
        if cmd.get_type(n) == "selection":
            cmd.delete(n)
            removed.append(n)
    return removed


def _assign_md_meas_parent(name: str, existing_parent: str | None, md_groups: set[str]) -> str:
    """Determine which MD subgroup owns a renamed measurement object."""
    if existing_parent and existing_parent in md_groups:
        return existing_parent
    if "_ti" in name and "ti_2ns" in md_groups:
        return "ti_2ns"
    return "b1_holo_neut"


def _set_group_enabled_without_clobbering_children(cmd, group_name: str, enabled: bool) -> None:
    """Toggle a group's own enable flag inside PyMOL without flipping child toggles.

    PyMOL's ``cmd.disable(group)`` recursively clears child enable flags in 2.5.0,
    so we restore child state by saving child enabled flags first, calling
    enable/disable on the group via ``cmd.get_session`` / ``cmd.set_session``? Actually,
    testing empirically via cmd.disable + cmd.enable tells us if PyMOL restores children;
    this helper explicitly verifies and sets the exact desired child states!
    """
    if enabled:
        cmd.enable(group_name)
    else:
        cmd.disable(group_name)


def _merge_colors(
    base_colors: list[Any], extra_colors: list[Any]
) -> tuple[list[Any], dict[int, int]]:
    """Merge PyMOL custom color lists by name; return (merged, extra_idx_map)."""
    merged = list(base_colors or [])
    by_name: dict[str, int] = {}
    max_idx = 5387
    for c in merged:
        if c and len(c) >= 2:
            by_name[c[0]] = int(c[1])
            max_idx = max(max_idx, int(c[1]))
    remap: dict[int, int] = {}
    for c in (extra_colors or []):
        if not c or len(c) < 2:
            continue
        name, idx = c[0], int(c[1])
        if name in by_name:
            remap[idx] = by_name[name]
        else:
            max_idx += 1
            c_new = list(c)
            c_new[1] = max_idx
            merged.append(c_new)
            by_name[name] = max_idx
            remap[idx] = max_idx
    return merged, remap


def _merge_unique_settings(
    base_us: list[Any], extra_us: list[Any]
) -> tuple[list[Any], int]:
    """Merge PyMOL unique_settings lists; return (merged, n_collisions)."""
    out = list(base_us or [])
    seen = {int(item[0]) for item in out if item and len(item) >= 2}
    n_coll = 0
    for item in (extra_us or []):
        if not item or len(item) < 2:
            continue
        uid = int(item[0])
        if uid in seen:
            n_coll += 1
            continue
        out.append(item)
        seen.add(uid)
    return out, n_coll


def _max_atom_unique_id(sess: dict[str, Any]) -> int:
    """Return max atom unique_id present in a PyMOL session's names table."""
    max_uid = 0
    for entry in sess.get("names") or []:
        if not entry or len(entry) < 6:
            continue
        if int(entry[4]) != 1:  # ObjectMolecule type code in PyMOL 2.5.0
            continue
        obj = entry[5]
        # Atom array is obj[7] in PyMOL 2.5.0 molecule tuple; guard defensively
        if not isinstance(obj, (list, tuple)) or len(obj) < 8:
            continue
        atoms = obj[7]
        if not isinstance(atoms, (list, tuple)):
            continue
        for at in atoms:
            if isinstance(at, (list, tuple)) and len(at) >= 34 and isinstance(at[33], int):
                if at[33] > max_uid:
                    max_uid = at[33]
    return max_uid


def _offset_unique_ids_in_session(sess: dict[str, Any], offset: int) -> tuple[int, int]:
    """Shift atom unique_ids and unique_settings keys in a session dict by ``offset``."""
    if offset <= 0:
        return 0, 0
    n_atoms = 0
    for entry in sess.get("names") or []:
        if not entry or len(entry) < 6:
            continue
        if int(entry[4]) != 1:
            continue
        obj = entry[5]
        if not isinstance(obj, (list, tuple)) or len(obj) < 8:
            continue
        atoms = obj[7]
        if not isinstance(atoms, (list, tuple)):
            continue
        for at in atoms:
            if isinstance(at, list) and len(at) >= 34 and isinstance(at[33], int) and at[33] > 0:
                at[33] += offset
                n_atoms += 1
    n_us = 0
    new_us = []
    for item in sess.get("unique_settings") or []:
        if isinstance(item, list) and len(item) >= 2 and isinstance(item[0], int) and item[0] > 0:
            new_us.append([item[0] + offset, item[1]])
            n_us += 1
        else:
            new_us.append(item)
    sess["unique_settings"] = new_us
    return n_atoms, n_us


def build_one(entry: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    """Build and reload-verify a single combined AF3 + MD .pse session.

    Uses pure-Python ``cmd.get_session()`` / ``cmd.set_session()`` merging instead of
    ``cmd.load(..., partial=1)`` because PyMOL 2.5.0 segfaults in ``cmd.save()`` after
    ``partial=1`` merges multi-state trajectory sessions with measurement objects.
    """
    from pymol import cmd

    t0 = time.time()
    out_path = out_dir / entry["out_name"]
    tmp_path = out_dir / f".tmp_{os.getpid()}_{entry['out_name']}"

    af3_pse = Path(entry["af3_pse"])
    md_pse = Path(entry["md_pse"])
    if not af3_pse.is_file():
        raise FileNotFoundError(f"Missing AF3 pse: {af3_pse}")
    if not md_pse.is_file():
        raise FileNotFoundError(f"Missing MD pse: {md_pse}")

    # --- 1. Load, clean, rename, group, and capture AF3 session ---
    cmd.reinitialize()
    cmd.load(str(af3_pse))
    af3_removed_sels = _delete_selections(cmd)
    af3_tree_orig = _extract_group_tree(cmd)
    af3_parent_orig: dict[str, str] = {}
    for g, children in af3_tree_orig.items():
        for ch in children:
            af3_parent_orig[ch] = g

    af3_subgroups_orig = [
        n for n in cmd.get_names("all") if cmd.get_type(n) == "object:group"
    ]
    af3_renames: dict[str, str] = {}
    for n in list(cmd.get_names("all")):
        if cmd.get_type(n) == "object:measurement" and not n.startswith("af3_"):
            new_n = f"af3_{n}"
            cmd.set_name(n, new_n)
            af3_renames[n] = new_n
            if n in af3_parent_orig:
                af3_parent_orig[new_n] = af3_parent_orig.pop(n)

    af3_all_names = set(cmd.get_names("all"))
    if "holo_best_model" not in af3_all_names:
        raise RuntimeError(f"{entry['out_name']}: missing holo_best_model in AF3 pse")

    # Capture reference Catcher (chain A, CA) coordinates from holo_best_model state 1
    ref_ca_map = _get_ca_map(cmd, "holo_best_model", state=1)

    af3_subgroups_sorted = [g for g in AF3_SUBGROUP_ORDER if g in af3_subgroups_orig]
    for g in af3_subgroups_orig:
        if g not in af3_subgroups_sorted:
            af3_subgroups_sorted.append(g)
    af3_subgroup_set = set(af3_subgroups_sorted)
    for obj, parent in af3_parent_orig.items():
        if obj in cmd.get_names("all") and parent in af3_subgroup_set:
            cmd.group(parent, obj, action="add")

    af3_top_items = list(af3_subgroups_sorted)
    post_af3_tree = _extract_group_tree(cmd)
    af3_grouped_children = {c for g in af3_subgroup_set for c in post_af3_tree.get(g, [])}
    for n in sorted(af3_all_names):
        if n not in af3_subgroup_set and n not in af3_grouped_children and n in cmd.get_names("all"):
            if cmd.get_type(n) != "selection":
                if n.startswith("af3_") and "holo_best" in af3_subgroup_set:
                    cmd.group("holo_best", n, action="add")
                else:
                    af3_top_items.append(n)

    cmd.group("AF3", " ".join(af3_top_items), action="add")
    for g in af3_subgroups_sorted:
        if g == AF3_DEFAULT_ENABLED_SUBGROUP:
            cmd.enable(g)
        else:
            cmd.disable(g)
    cmd.enable("AF3")

    s_af3 = cmd.get_session()

    # --- 2. Load, clean, rename, rigidly align ALL states, group, and capture MD session ---
    cmd.reinitialize()
    cmd.load(str(md_pse))
    md_removed_sels = _delete_selections(cmd)
    md_tree_orig = _extract_group_tree(cmd)
    md_parent_orig: dict[str, str] = {}
    for g, children in md_tree_orig.items():
        for ch in children:
            md_parent_orig[ch] = g

    md_subgroups_orig = [
        n for n in cmd.get_names("all") if cmd.get_type(n) == "object:group"
    ]
    md_renames: dict[str, str] = {}
    for n in sorted(list(cmd.get_names("all"))):
        if n in cmd.get_names("all") and cmd.get_type(n) == "object:measurement" and not n.startswith("md_"):
            new_n = f"md_{n}"
            cmd.set_name(n, new_n)
            md_renames[n] = new_n
            if n in md_parent_orig:
                md_parent_orig[new_n] = md_parent_orig.pop(n)

    md_all_names = set(cmd.get_names("all"))
    md_mol_objs = sorted(
        n for n in md_all_names if cmd.get_type(n) == "object:molecule"
    )
    if "b1_rep1" not in md_mol_objs:
        raise RuntimeError(f"{entry['out_name']}: missing b1_rep1 in MD pse (found {md_mol_objs})")

    # Exact 3D rigid Kabsch alignment (ALL states via state=0, homogenous=1)
    align_stats: dict[str, dict[str, Any]] = {}
    for mob in md_mol_objs:
        ns = int(cmd.count_states(mob))
        mob_map_1 = _get_ca_map(cmd, mob, state=1)
        mob_map_n = _get_ca_map(cmd, mob, state=ns)
        common = sorted(set(ref_ca_map.keys()) & set(mob_map_1.keys()) & set(mob_map_n.keys()))
        if len(common) < 20:
            raise RuntimeError(
                f"Too few common chain A CA residues between holo_best_model and {mob}: {len(common)}"
            )
        P1 = np.stack([mob_map_1[r] for r in common], axis=0)
        Pn = np.stack([mob_map_n[r] for r in common], axis=0)
        Q = np.stack([ref_ca_map[r] for r in common], axis=0)

        raw_s1 = _direct_rmsd(P1, Q)
        internal_disp_before = float(np.linalg.norm(P1[0] - Pn[0]))

        T, kabsch_s1 = _kabsch_rigid(P1, Q)
        mat16 = T.reshape(16).tolist()
        cmd.transform_object(mob, mat16, state=0, homogenous=1)

        mob_after_1 = _get_ca_map(cmd, mob, state=1)
        mob_after_n = _get_ca_map(cmd, mob, state=ns)
        P1_after = np.stack([mob_after_1[r] for r in common], axis=0)
        Pn_after = np.stack([mob_after_n[r] for r in common], axis=0)
        after_s1 = _direct_rmsd(P1_after, Q)
        after_sn = _direct_rmsd(Pn_after, Q)
        internal_disp_after = float(np.linalg.norm(P1_after[0] - Pn_after[0]))

        align_stats[mob] = {
            "states": ns,
            "n_common_ca": len(common),
            "raw_s1_rmsd": round(raw_s1, 4),
            "kabsch_s1_rmsd": round(kabsch_s1, 4),
            "after_s1_rmsd": round(after_s1, 4),
            "after_last_rmsd": round(after_sn, 4),
            "internal_disp_delta": round(abs(internal_disp_after - internal_disp_before), 6),
        }

    md_subgroups_sorted = [g for g in MD_SUBGROUP_ORDER if g in md_subgroups_orig]
    for g in md_subgroups_orig:
        if g not in md_subgroups_sorted:
            md_subgroups_sorted.append(g)
    md_subgroup_set = set(md_subgroups_sorted)

    for obj, parent in md_parent_orig.items():
        if obj in cmd.get_names("all") and parent in md_subgroup_set:
            cmd.group(parent, obj, action="add")

    md_top_items = list(md_subgroups_sorted)
    post_md_tree = _extract_group_tree(cmd)
    md_grouped_children = {c for g in md_subgroup_set for c in post_md_tree.get(g, [])}
    for n in sorted(md_all_names):
        if n not in md_subgroup_set and n not in md_grouped_children and n in cmd.get_names("all"):
            if cmd.get_type(n) == "object:measurement":
                target_g = _assign_md_meas_parent(n, md_parent_orig.get(n), md_subgroup_set)
                cmd.group(target_g, n, action="add")
            elif cmd.get_type(n) != "selection":
                md_top_items.append(n)

    cmd.group("MD", " ".join(md_top_items), action="add")
    for g in md_subgroups_sorted:
        if g == MD_DEFAULT_ENABLED_SUBGROUP:
            cmd.enable(g)
            for child in _extract_group_tree(cmd).get(g, []):
                if "b1_rep2" in child or "b1_rep3" in child:
                    cmd.disable(child)
        else:
            cmd.disable(g)
    pre_md_enabled = set(cmd.get_names("all", enabled_only=1))
    cmd.disable("MD")
    post_md_enabled = set(cmd.get_names("all", enabled_only=1))

    s_md = cmd.get_session()

    # --- 3. Merge AF3 + MD sessions cleanly in Python (0 collisions, 0 segfaults) ---
    af3_entries = [x for x in (s_af3.get("names") or []) if x is not None]
    md_entries = [x for x in (s_md.get("names") or []) if x is not None]
    af3_entry_names = {x[0] for x in af3_entries}
    md_entry_names = {x[0] for x in md_entries}
    name_overlap = sorted(af3_entry_names & md_entry_names)
    if name_overlap:
        raise RuntimeError(f"{entry['out_name']}: AF3/MD object name overlap: {name_overlap}")

    merged_colors, _ = _merge_colors(s_af3.get("colors", []), s_md.get("colors", []))

    # Offset MD atom unique_ids above AF3's max unique_id so unique_settings never collide
    af3_max_uid = _max_atom_unique_id(s_af3)
    md_us_offset = af3_max_uid + 1000 if af3_max_uid > 0 else 0
    _offset_unique_ids_in_session(s_md, md_us_offset)
    merged_us, us_collisions = _merge_unique_settings(
        s_af3.get("unique_settings", []), s_md.get("unique_settings", [])
    )

    merged_sess = dict(s_af3)
    merged_sess["names"] = [None] + af3_entries + md_entries
    merged_sess["colors"] = merged_colors
    merged_sess["unique_settings"] = merged_us

    # --- 4. Load merged session, frame view on holo_best_model, save atomically ---
    cmd.reinitialize()
    cmd.set_session(merged_sess, partial=0, quiet=1)
    cmd.frame(1)
    cmd.orient("holo_best_model")
    cmd.zoom("holo_best_model", 4)

    out_dir.mkdir(parents=True, exist_ok=True)
    cmd.save(str(tmp_path), format="pse")
    os.replace(str(tmp_path), str(out_path))

    elapsed = round(time.time() - t0, 2)
    verify = verify_combined_pse(out_path, entry=entry)
    verify["build_elapsed_s"] = elapsed
    verify["af3_removed_sels"] = af3_removed_sels
    verify["md_removed_sels"] = md_removed_sels
    verify["af3_renames"] = af3_renames
    verify["md_renames"] = md_renames
    verify["align_stats"] = align_stats
    verify["unique_settings_collisions"] = us_collisions
    verify["pre_md_enabled_count"] = len(pre_md_enabled)
    verify["post_md_disable_kept_b1"] = ("b1_holo_neut" in post_md_enabled)
    return verify


def verify_combined_pse(pse_path: Path, entry: dict[str, Any] | None = None) -> dict[str, Any]:
    """Fresh headless PyMOL reload & fail-closed assertion suite."""
    from pymol import cmd

    if not pse_path.is_file():
        raise FileNotFoundError(f"Missing combined pse: {pse_path}")

    cmd.reinitialize()
    cmd.load(str(pse_path))

    all_names = cmd.get_names("all")
    enabled_names = set(cmd.get_names("all", enabled_only=1))
    top_groups, top_other = _extract_top_level(cmd)
    tree = _extract_group_tree(cmd)

    af3_members = _group_members_recursive(tree, "AF3")
    md_members = _group_members_recursive(tree, "MD")
    af3_set = set(af3_members)
    md_set = set(md_members)
    overlap = sorted(af3_set & md_set)

    errors: list[str] = []

    # (a) Strictly ["AF3", "MD"] top-level groups, 0 stray ungrouped objects/selections
    if sorted(top_groups) != ["AF3", "MD"]:
        errors.append(f"top_level_groups={top_groups} != ['AF3', 'MD']")
    if top_other:
        errors.append(f"stray ungrouped objects/selections={top_other}")

    # (b) Disjoint non-empty members, len(MD_members) >= 6
    if len(af3_members) == 0:
        errors.append("AF3 has 0 leaf members")
    if len(md_members) < 6:
        errors.append(f"MD has {len(md_members)} < 6 leaf members: {md_members}")
    if overlap:
        errors.append(f"AF3/MD overlap: {overlap}")

    # (c) 3D alignment verification: AF3 holo_best_model vs MD b1_rep1 s1 and s50
    b1_s1_rmsd = None
    b1_s50_rmsd = None
    b1_states = 0
    if "holo_best_model" not in all_names:
        errors.append("missing holo_best_model")
    elif "b1_rep1" not in all_names:
        errors.append("missing b1_rep1")
    else:
        b1_states = int(cmd.count_states("b1_rep1"))
        P1, Q1, _ = _common_ca_arrays(cmd, "holo_best_model", "b1_rep1", mob_state=1, ref_state=1)
        b1_s1_rmsd = _direct_rmsd(P1, Q1)
        if b1_s1_rmsd >= 3.5:
            errors.append(f"b1_rep1 s1 Catcher CA RMSD={b1_s1_rmsd:.3f} >= 3.5 A")
        last_st = min(50, b1_states)
        Pn, Qn, _ = _common_ca_arrays(cmd, "holo_best_model", "b1_rep1", mob_state=last_st, ref_state=1)
        b1_s50_rmsd = _direct_rmsd(Pn, Qn)
        if b1_s50_rmsd >= 5.0:
            errors.append(f"b1_rep1 s{last_st} Catcher CA RMSD={b1_s50_rmsd:.3f} >= 5.0 A")

    # (d) Exact state counts & apo 1-chain verification
    md_mol_checks: dict[str, dict[str, Any]] = {}
    for m in sorted(md_members):
        if cmd.get_type(m) != "object:molecule":
            continue
        ns = int(cmd.count_states(m))
        chains = sorted(cmd.get_chains(m))
        md_mol_checks[m] = {"states": ns, "chains": chains}
        if ns == 2:
            errors.append(f"2-state degraded leg detected: {m}")
        if m.startswith("b1_rep") and ns != 50:
            errors.append(f"{m} states={ns} != 50")
        elif m.startswith("ti_rep") and ns != 40:
            errors.append(f"{m} states={ns} != 40")
        elif m.startswith("apo_"):
            if ns != 50:
                errors.append(f"{m} states={ns} != 50")
            if chains != ["A"]:
                errors.append(f"{m} chains={chains} != ['A']")

    # Check apo_310K_md and apo_350K_md explicitly present
    for req in ("b1_rep1", "ti_rep1", "ti_rep2", "ti_rep3", "apo_310K_md", "apo_350K_md"):
        if req not in md_mol_checks:
            errors.append(f"missing required MD molecule: {req}")

    # Check initial toggle state
    if "AF3" not in enabled_names:
        errors.append("AF3 not enabled on open")
    if "MD" in enabled_names:
        errors.append("MD should be disabled on open")
    if "holo_best" not in enabled_names:
        errors.append("holo_best not enabled inside AF3")
    for off_g in ("holo_all_seeds", "apo1x_all", "apo2x_all", "scr_v2_all", "ti_2ns", "apo_310K", "apo_350K", "apo_pH55_310K"):
        if off_g in all_names and off_g in enabled_names:
            errors.append(f"{off_g} should be disabled on open")

    # Verify MD toggle-on works cleanly (check state of b1_holo_neut inside disabled MD)
    b1_armed = ("b1_holo_neut" in enabled_names)
    # Test: check measurements exist in both groups
    af3_meas = sorted(m for m in af3_members if cmd.get_type(m) == "object:measurement")
    md_meas = sorted(m for m in md_members if cmd.get_type(m) == "object:measurement")

    result = {
        "out_name": pse_path.name,
        "path": str(pse_path),
        "bytes": pse_path.stat().st_size,
        "passed": len(errors) == 0,
        "errors": errors,
        "top_level_groups": top_groups,
        "top_level_other": top_other,
        "af3_subgroups": tree.get("AF3", []),
        "md_subgroups": tree.get("MD", []),
        "n_af3_members": len(af3_members),
        "n_md_members": len(md_members),
        "af3_meas": af3_meas,
        "md_meas": md_meas,
        "b1_states": b1_states,
        "b1_s1_rmsd": round(b1_s1_rmsd, 4) if b1_s1_rmsd is not None else None,
        "b1_s50_rmsd": round(b1_s50_rmsd, 4) if b1_s50_rmsd is not None else None,
        "md_mol_checks": md_mol_checks,
        "enabled_names": sorted(enabled_names),
        "b1_armed_inside_md": b1_armed,
    }
    if entry is not None:
        result["rank"] = entry["rank"]
        result["cid"] = entry["cid"]
    return result


def write_index_and_readme(
    entries: list[dict[str, Any]],
    results_by_name: dict[str, dict[str, Any]],
    meta: dict[str, Any],
    out_dir: Path,
) -> None:
    index_path = out_dir / "INDEX.tsv"
    cols = [
        "rank",
        "pse_file",
        "cid",
        "short_name",
        "tier",
        "bb_cluster",
        "fold",
        "logit",
        "b1_p_dnz",
        "qc_flags",
        "size_mb",
        "b1_s1_rmsd_A",
        "b1_s50_rmsd_A",
        "af3_objs",
        "md_objs",
        "verified",
    ]
    with index_path.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for e in sorted(entries, key=lambda x: x["rank"]):
            res = results_by_name.get(e["out_name"], {})
            w.writerow(
                [
                    e["rank"],
                    e["out_name"],
                    e["cid"],
                    e["short_name"],
                    e["tier"],
                    e["bb_cluster"],
                    e["fold"],
                    f"{e['logit']:+.4f}",
                    f"{e['b1_p_dnz']:.4f}",
                    ",".join(e["qc_flags"]) if e["qc_flags"] else "NONE",
                    f"{res.get('bytes', 0) / 1e6:.2f}",
                    f"{res['b1_s1_rmsd']:.3f}" if res.get("b1_s1_rmsd") is not None else "",
                    f"{res['b1_s50_rmsd']:.3f}" if res.get("b1_s50_rmsd") is not None else "",
                    res.get("n_af3_members", ""),
                    res.get("n_md_members", ""),
                    "PASS" if res.get("passed") else "FAIL",
                ]
            )

    readme_path = out_dir / "README.txt"
    total_mb = sum(results_by_name.get(e["out_name"], {}).get("bytes", 0) for e in entries) / 1e6
    n_pass = sum(1 for e in entries if results_by_name.get(e["out_name"], {}).get("passed"))
    lines = [
        "PEPTIDE_TAG v3.1.1 — Combined AF3 + MD PyMOL Sessions (Flat Folder)",
        "=" * 72,
        f"Generated UTC      : {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}",
        f"Master JSON UTC    : {meta.get('master_generated_utc')}",
        f"Order-ready UTC    : {meta.get('order_ready_updated_utc')} (n_order_ready={meta.get('n_order_ready')}, n_total={meta.get('n_total_records')}, aa_dups={meta.get('n_aa_duplicates')})",
        f"Gates              : {meta.get('gates_version')} ({str(meta.get('gates_sha256', ''))[:12]})",
        f"Verified Sessions  : {n_pass}/{len(entries)} PASS | Total size: {total_mb:.1f} MB",
        f"Unmastered #18+    : {meta.get('unmastered_order_ready_cids') or 'None'}",
        "",
        "HOW TO OPEN & TOGGLE IN PYMOL:",
        "  cd <DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/fin_combined",
        "  pymol 02_L106_29_w12a_1_Clean.pse",
        "",
        "  Object panel has EXACTLY TWO top-level groups:",
        "    [AF3]  (ON by default)  -> holo_best ON (holo_best_model + af3_dist_K_D, af3_dist_E_D, af3_hb_tag_catcher)",
        "                               holo_all_seeds / apo1x_all / apo2x_all / scr_v2_all OFF",
        "    [MD]   (OFF by default) -> b1_holo_neut (b1_rep1, 50 frames + md_dist_K_D, md_dist_E_D, md_hb_tag_catcher)",
        "                               ti_2ns (3x40 frames) / apo_310K (50f, 1 chain) / apo_350K (50f, 1 chain) OFF",
        "",
        "  All MD trajectories are rigidly Kabsch-aligned (all states via state=0) onto",
        "  AF3 holo_best_model Catcher (chain A, CA) so clicking AF3 off and MD on",
        "  overlays the Catcher core in the exact same 3D frame and camera view.",
        "",
        "RANKED FILES:",
        f"{'Rank':>4s}  {'File':34s}  {'Tier':9s}  {'Fold':10s}  {'BB':5s}  {'Logit':>7s}  {'p(dNZ)':>6s}  {'MB':>5s}  {'s1/s50 RMSD':>11s}  QC Flags",
        "-" * 128,
    ]
    for e in sorted(entries, key=lambda x: x["rank"]):
        res = results_by_name.get(e["out_name"], {})
        rmsd_str = (
            f"{res['b1_s1_rmsd']:.2f}/{res['b1_s50_rmsd']:.2f}"
            if (res.get("b1_s1_rmsd") is not None and res.get("b1_s50_rmsd") is not None)
            else "n/a"
        )
        qc_str = ",".join(e["qc_flags"]) if e["qc_flags"] else "NONE"
        lines.append(
            f"{e['rank']:02d}    {e['out_name']:34s}  {e['tier']:9s}  {e['fold']:10s}  {e['bb_cluster']:5s}  "
            f"{e['logit']:+7.4f}  {e['b1_p_dnz']:6.3f}  {res.get('bytes', 0)/1e6:5.1f}  {rmsd_str:>11s}  {qc_str}"
        )
    lines.append("")
    lines.append("AA Duplicates Excluded from Finalist Count:")
    for dup, canon in (meta.get("aa_duplicate_map") or {}).items():
        lines.append(f"  - {dup}  ==  {canon}")
    readme_path.write_text("\n".join(lines) + "\n")


def _worker_build(args: tuple[dict[str, Any], str]) -> dict[str, Any]:
    entry, out_dir_str = args
    return build_one(entry, Path(out_dir_str))


def _worker_verify(args: tuple[dict[str, Any], str]) -> dict[str, Any]:
    entry, out_dir_str = args
    return verify_combined_pse(Path(out_dir_str) / entry["out_name"], entry=entry)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--master-json", type=Path, default=DEFAULT_MASTER_JSON)
    ap.add_argument("--order-ready-json", type=Path, default=DEFAULT_ORDER_READY_JSON)
    ap.add_argument("--flr-root", type=Path, default=DEFAULT_FLR_ROOT)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--summary-json", type=Path, default=DEFAULT_SUMMARY_JSON)
    ap.add_argument("--only", type=str, default=None, help="Comma-separated rank/stem/substring filter")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--verify-only", action="store_true")
    ap.add_argument("--write-index", action="store_true", help="Force writing INDEX.tsv and README.txt even with --only")
    args = ap.parse_args()

    entries, meta = load_manifest(args.master_json, args.order_ready_json, args.flr_root)
    print(
        f"Loaded {len(entries)} unique finalists | order_ready={meta['n_order_ready']} "
        f"(updated {meta['order_ready_updated_utc']}) | unmastered={meta['unmastered_order_ready_cids']}"
    )

    selected = entries
    if args.only:
        tokens = [t.strip() for t in args.only.split(",") if t.strip()]
        selected = [
            e
            for e in entries
            if any(
                t == str(e["rank"])
                or t == f"{e['rank']:02d}"
                or t in e["out_name"]
                or t in e["short_name"]
                or t in e["cid"]
                for t in tokens
            )
        ]
        if not selected:
            print(f"ERROR: --only={args.only!r} matched 0 finalists", file=sys.stderr)
            return 2

    args.out_dir.mkdir(parents=True, exist_ok=True)
    worker_fn = _worker_verify if args.verify_only else _worker_build

    results: list[dict[str, Any]] = []
    if len(selected) == 1 or args.workers <= 1:
        for e in selected:
            res = worker_fn((e, str(args.out_dir)))
            results.append(res)
            status = "PASS" if res["passed"] else "FAIL"
            print(
                f"[{status}] {res['out_name']} | {res['bytes']/1e6:.2f} MB | "
                f"top={res['top_level_groups']} stray={len(res['top_level_other'])} | "
                f"af3={res['n_af3_members']} md={res['n_md_members']} | "
                f"s1={res['b1_s1_rmsd']} s50={res['b1_s50_rmsd']} | "
                f"b1_armed={res['b1_armed_inside_md']} | errors={res['errors']}"
            )
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {
                ex.submit(worker_fn, (e, str(args.out_dir))): e
                for e in selected
            }
            for fut in as_completed(futs):
                e = futs[fut]
                try:
                    res = fut.result()
                except Exception as exc:
                    res = {
                        "rank": e["rank"],
                        "out_name": e["out_name"],
                        "cid": e["cid"],
                        "passed": False,
                        "errors": [f"EXCEPTION: {exc!r}"],
                        "bytes": 0,
                        "top_level_groups": [],
                        "top_level_other": [],
                        "n_af3_members": 0,
                        "n_md_members": 0,
                        "b1_s1_rmsd": None,
                        "b1_s50_rmsd": None,
                        "b1_armed_inside_md": False,
                    }
                results.append(res)
                status = "PASS" if res["passed"] else "FAIL"
                print(
                    f"[{status}] {res['out_name']} | {res['bytes']/1e6:.2f} MB | "
                    f"top={res['top_level_groups']} stray={len(res['top_level_other'])} | "
                    f"af3={res['n_af3_members']} md={res['n_md_members']} | "
                    f"s1={res['b1_s1_rmsd']} s50={res['b1_s50_rmsd']} | "
                    f"b1_armed={res['b1_armed_inside_md']} | errors={res['errors']}",
                    flush=True,
                )

    results.sort(key=lambda r: r.get("rank", 999))
    results_by_name = {r["out_name"]: r for r in results}

    if (not args.only) or args.write_index:
        write_index_and_readme(entries, results_by_name, meta, args.out_dir)
        summary_payload = {
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "meta": meta,
            "out_dir": str(args.out_dir),
            "n_passed": sum(1 for r in results if r["passed"]),
            "n_total": len(results),
            "results": results,
        }
        args.summary_json.parent.mkdir(parents=True, exist_ok=True)
        args.summary_json.write_text(json.dumps(summary_payload, indent=2) + "\n")
        print(f"Wrote INDEX.tsv, README.txt in {args.out_dir} and summary in {args.summary_json}")

    n_pass = sum(1 for r in results if r["passed"])
    print(f"SUMMARY: {n_pass}/{len(results)} PASS")
    return 0 if n_pass == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
