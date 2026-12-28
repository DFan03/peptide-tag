#!/usr/bin/env python3
"""Build a verified single-finalist PyMOL review pack (.pse + md_trajs) on `work`.

Produces under `<out_base>/<cid>/`:
  - `<cid>_all_af3.pse`   All unique AF3 holo/apo1x/apo2x/scr_v2 models (0 MBP/sfGFP/Fc)
                          with mode=2 3.5 A cyan Tag<->Catcher H-bonds.
  - `md_trajs/`           Unwrapped, co-localized protein-only `.dcd` + `_top.pdb` legs
                          (`b1`, `ti`, true 1-chain `apo_310K` / `apo_350K` / opt `apo_pH55`).
  - `<cid>_all_md.pse`    Playable multi-state MD session aligned on `b1_rep1` Chain A CA
                          with dynamic state=0 distances & mode=2 3.5 A cyan H-bonds.
  - `manifest.json`       Machine-readable verification & metadata manifest.
  - `README.txt`          Plain-English review instructions with <WORKSTATION> path.

Invocation (orchestrated on `work`):
  python3 build_single_finalist_review_pack.py --mode all --cid <cid>

Internally dispatches:
  - `<cphmd_python> <self> --mode strip ...`   (mdtraj PBC unwrap & DCD stripping)
  - `<pymol_python> <self> --mode pse ...`    (headless PyMOL build + reload gate)
"""

import argparse
import collections
import json
import os
import re
import shlex
import subprocess
import sys
from datetime import datetime, timezone
from typing import Callable, Dict, List, Optional, Sequence, Tuple


DEFAULT_OUT_BASE = (
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/finalists_live_review"
)
DEFAULT_ORDER_JSON = (
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/order_ready_candidates_v311.json"
)
DEFAULT_ORCH_MANIFEST = (
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/stage2_orchestrator_manifest.json"
)
DEFAULT_LOCKED7_MANIFEST = (
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/"
    "v311_locked7_af3_sessions_2026-12-22/manifest.json"
)
DEFAULT_RUNS_ROOT = "<DATA_ROOT>/peptide_tag/runs"
DEFAULT_CPHMD_PYTHON = "<DATA_ROOT>/miniforge3/envs/cphmd/bin/python"
DEFAULT_PYMOL_PYTHON = "<DATA_ROOT>/miniforge3/envs/pymol/bin/python"
DEFAULT_RECOVERY_HOSTS: Tuple[str, ...] = ("cloud", "cloud2")
DEFAULT_CLOUD_OVERFLOW_ROOT = "<DATA_ROOT>/peptide_tag/runs/colab_overflow"
DEFAULT_CLOUD_STRIP_PYTHON = "/data/miniforge3/envs/openmm/bin/python"
DEFAULT_CLOUD_STRIPPER = (
    "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints/strip_protein_dcd.py"
)

# Standardized saved frame counts per leg group across ALL finalists.
# Native OpenMM outputs (50 ps/frame): b1_holo_neut (10 ns) = 200 frames,
# ti_2ns (2 ns) = 40 frames, apo_* (5 ns) = 100 frames.
STANDARD_FRAMES_BY_GROUP: Dict[str, int] = {
    "b1_holo_neut": 50,
    "ti_2ns": 40,
    "apo_310K": 50,
    "apo_350K": 50,
    "apo_pH55_310K": 50,
}

DF_VMLINUX_PREFIX = (
    "/home/df/mnt/work/protein-design/peptide_tag/deliverables/pymol/"
    "finalists_live_review"
)

BAD_DIR_TOKENS = ("contaminated", ".bak", "_bak", "aborted", "merged_preds")
HOST_BAN_TOKENS = ("mbp", "sfgfp", "fc_c3", "fc+c3", "dll4")


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _is_bad_dir(path: str) -> bool:
    low = path.lower()
    return any(tok in low for tok in BAD_DIR_TOKENS) or any(
        tok in low for tok in HOST_BAN_TOKENS
    )


def _atomic_write_json(path: str, payload: dict) -> None:
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    os.replace(tmp, path)


def _load_json(path: str) -> dict:
    with open(path, "r", encoding="utf-8") as fh:
        return json.load(fh)


def _parse_triad_entry(raw) -> Tuple[str, int]:
    if isinstance(raw, (list, tuple)) and len(raw) == 2:
        return str(raw[0]).strip(), int(re.sub(r"\D+", "", str(raw[1])))
    if isinstance(raw, str) and ":" in raw:
        ch, rest = raw.split(":", 1)
        return ch.strip(), int(re.sub(r"\D+", "", rest))
    raise ValueError(f"Unrecognized triad residue format: {raw!r}")


def resolve_candidate_metadata(
    cid: str,
    order_json: str,
    orch_manifest: str,
    locked7_manifest: str,
) -> dict:
    """Resolve candidate aliases, triad, metrics, and seed paths."""
    order_entry = None
    if os.path.exists(order_json):
        od = _load_json(order_json)
        for c in od.get("candidates", []):
            if c.get("catcher_id") == cid or c.get("name") == cid:
                order_entry = c
                break

    orch_entry = None
    if os.path.exists(orch_manifest):
        om = _load_json(orch_manifest)
        for c in om.get("candidates", []):
            if c.get("catcher_id") == cid:
                orch_entry = c
                break
        if orch_entry is None and order_entry is not None:
            nm = order_entry.get("name")
            for c in om.get("candidates", []):
                if nm and (c.get("name") == nm or c.get("catcher_id") == nm):
                    orch_entry = c
                    break

    locked7_entry = None
    if os.path.exists(locked7_manifest):
        l7 = _load_json(locked7_manifest)
        for f in l7.get("finalists", []):
            if f.get("catcher_id") == cid or f.get("short_name") == cid:
                locked7_entry = f
                break

    aliases = [cid]
    if order_entry and order_entry.get("name") and order_entry["name"] not in aliases:
        aliases.append(order_entry["name"])
    if orch_entry and orch_entry.get("name") and orch_entry["name"] not in aliases:
        aliases.append(orch_entry["name"])
    if (
        locked7_entry
        and locked7_entry.get("short_name")
        and locked7_entry["short_name"] not in aliases
    ):
        aliases.append(locked7_entry["short_name"])

    triad = None
    if order_entry and isinstance(order_entry.get("triad"), dict):
        tr = order_entry["triad"]
        if all(k in tr for k in ("lys", "asx", "glu")):
            triad = {
                "lys": _parse_triad_entry(tr["lys"]),
                "asx": _parse_triad_entry(tr["asx"]),
                "glu": _parse_triad_entry(tr["glu"]),
            }
    if triad is None and orch_entry and all(k in orch_entry for k in ("lys", "asx", "glu")):
        triad = {
            "lys": _parse_triad_entry(orch_entry["lys"]),
            "asx": _parse_triad_entry(orch_entry["asx"]),
            "glu": _parse_triad_entry(orch_entry["glu"]),
        }
    if triad is None and locked7_entry and isinstance(locked7_entry.get("triad"), dict):
        tr = locked7_entry["triad"]
        if all(k in tr for k in ("lys", "asx", "glu")):
            triad = {
                "lys": _parse_triad_entry(tr["lys"]),
                "asx": _parse_triad_entry(tr["asx"]),
                "glu": _parse_triad_entry(tr["glu"]),
            }
    if triad is None:
        raise RuntimeError(
            f"Fail-closed: could not resolve catalytic triad (lys/asx/glu) for {cid}"
        )

    short_name = aliases[1] if len(aliases) > 1 else cid
    # Keep short label compact if name == full catcher_id
    if short_name == cid and "_generated_prep_" in cid:
        m = re.search(r"(L\d+_\d+)_generated_prep_(\w+)$", cid)
        if m:
            short_name = f"{m.group(1)}_{m.group(2)}"

    s2 = (order_entry or {}).get("stage2_score", {}) or {}
    return {
        "cid": cid,
        "short_name": short_name,
        "aliases": aliases,
        "triad": {k: [v[0], int(v[1])] for k, v in triad.items()},
        "chemistry": (order_entry or {}).get("chemistry")
        or (orch_entry or {}).get("chemistry")
        or "KD",
        "fold_class": (orch_entry or {}).get("fold_class", "unknown"),
        "scored_utc": (order_entry or {}).get("scored_utc"),
        "work_input_cif": (orch_entry or {}).get("work_input_cif")
        or (orch_entry or {}).get("holo_cif_s101"),
        "work_sync_dir": (orch_entry or {}).get("work_sync_dir"),
        "order_lock_recommended": (order_entry or {}).get("order_lock_recommended"),
        "stage2_logit": s2.get("logit"),
        "stage2_prob": s2.get("prob"),
        "activity_barrier_index": s2.get("activity_barrier_index"),
        "qc_warnings": s2.get("qc_warnings", []),
        "b1_eval": (order_entry or {}).get("b1_eval", {}),
        "ti_eval": (order_entry or {}).get("ti_eval", {}),
        "apo_eval": (order_entry or {}).get("apo_eval", {}),
    }


def _classify_af3_subdir_mode(dirname: str, alias: str) -> Optional[str]:
    """Match exact AF3 mode subdirs for alias, avoiding prefix collisions like w12a_1 vs w12a_12."""
    low = dirname.lower()
    if any(tok in low for tok in BAD_DIR_TOKENS) or any(
        tok in low for tok in HOST_BAN_TOKENS
    ):
        return None
    if dirname == "holo":
        return "holo"
    if dirname == "apo1x":
        return "apo1x"
    if dirname == "apo2x":
        return "apo2x"
    if dirname in ("sel_tag_scr_v2", "scr_v2"):
        return "scr_v2"
    prefix = f"{alias}__"
    if not dirname.startswith(prefix):
        return None
    tail = dirname[len(prefix) :]
    if tail == "holo" or tail.startswith("holo_"):
        return "holo"
    if tail == "apo1x" or tail.startswith("apo1x_"):
        return "apo1x"
    if tail == "apo2x" or tail.startswith("apo2x_"):
        return "apo2x"
    if tail in ("sel_tag_scr_v2", "scr_v2") or tail.startswith("sel_tag_scr_v2_"):
        return "scr_v2"
    return None


def _dir_has_seed_samples(dpath: str) -> bool:
    if not os.path.isdir(dpath):
        return False
    for sub in os.listdir(dpath):
        if re.match(r"^seed-\d+_sample-\d+$", sub):
            sp = os.path.join(dpath, sub)
            if os.path.isdir(sp) and any(f.endswith("_model.cif") for f in os.listdir(sp)):
                return True
    return False


def resolve_af3_dirs(meta: dict, runs_root: str) -> List[Tuple[str, str]]:
    """Return unique (mode, dir_path) pairs for holo/apo1x/apo2x/scr_v2."""
    aliases = meta["aliases"]
    found: List[Tuple[str, str]] = []
    seen_dirs = set()

    def _add(mode: str, dpath: str) -> None:
        rp = os.path.realpath(dpath)
        if rp in seen_dirs or _is_bad_dir(dpath):
            return
        if _dir_has_seed_samples(dpath):
            seen_dirs.add(rp)
            found.append((mode, dpath))

    wic = meta.get("work_input_cif")
    if wic:
        parts = os.path.normpath(wic).split(os.sep)
        # Case A: .../af3_2stage/{s1_holo_preds,s2_apo1x_preds,s3_rest_preds}/<dir>/...
        if "af3_2stage" in parts:
            idx = parts.index("af3_2stage")
            a2s = os.sep.join(parts[: idx + 1])
            for sub in ("s1_holo_preds", "s2_apo1x_preds", "s3_rest_preds"):
                sp = os.path.join(a2s, sub)
                if not os.path.isdir(sp):
                    continue
                for dn in sorted(os.listdir(sp)):
                    full = os.path.join(sp, dn)
                    if not os.path.isdir(full):
                        continue
                    for al in aliases:
                        mode = _classify_af3_subdir_mode(dn, al)
                        if mode is not None:
                            _add(mode, full)
                            break
        # Case B: .../min_bundle/<cid>/<mode>/...
        if "min_bundle" in parts:
            idx = parts.index("min_bundle")
            mb_root = os.sep.join(parts[: idx + 1])
            for al in aliases:
                cd = os.path.join(mb_root, al)
                if not os.path.isdir(cd):
                    continue
                for dn in sorted(os.listdir(cd)):
                    full = os.path.join(cd, dn)
                    if not os.path.isdir(full):
                        continue
                    mode = _classify_af3_subdir_mode(dn, al)
                    if mode is not None:
                        _add(mode, full)
        # Case C: .../af3_preds/<cid>__<mode>/...
        if "af3_preds" in parts:
            idx = parts.index("af3_preds")
            ap_root = os.sep.join(parts[: idx + 1])
            if os.path.isdir(ap_root):
                for dn in sorted(os.listdir(ap_root)):
                    full = os.path.join(ap_root, dn)
                    if not os.path.isdir(full):
                        continue
                    for al in aliases:
                        mode = _classify_af3_subdir_mode(dn, al)
                        if mode is not None:
                            _add(mode, full)
                            break

    # Case D: bounded fallback search if holo still missing
    if not any(m == "holo" for m, _ in found) and os.path.isdir(runs_root):
        for wave_name in sorted(os.listdir(runs_root)):
            wave_p = os.path.join(runs_root, wave_name)
            if not os.path.isdir(wave_p) or _is_bad_dir(wave_p):
                continue
            cand_roots = [
                os.path.join(wave_p, "af3_preds"),
                os.path.join(wave_p, "min_bundle"),
            ]
            for root_dir, dirs, _files in os.walk(wave_p):
                depth = root_dir[len(wave_p) :].count(os.sep)
                if depth > 5:
                    dirs[:] = []
                    continue
                dirs[:] = [d for d in sorted(dirs) if not _is_bad_dir(os.path.join(root_dir, d))]
                base = os.path.basename(root_dir)
                if base in ("s1_holo_preds", "s2_apo1x_preds", "s3_rest_preds", "af3_preds"):
                    cand_roots.append(root_dir)
                elif base == "min_bundle":
                    for al in aliases:
                        cd = os.path.join(root_dir, al)
                        if os.path.isdir(cd):
                            for dn in sorted(os.listdir(cd)):
                                mode = _classify_af3_subdir_mode(dn, al)
                                if mode is not None:
                                    _add(mode, os.path.join(cd, dn))
            for cr in cand_roots:
                if not os.path.isdir(cr):
                    continue
                for dn in sorted(os.listdir(cr)):
                    full = os.path.join(cr, dn)
                    if not os.path.isdir(full):
                        continue
                    for al in aliases:
                        mode = _classify_af3_subdir_mode(dn, al)
                        if mode is not None:
                            _add(mode, full)
                            break

    if not any(m == "holo" for m, _ in found):
        raise RuntimeError(
            f"Fail-closed: no AF3 holo sample dirs found for {meta['cid']} (aliases={aliases})"
        )
    return found


def _leg_dir_ready(dpath: str) -> bool:
    if not os.path.isdir(dpath) or _is_bad_dir(dpath):
        return False
    files = os.listdir(dpath)
    has_done = any(f.startswith(".done_") for f in files)
    has_top = any(f.endswith("_solvated.pdb") or f.endswith("_protein.pdb") for f in files)
    has_traj_or_fin = any(
        f.endswith(".dcd") or f.endswith("_final.pdb") for f in files
    )
    return has_done and has_top and has_traj_or_fin


def resolve_md_legs(meta: dict, runs_root: str) -> List[Tuple[str, str, int, str]]:
    """Return ordered list of (leg_name, group_name, target_n_frames, src_dir)."""
    aliases = meta["aliases"]
    search_roots: List[str] = []

    def _push_root(p: Optional[str]) -> None:
        if p and os.path.isdir(p) and not _is_bad_dir(p):
            rp = os.path.realpath(p)
            if rp not in [os.path.realpath(x) for x in search_roots]:
                search_roots.append(p)

    _push_root(meta.get("work_sync_dir"))
    for rel in (
        "track_b_v311_2026-12-21",
        "wave13_w10o_prod_2026-12-22/stage2_md",
        "wave12a_e2e_v311_2026-12-21/stage2_md",
        "cloud2_stage2_md",
        "wave12a_pilot_v2_2026-12-21/stage2_md",
        "t5v_sib3_stage2_md_2026-12-18",
    ):
        _push_root(os.path.join(runs_root, rel))

    if os.path.isdir(runs_root):
        for name in sorted(os.listdir(runs_root)):
            p = os.path.join(runs_root, name)
            if os.path.isdir(p) and ("stage2_md" in name or "track_b" in name):
                _push_root(p)
            s2 = os.path.join(p, "stage2_md")
            if os.path.isdir(s2):
                _push_root(s2)

    leg_specs = [
        ("b1_rep1", "b1_holo_neut", STANDARD_FRAMES_BY_GROUP["b1_holo_neut"], [f"b1_holo_neut_{a}_rep1" for a in aliases]),
        ("b1_rep2", "b1_holo_neut", STANDARD_FRAMES_BY_GROUP["b1_holo_neut"], [f"b1_holo_neut_{a}_rep2" for a in aliases]),
        ("b1_rep3", "b1_holo_neut", STANDARD_FRAMES_BY_GROUP["b1_holo_neut"], [f"b1_holo_neut_{a}_rep3" for a in aliases]),
        ("ti_rep1", "ti_2ns", STANDARD_FRAMES_BY_GROUP["ti_2ns"], [f"{a}__ti_2ns_rep1" for a in aliases]),
        ("ti_rep2", "ti_2ns", STANDARD_FRAMES_BY_GROUP["ti_2ns"], [f"{a}__ti_2ns_rep2" for a in aliases]),
        ("ti_rep3", "ti_2ns", STANDARD_FRAMES_BY_GROUP["ti_2ns"], [f"{a}__ti_2ns_rep3" for a in aliases]),
        ("apo_310K", "apo_310K", STANDARD_FRAMES_BY_GROUP["apo_310K"], [f"{a}_apo_pH74_310K" for a in aliases]),
        ("apo_350K", "apo_350K", STANDARD_FRAMES_BY_GROUP["apo_350K"], [f"{a}_apo_pH74_350K" for a in aliases]),
        ("apo_pH55_310K", "apo_pH55_310K", STANDARD_FRAMES_BY_GROUP["apo_pH55_310K"], [f"{a}_apo_pH55_310K" for a in aliases]),
    ]

    found: List[Tuple[str, str, int, str]] = []
    for leg_name, grp, target_n, cand_names in leg_specs:
        hit = None
        for root in search_roots:
            for cn in cand_names:
                p = os.path.join(root, cn)
                if _leg_dir_ready(p):
                    hit = p
                    break
            if hit is not None:
                break
        if hit is not None:
            found.append((leg_name, grp, target_n, hit))

    found_names = {x[0] for x in found}
    required = {"b1_rep1", "apo_310K", "apo_350K"}
    missing_req = sorted(required - found_names)
    if missing_req:
        raise RuntimeError(
            f"Fail-closed: missing required MD legs {missing_req} for {meta['cid']} "
            f"(found={sorted(found_names)})"
        )
    return found


def unwrap_and_colocalize(traj):
    """Covalent-bond BFS PBC unwrap + 27-image whole-chain co-localization onto largest chain."""
    import numpy as np

    top = traj.topology
    n_atoms = top.n_atoms
    adj = [[] for _ in range(n_atoms)]
    bond_pairs = []
    for a1, a2 in top.bonds:
        adj[a1.index].append(a2.index)
        adj[a2.index].append(a1.index)
        bond_pairs.append((a1.index, a2.index))

    comp_id = [-1] * n_atoms
    comps = []
    for i in range(n_atoms):
        if comp_id[i] != -1:
            continue
        q = collections.deque([i])
        comp_id[i] = len(comps)
        members = [i]
        while q:
            u = q.popleft()
            for v in adj[u]:
                if comp_id[v] == -1:
                    comp_id[v] = comp_id[i]
                    q.append(v)
                    members.append(v)
        comps.append(members)

    comps.sort(key=len, reverse=True)

    xyz_out = traj.xyz.copy()
    has_box = traj.unitcell_vectors is not None
    shifts_27 = np.array(
        [(ix, iy, iz) for ix in (-1, 0, 1) for iy in (-1, 0, 1) for iz in (-1, 0, 1)],
        dtype=np.float64,
    )

    for f in range(traj.n_frames):
        if not has_box:
            continue
        box = traj.unitcell_vectors[f].astype(np.float64)
        inv_box = np.linalg.inv(box)
        pos = xyz_out[f].astype(np.float64)

        visited = np.zeros(n_atoms, dtype=bool)
        for members in comps:
            root = members[0]
            visited[root] = True
            q = collections.deque([root])
            while q:
                u = q.popleft()
                pu = pos[u]
                for v in adj[u]:
                    if not visited[v]:
                        dv = pos[v] - pu
                        frac = dv @ inv_box
                        frac -= np.round(frac)
                        pos[v] = pu + (frac @ box)
                        visited[v] = True
                        q.append(v)

        ref_pts = pos[comps[0]]
        ref_com = ref_pts.mean(axis=0)
        for members in comps[1:]:
            pts = pos[members]
            com = pts.mean(axis=0)
            d_frac = (com - ref_com) @ inv_box
            d_shift = -np.round(d_frac) @ box
            pts_base = pts + d_shift
            best_d2 = float("inf")
            best_vec = np.zeros(3)
            base_com = pts_base.mean(axis=0)
            for s in shifts_27:
                vec = s @ box
                d2 = np.sum((ref_pts[::4] - (base_com + vec)) ** 2, axis=1).min()
                if d2 < best_d2:
                    best_d2 = d2
                    best_vec = vec
            pos[members] = pts_base + best_vec

        pos -= pos.mean(axis=0)
        xyz_out[f] = pos.astype(np.float32)

    out = traj[:]
    out.xyz = xyz_out
    max_bond_A = 0.0
    if bond_pairs:
        bp = np.array(bond_pairs, dtype=np.int32)
        for f in range(out.n_frames):
            d_nm = np.linalg.norm(out.xyz[f, bp[:, 0]] - out.xyz[f, bp[:, 1]], axis=1)
            mx = float(d_nm.max()) * 10.0
            if mx > max_bond_A:
                max_bond_A = mx
    return out, max_bond_A, len(comps)


def compute_uniform_frame_indices(raw_n: int, target_n: int) -> List[int]:
    """Return strictly sorted unique frame indices subsampling raw_n -> target_n.

    Preserves frame 0 (first) and frame raw_n-1 (last) whenever raw_n >= 2 and target_n >= 2.
    When raw_n <= target_n, returns all frames [0..raw_n-1] without duplicating frames.
    """
    raw_n = int(raw_n)
    target_n = int(target_n)
    if raw_n <= 0:
        raise ValueError(f"raw_n must be > 0, got {raw_n}")
    if target_n <= 0:
        raise ValueError(f"target_n must be > 0, got {target_n}")
    if raw_n <= target_n:
        return list(range(raw_n))
    if target_n == 1:
        return [0]
    idx = sorted({int(round(i * (raw_n - 1) / (target_n - 1))) for i in range(target_n)})
    if idx[0] != 0 or idx[-1] != raw_n - 1 or len(idx) != target_n:
        raise RuntimeError(
            f"Uniform subsampling invariant failed for raw_n={raw_n}, target_n={target_n}: "
            f"len={len(idx)}, first={idx[0]}, last={idx[-1]}"
        )
    return idx


def select_consensus_ss_states(n_states: int, max_samples: int = 5) -> List[int]:
    """Return strictly increasing 1-indexed state numbers sampled evenly across [1..n_states]."""
    n_states = int(n_states)
    max_samples = int(max_samples)
    if n_states <= 0:
        raise ValueError(f"n_states must be > 0, got {n_states}")
    if max_samples <= 0:
        raise ValueError(f"max_samples must be > 0, got {max_samples}")
    if n_states == 1:
        return [1]
    if n_states <= max_samples:
        return list(range(1, n_states + 1))
    if max_samples == 1:
        return [max(1, n_states // 2)]
    return sorted(
        {
            max(1, min(n_states, int(round(1 + i * (n_states - 1) / (max_samples - 1)))))
            for i in range(max_samples)
        }
    )


def majority_vote_ss(
    votes_by_res: Dict[Tuple[str, int], Sequence[str]],
    fallback_mid: Optional[Dict[Tuple[str, int], str]] = None,
) -> Dict[Tuple[str, int], str]:
    """Return consensus H/S/L secondary structure per (chain, resv) from multi-state DSS votes."""
    priority = ("H", "S", "L")
    result: Dict[Tuple[str, int], str] = {}
    for key, raw_votes in votes_by_res.items():
        norm_votes = [v if v in ("H", "S") else "L" for v in raw_votes]
        if not norm_votes:
            mid = (fallback_mid or {}).get(key, "L")
            result[key] = mid if mid in ("H", "S") else "L"
            continue
        counts = collections.Counter(norm_votes)
        best_n = max(counts.values())
        tied = [code for code, cnt in counts.items() if cnt == best_n]
        if len(tied) == 1:
            result[key] = tied[0]
        else:
            mid = (fallback_mid or {}).get(key)
            if mid in tied:
                result[key] = str(mid)
            else:
                result[key] = next(code for code in priority if code in tied)
    return result


def assign_consensus_ss(
    cmd_mod, obj_name: str, n_states: int, max_samples: int = 5
) -> dict:
    """Assign trajectory-wide consensus secondary structure on a PyMOL object and rebuild."""
    sample_states = select_consensus_ss_states(n_states, max_samples=max_samples)
    if n_states <= 1 or len(sample_states) <= 1:
        cmd_mod.dss(obj_name, state=1)
        cmd_mod.rebuild(obj_name)
        ca_ss: Dict[Tuple[str, int], str] = {}
        cmd_mod.iterate(
            f"({obj_name}) and name CA",
            "ca_ss[(chain, resv)] = ss",
            space={"ca_ss": ca_ss},
        )
        return {
            "ss_S_count": sum(1 for v in ca_ss.values() if v == "S"),
            "ss_H_count": sum(1 for v in ca_ss.values() if v == "H"),
            "ss_L_count": sum(1 for v in ca_ss.values() if v not in ("H", "S")),
            "ss_sample_states": sample_states,
        }

    mid_state = sample_states[len(sample_states) // 2]
    votes: Dict[Tuple[str, int], List[str]] = {}
    mid_map: Dict[Tuple[str, int], str] = {}
    method = "consensus_dss"
    try:
        for st in sample_states:
            cmd_mod.dss(obj_name, state=st)
            cur: Dict[Tuple[str, int], str] = {}
            cmd_mod.iterate(
                f"({obj_name}) and name CA",
                "cur[(chain, resv)] = ss",
                space={"cur": cur},
            )
            for k, code in cur.items():
                norm = code if code in ("H", "S") else "L"
                votes.setdefault(k, []).append(norm)
                if st == mid_state:
                    mid_map[k] = norm
        cons = majority_vote_ss(votes, fallback_mid=mid_map)
        cmd_mod.alter(
            f"({obj_name})",
            "ss = ss_map.get((chain, resv), ss)",
            space={"ss_map": cons},
        )
        ca_ss = cons
    except Exception as exc:
        print(
            f"WARN [CONSENSUS_SS_FALLBACK] {obj_name}: {type(exc).__name__}: {exc}; "
            f"falling back to cmd.dss(state={mid_state})",
            file=sys.stderr,
            flush=True,
        )
        method = "fallback_mid_dss"
        cmd_mod.dss(obj_name, state=mid_state)
        ca_ss = {}
        cmd_mod.iterate(
            f"({obj_name}) and name CA",
            "ca_ss[(chain, resv)] = ss",
            space={"ca_ss": ca_ss},
        )
    cmd_mod.rebuild(obj_name)
    return {
        "ss_method": method,
        "ss_S_count": sum(1 for v in ca_ss.values() if v == "S"),
        "ss_H_count": sum(1 for v in ca_ss.values() if v == "H"),
        "ss_L_count": sum(1 for v in ca_ss.values() if v not in ("H", "S")),
        "ss_sample_states": sample_states,
    }


def build_trajectory_audit(legs: Sequence[dict]) -> dict:
    """Summarize trajectory completeness and frame-count uniformity across all MD legs."""
    audit_legs: List[dict] = []
    by_group: Dict[str, set] = collections.defaultdict(set)
    n_2state = 0
    n_inconsistent = 0

    for entry in legs:
        grp = str(entry.get("group", ""))
        target_n = int(entry.get("target_n_frames") or STANDARD_FRAMES_BY_GROUP.get(grp, 0))
        saved_n = int(entry.get("saved_n_frames", entry.get("n_states", 0)))
        raw_n = int(entry.get("raw_n_frames", saved_n))
        mode = str(entry.get("mode", "unknown"))
        is_full = (mode == "dcd") and (raw_n > 2) and (saved_n > 2)
        consistent = (target_n > 0) and (saved_n == target_n) and is_full
        if not is_full:
            n_2state += 1
        if target_n > 0 and saved_n != target_n:
            n_inconsistent += 1
        by_group[grp].add(saved_n)

        if is_full and consistent:
            status = "OK"
        elif not is_full:
            status = "DEGRADED_2STATE_NO_DCD"
        else:
            status = f"FRAME_COUNT_MISMATCH_{saved_n}_VS_{target_n}"

        audit_legs.append(
            {
                "leg": str(entry.get("leg", "")),
                "group": grp,
                "mode": mode,
                "n_frames": saved_n,
                "raw_n_frames": raw_n,
                "target_n_frames": target_n,
                "is_full_traj": bool(is_full),
                "source_host": str(entry.get("source_host", "unknown")),
                "recovered_from_host": entry.get("recovered_from_host"),
                "status": status,
            }
        )

    all_full = (len(audit_legs) > 0) and (n_2state == 0)
    frame_consistency_pass = all_full and (n_inconsistent == 0)
    return {
        "standard_frames_by_group": dict(STANDARD_FRAMES_BY_GROUP),
        "total_legs": len(audit_legs),
        "n_full_traj_legs": len(audit_legs) - n_2state,
        "n_2state_legs": n_2state,
        "n_inconsistent_legs": n_inconsistent,
        "all_full_traj": all_full,
        "frame_consistency_pass": frame_consistency_pass,
        "by_group_saved_frames": {k: sorted(v) for k, v in sorted(by_group.items())},
        "legs": audit_legs,
    }


def _default_ssh_runner(
    cmd: Sequence[str], *, timeout_s: int = 180
) -> subprocess.CompletedProcess:
    return subprocess.run(
        list(cmd),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        timeout=timeout_s,
        check=False,
    )


def _find_matching_protein_pair(src_dir: str) -> Optional[Tuple[str, str]]:
    """Return (protein_dcd, protein_pdb) filenames if a stem-matched pair exists."""
    if not os.path.isdir(src_dir):
        return None
    files = set(os.listdir(src_dir))
    for fn in sorted(files):
        if fn.endswith("_protein.dcd"):
            stem = fn[: -len("_protein.dcd")]
            pdb = f"{stem}_protein.pdb"
            if pdb in files:
                dcd_p = os.path.join(src_dir, fn)
                pdb_p = os.path.join(src_dir, pdb)
                if os.path.getsize(dcd_p) > 276 and os.path.getsize(pdb_p) > 0:
                    return fn, pdb
    return None


def recover_missing_dcd_from_hosts(
    src_dir: str,
    group_name: str,
    *,
    hosts: Sequence[str] = DEFAULT_RECOVERY_HOSTS,
    overflow_root: str = DEFAULT_CLOUD_OVERFLOW_ROOT,
    strip_python: str = DEFAULT_CLOUD_STRIP_PYTHON,
    stripper_script: str = DEFAULT_CLOUD_STRIPPER,
    expected_n_atoms: Optional[int] = None,
    ssh_runner: Optional[Callable[..., subprocess.CompletedProcess]] = None,
) -> dict:
    """Recover missing *_protein.{dcd,pdb} from cloud1/cloud2 without pulling raw GB DCDs.

    Searches `<overflow_root>/*/out/<leg_basename>/` on each host ordered by newest mtime.
    Verifies atom-count parity against `expected_n_atoms` (when provided) and enforces
    `--md-mode b1_apo --expected-chains 1` on all apo legs. Strips remotely before rsync.
    """
    run_cmd = ssh_runner or _default_ssh_runner
    leg_basename = os.path.basename(src_dir.rstrip("/"))
    is_apo = group_name.startswith("apo_")
    errors: List[str] = []

    if not hosts:
        return {"recovered": False, "host": None, "remote_dir": None, "errors": ["recovery disabled"]}

    # Small python probe run on remote host to enumerate valid raw or stripped DCDs sorted newest-first.
    probe_py = (
        "import json, os, struct\n"
        f"root = {overflow_root!r}\n"
        f"leg = {leg_basename!r}\n"
        "cands = []\n"
        "if os.path.isdir(root):\n"
        "    for jname in os.listdir(root):\n"
        "        ldir = os.path.join(root, jname, 'out', leg)\n"
        "        if not os.path.isdir(ldir):\n"
        "            continue\n"
        "        files = set(os.listdir(ldir))\n"
        "        for fn in files:\n"
        "            if not fn.endswith('.dcd') or fn.endswith('_protein.dcd') or fn.startswith('.tmp_'):\n"
        "                continue\n"
        "            stem = fn[:-4]\n"
        "            solv = stem + '_solvated.pdb'\n"
        "            if solv not in files:\n"
        "                continue\n"
        "            dcd_p = os.path.join(ldir, fn)\n"
        "            sz = os.path.getsize(dcd_p)\n"
        "            if sz < 276:\n"
        "                continue\n"
        "            try:\n"
        "                with open(dcd_p, 'rb') as fh:\n"
        "                    rec1 = fh.read(4)\n"
        "                    end = '<' if struct.unpack('<i', rec1)[0] == 84 else '>'\n"
        "                    hdr = fh.read(84)\n"
        "                    if hdr[:4] != b'CORD':\n"
        "                        continue\n"
        "                    nf = struct.unpack(end + 'i', hdr[4:8])[0]\n"
        "                    fh.read(4)\n"
        "                    tlen = struct.unpack(end + 'i', fh.read(4))[0]\n"
        "                    fh.read(tlen + 4 + 4)\n"
        "                    nat = struct.unpack(end + 'i', fh.read(4))[0]\n"
        "            except Exception:\n"
        "                continue\n"
        "            mt = os.path.getmtime(dcd_p)\n"
        "            pdcd = stem + '_protein.dcd'\n"
        "            ppdb = stem + '_protein.pdb'\n"
        "            has_prot = (\n"
        "                pdcd in files and ppdb in files\n"
        "                and os.path.getsize(os.path.join(ldir, pdcd)) > 276\n"
        "                and os.path.getsize(os.path.join(ldir, ppdb)) > 0\n"
        "                and os.path.getmtime(os.path.join(ldir, pdcd)) >= mt\n"
        "            )\n"
        "            cands.append({\n"
        "                'job_dir': jname, 'leg_dir': ldir, 'stem': stem,\n"
        "                'raw_dcd': dcd_p, 'solv_pdb': os.path.join(ldir, solv),\n"
        "                'prot_dcd': os.path.join(ldir, pdcd), 'prot_pdb': os.path.join(ldir, ppdb),\n"
        "                'n_frames': nf, 'n_atoms': nat, 'mtime': mt, 'has_prot': has_prot,\n"
        "            })\n"
        "cands.sort(key=lambda x: x['mtime'], reverse=True)\n"
        "print(json.dumps(cands))\n"
    )

    for host in hosts:
        probe_cmd = [
            "ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", str(host),
            f"python3 -c {shlex.quote(probe_py)}",
        ]
        try:
            pr = run_cmd(probe_cmd, timeout_s=30)
        except Exception as exc:
            errors.append(f"{host}: probe raised {type(exc).__name__}: {exc}")
            continue
        if int(getattr(pr, "returncode", 1)) != 0:
            err_s = (getattr(pr, "stderr", "") or "").strip()[:200]
            errors.append(f"{host}: probe rc={pr.returncode} {err_s}")
            continue
        try:
            cands = json.loads((getattr(pr, "stdout", "") or "[]").strip())
        except Exception as exc:
            errors.append(f"{host}: bad probe JSON ({exc})")
            continue
        if not cands:
            continue

        for cand in cands:
            cand_nat = int(cand.get("n_atoms", -1))
            if expected_n_atoms is not None and cand_nat != int(expected_n_atoms):
                msg = (
                    f"{host}:{cand['job_dir']} atom mismatch "
                    f"(remote={cand_nat} vs work={expected_n_atoms}); skipping stale candidate"
                )
                print(f"[recover] SKIP {leg_basename}: {msg}", flush=True)
                errors.append(msg)
                continue
            if int(cand.get("n_frames", 0)) <= 2:
                errors.append(f"{host}:{cand['job_dir']} has only {cand.get('n_frames')} frames; skipping")
                continue

            if not cand.get("has_prot"):
                strip_args = [
                    shlex.quote(strip_python), "-u", shlex.quote(stripper_script),
                    "--dcd", shlex.quote(cand["raw_dcd"]),
                    "--top", shlex.quote(cand["solv_pdb"]),
                    "--out-dir", shlex.quote(cand["leg_dir"]),
                    "--stem", shlex.quote(cand["stem"]),
                ]
                if is_apo:
                    strip_args.extend(["--md-mode", "b1_apo", "--expected-chains", "1"])
                strip_cmd = [
                    "ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", str(host),
                    " ".join(strip_args),
                ]
                try:
                    sr = run_cmd(strip_cmd, timeout_s=180)
                except Exception as exc:
                    errors.append(f"{host}:{cand['job_dir']} strip raised {type(exc).__name__}: {exc}")
                    continue
                if int(getattr(sr, "returncode", 1)) != 0:
                    err_s = (getattr(sr, "stderr", "") or "").strip()[:300]
                    errors.append(f"{host}:{cand['job_dir']} strip rc={sr.returncode}: {err_s}")
                    continue

            rsync_cmd = [
                "rsync", "-az", "--partial",
                "-e", "ssh -o BatchMode=yes -o ConnectTimeout=10",
                f"--include={cand['stem']}_protein.dcd",
                f"--include={cand['stem']}_protein.pdb",
                "--exclude=*",
                f"{host}:{cand['leg_dir']}/",
                f"{src_dir}/",
            ]
            try:
                rr = run_cmd(rsync_cmd, timeout_s=120)
            except Exception as exc:
                errors.append(f"{host}:{cand['job_dir']} rsync raised {type(exc).__name__}: {exc}")
                continue
            if int(getattr(rr, "returncode", 1)) != 0:
                err_s = (getattr(rr, "stderr", "") or "").strip()[:300]
                errors.append(f"{host}:{cand['job_dir']} rsync rc={rr.returncode}: {err_s}")
                continue

            print(
                f"[recover] RECOVERED {leg_basename} from {host}:{cand['job_dir']} "
                f"(frames={cand['n_frames']}, atoms={cand_nat}) -> {src_dir}",
                flush=True,
            )
            return {
                "recovered": True,
                "host": str(host),
                "remote_dir": f"{overflow_root}/{cand['job_dir']}/out/{leg_basename}",
                "protein_dcd": f"{cand['stem']}_protein.dcd",
                "protein_pdb": f"{cand['stem']}_protein.pdb",
                "n_frames": int(cand["n_frames"]),
                "n_atoms": cand_nat,
                "errors": errors,
            }

    print(
        f"WARN [MISSING_DCD_UNRECOVERABLE] {leg_basename} not recoverable on {list(hosts)}: {errors}",
        file=sys.stderr,
        flush=True,
    )
    return {"recovered": False, "host": None, "remote_dir": None, "errors": errors}


def run_strip_stage(args) -> None:
    import numpy as np
    import mdtraj as md

    meta = resolve_candidate_metadata(
        args.cid, args.order_json, args.orch_manifest, args.locked7_manifest
    )
    leg_list = resolve_md_legs(meta, args.runs_root)
    cdir = os.path.join(args.out_base, args.cid, "md_trajs")
    os.makedirs(cdir, exist_ok=True)
    recovery_hosts = tuple(
        h.strip() for h in str(getattr(args, "recovery_hosts", "") or "").split(",") if h.strip()
    )

    entries = []
    n_dcd = 0
    n_2state = 0

    for leg_name, group_name, target_n, src_dir in leg_list:
        files = os.listdir(src_dir)
        raw_dcds = sorted(
            [f for f in files if f.endswith(".dcd") and not f.endswith("_protein.dcd")]
        )
        prot_pair = _find_matching_protein_pair(src_dir)
        solvs = sorted([f for f in files if f.endswith("_solvated.pdb")])
        fins = sorted([f for f in files if f.endswith("_final.pdb")])
        recovered_from_host: Optional[str] = None

        if not raw_dcds and prot_pair is None and recovery_hosts:
            exp_nat = None
            if solvs:
                exp_nat = int(md.load_pdb(os.path.join(src_dir, solvs[0])).topology.n_atoms)
            rec = recover_missing_dcd_from_hosts(
                src_dir,
                group_name,
                hosts=recovery_hosts,
                expected_n_atoms=exp_nat,
            )
            if rec.get("recovered"):
                recovered_from_host = str(rec["host"])
                files = os.listdir(src_dir)
                raw_dcds = sorted(
                    [f for f in files if f.endswith(".dcd") and not f.endswith("_protein.dcd")]
                )
                prot_pair = _find_matching_protein_pair(src_dir)

        prot_pdbs = sorted([f for f in files if f.endswith("_protein.pdb")])
        if not solvs and not prot_pdbs:
            raise FileNotFoundError(
                f"Missing _solvated.pdb or _protein.pdb in {src_dir}"
            )

        if raw_dcds and solvs:
            dcd_p = os.path.join(src_dir, raw_dcds[0])
            solv_p = os.path.join(src_dir, solvs[0])
            t_full = md.load(dcd_p, top=solv_p)
            raw_n = t_full.n_frames
            idx = np.array(compute_uniform_frame_indices(raw_n, target_n), dtype=int)
            prot_idx = t_full.topology.select("protein")
            t_sub = t_full.slice(idx, copy=True).atom_slice(prot_idx)
            mode = "dcd"
            source_host = "work_or_colab_raw_dcd"
            n_dcd += 1
        elif prot_pair is not None:
            pdcd, match_pdb = prot_pair
            t_full = md.load(
                os.path.join(src_dir, pdcd), top=os.path.join(src_dir, match_pdb)
            )
            raw_n = t_full.n_frames
            idx = np.array(compute_uniform_frame_indices(raw_n, target_n), dtype=int)
            prot_idx = t_full.topology.select("protein")
            t_sub = t_full.slice(idx, copy=True).atom_slice(prot_idx)
            mode = "dcd"
            source_host = (
                f"{recovered_from_host}_recovered"
                if recovered_from_host
                else "cloud_stripped_dcd"
            )
            n_dcd += 1
        else:
            if not fins or not solvs:
                raise FileNotFoundError(
                    f"Missing _solvated.pdb/_final.pdb in {src_dir}"
                )
            print(
                f"WARN [DEGRADED_2STATE_FALLBACK] {args.cid}/{leg_name}: no DCD available in {src_dir} "
                f"(after recovery hosts={list(recovery_hosts)}); falling back to 2-frame start/end!",
                file=sys.stderr,
                flush=True,
            )
            t0 = md.load(os.path.join(src_dir, solvs[0]))
            t1 = md.load(os.path.join(src_dir, fins[0]))
            prot0 = t0.topology.select("protein")
            prot1 = t1.topology.select("protein")
            if len(prot0) != len(prot1):
                raise RuntimeError(
                    f"Atom mismatch {len(prot0)} vs {len(prot1)} in {src_dir}"
                )
            t_sub = md.join([t0.atom_slice(prot0), t1.atom_slice(prot1)])
            raw_n = 2
            mode = "start_end_2state"
            source_host = "work_missing_dcd_2state"
            n_2state += 1

        t_clean, max_bond_A, n_comps = unwrap_and_colocalize(t_sub)
        if mode == "dcd":
            if max_bond_A >= 2.5:
                raise RuntimeError(
                    f"BROKEN BOND in {args.cid}/{leg_name}: max_bond_A={max_bond_A:.3f}"
                )
        else:
            bp = np.array(
                [(a1.index, a2.index) for a1, a2 in t_clean.topology.bonds],
                dtype=np.int32,
            )
            if len(bp) > 0:
                max_fin_A = (
                    float(
                        np.linalg.norm(
                            t_clean.xyz[-1, bp[:, 0]] - t_clean.xyz[-1, bp[:, 1]],
                            axis=1,
                        ).max()
                    )
                    * 10.0
                )
                if max_fin_A >= 2.5:
                    raise RuntimeError(
                        f"BROKEN FINAL BOND in {args.cid}/{leg_name}: max_fin_A={max_fin_A:.3f}"
                    )
                max_bond_A = max_fin_A

        chains_info = []
        for ch in t_clean.topology.chains:
            chains_info.append(
                {"chain_id": ch.chain_id, "n_res": len(list(ch.residues))}
            )

        # Mandatory fail-closed 1-chain monomer check on all apo trajectories
        if group_name.startswith("apo_") and len(chains_info) != 1:
            raise RuntimeError(
                f"FAIL-CLOSED: apo leg {args.cid}/{leg_name} has {len(chains_info)} chains "
                f"(expected 1 monomer chain!): {chains_info} from {src_dir}"
            )

        ca_a = t_clean.topology.select("chainid 0 and name CA")
        if len(ca_a) >= 3:
            t_clean.superpose(t_clean, frame=0, atom_indices=ca_a)

        top_out = os.path.join(cdir, f"{leg_name}_top.pdb")
        dcd_out = os.path.join(cdir, f"{leg_name}.dcd")
        top_tmp = top_out + ".tmp"
        dcd_tmp = dcd_out + ".tmp"
        t_clean[0].save_pdb(top_tmp)
        t_clean.save_dcd(dcd_tmp)
        os.replace(top_tmp, top_out)
        os.replace(dcd_tmp, dcd_out)

        sz_dcd = os.path.getsize(dcd_out)
        sz_top = os.path.getsize(top_out)
        is_full_traj = (mode == "dcd") and (raw_n > 2) and (t_clean.n_frames > 2)
        print(
            f"[strip] {leg_name:14s} | {mode:16s} | frames={raw_n:3d}->{t_clean.n_frames:2d} "
            f"(tgt={target_n:2d}) | src={source_host:23s} | chains={len(chains_info)} "
            f"| max_bond={max_bond_A:.3f} A | {(sz_dcd+sz_top)/1e6:.2f} MB",
            flush=True,
        )
        entries.append(
            {
                "leg": leg_name,
                "group": group_name,
                "mode": mode,
                "has_dcd": (mode == "dcd"),
                "is_full_traj": bool(is_full_traj),
                "source_host": source_host,
                "recovered_from_host": recovered_from_host,
                "raw_n_frames": int(raw_n),
                "target_n_frames": int(target_n),
                "saved_n_frames": int(t_clean.n_frames),
                "n_prot_atoms": int(t_clean.n_atoms),
                "chains": chains_info,
                "n_comps": int(n_comps),
                "max_covalent_bond_A": round(max_bond_A, 4),
                "top_pdb": top_out,
                "dcd_file": dcd_out,
                "source_dir": src_dir,
                "size_bytes": int(sz_dcd + sz_top),
            }
        )

    traj_audit = build_trajectory_audit(entries)
    if not traj_audit["frame_consistency_pass"]:
        print(
            f"WARN [TRAJECTORY_AUDIT_FAIL] {args.cid}: "
            f"n_2state={traj_audit['n_2state_legs']} "
            f"n_inconsistent={traj_audit['n_inconsistent_legs']} "
            f"by_group={traj_audit['by_group_saved_frames']}",
            file=sys.stderr,
            flush=True,
        )
        if getattr(args, "fail_on_2state", False) and traj_audit["n_2state_legs"] > 0:
            raise RuntimeError(
                f"FAIL-CLOSED (--fail-on-2state): {args.cid} has {traj_audit['n_2state_legs']} "
                f"unrecoverable 2-state legs!"
            )

    strip_man = {
        "created_utc": _utc_now(),
        "cid": args.cid,
        "summary": {
            "total_legs": len(entries),
            "dcd_legs": n_dcd,
            "start_end_2state_legs": n_2state,
            "recovered_legs": sum(1 for e in entries if e.get("recovered_from_host")),
            "frame_consistency_pass": traj_audit["frame_consistency_pass"],
        },
        "trajectory_audit": traj_audit,
        "legs": entries,
    }
    _atomic_write_json(os.path.join(cdir, "strip_manifest.json"), strip_man)
    print(
        f"[strip] DONE: {len(entries)} legs ({n_dcd} dcd, {n_2state} 2state, "
        f"recovered={strip_man['summary']['recovered_legs']}, "
        f"frame_consistency_pass={traj_audit['frame_consistency_pass']})",
        flush=True,
    )


def run_pse_stage(args) -> None:
    import numpy as np
    import pymol

    pymol.finish_launching(["pymol", "-cq"])
    from pymol import cmd

    meta = resolve_candidate_metadata(
        args.cid, args.order_json, args.orch_manifest, args.locked7_manifest
    )
    af3_dirs = resolve_af3_dirs(meta, args.runs_root)
    cid = args.cid
    out_dir = os.path.join(args.out_base, cid)
    md_dir = os.path.join(out_dir, "md_trajs")
    strip_man_path = os.path.join(md_dir, "strip_manifest.json")
    if not os.path.exists(strip_man_path):
        raise FileNotFoundError(f"Missing strip manifest: {strip_man_path}")
    strip_man = _load_json(strip_man_path)

    tr = {
        "lys": (meta["triad"]["lys"][0], int(meta["triad"]["lys"][1])),
        "asx": (meta["triad"]["asx"][0], int(meta["triad"]["asx"][1])),
        "glu": (meta["triad"]["glu"][0], int(meta["triad"]["glu"][1])),
    }

    def apply_preset(movie_mode: bool = False) -> None:
        cmd.bg_color("white")
        cmd.set("use_shaders", 0)
        cmd.set("cartoon_use_shader", 0)
        cmd.set("stick_use_shader", 0)
        cmd.set("precomputed_lighting", 1)
        cmd.set("two_sided_lighting", 1)
        cmd.set("light_count", 2)
        cmd.set("ambient", 0.45)
        cmd.set("direct", 0.55)
        cmd.set("spec_reflect", 0.15)
        cmd.set("depth_cue", 0)
        cmd.set("fog", 0)
        cmd.set("ray_shadows", 0)
        cmd.set("antialias", 2)
        cmd.set("cartoon_flat_sheets", 1)
        cmd.set("cartoon_fancy_helices", 1)
        cmd.set("cartoon_smooth_loops", 1)
        cmd.set("cartoon_highlight_color", "grey90")
        cmd.set("label_font_id", 7)
        cmd.set("label_size", 13)
        cmd.set("label_color", "gray15")
        cmd.set("label_bg_color", "white")
        cmd.set("label_bg_transparency", 0.15)
        cmd.set("label_bg_outline", 1)
        cmd.set("label_position", (0, 0, 7.5))
        cmd.set("label_connector", 1)
        cmd.set("label_connector_color", "gray40")
        cmd.set("dash_radius", 0.10 if movie_mode else 0.12)
        cmd.set("dash_gap", 0.24 if movie_mode else 0.25)
        cmd.set("stick_radius", 0.18 if movie_mode else 0.20)
        cmd.set("group_auto_mode", 0)
        cmd.set_color("c_teal_pub", [0.059, 0.463, 0.431])
        cmd.set_color("c_coral_pub", [0.918, 0.345, 0.047])
        cmd.set_color("c_slate_apo", [0.580, 0.639, 0.722])
        cmd.set_color("c_pink_apo2", [0.925, 0.545, 0.620])
        cmd.set_color("c_gray_scr", [0.659, 0.549, 0.749])
        cmd.set_color("c_slate_ti", [0.231, 0.412, 0.651])
        cmd.set_color("c_gold_ti", [0.898, 0.667, 0.118])
        cmd.set_color("c_steel_apo", [0.580, 0.667, 0.761])
        cmd.set_color("c_amber_apo", [0.898, 0.741, 0.518])
        cmd.set_color("c_ph55_apo", [0.647, 0.584, 0.780])
        cmd.set_color("c_nterm_lime", [0.133, 0.773, 0.369])
        cmd.set_color("c_cterm_red", [0.863, 0.149, 0.149])
        if movie_mode:
            cmd.set("movie_fps", 12)
            cmd.set("movie_loop", 1)
            cmd.set("dynamic_measures", 1)

    def closest_od_oe(obj_name: str, state: int = 1):
        ech, eresi = tr["glu"]
        ach, aresi = tr["asx"]
        best = None
        for ea in ("OE1", "OE2"):
            s1 = f"({obj_name}) and chain {ech} and resi {eresi} and name {ea}"
            if cmd.count_atoms(s1) == 0:
                continue
            for da in ("OD1", "OD2", "ND2"):
                s2 = f"({obj_name}) and chain {ach} and resi {aresi} and name {da}"
                if cmd.count_atoms(s2) == 0:
                    continue
                d = cmd.get_distance(s1, s2, state=state)
                if best is None or d < best[0]:
                    best = (d, ea, da)
        return best

    def get_hb_dashes_state(obj_name: str, hb_name: str, state: int = 1):
        sess = cmd.get_session(hb_name, partial=1)
        coords_a, info_a = [], []
        cmd.iterate_state(
            state,
            f"({obj_name}) and chain A and elem N+O",
            "info_a.append((chain, resi, resn, name, elem)); coords_a.append((x, y, z))",
            space={"info_a": info_a, "coords_a": coords_a},
        )
        coords_b, info_b = [], []
        cmd.iterate_state(
            state,
            f"({obj_name}) and chain B and elem N+O",
            "info_b.append((chain, resi, resn, name, elem)); coords_b.append((x, y, z))",
            space={"info_b": info_b, "coords_b": coords_b},
        )
        ca = np.array(coords_a) if coords_a else np.zeros((0, 3))
        cb = np.array(coords_b) if coords_b else np.zeros((0, 3))
        dashes = []
        for nm in sess.get("names", []):
            if nm and nm[0] == hb_name and nm[5]:
                raw = nm[5][2][0][1] if (len(nm[5]) > 2 and nm[5][2] and nm[5][2][0]) else None
                if not raw:
                    continue
                pts = np.array(raw, dtype=float).reshape(-1, 6)
                for row in pts:
                    p1, p2 = row[:3], row[3:]
                    da1 = np.linalg.norm(ca - p1, axis=1).min() if len(ca) else 99.0
                    db1 = np.linalg.norm(cb - p1, axis=1).min() if len(cb) else 99.0
                    if da1 < db1:
                        ia = int(np.linalg.norm(ca - p1, axis=1).argmin())
                        ib = int(np.linalg.norm(cb - p2, axis=1).argmin())
                    else:
                        ia = int(np.linalg.norm(ca - p2, axis=1).argmin())
                        ib = int(np.linalg.norm(cb - p1, axis=1).argmin())
                    dashes.append((info_a[ia], info_b[ib], float(np.linalg.norm(p1 - p2))))
        return dashes

    def collect_samples(run_dir: str) -> List[dict]:
        samples = []
        for sub in sorted(os.listdir(run_dir)):
            sp = os.path.join(run_dir, sub)
            m = re.match(r"^seed-(\d+)_sample-(\d+)$", sub)
            if not (os.path.isdir(sp) and m):
                continue
            cifs = [f for f in os.listdir(sp) if f.endswith("_model.cif")]
            if len(cifs) != 1:
                continue
            cif_path = os.path.join(sp, cifs[0])
            rscore = iptm = ptm = None
            scs = [f for f in os.listdir(sp) if f.endswith("_summary_confidences.json")]
            if scs:
                sc = _load_json(os.path.join(sp, scs[0]))
                rscore = sc.get("ranking_score")
                iptm = sc.get("iptm")
                ptm = sc.get("ptm")
            samples.append(
                {
                    "sub": sub,
                    "short_tag": f"s{m.group(1)}_m{m.group(2)}",
                    "cif": cif_path,
                    "rscore": rscore,
                    "iptm": iptm,
                    "ptm": ptm,
                }
            )
        return samples

    # =========================================================
    # PART A: Build & reload-verify <cid>_all_af3.pse
    # =========================================================
    print(f"\n[pse] Building AF3 PSE for {cid} ({len(af3_dirs)} dirs)", flush=True)
    cmd.reinitialize()
    apply_preset(movie_mode=False)

    by_mode_raw: Dict[str, List[dict]] = {"holo": [], "apo1x": [], "apo2x": [], "scr_v2": []}
    for mode, d in af3_dirs:
        by_mode_raw[mode].extend(collect_samples(d))

    # Deduplicate by (mode, sub) keeping highest ranking_score
    by_mode: Dict[str, List[dict]] = {}
    for mode, items in by_mode_raw.items():
        dedup: Dict[str, dict] = {}
        for it in items:
            prev = dedup.get(it["sub"])
            if prev is None or (it["rscore"] or -1.0) > (prev["rscore"] or -1.0):
                dedup[it["sub"]] = it
        by_mode[mode] = [dedup[k] for k in sorted(dedup.keys())]

    if not by_mode["holo"]:
        raise RuntimeError(f"Fail-closed: 0 holo AF3 samples collected for {cid}")

    best_holo = max(
        by_mode["holo"], key=lambda x: (x["rscore"] if x["rscore"] is not None else -1.0)
    )
    missing_optional_modes = [
        m for m in ("apo1x", "apo2x", "scr_v2") if len(by_mode[m]) == 0
    ]

    best_obj = "holo_best_model"
    cmd.load(best_holo["cif"], best_obj)
    cmd.dss(best_obj)
    cmd.hide("everything", best_obj)
    cmd.show("cartoon", best_obj)
    cmd.color("c_teal_pub", f"{best_obj} and chain A")
    cmd.color("c_coral_pub", f"{best_obj} and chain B")

    kch, kresi = tr["lys"]
    ach, aresi = tr["asx"]
    ech, eresi = tr["glu"]
    sel_k = f"({best_obj}) and chain {kch} and resi {kresi}"
    sel_d = f"({best_obj}) and chain {ach} and resi {aresi}"
    sel_e = f"({best_obj}) and chain {ech} and resi {eresi}"
    triad_sel = f"({sel_k}) or ({sel_d}) or ({sel_e})"

    b_resis: List[int] = []
    cmd.iterate(
        f"({best_obj}) and chain B and name CA",
        "b_resis.append(resv)",
        space={"b_resis": b_resis},
    )
    if b_resis:
        sel_nt = f"({best_obj}) and chain B and resi {min(b_resis)} and name N"
        sel_ct = f"({best_obj}) and chain B and resi {max(b_resis)} and name C"
        if cmd.count_atoms(sel_nt) == 0:
            sel_nt = f"({best_obj}) and chain B and resi {min(b_resis)} and name CA"
        if cmd.count_atoms(sel_ct) == 0:
            sel_ct = f"({best_obj}) and chain B and resi {max(b_resis)} and name CA"
        cmd.show("spheres", f"({sel_nt}) or ({sel_ct})")
        cmd.color("c_nterm_lime", sel_nt)
        cmd.color("c_cterm_red", sel_ct)
        cmd.set("sphere_scale", 0.55, f"({sel_nt}) or ({sel_ct})")

    d_kd = cmd.distance("dist_K_D", f"{sel_k} and name NZ", f"{sel_d} and name CG")
    cmd.color("brightorange", "dist_K_D")
    cmd.set("label_size", 13, "dist_K_D")

    pair = closest_od_oe(best_obj, state=1)
    d_ed = -1.0
    ed_atoms = None
    if pair is not None:
        d_ed, ea, da = pair
        ed_atoms = f"{ea}-{da}"
        cmd.distance("dist_E_D", f"{sel_e} and name {ea}", f"{sel_d} and name {da}")
        cmd.color("deeppurple", "dist_E_D")
        cmd.set("label_size", 13, "dist_E_D")

    # mode=2 3.5 A cyan Tag<->Catcher H-bonds + thin interfacial sidechain sticks
    cmd.distance(
        "hb_tag_catcher",
        f"({best_obj}) and chain A",
        f"({best_obj}) and chain B",
        cutoff=3.5,
        mode=2,
    )
    cmd.color("cyan", "hb_tag_catcher")
    cmd.set("dash_width", 2.0, "hb_tag_catcher")
    cmd.set("dash_radius", 0.07, "hb_tag_catcher")
    cmd.set("dash_gap", 0.22, "hb_tag_catcher")
    cmd.hide("labels", "hb_tag_catcher")

    dashes_af3 = get_hb_dashes_state(best_obj, "hb_tag_catcher", state=1)
    sc_a = {a[1] for a, _b, _d in dashes_af3 if a[3] not in ("N", "O", "C", "CA")}
    sc_b = {b[1] for _a, b, _d in dashes_af3 if b[3] not in ("N", "O", "C", "CA")}
    hb_sc_sels = []
    if sc_a:
        hb_sc_sels.append(
            f"(({best_obj}) and chain A and resi {'+'.join(sorted(sc_a, key=int))})"
        )
    if sc_b:
        hb_sc_sels.append(
            f"(({best_obj}) and chain B and resi {'+'.join(sorted(sc_b, key=int))})"
        )
    if hb_sc_sels:
        if_sel = f"({' or '.join(hb_sc_sels)}) and not ({triad_sel}) and not name C+O+N"
        if cmd.count_atoms(if_sel) > 0:
            cmd.show("sticks", if_sel)
            cmd.set_bond("stick_radius", 0.11, if_sel)
            cmd.color("c_teal_pub", f"({if_sel}) and chain A and elem C")
            cmd.color("c_coral_pub", f"({if_sel}) and chain B and elem C")
            cmd.util.cnc(if_sel)

    cmd.show("sticks", triad_sel)
    cmd.color("magenta", f"(({sel_k}) or ({sel_e})) and elem C")
    cmd.color("yellow", f"({sel_d}) and elem C")
    cmd.util.cnc(triad_sel)
    cmd.set_bond("stick_radius", 0.22, triad_sel)

    hb_grp_members = [best_obj, "dist_K_D", "hb_tag_catcher"] + (
        ["dist_E_D"] if ed_atoms else []
    )
    cmd.group("holo_best", " ".join(hb_grp_members))

    holo_objs = []
    for s in by_mode["holo"]:
        oname = f"holo_{s['short_tag']}"
        cmd.load(s["cif"], oname)
        cmd.dss(oname)
        cmd.align(f"{oname} and chain A and name CA", f"{best_obj} and chain A and name CA")
        cmd.hide("everything", oname)
        cmd.show("cartoon", oname)
        cmd.color("palecyan", f"{oname} and chain A")
        cmd.color("lightorange", f"{oname} and chain B")
        cmd.set("cartoon_transparency", 0.55, oname)
        holo_objs.append(oname)
    cmd.group("holo_all_seeds", " ".join(holo_objs))
    cmd.disable("holo_all_seeds")

    apo1_objs = []
    for s in by_mode["apo1x"]:
        oname = f"apo1x_{s['short_tag']}"
        cmd.load(s["cif"], oname)
        cmd.dss(oname)
        cmd.align(f"{oname} and chain A and name CA", f"{best_obj} and chain A and name CA")
        cmd.hide("everything", oname)
        cmd.show("cartoon", oname)
        cmd.color("c_slate_apo", oname)
        cmd.set("cartoon_transparency", 0.25, oname)
        apo1_objs.append(oname)
    if apo1_objs:
        cmd.group("apo1x_all", " ".join(apo1_objs))
        cmd.disable("apo1x_all")

    apo2_objs = []
    for s in by_mode["apo2x"]:
        oname = f"apo2x_{s['short_tag']}"
        cmd.load(s["cif"], oname)
        cmd.dss(oname)
        cmd.align(f"{oname} and chain A and name CA", f"{best_obj} and chain A and name CA")
        cmd.hide("everything", oname)
        cmd.show("cartoon", oname)
        cmd.color("c_slate_apo", f"{oname} and chain A")
        cmd.color("c_pink_apo2", f"{oname} and chain B")
        cmd.set("cartoon_transparency", 0.20, oname)
        apo2_objs.append(oname)
    if apo2_objs:
        cmd.group("apo2x_all", " ".join(apo2_objs))
        cmd.disable("apo2x_all")

    scr_objs = []
    for s in by_mode["scr_v2"]:
        oname = f"scr_{s['short_tag']}"
        cmd.load(s["cif"], oname)
        cmd.dss(oname)
        cmd.align(f"{oname} and chain A and name CA", f"{best_obj} and chain A and name CA")
        cmd.hide("everything", oname)
        cmd.show("cartoon", oname)
        cmd.color("gray75", f"{oname} and chain A")
        cmd.color("c_gray_scr", f"{oname} and chain B")
        cmd.set("cartoon_transparency", 0.20, oname)
        scr_objs.append(oname)
    if scr_objs:
        cmd.group("scr_v2_all", " ".join(scr_objs))
        cmd.disable("scr_v2_all")

    cmd.orient(best_obj)
    cmd.zoom(best_obj, buffer=4.0)

    af3_pse_name = f"{cid}_all_af3.pse"
    af3_pse_path = os.path.join(out_dir, af3_pse_name)
    af3_tmp_path = os.path.join(out_dir, f"{cid}_all_af3.building.pse")
    cmd.save(af3_tmp_path)

    # Mandatory AF3 Reload Gate
    cmd.reinitialize()
    cmd.load(af3_tmp_path)
    loaded_af3 = set(cmd.get_names("all"))
    exp_af3 = hb_grp_members + holo_objs + apo1_objs + apo2_objs + scr_objs
    missing_af3 = [o for o in exp_af3 if o not in loaded_af3]
    af3_ban_hits = [
        o for o in loaded_af3 if any(tok in o.lower() for tok in HOST_BAN_TOKENS)
    ]
    af3_best_states = int(cmd.count_states(best_obj))
    af3_sz = os.path.getsize(af3_tmp_path)
    if missing_af3 or af3_ban_hits or af3_best_states <= 0 or af3_sz <= 0:
        raise RuntimeError(
            f"AF3 PSE reload gate FAILED for {cid}: missing={missing_af3} "
            f"ban_hits={af3_ban_hits} states={af3_best_states} size={af3_sz}"
        )
    os.replace(af3_tmp_path, af3_pse_path)
    print(
        f"[pse] AF3 VERIFY PASS | {af3_pse_name} ({af3_sz/1e6:.2f} MB) | "
        f"holo={len(holo_objs)} apo1x={len(apo1_objs)} apo2x={len(apo2_objs)} "
        f"scr_v2={len(scr_objs)} | hb={len(dashes_af3)} | ban_hits=0",
        flush=True,
    )

    # =========================================================
    # PART B: Build & reload-verify <cid>_all_md.pse
    # =========================================================
    print(f"\n[pse] Building MD PSE for {cid} ({len(strip_man['legs'])} legs)", flush=True)
    cmd.reinitialize()
    apply_preset(movie_mode=True)

    groups: Dict[str, List[str]] = {
        "b1_holo_neut": [],
        "ti_2ns": [],
        "apo_310K": [],
        "apo_350K": [],
        "apo_pH55_310K": [],
    }
    leg_reports = []
    ref_obj = "b1_rep1"

    def style_holo_md(obj_name: str, suffix: str, catcher_col: str, tag_col: str, n_states: int):
        cmd.hide("everything", obj_name)
        cmd.show("cartoon", obj_name)
        cmd.color(catcher_col, f"({obj_name}) and chain A")
        cmd.color(tag_col, f"({obj_name}) and chain B")

        sk = f"({obj_name}) and chain {kch} and resi {kresi}"
        sd = f"({obj_name}) and chain {ach} and resi {aresi}"
        se = f"({obj_name}) and chain {ech} and resi {eresi}"
        tsel = f"({sk}) or ({sd}) or ({se})"

        br: List[int] = []
        cmd.iterate(
            f"({obj_name}) and chain B and name CA",
            "br.append(resv)",
            space={"br": br},
        )
        if br:
            snt = f"({obj_name}) and chain B and resi {min(br)} and name N"
            sct = f"({obj_name}) and chain B and resi {max(br)} and name C"
            if cmd.count_atoms(snt) == 0:
                snt = f"({obj_name}) and chain B and resi {min(br)} and name CA"
            if cmd.count_atoms(sct) == 0:
                sct = f"({obj_name}) and chain B and resi {max(br)} and name CA"
            cmd.show("spheres", f"({snt}) or ({sct})")
            cmd.color("c_nterm_lime", snt)
            cmd.color("c_cterm_red", sct)
            cmd.set("sphere_scale", 0.50, f"({snt}) or ({sct})")

        dkd = "dist_K_D" if suffix == "" else f"dist_K_D_{suffix}"
        ded = "dist_E_D" if suffix == "" else f"dist_E_D_{suffix}"
        hbn = "hb_tag_catcher" if suffix == "" else f"hb_tag_catcher_{suffix}"

        cmd.distance(dkd, f"{sk} and name NZ", f"{sd} and name CG", state=0)
        cmd.color("brightorange", dkd)
        cmd.set("dash_width", 2.4, dkd)
        cmd.set("dash_radius", 0.10, dkd)
        cmd.set("label_size", 13, dkd)

        d_objs = [dkd]
        ep = None
        pr = closest_od_oe(obj_name, state=1)
        if pr is not None:
            _, ea_m, da_m = pr
            ep = f"{ea_m}-{da_m}"
            cmd.distance(ded, f"{se} and name {ea_m}", f"{sd} and name {da_m}", state=0)
            cmd.color("deeppurple", ded)
            cmd.set("dash_width", 2.4, ded)
            cmd.set("dash_radius", 0.10, ded)
            cmd.set("label_size", 13, ded)
            d_objs.append(ded)

        cmd.distance(
            hbn,
            f"({obj_name}) and chain A",
            f"({obj_name}) and chain B",
            cutoff=3.5,
            mode=2,
            state=0,
        )
        cmd.color("cyan", hbn)
        cmd.set("dash_width", 2.0, hbn)
        cmd.set("dash_radius", 0.07, hbn)
        cmd.set("dash_gap", 0.22, hbn)
        cmd.hide("labels", hbn)
        d_objs.append(hbn)

        df1 = get_hb_dashes_state(obj_name, hbn, state=1)
        dfn = get_hb_dashes_state(obj_name, hbn, state=n_states) if n_states > 1 else df1
        sca, scb = set(), set()
        for ai, bi, _ in df1 + dfn:
            if ai[3] not in ("N", "O", "C", "CA"):
                sca.add(ai[1])
            if bi[3] not in ("N", "O", "C", "CA"):
                scb.add(bi[1])
        sels = []
        if sca:
            sels.append(f"(({obj_name}) and chain A and resi {'+'.join(sorted(sca, key=int))})")
        if scb:
            sels.append(f"(({obj_name}) and chain B and resi {'+'.join(sorted(scb, key=int))})")
        if sels:
            ifs = f"({' or '.join(sels)}) and not ({tsel}) and not name C+O+N"
            if cmd.count_atoms(ifs) > 0:
                cmd.show("sticks", ifs)
                cmd.set_bond("stick_radius", 0.11, ifs)
                cmd.color(catcher_col, f"({ifs}) and chain A and elem C")
                cmd.color(tag_col, f"({ifs}) and chain B and elem C")
                cmd.util.cnc(ifs)

        cmd.show("sticks", tsel)
        cmd.color("magenta", f"(({sk}) or ({se})) and elem C")
        cmd.color("yellow", f"({sd}) and elem C")
        cmd.util.cnc(tsel)
        cmd.set_bond("stick_radius", 0.22, tsel)

        return {
            "dist_objs": d_objs,
            "ed_pair": ep,
            "n_hb_f1": len(df1),
            "n_hb_end": len(dfn),
            "d_kd_f1": round(cmd.get_distance(f"{sk} and name NZ", f"{sd} and name CG", state=1), 3),
            "d_kd_end": round(
                cmd.get_distance(f"{sk} and name NZ", f"{sd} and name CG", state=n_states), 3
            ),
        }

    legs_sorted = sorted(
        strip_man["legs"], key=lambda x: (0 if x["leg"] == "b1_rep1" else 1, x["leg"])
    )
    for entry in legs_sorted:
        grp = entry["group"]
        obj = f"{entry['leg']}_md" if entry["leg"] == grp else entry["leg"]
        cmd.load(entry["top_pdb"], obj)
        cmd.load_traj(entry["dcd_file"], obj, state=1)
        got_n = int(cmd.count_states(obj))
        if got_n != entry["saved_n_frames"] or got_n <= 0:
            raise RuntimeError(
                f"State mismatch {cid}/{obj}: got {got_n} != {entry['saved_n_frames']}"
            )
        ss_info = assign_consensus_ss(cmd, obj, got_n, max_samples=5)
        if obj != ref_obj:
            cmd.align(
                f"({obj}) and chain A and name CA",
                f"({ref_obj}) and chain A and name CA",
                mobile_state=1,
                target_state=1,
                transform=1,
            )
        if got_n > 1:
            cmd.intra_fit(f"({obj}) and chain A and name CA", state=1)

        aln_rmsd = (
            float(
                cmd.rms_cur(
                    f"({obj}) and chain A and name CA",
                    f"({ref_obj}) and chain A and name CA",
                    mobile_state=1,
                    target_state=1,
                )
            )
            if obj != ref_obj
            else 0.0
        )
        aln_rmsd_end = (
            float(
                cmd.rms_cur(
                    f"({obj}) and chain A and name CA",
                    f"({ref_obj}) and chain A and name CA",
                    mobile_state=got_n,
                    target_state=1,
                )
            )
            if got_n > 1
            else 0.0
        )

        chains = list(cmd.get_chains(obj))
        extra = {}
        if grp == "b1_holo_neut":
            sfx = "" if obj == "b1_rep1" else obj
            extra = style_holo_md(obj, sfx, "c_teal_pub", "c_coral_pub", got_n)
            groups[grp].append(obj)
            groups[grp].extend(extra["dist_objs"])
            if obj != "b1_rep1":
                cmd.disable(obj)
                for dn in extra["dist_objs"]:
                    cmd.disable(dn)
        elif grp == "ti_2ns":
            sfx = obj.replace("_rep", "")
            extra = style_holo_md(obj, sfx, "c_slate_ti", "c_gold_ti", got_n)
            groups[grp].append(obj)
            groups[grp].extend(extra["dist_objs"])
        elif grp in ("apo_310K", "apo_350K", "apo_pH55_310K"):
            if len(chains) != 1:
                raise RuntimeError(
                    f"FAIL-CLOSED PyMOL apo check: {obj} has chains={chains} (expected 1)"
                )
            col = {
                "apo_310K": "c_steel_apo",
                "apo_350K": "c_amber_apo",
                "apo_pH55_310K": "c_ph55_apo",
            }[grp]
            cmd.hide("everything", obj)
            cmd.show("cartoon", obj)
            cmd.color(col, f"({obj}) and chain A")
            groups[grp].append(obj)

        print(
            f"[pse] {obj:16s} | {entry['mode']:16s} | n_states={got_n:2d} "
            f"| chains={chains} | ss(S={ss_info['ss_S_count']},H={ss_info['ss_H_count']}) "
            f"| rmsd1={aln_rmsd:.2f} end={aln_rmsd_end:.2f} A "
            f"| hb={extra.get('n_hb_f1','-')}->{extra.get('n_hb_end','-')}",
            flush=True,
        )
        leg_reports.append(
            {
                "leg": obj,
                "group": grp,
                "mode": entry["mode"],
                "n_states": got_n,
                "raw_n_frames": int(entry["raw_n_frames"]),
                "target_n_frames": int(
                    entry.get("target_n_frames") or STANDARD_FRAMES_BY_GROUP.get(grp, 0)
                ),
                "is_full_traj": bool(
                    entry.get("is_full_traj", entry["mode"] == "dcd" and got_n > 2)
                ),
                "source_host": str(entry.get("source_host", "unknown")),
                "recovered_from_host": entry.get("recovered_from_host"),
                "chains": chains,
                "max_covalent_bond_A": entry["max_covalent_bond_A"],
                "aln_rmsd_state1_A": round(aln_rmsd, 3),
                "aln_rmsd_end_A": round(aln_rmsd_end, 3),
                **ss_info,
                **extra,
            }
        )

    for gname in ("b1_holo_neut", "ti_2ns", "apo_310K", "apo_350K", "apo_pH55_310K"):
        members = groups[gname]
        if not members:
            continue
        cmd.group(gname, " ".join(members))
        if gname == "b1_holo_neut":
            cmd.enable(gname)
        else:
            cmd.disable(gname)

    cmd.frame(1)
    cmd.orient(f"{ref_obj} and chain A+B")
    cmd.zoom(f"{ref_obj} and chain A+B", 4.0)

    md_pse_name = f"{cid}_all_md.pse"
    md_pse_path = os.path.join(out_dir, md_pse_name)
    md_tmp_path = os.path.join(out_dir, f"{cid}_all_md.building.pse")
    cmd.save(md_tmp_path)

    # Mandatory MD Reload Gate
    cmd.reinitialize()
    cmd.load(md_tmp_path)
    all_names = set(cmd.get_names("all"))
    apo_all_1chain = True
    for lr in leg_reports:
        o = lr["leg"]
        if o not in all_names:
            raise RuntimeError(f"MD reload FAILED: missing {o}")
        got_s = int(cmd.count_states(o))
        if got_s != lr["n_states"] or got_s <= 0:
            raise RuntimeError(f"MD reload state mismatch {o}: {got_s} != {lr['n_states']}")
        for dn in lr.get("dist_objs", []):
            if dn not in all_names or int(cmd.count_states(dn)) != lr["n_states"]:
                raise RuntimeError(f"MD reload dist mismatch {dn}")
        if lr["group"].startswith("apo_"):
            chs = list(cmd.get_chains(o))
            if len(chs) != 1:
                apo_all_1chain = False
                raise RuntimeError(f"MD reload apo 1-chain FAILED for {o}: chains={chs}")

    n_line_atoms = int(cmd.count_atoms("rep lines"))
    if n_line_atoms != 0:
        raise RuntimeError(f"MD reload FAILED: rep lines atoms={n_line_atoms} != 0")
    en = set(cmd.get_names("public_objects", enabled_only=1))
    if "b1_holo_neut" not in en:
        raise RuntimeError("MD reload FAILED: b1_holo_neut not enabled by default")
    md_sz = os.path.getsize(md_tmp_path)
    if md_sz <= 0:
        raise RuntimeError("MD reload FAILED: zero-byte PSE")
    os.replace(md_tmp_path, md_pse_path)
    print(
        f"[pse] MD  VERIFY PASS | {md_pse_name} ({md_sz/1e6:.2f} MB) | "
        f"legs={len(leg_reports)} | rep_lines=0 | apo_1chain=True",
        flush=True,
    )

    # Count actual trajectory files in md_trajs/
    md_files = sorted(
        f for f in os.listdir(md_dir) if f.endswith(".dcd") or f.endswith("_top.pdb")
    )
    df_vmlinux_dir = f"{DF_VMLINUX_PREFIX}/{cid}/"

    traj_audit = build_trajectory_audit(leg_reports)
    if not traj_audit["frame_consistency_pass"]:
        print(
            f"WARN [TRAJECTORY_AUDIT_FAIL] {cid}: "
            f"n_2state={traj_audit['n_2state_legs']} "
            f"n_inconsistent={traj_audit['n_inconsistent_legs']} "
            f"by_group={traj_audit['by_group_saved_frames']}",
            file=sys.stderr,
            flush=True,
        )

    manifest = {
        "created_utc": _utc_now(),
        "cid": cid,
        "short_name": meta["short_name"],
        "chemistry": meta["chemistry"],
        "fold_class": meta["fold_class"],
        "scored_utc": meta["scored_utc"],
        "output_dir_work": out_dir,
        "output_dir_df_vmlinux": df_vmlinux_dir,
        "pymol_version": cmd.get_version()[0],
        "triad": {
            "lys": f"{kch}:LYS{kresi}",
            "asx": f"{ach}:ASP{aresi}",
            "glu": f"{ech}:GLU{eresi}",
            "d_NZ_CG_A": round(float(d_kd), 3),
            "d_OE_OD_min_A": round(float(d_ed), 3),
            "ed_atoms": ed_atoms,
        },
        "metrics": {
            "stage2_logit": meta["stage2_logit"],
            "stage2_prob": meta["stage2_prob"],
            "activity_barrier_index": meta["activity_barrier_index"],
            "qc_warnings": meta["qc_warnings"],
            "b1_eval": meta["b1_eval"],
            "ti_eval": meta["ti_eval"],
            "apo_eval": meta["apo_eval"],
        },
        "af3": {
            "pse_file": af3_pse_name,
            "size_bytes": af3_sz,
            "size_mb": round(af3_sz / (1024 * 1024), 2),
            "counts": {
                "holo_best": 1,
                "holo_all_seeds": len(holo_objs),
                "apo1x_all": len(apo1_objs),
                "apo2x_all": len(apo2_objs),
                "scr_v2_all": len(scr_objs),
                "total_unique_af3_models": len(holo_objs)
                + len(apo1_objs)
                + len(apo2_objs)
                + len(scr_objs),
            },
            "missing_optional_modes": missing_optional_modes,
            "best_holo": best_holo,
            "hb_tag_catcher_count": len(dashes_af3),
            "ban_hits": 0,
            "verify_load_pass": True,
        },
        "trajectory_audit": traj_audit,
        "md": {
            "pse_file": md_pse_name,
            "size_bytes": md_sz,
            "size_mb": round(md_sz / (1024 * 1024), 2),
            "md_trajs_dir": md_dir,
            "md_trajs_file_count": len(md_files),
            "n_dcd_legs": sum(1 for r in leg_reports if r["mode"] == "dcd"),
            "n_2state_legs": sum(1 for r in leg_reports if r["mode"] != "dcd"),
            "frame_consistency_pass": traj_audit["frame_consistency_pass"],
            "legs": leg_reports,
            "apo_all_1chain": apo_all_1chain,
            "verify_rep_lines_zero": True,
            "verify_load_pass": True,
        },
    }
    _atomic_write_json(os.path.join(out_dir, "manifest.json"), manifest)

    lines = [
        f"ORDER-LOCKED Finalist Review Pack — {meta['short_name']} ({cid})",
        "=" * 78,
        f"Created UTC        : {manifest['created_utc']}",
        f"<WORKSTATION> dir     : {df_vmlinux_dir}",
        f"work dir           : {out_dir}/",
        f"Chemistry / Fold   : {meta['chemistry']} / {meta['fold_class']}",
        f"Stage-2 Score      : logit={meta['stage2_logit']} | prob={meta['stage2_prob']} | ABI={meta['activity_barrier_index']}",
        f"QC Warnings        : {meta['qc_warnings']}",
        f"Triad              : {kch}:LYS{kresi} / {ach}:ASP{aresi} / {ech}:GLU{eresi} "
        f"(AF3 NZ-CG={d_kd:.2f} A, OE-OD={d_ed:.2f} A)",
        "",
        "AF3 SESSION:",
        f"  {af3_pse_name} ({manifest['af3']['size_mb']:.2f} MB) | PASS reload | 0 MBP/sfGFP/Fc",
        f"  holo={len(holo_objs)} apo1x={len(apo1_objs)} apo2x={len(apo2_objs)} scr_v2={len(scr_objs)} "
        f"| hb_tag_catcher={len(dashes_af3)} (mode=2, 3.5 A cyan)",
    ]
    if missing_optional_modes:
        lines.append(f"  NOTE: Optional AF3 modes not present on disk: {missing_optional_modes}")
    lines += [
        "",
        "MD SESSION & TRAJECTORIES:",
        f"  {md_pse_name} ({manifest['md']['size_mb']:.2f} MB) | PASS reload | rep_lines=0 | apo_1chain=True",
        f"  trajectory_audit: frame_consistency_pass={traj_audit['frame_consistency_pass']} "
        f"| full_traj={traj_audit['n_full_traj_legs']}/{traj_audit['total_legs']} "
        f"| 2state={traj_audit['n_2state_legs']} | inconsistent={traj_audit['n_inconsistent_legs']}",
        f"  md_trajs/ ({len(md_files)} files: {manifest['md']['n_dcd_legs']} full DCD legs, {manifest['md']['n_2state_legs']} start/end 2-state legs)",
    ]
    for lr in leg_reports:
        lines.append(
            f"    - {lr['leg']:14s} | {lr['mode']:16s} | states={lr['n_states']:2d}/{lr['target_n_frames']:2d} (raw={lr['raw_n_frames']:3d}) "
            f"| src={lr['source_host']} | chains={lr['chains']} | rmsd1={lr['aln_rmsd_state1_A']:.2f}A end={lr['aln_rmsd_end_A']:.2f}A"
        )
    with open(os.path.join(out_dir, "README.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")

    result_summary = {
        "cid": cid,
        "short_name": meta["short_name"],
        "out_dir_work": out_dir,
        "out_dir_df_vmlinux": df_vmlinux_dir,
        "af3_pse": af3_pse_path,
        "af3_size_mb": manifest["af3"]["size_mb"],
        "af3_verify_pass": True,
        "af3_mbp_sfgfp_hits": 0,
        "af3_counts": manifest["af3"]["counts"],
        "af3_missing_optional_modes": missing_optional_modes,
        "af3_hb_count": len(dashes_af3),
        "md_pse": md_pse_path,
        "md_size_mb": manifest["md"]["size_mb"],
        "md_verify_pass": True,
        "md_trajs_file_count": len(md_files),
        "apo_all_1chain": apo_all_1chain,
        "trajectory_audit": traj_audit,
        "md_frame_consistency_pass": traj_audit["frame_consistency_pass"],
        "md_legs": [
            {
                "leg": r["leg"],
                "mode": r["mode"],
                "n_states": r["n_states"],
                "raw_n_frames": r["raw_n_frames"],
                "target_n_frames": r["target_n_frames"],
                "is_full_traj": r["is_full_traj"],
                "source_host": r["source_host"],
                "chains": r["chains"],
            }
            for r in leg_reports
        ],
        "stage2_logit": meta["stage2_logit"],
    }
    print("RESULT_JSON:" + json.dumps(result_summary), flush=True)


def run_all(args) -> None:
    self_path = os.path.abspath(__file__)
    common = [
        "--cid",
        args.cid,
        "--out-base",
        args.out_base,
        "--order-json",
        args.order_json,
        "--orch-manifest",
        args.orch_manifest,
        "--locked7-manifest",
        args.locked7_manifest,
        "--runs-root",
        args.runs_root,
    ]
    strip_cmd = [
        args.cphmd_python,
        self_path,
        "--mode",
        "strip",
        *common,
        "--recovery-hosts",
        str(args.recovery_hosts),
    ]
    if args.fail_on_2state:
        strip_cmd.append("--fail-on-2state")
    print(f"[all] Stage 1/2: strip & unwrap MD trajectories for {args.cid}", flush=True)
    r1 = subprocess.run(strip_cmd, check=False)
    if r1.returncode != 0:
        raise RuntimeError(f"strip stage failed with rc={r1.returncode}")

    print(f"[all] Stage 2/2: build & reload-verify AF3 + MD PSEs for {args.cid}", flush=True)
    r2 = subprocess.run(
        [args.pymol_python, self_path, "--mode", "pse", *common],
        check=False,
    )
    if r2.returncode != 0:
        raise RuntimeError(f"pse stage failed with rc={r2.returncode}")


def parse_args(argv: List[str]):
    # When invoked via `pymol -cq script.py -- --mode pse ...`, strip pymol flags before `--`
    if "--" in argv:
        argv = argv[argv.index("--") + 1 :]
    elif "--mode" in argv:
        argv = argv[argv.index("--mode") :]
    p = argparse.ArgumentParser(description="Build single-finalist PyMOL review pack on work.")
    p.add_argument("--mode", choices=("all", "strip", "pse"), default="all")
    p.add_argument("--cid", required=True)
    p.add_argument("--out-base", default=DEFAULT_OUT_BASE)
    p.add_argument("--order-json", default=DEFAULT_ORDER_JSON)
    p.add_argument("--orch-manifest", default=DEFAULT_ORCH_MANIFEST)
    p.add_argument("--locked7-manifest", default=DEFAULT_LOCKED7_MANIFEST)
    p.add_argument("--runs-root", default=DEFAULT_RUNS_ROOT)
    p.add_argument("--cphmd-python", default=DEFAULT_CPHMD_PYTHON)
    p.add_argument("--pymol-python", default=DEFAULT_PYMOL_PYTHON)
    p.add_argument(
        "--recovery-hosts",
        default=",".join(DEFAULT_RECOVERY_HOSTS),
        help="Comma-separated SSH hosts to auto-recover missing DCDs from (empty disables).",
    )
    p.add_argument(
        "--fail-on-2state",
        action="store_true",
        help="Fail closed if any leg falls back to a 2-frame start/end trajectory after recovery.",
    )
    return p.parse_args(argv)


def main() -> None:
    args = parse_args(sys.argv[1:])
    if args.mode == "strip":
        run_strip_stage(args)
    elif args.mode == "pse":
        try:
            run_pse_stage(args)
        except Exception:
            import traceback

            traceback.print_exc(file=sys.stderr)
            sys.stderr.flush()
            # pymol.finish_launching(["pymol", "-cq"]) can exit 0 after uncaught exceptions.
            os._exit(1)
    else:
        run_all(args)


if __name__ == "__main__":
    main()
