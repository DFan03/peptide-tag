#!/usr/bin/env python3
"""Pre-MPNN apo-anchored backbone filter and Pilot v2 stratified backbone selector.

Replaces unanchored terminal-flap backbones with interior-anchored scaffolds before
spending SolubleMPNN / FastRelax / PROPKA3 / 3D-RISM / AF3 compute.

All geometric thresholds are configurable arguments; gate metadata (`gates_version`
and `gates_sha256`) is loaded from the single frozen YAML via `scripts/v3_gates.py`.
"""
from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

LOCAL_SCRIPT_DIR = Path(__file__).resolve().parent
LOCAL_SCRIPTS_DIR = LOCAL_SCRIPT_DIR.parent
for _p in (str(LOCAL_SCRIPT_DIR), str(LOCAL_SCRIPTS_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from v3_gates import assert_gates_yaml_clean, stamp_gates_metadata  # noqa: E402

CHAI1_PY = "<DATA_ROOT>/miniforge3/envs/chai1/bin/python"
DEFAULT_ALL_PREP_DIR = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_pilot48_2026-12-21/all_pass_prep_pdbs")
DEFAULT_STEP0_JSON = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_pilot48_2026-12-21/step0_candidates.json")
DEFAULT_PILOT_V2_OUT = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_pilot_v2_2026-12-21")


def _atom_pos(res: gemmi.Residue, atom_name: str) -> np.ndarray | None:
    if atom_name not in res:
        return None
    p = res[atom_name][0].pos
    return np.array([p.x, p.y, p.z], dtype=np.float64)


def _aa_residues(chain: gemmi.Chain) -> list[gemmi.Residue]:
    return [r for r in chain if gemmi.find_tabulated_residue(r.name).is_amino_acid()]


def _detect_catalytic_indices(
    res_a: list[gemmi.Residue],
    res_b: list[gemmi.Residue],
) -> tuple[int, int]:
    """Auto-detect 1-based (idx_k on Chain A, idx_d on Chain B) by closest Lys.NZ..Asx.CG."""
    best_d = math.inf
    best_pair: tuple[int, int] | None = None
    for i, ra in enumerate(res_a, 1):
        if ra.name != "LYS":
            continue
        nz = _atom_pos(ra, "NZ")
        if nz is None:
            continue
        for j, rb in enumerate(res_b, 1):
            if rb.name not in ("ASP", "ASN"):
                continue
            cg = _atom_pos(rb, "CG")
            if cg is None:
                continue
            d = float(np.linalg.norm(nz - cg))
            if d < best_d:
                best_d = d
                best_pair = (i, j)
    if best_pair is None:
        raise ValueError("Could not detect catalytic Lys.NZ (chain A) / Asx.CG (chain B) pair")
    return best_pair


def _merge_contiguous(indices: list[int], gap_max: int) -> list[tuple[int, int]]:
    if not indices:
        return []
    segs: list[list[int]] = []
    for idx in sorted(set(indices)):
        if not segs or idx - segs[-1][1] > (gap_max + 1):
            segs.append([idx, idx])
        else:
            segs[-1][1] = idx
    return [(s, e) for s, e in segs]


def evaluate_apo_backbone_anchor(
    pdb_path: str | Path,
    idx_k: int | None = None,
    idx_d: int | None = None,
    *,
    hb_cut: float = 3.5,
    gap_max: int = 2,
    term_margin: int = 8,
    min_sep: int = 5,
    ca_cut: float = 8.0,
    min_nl_hb: int = 2,
    min_ca_c: float = 3.0,
    major_min_len: int = 3,
    major_min_tag_hb: int = 3,
    max_d_kd_ca: float = 8.5,
    require_non_terminal_k: bool = True,
    forbid_unanchored_major: bool = True,
    forbid_unanchored_term: bool = True,
    forbid_multi_unanchored: bool = True,
    forbid_any_term_major: bool = False,
) -> dict[str, Any]:
    """Evaluate apo-core anchoring of Tag-H-bonding wall segments on Chain A.

    Returns a dict with `pass`, `fails`, segment-level metrics (`nlHB`, `caC`, `term`),
    `term_seg`, `unanchored_wall`, and catalytic `d_KD_CA`.
    Raises `FileNotFoundError` / `ValueError` on missing file or malformed chains.
    """
    p = Path(pdb_path)
    if not p.is_file():
        raise FileNotFoundError(f"Structure not found: {p}")

    st = gemmi.read_structure(str(p))
    if len(st) == 0:
        raise ValueError(f"Empty structure: {p}")
    model = st[0]
    chain_names = [c.name for c in model]
    if "A" not in chain_names or "B" not in chain_names:
        raise ValueError(f"Expected chains A and B in {p}, found {chain_names}")

    res_a = _aa_residues(model["A"])
    res_b = _aa_residues(model["B"])
    na = len(res_a)
    nb = len(res_b)
    if na < 20 or nb < 5:
        raise ValueError(f"Unexpected chain lengths A={na}, B={nb} in {p}")

    if idx_k is None or idx_d is None:
        det_k, det_d = _detect_catalytic_indices(res_a, res_b)
        ik = det_k if idx_k is None else int(idx_k)
        id_ = det_d if idx_d is None else int(idx_d)
    else:
        ik, id_ = int(idx_k), int(idx_d)

    if not (1 <= ik <= na) or not (1 <= id_ <= nb):
        raise ValueError(f"Out-of-range catalytic indices K={ik} (A len {na}), D={id_} (B len {nb}) in {p}")

    a_n = [_atom_pos(r, "N") for r in res_a]
    a_o = [_atom_pos(r, "O") for r in res_a]
    a_ca = [_atom_pos(r, "CA") for r in res_a]
    b_n = [_atom_pos(r, "N") for r in res_b]
    b_o = [_atom_pos(r, "O") for r in res_b]

    k_ca = a_ca[ik - 1]
    d_ca = _atom_pos(res_b[id_ - 1], "CA")
    if k_ca is None or d_ca is None:
        raise ValueError(f"Missing catalytic CA atom(s) at A{ik}/B{id_} in {p}")
    d_kd_ca = float(np.linalg.norm(k_ca - d_ca))

    # Tag-H-bonding wall residues on Chain A (backbone N..O <= hb_cut to Chain B Tag)
    hb_a: set[int] = set()
    for i in range(1, na + 1):
        an_i, ao_i = a_n[i - 1], a_o[i - 1]
        for bn_j, bo_j in zip(b_n, b_o):
            if an_i is not None and bo_j is not None and float(np.linalg.norm(an_i - bo_j)) <= hb_cut:
                hb_a.add(i)
                break
            if ao_i is not None and bn_j is not None and float(np.linalg.norm(ao_i - bn_j)) <= hb_cut:
                hb_a.add(i)
                break

    hb_segs = _merge_contiguous(sorted(hb_a), gap_max=gap_max)
    segments: list[dict[str, Any]] = []
    for s, e in hb_segs:
        seg_set = set(range(s, e + 1))
        seg_len = len(seg_set)
        n_tag_hb = len(seg_set & hb_a)

        nl_hb = 0
        nl_hb_atoms = 0
        for i in seg_set:
            an_i, ao_i = a_n[i - 1], a_o[i - 1]
            for j in range(1, na + 1):
                if j in seg_set or abs(i - j) < min_sep:
                    continue
                h1 = an_i is not None and a_o[j - 1] is not None and float(np.linalg.norm(an_i - a_o[j - 1])) <= hb_cut
                h2 = ao_i is not None and a_n[j - 1] is not None and float(np.linalg.norm(ao_i - a_n[j - 1])) <= hb_cut
                if h1 or h2:
                    nl_hb += 1
                nl_hb_atoms += int(h1) + int(h2)

        ca_sum = 0
        for i in seg_set:
            ci = a_ca[i - 1]
            if ci is None:
                continue
            for j in range(1, na + 1):
                if j in seg_set or abs(i - j) < min_sep:
                    continue
                cj = a_ca[j - 1]
                if cj is not None and float(np.linalg.norm(ci - cj)) <= ca_cut:
                    ca_sum += 1
        ca_c = float(ca_sum) / float(seg_len)

        is_term = (s <= term_margin) or (e >= na - term_margin + 1)
        is_major = (seg_len >= major_min_len) and (n_tag_hb >= major_min_tag_hb)
        is_unanch_hb = (nl_hb < min_nl_hb)
        is_unanch_both = (nl_hb < min_nl_hb) and (ca_c < min_ca_c)
        segments.append({
            "start": s,
            "end": e,
            "len": seg_len,
            "tag_hb_res": n_tag_hb,
            "nlHB": int(nl_hb),
            "nlHB_atoms": int(nl_hb_atoms),
            "caC": round(ca_c, 3),
            "term": bool(is_term),
            "is_major": bool(is_major),
            "unanchored_hb": bool(is_unanch_hb),
            "unanchored_both": bool(is_unanch_both),
        })

    k_term = (ik <= term_margin) or (ik >= na - term_margin + 1)
    major_segs = [sg for sg in segments if sg["is_major"]]
    len3_segs = [sg for sg in segments if sg["len"] >= major_min_len]
    term_major_segs = [sg for sg in major_segs if sg["term"]]
    unanch_major_segs = [sg for sg in major_segs if sg["unanchored_hb"]]
    unanch_term_segs = [sg for sg in len3_segs if sg["term"] and sg["unanchored_hb"]]
    unanch_len3_segs = [sg for sg in len3_segs if sg["unanchored_hb"]]

    term_seg = len(term_major_segs) > 0
    unanchored_wall = len(unanch_major_segs) > 0 or len(unanch_term_segs) > 0 or (len(unanch_len3_segs) >= 2)

    fails: list[str] = []
    if d_kd_ca > max_d_kd_ca:
        fails.append(f"D_KD_CA:{d_kd_ca:.2f}>{max_d_kd_ca:.2f}")
    if require_non_terminal_k and k_term:
        fails.append(f"K_TERM:A{ik}")
    if not major_segs:
        fails.append("NO_MAJOR_WALL")
    if forbid_unanchored_major and unanch_major_segs:
        desc = ",".join(f"[{sg['start']}..{sg['end']}]:nl={sg['nlHB']}" for sg in unanch_major_segs)
        fails.append(f"UNANCHORED_MAJOR_WALL:{desc}")
    if forbid_unanchored_term and unanch_term_segs:
        desc = ",".join(f"[{sg['start']}..{sg['end']}]:nl={sg['nlHB']}" for sg in unanch_term_segs)
        fails.append(f"UNANCHORED_TERM_WALL:{desc}")
    if forbid_multi_unanchored and len(unanch_len3_segs) >= 2:
        desc = ",".join(f"[{sg['start']}..{sg['end']}]:nl={sg['nlHB']}" for sg in unanch_len3_segs)
        fails.append(f"MULTI_UNANCHORED_WALL:{desc}")
    if forbid_any_term_major and term_major_segs:
        desc = ",".join(f"[{sg['start']}..{sg['end']}]" for sg in term_major_segs)
        fails.append(f"TERM_MAJOR_WALL:{desc}")

    return {
        "pass": len(fails) == 0,
        "fails": fails,
        "L_c": na,
        "L_T": nb,
        "idx_k": ik,
        "idx_d": id_,
        "d_KD_CA": round(d_kd_ca, 3),
        "k_term": bool(k_term),
        "term_seg": bool(term_seg),
        "unanchored_wall": bool(unanchored_wall),
        "n_major_walls": len(major_segs),
        "n_term_major_walls": len(term_major_segs),
        "n_unanchored_len3": len(unanch_len3_segs),
        "min_major_nl_hb": min((sg["nlHB"] for sg in major_segs), default=0),
        "min_major_ca_c": round(min((sg["caC"] for sg in major_segs), default=0.0), 3),
        "segments": segments,
    }


def select_pilot_v2_backbones(
    *,
    all_prep_dir: Path = DEFAULT_ALL_PREP_DIR,
    step0_json: Path = DEFAULT_STEP0_JSON,
    outdir: Path = DEFAULT_PILOT_V2_OUT,
    target_total: int = 36,
    tm_cutoff: float = 0.70,
    lengths: tuple[int, ...] = (94, 98, 102, 106),
    ss_list: tuple[str, ...] = ("alpha_beta", "all_alpha"),
    allow_dirty_gates: bool = False,
) -> dict[str, Any]:
    """Filter all Arm B prep PDBs with apo_backbone_filter, TM-dedup (<0.70), select 36 stratified."""
    meta = assert_gates_yaml_clean(allow_dirty=allow_dirty_gates)
    if not all_prep_dir.is_dir():
        raise FileNotFoundError(f"Missing prep directory: {all_prep_dir}")
    if not step0_json.is_file():
        raise FileNotFoundError(f"Missing step0 candidates JSON: {step0_json}")

    step0_rows = json.loads(step0_json.read_text(encoding="utf-8"))
    smap = {str(r["uid"]): r for r in step0_rows}
    all_pdbs = sorted(all_prep_dir.glob("*.pdb"))
    if not all_pdbs:
        raise RuntimeError(f"No prep PDBs found in {all_prep_dir}")

    passed: list[dict[str, Any]] = []
    reject_counts: dict[str, int] = {}
    for p in all_pdbs:
        uid = p.stem
        rec = smap.get(uid)
        if rec is None:
            raise KeyError(f"UID {uid} from {p} missing in {step0_json}")
        anc = evaluate_apo_backbone_anchor(p, int(rec["idx_k"]), int(rec["idx_d"]))
        if not anc["pass"]:
            for f in anc["fails"]:
                tag = f.split(":", 1)[0]
                reject_counts[tag] = reject_counts.get(tag, 0) + 1
            continue
        shard = "B0" if uid.startswith("B0__") else ("B1" if uid.startswith("B1__") else "OTHER")
        passed.append({
            "uid": uid,
            "pdb": str(p),
            "shard": shard,
            "L_c": int(rec["L_c"]),
            "L_T": int(rec["L_T"]),
            "ss_class": str(rec["ss_class"]),
            "idx_k": int(rec["idx_k"]),
            "idx_e": int(rec["idx_e"]),
            "idx_d": int(rec["idx_d"]),
            "track_c_score": float(rec["track_c_score"]),
            "tip_rmsd": float(rec.get("tip_rmsd", 0.0)),
            "aa_sheet_hb": int(rec.get("aa_sheet_hb", 0)),
            "d_KD_CA": anc["d_KD_CA"],
            "term_seg": anc["term_seg"],
            "n_term_major_walls": anc["n_term_major_walls"],
            "min_major_nl_hb": anc["min_major_nl_hb"],
            "min_major_ca_c": anc["min_major_ca_c"],
            "n_major_walls": anc["n_major_walls"],
            "ca_coords": rec["ca_coords"],
            "seq_dummy": rec["seq_dummy"],
        })

    # Prefer interior non-terminal walls first, then B0, then highest Track-C score
    passed.sort(
        key=lambda r: (
            int(r["n_term_major_walls"]),
            0 if r["shard"] == "B0" else 1,
            -float(r["track_c_score"]),
            float(r["tip_rmsd"]),
            r["uid"],
        )
    )

    outdir.mkdir(parents=True, exist_ok=True)
    cand_tmp = outdir / "_anchor_pass_candidates.json"
    tm_out = outdir / "_anchor_tm_selected.json"
    cand_tmp.write_text(json.dumps(passed) + "\n", encoding="utf-8")

    # TM-align dedup in chai1 env (tmtools)
    tm_script = r"""
import json, sys
import numpy as np
import tmtools

cands = json.load(open(sys.argv[1]))
tm_cut = float(sys.argv[3])
total_target = int(sys.argv[4])
lengths = json.loads(sys.argv[5])
ss_list = json.loads(sys.argv[6])

coords = [np.asarray(c["ca_coords"], dtype=np.float64) for c in cands]
seqs = [c["seq_dummy"] for c in cands]

def max_tm(i, j):
    res = tmtools.tm_align(coords[i], coords[j], seqs[i], seqs[j])
    return max(float(res.tm_norm_chain1), float(res.tm_norm_chain2))

selected = []
selected_idx = []
cell_counts = {}
cell_keys = [(lc, ss) for lc in lengths for ss in ss_list]
per_cell_base = total_target // len(cell_keys)
per_cell_rem = total_target % len(cell_keys)

# Pass 1: stratified round-robin across (L_c x ss_class), ensuring fair share before extras
pools = {ck: [i for i, c in enumerate(cands) if (c["L_c"], c["ss_class"]) == ck] for ck in cell_keys}
for ck in cell_keys:
    cell_counts[f"L{ck[0]}_{ck[1]}"] = 0

# Round-robin up to per_cell_base first (then +1 for remainder cells where available)
max_rounds = per_cell_base + (1 if per_cell_rem > 0 else 0)
extra_left = per_cell_rem
for rnd in range(max_rounds):
    if len(selected) >= total_target:
        break
    for ck in cell_keys:
        if len(selected) >= total_target:
            break
        ck_str = f"L{ck[0]}_{ck[1]}"
        if rnd == per_cell_base and extra_left <= 0:
            break
        for i in pools[ck]:
            if i in selected_idx:
                continue
            if any(max_tm(i, j) >= tm_cut for j in selected_idx):
                continue
            selected.append(cands[i])
            selected_idx.append(i)
            cell_counts[ck_str] += 1
            if rnd == per_cell_base:
                extra_left -= 1
            break

# Pass 2: backfill globally if any cell ran dry
backfilled = 0
if len(selected) < total_target:
    for i, c in enumerate(cands):
        if len(selected) >= total_target:
            break
        if i in selected_idx:
            continue
        if any(max_tm(i, j) >= tm_cut for j in selected_idx):
            continue
        selected.append(c)
        selected_idx.append(i)
        ck_str = f"L{c['L_c']}_{c['ss_class']}"
        cell_counts[ck_str] = cell_counts.get(ck_str, 0) + 1
        backfilled += 1

# Verify pairwise TM < tm_cut across all selected pairs
max_pair_tm = 0.0
for a in range(len(selected_idx)):
    for b in range(a + 1, len(selected_idx)):
        t = max_tm(selected_idx[a], selected_idx[b])
        if t > max_pair_tm:
            max_pair_tm = t

out_sel = [{k: v for k, v in c.items() if k not in ("ca_coords", "seq_dummy")} for c in selected]
json.dump({
    "selected": out_sel,
    "cell_counts": dict(sorted(cell_counts.items())),
    "backfilled": backfilled,
    "tm_cutoff": tm_cut,
    "max_pairwise_tm": round(max_pair_tm, 4),
}, open(sys.argv[2], "w"), indent=2)
print(f"[TM-dedup] {len(out_sel)}/{total_target} (backfilled={backfilled}, max_pair_TM={max_pair_tm:.4f})")
"""
    subprocess.run(
        [
            CHAI1_PY,
            "-c",
            tm_script,
            str(cand_tmp),
            str(tm_out),
            str(tm_cutoff),
            str(target_total),
            json.dumps(list(lengths)),
            json.dumps(list(ss_list)),
        ],
        check=True,
    )
    tm_res = json.loads(tm_out.read_text(encoding="utf-8"))
    if tm_res["max_pairwise_tm"] >= tm_cutoff:
        raise RuntimeError(f"TM dedup violation: max_pairwise_tm={tm_res['max_pairwise_tm']} >= {tm_cutoff}")

    prep_out = outdir / "prep_pdbs"
    if prep_out.exists():
        for old_p in prep_out.glob("*.pdb"):
            old_p.unlink()
    prep_out.mkdir(parents=True, exist_ok=True)

    selected_rows: list[dict[str, Any]] = []
    shard_counts: dict[str, int] = {}
    cell_shard_counts: dict[str, dict[str, int]] = {}
    for row in tm_res["selected"]:
        src = Path(row["pdb"])
        dst = prep_out / src.name
        shutil.copy2(src, dst)
        r = dict(row)
        r["pilot_v2_pdb"] = str(dst)
        selected_rows.append(r)
        sh = r["shard"]
        shard_counts[sh] = shard_counts.get(sh, 0) + 1
        ck = f"L{r['L_c']}_{r['ss_class']}"
        d_cs = cell_shard_counts.setdefault(ck, {"B0": 0, "B1": 0})
        d_cs[sh] = d_cs.get(sh, 0) + 1

    # Strip temporary bulky JSONs
    cand_tmp.unlink(missing_ok=True)
    tm_out.unlink(missing_ok=True)

    pass_cells: dict[str, int] = {}
    pass_shards: dict[str, int] = {}
    for r in passed:
        ck = f"L{r['L_c']}_{r['ss_class']}"
        pass_cells[ck] = pass_cells.get(ck, 0) + 1
        pass_shards[r["shard"]] = pass_shards.get(r["shard"], 0) + 1

    manifest = stamp_gates_metadata({
        "wave": "wave12a_pilot_v2_2026-12-21",
        "source_prep_dir": str(all_prep_dir),
        "n_source_pdbs": len(all_pdbs),
        "n_anchor_pass": len(passed),
        "anchor_pass_cells": dict(sorted(pass_cells.items())),
        "anchor_pass_shards": dict(sorted(pass_shards.items())),
        "reject_reason_counts": dict(sorted(reject_counts.items(), key=lambda kv: -kv[1])),
        "tm_cutoff": tm_res["tm_cutoff"],
        "max_pairwise_tm": tm_res["max_pairwise_tm"],
        "backfilled": tm_res["backfilled"],
        "n_selected": len(selected_rows),
        "selected_cells": tm_res["cell_counts"],
        "selected_shards": dict(sorted(shard_counts.items())),
        "selected_cell_shards": dict(sorted(cell_shard_counts.items())),
        "selected_n_term_seg": sum(1 for r in selected_rows if r["term_seg"]),
        "prep_dir": str(prep_out),
        "backbones": selected_rows,
    })
    m_path = outdir / "pilot_v2_manifest.json"
    m_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(
        f"[Pilot-v2 Select] {len(selected_rows)}/{target_total} from {len(passed)}/{len(all_pdbs)} anchor-pass "
        f"(B0/B1={manifest['selected_shards']}, term_seg={manifest['selected_n_term_seg']}, "
        f"max_pair_TM={tm_res['max_pairwise_tm']:.4f}) -> {m_path}",
        flush=True,
    )
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--all-prep-dir", type=Path, default=DEFAULT_ALL_PREP_DIR)
    ap.add_argument("--step0-json", type=Path, default=DEFAULT_STEP0_JSON)
    ap.add_argument("--outdir", type=Path, default=DEFAULT_PILOT_V2_OUT)
    ap.add_argument("--target-total", type=int, default=36)
    ap.add_argument("--tm-cutoff", type=float, default=0.70)
    ap.add_argument("--allow-dirty-gates", action="store_true")
    args = ap.parse_args()
    select_pilot_v2_backbones(
        all_prep_dir=args.all_prep_dir,
        step0_json=args.step0_json,
        outdir=args.outdir,
        target_total=args.target_total,
        tm_cutoff=args.tm_cutoff,
        allow_dirty_gates=args.allow_dirty_gates,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
