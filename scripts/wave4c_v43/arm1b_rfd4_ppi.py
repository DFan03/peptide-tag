#!/usr/bin/env python3
"""Wave-4C Stage 1 Arm 1B: RFD4-PPI (3.40.x/3.30.x N=32, 0 uncond) + P3 Ranker + 3 MPNN Regimes (incl. 2-Chain Joint + P2 Tag FTO)."""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"

for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    H2_TEMPLATE_META,
    HF_HOME_DEFAULT,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    RFD4_GEN,
    SOLUBLEMPNN_CKPT,
    check_tag_fto_and_dev,
    deduplicate_ranked_candidates,
    pair_sha1,
    run_wave4c_af3_funnel,
    score_split_complex_wave4c,
)
from score_bakeoff_filters import MAX_ASA, THREE_TO_ONE, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402
from trackA_rfd4 import _build_c_hot_select, _run_rfd4_batch, _split_raw_rfd4_cif  # noqa: E402


def _build_arm1b_yamls(tmpl: Dict[str, Any], yaml_dir: Path) -> List[Dict[str, Any]]:
    yaml_dir.mkdir(parents=True, exist_ok=True)
    tot_len = int(tmpl["total_len"])
    c_hot_expr = _build_c_hot_select(tmpl)
    specs_cfg = [
        (98, "3.30.x", 8, 4),
        (102, "3.30.x", 8, 4),
        (102, "3.40.x", 8, 4),
        (106, "3.40.x", 8, 4),
    ]
    specs: List[Dict[str, Any]] = []
    for lc, cath, n_rep, bsz in specs_cfg:
        cath_tag = cath.replace(".", "")
        key = f"rfd4_v43_{tmpl['template_id']}_L{lc}_{cath_tag}"
        yobj = {
            key: {
                "input": tmpl["cif_path"],
                "input_as_annotated_cif": False,
                "contig": f"E1:{lc}-{lc}, /0, A1-{tot_len}",
                "conditions": {
                    "C_CRDGRP": {1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}]},
                    "C_SEQ": {True: [{"select": "sel('A/*/*/*')"}]},
                    "C_HOT": {True: [{"select": c_hot_expr}]},
                    "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('*/E1')"}]},
                    "C_CATH": {cath: [{"select": "sel('*/E1')"}]},
                },
            }
        }
        yp = yaml_dir / f"{key}.yaml"
        yp.write_text(yaml.safe_dump(yobj, sort_keys=False))
        specs.append({
            "key": key,
            "L_c": lc,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "yaml_path": str(yp),
        })
    return specs


def _run_mpnn_regime(
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    regime: str,
    seed: int,
    orig_c_seq: str,
) -> List[Tuple[Path, Path, str, str]]:
    """Run one of 3 MPNN regimes: surfMPNN | fullCatcher | joint2chain (with rim 0W & Tag FTO)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    atoms = parse_structure_atoms(ab_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_at})
    t_rnums = sorted({int(a["resseq"]) for a in t_at})
    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)

    sa_apo = compute_fast_atom_sasa(c_at)
    tot_s: Dict[int, float] = {}
    aa_m: Dict[int, str] = {}
    for a, s in zip(c_at, sa_apo):
        rn = int(a["resseq"])
        tot_s[rn] = tot_s.get(rn, 0.0) + float(s)
        aa_m[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    rasa_apo = {rn: tot_s[rn] / MAX_ASA.get(aa_m[rn], 170.0) for rn in tot_s}

    fixed_pos: List[str] = []
    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        pts = np.asarray([a["xyz"] for a in c_at if int(a["resseq"]) == rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra = rasa_apo.get(rn, 0.0)
        if regime == "surfMPNN" and (ra < 0.25 or d_tag <= 5.5):
            fixed_pos.append(f"A{rn}")
            continue
        omit_per_res[f"A{rn}"] = "CW" if (d_tag <= 6.0 and ra >= 0.15) else "C"
        if ra >= 0.30 and d_tag > 6.0:
            bias_per_res[f"A{rn}"] = {"D": 0.40, "E": 0.40, "K": -0.30, "R": -0.30, "W": -0.50}

    if regime in ("surfMPNN", "fullCatcher"):
        chains_to_design = "A"
        fixed_pos.extend([f"B{r}" for r in t_rnums])
    else:
        # 2-chain joint Catcher + Tag co-design (lock turn 7,8 + T9; omit CKPW on Tag; Face-A zero DEKR)
        chains_to_design = "A,B"
        locked_t_idx0 = set(H2_TEMPLATE_META["turn_idx0"]) | set(H2_TEMPLATE_META["turn_prox_thr_idx0"])
        face_a_idx0 = set(H2_TEMPLATE_META["face_a_idx0"])
        for idx_t, rn in enumerate(t_rnums):
            if idx_t in locked_t_idx0:
                fixed_pos.append(f"B{rn}")
            elif idx_t in face_a_idx0:
                omit_per_res[f"B{rn}"] = "CKPWDER"
                bias_per_res[f"B{rn}"] = {"V": 0.4, "I": 0.4, "L": 0.3, "Y": 0.2, "F": 0.2}
            else:
                omit_per_res[f"B{rn}"] = "CKPW"
                bias_per_res[f"B{rn}"] = {"R": 0.5, "E": 0.3, "Q": 0.3, "T": 0.3, "D": -0.5}

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_per_res, indent=2) + "\n")

    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", chains_to_design,
        "--fixed_residues", " ".join(fixed_pos),
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", "0.10" if regime != "joint2chain" else "0.15",
        "--batch_size", "4",
        "--number_of_batches", "3" if regime == "joint2chain" else "2",
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    results: List[Tuple[Path, Path, str, str]] = []
    seen = set()
    for idx_p, p in enumerate(sorted((out_dir / "packed").glob("*.pdb")), 1):
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        c_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        t_new = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["B"].get_residues() if r.id[0] == " ")
        if "C" in c_new or "C" in t_new or re.search(r"N[^P][ST]", c_new):
            continue
        if c_new == orig_c_seq and regime != "joint2chain":
            continue
        if (c_new, t_new) in seen:
            continue
        if regime == "joint2chain":
            ok_t, _ = check_tag_fto_and_dev(t_new, cat_tag_idx0=None, allow_catalytic_lys=False, post_triad=False)
            if not ok_t:
                continue
        seen.add((c_new, t_new))

        st_full = PDBParser(QUIET=True).get_structure("f", str(full_pdb))
        m_f = st_full[0]
        m_f.detach_child("A")
        m_f.add(st_p["A"].copy())
        m_f.detach_child("B")
        m_f.add(st_p["B"].copy())
        new_full = out_dir / f"full_{idx_p:02d}.pdb"
        io = PDBIO()
        io.set_structure(st_full)
        io.save(str(new_full))
        results.append((p, new_full, c_new, t_new))
    return results


def run_arm1b(h_win_manifest_path: Path, out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    specs = _build_arm1b_yamls(tmpl, out_root / "yamls")

    raw_rows: List[Dict[str, Any]] = []
    for sp in specs:
        cifs = _run_rfd4_batch(
            Path(sp["yaml_path"]),
            out_root / "rfd4" / sp["key"],
            n_rep=sp["n_rep"],
            batch_size=sp["batch_size"],
            gpu_device=gpu_device,
        )
        for i, cp in enumerate(cifs, 1):
            bid = f"{sp['key']}__bb{i:02d}"
            ab_pdb = out_root / "pdbs" / f"{bid}_ab.pdb"
            full_pdb = out_root / "pdbs" / f"{bid}_full.pdb"
            _split_raw_rfd4_cif(cp, tmpl, sp["L_c"], ab_pdb, full_pdb)
            sc = score_split_complex_wave4c(ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6)
            _, pi_val = compute_charge_and_pi(sc["catcher_seq"])
            raw_rows.append({
                "design_id": f"{bid}__raw",
                "bb_id": bid,
                "track": "Arm1B_RFD4_PPI",
                "variant": "raw_rfd4",
                "chemistry": "NONE",
                "L_c": sp["L_c"],
                "cath": sp["cath"],
                "cif_path": str(cp),
                "pI": round(pi_val, 2),
                "tag_template_meta": H2_TEMPLATE_META,
                **sc,
            })

    raw_rows.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["backside_exit_ok"]),
            int(r["core_np_total"] >= 15),
            int(r["bb_hbs"] >= 6),
            r["bb_hbs"],
            r["core_np_total"],
            r["max_theta_exit_deg"],
        ),
        reverse=True,
    )
    (out_root / "arm1b_raw_scored.json").write_text(json.dumps(raw_rows, indent=2) + "\n")

    # Select top 6 unique backbones passing invariants (or best available passing bb_hbs>=6 & FTO & BB+CB >= 3.0)
    eligible_bb = [r for r in raw_rows if r["hard_invariant_ok"]]
    if len(eligible_bb) < 6:
        seen_b = {r["bb_id"] for r in eligible_bb}
        for r in raw_rows:
            if r["bb_id"] not in seen_b and r["cys_count"] == 0 and r["bad_cn"] == 0 and r["fto_strict_ok"] and r["bb_hbs"] >= 6 and r["d_min_sfgfp_bbcb_A"] >= 3.0:
                eligible_bb.append(r)
                seen_b.add(r["bb_id"])
            if len(eligible_bb) >= 6:
                break
    top6_bb = eligible_bb[:6]

    mpnn_cands: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()
    for b_idx, base in enumerate(top6_bb, 1):
        for reg_idx, regime in enumerate(("surfMPNN", "fullCatcher", "joint2chain"), 1):
            mp_dir = out_root / "mpnn" / base["bb_id"] / regime
            res_list = _run_mpnn_regime(
                Path(base["ab_pdb"]),
                Path(base["full_pdb"]),
                mp_dir,
                regime=regime,
                seed=1100 + b_idx * 37 + reg_idx * 7,
                orig_c_seq=base["catcher_seq"],
            )
            for p_ab, p_full, _, _ in res_list:
                sc_m = score_split_complex_wave4c(
                    p_ab,
                    p_full,
                    ref_pdb_dir=DEFAULT_REF_PDB_DIR,
                    bb_hbs_min=6,
                    check_tag_fto=(regime == "joint2chain"),
                    post_triad=False,
                )
                if not (sc_m["cys_count"] == 0 and sc_m["bad_cn"] == 0 and sc_m["fto_strict_ok"]):
                    continue
                if sc_m["d_min_sfgfp_bbcb_A"] < 3.0 or sc_m["sfgfp_bsa_1sided"] > 130.0:
                    continue
                if sc_m["pair_sha1"] in seen_sha:
                    continue
                seen_sha.add(sc_m["pair_sha1"])
                _, pi_m = compute_charge_and_pi(sc_m["catcher_seq"])
                mpnn_cands.append({
                    "design_id": f"{base['bb_id']}__{regime}",
                    "bb_id": base["bb_id"],
                    "track": "Arm1B_RFD4_PPI",
                    "variant": regime,
                    "chemistry": "NONE",
                    "L_c": base["L_c"],
                    "cath": base["cath"],
                    "pI": round(pi_m, 2),
                    "tag_template_meta": H2_TEMPLATE_META,
                    **sc_m,
                })
                break

    mpnn_cands.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            int(r["backside_exit_ok"]),
            int(r["core_np_total"] >= 15),
            int(3.8 <= r["pI"] <= 5.6),
            r["bb_hbs"],
            r["core_np_total"],
            -abs(r["tag_bsa_2sided"] - 1900.0),
        ),
        reverse=True,
    )
    top10 = deduplicate_ranked_candidates(mpnn_cands, k=10)
    (out_root / "arm1b_top10.json").write_text(json.dumps(top10, indent=2) + "\n")
    print(f"[Arm 1B] Selected {len(top10)} deduplicated designs from {len(raw_rows)} RFD4-PPI backbones", flush=True)

    _, design_rows, _ = run_wave4c_af3_funnel(
        top10,
        out_root=out_root,
        arm_label="arm1b",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=0,
        max_stage2=8,
        run_exit_cys=False,
    )
    n_pre15 = sum(r["pretriad_15_pass"] for r in design_rows)
    (out_root / ".done_wave4c_arm1b").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} raw={len(raw_rows)} af3={len(design_rows)} pre15={n_pre15} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Arm 1B COMPLETE] pre15={n_pre15}/{len(design_rows)} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_arm1b(args.h_win_manifest, args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
