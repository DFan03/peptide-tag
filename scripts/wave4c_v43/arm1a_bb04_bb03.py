#!/usr/bin/env python3
"""Wave-4C Stage 0 Arm 1A: bb04 + bb03__raw Direct Triad Install + Multistate apo+holo C-Lip/Core Co-Design + 7-Mode AF3."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO, PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"

for p in (str(SCRIPT_DIR), str(WAVE4_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import THREE_TO_ONE  # noqa: E402
from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    H2_TEMPLATE_META,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    WT_SFGFP_238,
    build_wave4c_af3_jobs,
    check_tag_fto_and_dev,
    deduplicate_ranked_candidates,
    pair_sha1,
    run_wave4c_af3_funnel,
)
from install_triad_on_binder import (  # noqa: E402
    relax_pocket_openmm,
    scan_and_place_triads,
    strip_interface_to_polyala,
    write_installed_triad_pdb,
)
from install_triad_on_binder_v43 import (  # noqa: E402
    _build_apo_bias_for_res,
    _merge_bias,
    run_hybrid_pocket_and_surface_mpnn_v43,
)
from multistate_mpnn_v31 import compute_apo_soluble_log_probs, write_apo_catcher_pdb  # noqa: E402
from run_af3_pilot40_validation import assemble_pilot40_jsons  # noqa: E402
from run_af3_stageAB_reanchor import prepare_wt_host_msas  # noqa: E402
from score_bakeoff_filters import MAX_ASA, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa, evaluate_two_tier_fto  # noqa: E402

BB04_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/af3_bakeoff/preds/rfd4_H2_Ip_EG_v2_L102_340x__bb04__surfMPNN__holo")
BB03_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/af3_bakeoff/preds/rfd4_H2_Ip_EG_v2_L96_330x__bb03__raw__holo")


def _pick_best_cif(job_dir: Path, fallback_sample: str) -> Path:
    rs_csvs = sorted(job_dir.glob("*ranking_scores.csv"))
    if rs_csvs:
        import csv
        best_s, best_v = None, -1e9
        with rs_csvs[0].open() as fh:
            for row in csv.DictReader(fh):
                v = float(row["ranking_score"])
                if v > best_v:
                    best_v = v
                    best_s = f"seed-{row['seed'].strip()}_sample-{row['sample'].strip()}"
        if best_s:
            cifs = sorted((job_dir / best_s).glob("*model.cif"))
            if cifs:
                return cifs[0]
    cifs = sorted((job_dir / fallback_sample).glob("*model.cif"))
    assert cifs, f"No model.cif found in {job_dir}"
    return cifs[0]


def _cif_to_ab_pdb(cif_path: Path, out_pdb: Path) -> Path:
    st = MMCIFParser(QUIET=True).get_structure("holo", str(cif_path))
    m = st[0]
    for ch in m.get_chains():
        for i, r in enumerate([res for res in ch.get_residues() if res.id[0] == " "], 1):
            r.id = (" ", i, " ")
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st)
    io.save(str(out_pdb))
    return out_pdb


def _select_bb04_slots(ab_pdb: Path, work_dir: Path) -> List[Dict[str, Any]]:
    """Select #1 C:78-T:13-C:6, #2 C:6-T:13-C:80, and T:4 C:20-T:4-C:9 on bb04."""
    full_cands = scan_and_place_triads(
        ab_pdb,
        catcher_chain="A",
        tag_chain="B",
        allowed_tag_res=list(range(3, 15)),
        excluded_tag_res=[8, 9],
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=True,
        max_candidates=12,
    )
    stripped = work_dir / "bb04_polyala.pdb"
    strip_interface_to_polyala(ab_pdb, "A", "B", stripped, rasa_thresh=0.25)
    poly_cands = scan_and_place_triads(
        stripped,
        catcher_chain="A",
        tag_chain="B",
        allowed_tag_res=[4, 13],
        excluded_tag_res=[8, 9],
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=False,
        max_candidates=24,
    )

    wanted = [
        ("MC_4H_std", 78, 13, 6),
        ("MC_4H_std", 6, 13, 80),
        ("MC_4H_inv", 20, 4, 9),
    ]
    selected: List[Dict[str, Any]] = []
    seen_keys = set()
    for w_key in wanted:
        hit = None
        for pool in (full_cands, poly_cands):
            for c in pool:
                ck = (c["chemistry"], int(c["catcher_cat_resseq"]), int(c["tag_cat_resseq"]), int(c["catcher_glu_resseq"]))
                if ck == w_key:
                    hit = c
                    break
            if hit is not None:
                break
        if hit is not None and w_key not in seen_keys:
            selected.append(hit)
            seen_keys.add(w_key)

    for c in full_cands + poly_cands:
        if len(selected) >= 3:
            break
        ck = (c["chemistry"], int(c["catcher_cat_resseq"]), int(c["tag_cat_resseq"]), int(c["catcher_glu_resseq"]))
        if ck not in seen_keys:
            selected.append(c)
            seen_keys.add(ck)
    return selected


def _generate_bb04_pretria_clip_controls(
    ab_pdb: Path,
    orig_bb04_seq: str,
    out_dir: Path,
    n_controls: int = 4,
    seed: int = 707,
) -> List[Dict[str, Any]]:
    """Generate 4 pre-triad C-lip-stabilized bb04 controls (res 73-96 + surface unfrozen, multistate apo+holo SolubleMPNN)."""
    out_dir.mkdir(parents=True, exist_ok=True)
    apo_pdb = out_dir / "bb04_apo_for_score.pdb"
    write_apo_catcher_pdb(ab_pdb, apo_pdb)
    lp_apo = compute_apo_soluble_log_probs(apo_pdb, out_dir / "apo_score", seed=seed)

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

    fixed_pos: List[str] = [f"B{r}" for r in t_rnums]
    omit_per_res: Dict[str, str] = {}
    bias_s2: Dict[str, Dict[str, float]] = {}

    for rn in c_rnums:
        rpts = np.asarray([a["xyz"] for a in c_at if int(a["resseq"]) == rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(rpts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        in_clip = 73 <= rn <= 96
        ra = rasa_apo.get(rn, 0.0)
        if not in_clip and (ra < 0.25 or d_tag <= 5.5):
            fixed_pos.append(f"A{rn}")
        else:
            omit_per_res[f"A{rn}"] = "CW" if (d_tag <= 6.0 and ra >= 0.15) else "C"
            b_base = {"D": 0.35, "E": 0.35, "K": -0.25, "R": -0.25, "W": -0.5, "N": -0.35} if ra >= 0.30 else {"N": -0.35}
            bias_s2[f"A{rn}"] = _merge_bias(b_base, _build_apo_bias_for_res(lp_apo, rn, apo_weight=0.50))

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_s2, indent=2) + "\n")

    mpnn_dir = out_dir / "solublempnn"
    mpnn_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", " ".join(fixed_pos),
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", "0.10",
        "--batch_size", "4",
        "--number_of_batches", "4",
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(mpnn_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    packed = sorted((mpnn_dir / "packed").glob("*.pdb"))
    controls: List[Dict[str, Any]] = []
    seen = set()
    for idx_p, p in enumerate(packed, 1):
        st = PDBParser(QUIET=True).get_structure("c", str(p))[0]
        c_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st["A"].get_residues() if r.id[0] == " ")
        t_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st["B"].get_residues() if r.id[0] == " ")
        if "C" in c_seq or re.search(r"N[^P][ST]", c_seq) or (c_seq, t_seq) in seen:
            continue
        lip_muts = sum(1 for i in range(74, 90) if c_seq[i] != orig_bb04_seq[i])
        if lip_muts < 4:
            continue
        seen.add((c_seq, t_seq))
        _, pi_val = compute_charge_and_pi(c_seq)
        did = f"arm1a_bb04_pretriad_clip__s{len(controls)+1:02d}"
        controls.append({
            "design_id": did,
            "track": "Arm1A_PreTriad",
            "variant": "bb04_clip_stabilized",
            "chemistry": "NONE",
            "L_c": len(c_seq),
            "ab_pdb": str(p),
            "file": str(p),
            "catcher_seq": c_seq,
            "tag_seq": t_seq,
            "pair_sha1": pair_sha1(c_seq, t_seq),
            "clip_75_90_mutations": lip_muts,
            "catcher_pI": round(pi_val, 2),
            "strict_pass": True,
            "tag_template_meta": H2_TEMPLATE_META,
        })
        if len(controls) >= n_controls:
            break
    return controls


def run_dry_test_1(out_dir: Path) -> int:
    """Mandatory Neon Dry Test 1: bb04 triad install + MPNN filtering (2 seqs) + V13D FTO rejection + Chimeric A3M."""
    t0 = time.time()
    out_dir.mkdir(parents=True, exist_ok=True)
    bb04_cif = _pick_best_cif(BB04_HOLO_DIR, "seed-101_sample-1")
    bb04_ab = _cif_to_ab_pdb(bb04_cif, out_dir / "bb04_holo_ab.pdb")
    st0 = PDBParser(QUIET=True).get_structure("bb04", str(bb04_ab))[0]
    orig_bb04_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st0["A"].get_residues() if r.id[0] == " ")

    # Assert raw H2 V13D is REJECTED by tag_fto_pass (tag_anc_blosum == 0.500 >= 0.50)
    raw_v13d = "RVSYQVSEGTYRDQVQ"
    ok_v13d, info_v13d = check_tag_fto_and_dev(raw_v13d, cat_tag_idx0=12, allow_catalytic_lys=False, post_triad=True)
    assert info_v13d["tag_fto_pass"] is False and info_v13d["tag_anc_blosum"] >= 0.50, (
        f"Expected raw V13D FTO rejection, got {info_v13d}"
    )

    slots = _select_bb04_slots(bb04_ab, out_dir / "scan")
    assert slots, "No triad slots found on bb04!"
    cand0 = slots[0]
    triad_pdb = out_dir / "slot0_triad.pdb"
    write_installed_triad_pdb(bb04_ab, cand0, triad_pdb)
    rel_pdb = relax_pocket_openmm(triad_pdb, cand0, out_dir / "slot0_relaxed.pdb")
    recs = run_hybrid_pocket_and_surface_mpnn_v43(
        rel_pdb,
        cand0,
        out_dir / "mpnn_slot0",
        tag_template_meta=H2_TEMPLATE_META,
        joint_tag_codesign=True,
        num_seqs=6,
        seed=101,
        multistate_res_range=(73, 96),
        mpnn_temp=0.10,
    )
    assert len(recs) >= 2, f"Expected >= 2 valid bb04 post-triad seqs, got {len(recs)}"
    top2 = recs[:2]
    for r in top2:
        c_seq, t_seq = r["catcher_seq"], r["tag_seq"]
        assert "C" not in c_seq and "C" not in t_seq, "Cys present!"
        for dp in ("DS", "DG", "NG", "DN", "DP"):
            assert dp not in ("GS" + t_seq + "SG"), f"Degradation motif {dp} in Tag {t_seq}"
        assert r["tag_fto_pass"] is True and r["tag_anc_blosum"] < 0.50, f"Tag FTO failed: {r}"
        assert r["min_d_tag_arg_cat_A"] > 5.5, f"Arg clash: {r['min_d_tag_arg_cat_A']}"
        assert 0 <= r["tag_q_int"] <= 1, f"q_int out of [0,1]: {r['tag_q_int']}"
        lip_muts = sum(1 for i in range(74, 90) if c_seq[i] != orig_bb04_seq[i])
        r["clip_75_90_mutations"] = lip_muts

    # Verify >= 1 valid chimeric A3M assembled with 0 ValueError
    d0 = dict(top2[0])
    d0["design_id"] = "dry_bb04_t1"
    jobs = build_wave4c_af3_jobs([d0], modes=("loop_gfp", "loop_halo", "bare_host_gfp"))
    wt_msas = prepare_wt_host_msas(jobs, DEFAULT_MSA_CACHE, jackhmmer_cpus=4)
    a3m_dir = out_dir / "dry_a3m"
    jsons = assemble_pilot40_jsons(jobs, wt_msas, a3m_dir, seeds=[101])
    assert len(jsons) == 3, f"Expected 3 assembled chimeric A3M JSONs, got {len(jsons)}"
    for jp in jsons:
        payload = json.loads(jp.read_text())
        msa_str = payload["sequences"][0]["protein"]["unpairedMsa"]
        assert len(msa_str.splitlines()) >= 4, f"Empty chimeric MSA in {jp}"

    report = {
        "dry_test": "DryTest1_P1_P2_bb04_Triad_FTO_A3M",
        "raw_v13d_rejected": True,
        "raw_v13d_anc_blosum": info_v13d["tag_anc_blosum"],
        "slot0": {
            "chemistry": cand0["chemistry"],
            "catcher_cat": cand0["catcher_cat_resseq"],
            "tag_cat": cand0["tag_cat_resseq"],
            "catcher_glu": cand0["catcher_glu_resseq"],
        },
        "n_valid_mpnn_seqs": len(recs),
        "top2_seqs": [
            {
                "tag_seq": r["tag_seq"],
                "tag_anc_blosum": r["tag_anc_blosum"],
                "tag_max_ref_nw_id": r["tag_max_ref_nw_id"],
                "tag_q_int": r["tag_q_int"],
                "min_d_tag_arg_cat_A": r["min_d_tag_arg_cat_A"],
                "clip_75_90_mutations": r["clip_75_90_mutations"],
                "catcher_pI": r["catcher_pI"],
            }
            for r in top2
        ],
        "assembled_chimeric_a3m_count": len(jsons),
        "wall_s": round(time.time() - t0, 1),
    }
    (out_dir / "dry_test_1_report.json").write_text(json.dumps(report, indent=2) + "\n")
    print("[Dry Test 1 PASS]", json.dumps(report, indent=2), flush=True)
    return 0


def run_arm1a(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    prep_dir = out_root / "prep"
    prep_dir.mkdir(parents=True, exist_ok=True)

    bb04_cif = _pick_best_cif(BB04_HOLO_DIR, "seed-101_sample-1")
    bb03_cif = _pick_best_cif(BB03_HOLO_DIR, "seed-101_sample-4")
    bb04_ab = _cif_to_ab_pdb(bb04_cif, prep_dir / "bb04_holo_ab.pdb")
    bb03_ab = _cif_to_ab_pdb(bb03_cif, prep_dir / "bb03_raw_holo_ab.pdb")

    st04 = PDBParser(QUIET=True).get_structure("bb04", str(bb04_ab))[0]
    orig_bb04_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st04["A"].get_residues() if r.id[0] == " ")

    # (a) Direct catalytic triad install FIRST on bb04 (3 slots) & bb03__raw (top 2 full-SC rASA<=0.041 slots)
    bb04_slots = _select_bb04_slots(bb04_ab, prep_dir / "bb04_scan")
    bb03_slots = scan_and_place_triads(
        bb03_ab,
        catcher_chain="A",
        tag_chain="B",
        allowed_tag_res=list(range(3, 15)),
        excluded_tag_res=[8, 9],
        allow_chems=("MC_4H_std", "MC_4H_inv"),
        require_headgroup_rasa=True,
        max_candidates=2,
    )

    post_designs: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()

    for label, ab_pdb, slots, clip_rng, unfreeze_core, max_per_slot in (
        ("bb04", bb04_ab, bb04_slots, (73, 96), False, 3),
        ("bb03raw", bb03_ab, bb03_slots, None, True, 1),
    ):
        for s_idx, cand in enumerate(slots, 1):
            sdir = out_root / "triad_mpnn" / f"{label}_site{s_idx}"
            sdir.mkdir(parents=True, exist_ok=True)
            t_pdb = sdir / "triad_placed.pdb"
            write_installed_triad_pdb(ab_pdb, cand, t_pdb)
            r_pdb = relax_pocket_openmm(t_pdb, cand, sdir / "triad_relaxed.pdb")
            recs = run_hybrid_pocket_and_surface_mpnn_v43(
                r_pdb,
                cand,
                sdir,
                tag_template_meta=H2_TEMPLATE_META,
                joint_tag_codesign=True,
                num_seqs=8,
                seed=200 + s_idx * 31 + (0 if label == "bb04" else 500),
                multistate_res_range=clip_rng,
                unfreeze_core_in_s2=unfreeze_core,
                apo_weight=0.45,
                mpnn_temp=0.10,
            )
            taken = 0
            for rec in recs:
                sha = pair_sha1(rec["catcher_seq"], rec["tag_seq"])
                if sha in seen_sha:
                    continue
                seen_sha.add(sha)
                did = f"arm1a_{label}_t{s_idx}__s{taken+1:02d}"
                mpath = sdir / f"{did}_meta.json"
                meta = {
                    "design_id": did,
                    "chemistry": rec["chemistry"],
                    "triad_catcher_res": rec["triad_catcher_res"],
                    "cat_tag_res": rec["cat_tag_res"],
                    "oxy_catcher_res": rec["oxy_catcher_res"],
                }
                mpath.write_text(json.dumps(meta, indent=2) + "\n")
                post_designs.append({
                    "design_id": did,
                    "track": f"Arm1A_{label}",
                    "variant": f"post_triad_{rec['chemistry']}",
                    "L_c": len(rec["catcher_seq"]),
                    "file": rec["pdb_path"],
                    "meta_json": str(mpath),
                    "pair_sha1": sha,
                    "strict_pass": True,
                    "tag_template_meta": H2_TEMPLATE_META,
                    **rec,
                })
                taken += 1
                if taken >= max_per_slot:
                    break

    # (b) 4 pre-triad C-lip-stabilized bb04 controls
    pre_controls = _generate_bb04_pretria_clip_controls(
        bb04_ab, orig_bb04_seq, out_root / "pretriad_clip_controls", n_controls=4, seed=707
    )
    all_designs = post_designs[:8] + pre_controls
    (out_root / "arm1a_manifest.json").write_text(json.dumps(all_designs, indent=2) + "\n")
    print(f"[Arm 1A] Built {len(post_designs[:8])} post-triad + {len(pre_controls)} pre-triad C-lip controls", flush=True)

    _, design_rows, _ = run_wave4c_af3_funnel(
        all_designs,
        out_root=out_root,
        arm_label="arm1a",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=10,
        run_exit_cys=True,
    )
    n_pre15 = sum(r["pretriad_15_pass"] for r in design_rows)
    n_full = sum(r["full_pass"] for r in design_rows)
    (out_root / ".done_wave4c_arm1a").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} designs={len(design_rows)} pre15={n_pre15} full_pass={n_full} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Arm 1A COMPLETE] pre15={n_pre15}, full_pass={n_full} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm1a"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    if args.dry_test:
        return run_dry_test_1(args.out_root / "dry_test_1")
    return run_arm1a(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
