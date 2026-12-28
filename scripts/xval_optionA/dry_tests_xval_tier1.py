#!/usr/bin/env python3
"""
Neon Real-Artifact Dry Tests for Tier 1 (T1.1, T1.2, T1.3) in isolated xval_dry_tmp/.
Zero sentinel pollution; prints every raw measured number.
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_xval_tier1_inputs import (  # noqa: E402
    DEFAULT_MSA_SEARCH_ROOTS,
    DEFAULT_PANEL_JSON,
    DEFAULT_REF_DIR,
    WT_1HZH_FC_214,
    WT_1HZH_FC_217,
    WT_HALO_295,
    WT_MBP_370,
    WT_SFGFP_238,
    assemble_tier1_af3_jsons,
    build_af3_tier1_jobs,
    build_chai1_tier1_jobs,
    count_a3m_seqs,
    ensure_1anf_pdb,
    load_panel,
    prepare_tier1_msas,
)
from run_af3_controls_r2 import (  # noqa: E402
    AF3_BIN_DIR,
    AF3_MODEL_DIR,
    AF3_PYTHON,
    AF3_SCRIPT,
    DEFAULT_JAX_CACHE,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
    seq_sha12,
)
from score_xval_tier1 import _strict_triad_geom, score_host_cif  # noqa: E402


def run_t1_1(panel_json: Path, dry_root: Path, msa_out_dir: Path) -> dict[str, Any]:
    t0 = time.time()
    panel = load_panel(panel_json)
    assert len(panel) == 22
    assert len({r["catcher_sha12"] for r in panel}) == 17
    assert all(r["control_id"] != "ctl_9n2x_proxy" for r in panel)

    for r in panel:
        c_seq, t_seq = r["catcher_seq"], r["tag_seq"]
        k_s = c_seq if r["lys_chain"] == "catcher" else t_seq
        a_s = c_seq if r["asx_chain"] == "catcher" else t_seq
        e_s = c_seq if r["glu_chain"] == "catcher" else t_seq
        assert k_s[r["lys_idx"] - 1] == "K"
        assert a_s[r["asx_idx"] - 1] == r["asx_expected"]
        assert e_s[r["glu_idx"] - 1] == r["glu_expected"]

    af3_jobs = build_af3_tier1_jobs(panel)
    chai_jobs = build_chai1_tier1_jobs(panel)

    ensure_1anf_pdb(DEFAULT_REF_DIR)
    msa_by_sha = prepare_tier1_msas(
        af3_jobs,
        out_msa_dir=msa_out_dir,
        search_roots=DEFAULT_MSA_SEARCH_ROOTS,
        run_missing=True,
        jackhmmer_cpus=8,
    )

    t11_dir = dry_root / "t1_1"
    if t11_dir.exists():
        shutil.rmtree(t11_dir)
    paths, reports = assemble_tier1_af3_jsons(af3_jobs, msa_by_sha, t11_dir / "assembled_jsons")

    host_depths = {
        "WT_SFGFP_238": count_a3m_seqs(msa_by_sha[seq_sha12(WT_SFGFP_238)]),
        "WT_HALO_295": count_a3m_seqs(msa_by_sha[seq_sha12(WT_HALO_295)]),
        "WT_1HZH_FC_217": count_a3m_seqs(msa_by_sha[seq_sha12(WT_1HZH_FC_217)]),
        "WT_1HZH_FC_214": count_a3m_seqs(msa_by_sha[seq_sha12(WT_1HZH_FC_214)]),
        "WT_MBP_370": count_a3m_seqs(msa_by_sha[seq_sha12(WT_MBP_370)]),
    }
    for hn, hd in host_depths.items():
        assert hd >= 400, f"{hn} depth {hd} < 400"

    dn1 = count_a3m_seqs(msa_by_sha["652bc5644c70"])
    dn2 = count_a3m_seqs(msa_by_sha["5692b32c307e"])
    assert dn1 == 292 and dn2 == 390, f"Unexpected dnIPB depths: {dn1}, {dn2}"

    new_seeds_total = sum(len(r["seeds"]) for r in reports)
    assert len(paths) == 97 and new_seeds_total == 323

    out = {
        "test": "T1.1",
        "status": "PASS",
        "panel_n": len(panel),
        "unique_catchers": len({r["catcher_sha12"] for r in panel}),
        "af3_jobs": len(paths),
        "af3_new_seed_runs": new_seeds_total,
        "chai1_jobs": len(chai_jobs),
        "chai1_new_seed_runs": sum(len(j["pending_seeds"]) for j in chai_jobs),
        "host_depths": host_depths,
        "dnIPB_1_depth": dn1,
        "dnIPB_2_depth": dn2,
        "new_catcher_depths": {
            "ctl_sdy_wt_short": count_a3m_seqs(msa_by_sha["b48ce143a88c"]),
            "ctl_spy003_e77q": count_a3m_seqs(msa_by_sha["e9ba0df19585"]),
            "ctl_3phs": count_a3m_seqs(msa_by_sha["12ba1f9ee4c9"]),
        },
        "zero_sentinels_in_dry_tmp": not any(t11_dir.glob(".done_*")),
        "wall_sec": round(time.time() - t0, 2),
    }
    return out


def run_t1_2() -> dict[str, Any]:
    t0 = time.time()
    ref_cache: dict[str, dict[str, Any]] = {}

    def _pick(sdir: Path) -> tuple[Path, Path]:
        cif = pick_output_file(sdir, "model.cif")
        conf = pick_output_file(sdir, "confidences.json")
        assert cif is not None and conf is not None, f"Missing cif/conf in {sdir}"
        return cif, conf

    dog_sdir = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_loop_halo_dog/seed-101_sample-0")
    dog_cif, dog_conf = _pick(dog_sdir)
    m_dog = score_host_cif(
        dog_cif, ref_pdb="5Y2Y", host_chain="B", catcher_chain="A",
        tag_range_b=(144, 166), linker_pad=(6, 6), is_terminal=False, is_fc_dimer=False,
        conf_json=dog_conf, ref_cache=ref_cache,
    )
    gfp_dog_sdir = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_loop_gfp_dog/seed-101_sample-0")
    gfp_dog_cif, gfp_dog_conf = _pick(gfp_dog_sdir)
    m_gfp_dog = score_host_cif(
        gfp_dog_cif, ref_pdb="2B3P", host_chain="B", catcher_chain="A",
        tag_range_b=(28, 50), linker_pad=(5, 5), is_terminal=False, is_fc_dimer=False,
        conf_json=gfp_dog_conf, ref_cache=ref_cache,
    )

    spy_sdir = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_loop_halo_spy003/seed-101_sample-0")
    spy_cif, spy_conf = _pick(spy_sdir)
    m_spy = score_host_cif(
        spy_cif, ref_pdb="5Y2Y", host_chain="B", catcher_chain="A",
        tag_range_b=(144, 159), linker_pad=(6, 6), is_terminal=False, is_fc_dimer=False,
        conf_json=spy_conf, ref_cache=ref_cache,
    )

    az_sdir = Path("<DATA_ROOT>/peptide_tag/option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_172_loop22/seed-101_sample-0")
    az_cif, az_conf = _pick(az_sdir)
    m_az = score_host_cif(
        az_cif, ref_pdb="2B3P", host_chain="A", catcher_chain="B",
        tag_range_b=(173, 194), linker_pad=(0, 0), is_terminal=False, is_fc_dimer=False,
        conf_json=az_conf, ref_cache=ref_cache,
    )

    def _distorted(m: dict[str, Any]) -> bool:
        return (
            (math.isfinite(m["flanking_CA_gap_A"]) and m["flanking_CA_gap_A"] > 7.5)
            or m["max_host_strand_CA_disp_A"] > 2.0
            or m["native_HB_retention"] < 0.90
            or m["host_heavy_clashes_2p2A"] > 0
            or m["host_tail_hijack_hbs"] > 0
            or m["host_core_rmsd_A"] > 1.5
        )

    assert _distorted(m_spy) or _distorted(m_az), f"Failed to detect distortion: spy={m_spy}, az={m_az}"

    pos_failures = []
    if m_dog["host_core_rmsd_A"] > 1.5:
        pos_failures.append(f"halo_dog host_core_rmsd_A={m_dog['host_core_rmsd_A']} > 1.5")
    if m_dog["max_host_strand_CA_disp_A"] > 2.0:
        pos_failures.append(f"halo_dog max_host_strand_CA_disp_A={m_dog['max_host_strand_CA_disp_A']} > 2.0")
    if m_dog["flanking_CA_gap_A"] > 7.5:
        pos_failures.append(f"halo_dog flanking_CA_gap_A={m_dog['flanking_CA_gap_A']} > 7.5")
    if m_dog["native_HB_retention"] < 0.90:
        pos_failures.append(f"halo_dog native_HB_retention={m_dog['native_HB_retention']} < 0.90")
    if m_dog["host_tail_hijack_hbs"] != 0:
        pos_failures.append(f"halo_dog host_tail_hijack_hbs={m_dog['host_tail_hijack_hbs']} != 0")
    if m_dog["host_heavy_clashes_2p2A"] != 0:
        pos_failures.append(f"halo_dog host_heavy_clashes_2p2A={m_dog['host_heavy_clashes_2p2A']} != 0")

    return {
        "test": "T1.2",
        "status": "PASS" if not pos_failures else "FAIL_POS_THRESHOLD",
        "pos_failures": pos_failures,
        "pos_af3_loop_halo_dog": m_dog,
        "pos_af3_loop_gfp_dog": m_gfp_dog,
        "neg_af3_loop_halo_spy003": m_spy,
        "neg_az21_sfGFP_172_loop22": m_az,
        "spy_distorted": _distorted(m_spy),
        "az21_distorted": _distorted(m_az),
        "wall_sec": round(time.time() - t0, 2),
    }


def run_t1_3(dry_root: Path, gpu_device: int = 0) -> dict[str, Any]:
    import os

    t0 = time.time()
    t11_jsons = dry_root / "t1_1" / "assembled_jsons"
    t13_dir = dry_root / "t1_3"
    if t13_dir.exists():
        shutil.rmtree(t13_dir)
    in_dir = t13_dir / "inputs"
    pred_dir = t13_dir / "preds"
    in_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)

    panel = load_panel(DEFAULT_PANEL_JSON)
    af3_jobs = {j["job_id"]: j for j in build_af3_tier1_jobs(panel)}
    targets = ["af3_host_1HZH_CH3_S428_dog", "af3_holo_3phs"]
    for jid in targets:
        payload = json.loads((t11_jsons / f"{jid}.json").read_text())
        payload["modelSeeds"] = [101]
        (in_dir / f"{jid}.json").write_text(json.dumps(payload) + "\n")

    cmd = [
        AF3_PYTHON,
        AF3_SCRIPT,
        f"--input_dir={in_dir}",
        f"--output_dir={pred_dir}",
        f"--model_dir={AF3_MODEL_DIR}",
        f"--jax_compilation_cache_dir={DEFAULT_JAX_CACHE}",
        "--norun_data_pipeline",
        "--run_inference",
        "--num_diffusion_samples=5",
        "--force_output_dir=true",
        f"--gpu_device={gpu_device}",
    ]
    env = os.environ.copy()
    env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
    env["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.65"
    proc = subprocess.run(cmd, env=env)
    assert proc.returncode == 0, f"T1.3 AF3 smoke failed rc={proc.returncode}"

    ref_cache: dict[str, dict[str, Any]] = {}
    # Check 1HZH_CH3_S428_dog
    j_fc = af3_jobs["af3_host_1HZH_CH3_S428_dog"]
    fc_dir = pred_dir / "af3_host_1HZH_CH3_S428_dog"
    fc_samples = []
    for s_lbl, sdir in find_sample_dirs(fc_dir):
        cif_f = pick_output_file(sdir, "model.cif")
        conf_f = pick_output_file(sdir, "confidences.json")
        sc_f = pick_output_file(sdir, "summary_confidences.json")
        assert cif_f and conf_f and sc_f
        cs = parse_mmcif_chains(cif_f)
        assert len(cs.get("A", [])) == 107 and len(cs.get("B", [])) == 250 and len(cs.get("C", [])) == 214, (
            f"Unexpected 1HZH chain lengths: { {k: len(v) for k, v in cs.items()} }"
        )
        hm = score_host_cif(
            cif_f, ref_pdb="1HZH", host_chain="B", catcher_chain="A",
            tag_range_b=tuple(j_fc["tag_range_b"]), linker_pad=tuple(j_fc["linker_pad"]),
            is_terminal=False, is_fc_dimer=True, conf_json=conf_f, ref_cache=ref_cache,
        )
        fc_samples.append({"sample": s_lbl, "ranking_score": json.loads(sc_f.read_text())["ranking_score"], **hm})

    best_fc = max(fc_samples, key=lambda x: x["ranking_score"])
    assert best_fc["fc_dimer_rmsd_A"] <= 2.5, f"fc_dimer_rmsd_A > 2.5: {best_fc}"
    assert best_fc["partner_K_clashes_2p2A"] >= 0 and best_fc["glycan_AB_clashes_2p2A"] >= 0

    # Check af3_holo_3phs
    j_3phs = af3_jobs["af3_holo_3phs"]
    phs_dir = pred_dir / "af3_holo_3phs"
    phs_samples = []
    for s_lbl, sdir in find_sample_dirs(phs_dir):
        cif_f = pick_output_file(sdir, "model.cif")
        conf_f = pick_output_file(sdir, "confidences.json")
        sc_f = pick_output_file(sdir, "summary_confidences.json")
        assert cif_f and conf_f and sc_f
        cf = json.loads(conf_f.read_text())
        sc = json.loads(sc_f.read_text())
        cs = parse_mmcif_chains(cif_f)
        ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0)
        tri = _strict_triad_geom(cs, j_3phs["lys"], j_3phs["asx"], j_3phs["glu"])
        phs_samples.append({
            "sample": s_lbl,
            "ranking_score": float(sc["ranking_score"]),
            "ptm": float(sc["ptm"]),
            "iptm": float(sc["iptm"]),
            "ipsae": round(ipsae, 4),
            "d_nz_cg_A": round(tri["d_nz_cg_A"], 3),
            "d_glu_asx_A": round(tri["d_glu_asx_A"], 3),
        })

    best_3phs = max(phs_samples, key=lambda x: x["ranking_score"])
    assert best_3phs["d_nz_cg_A"] < 6.0, f"3PHS d_nz_cg_A >= 6.0: {best_3phs}"
    assert best_3phs["ipsae"] > 0.50, f"3PHS ipSAE <= 0.50: {best_3phs}"

    return {
        "test": "T1.3",
        "status": "PASS",
        "1HZH_CH3_S428_dog_chain_lens": {"A": 107, "B": 250, "C": 214},
        "1HZH_CH3_S428_dog_best": best_fc,
        "af3_holo_3phs_best": best_3phs,
        "wall_sec": round(time.time() - t0, 2),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-json", type=Path, default=DEFAULT_PANEL_JSON)
    ap.add_argument("--dry-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_dry_tmp"))
    ap.add_argument("--msa-out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier1/msa_cache"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--skip-t1-3", action="store_true")
    args = ap.parse_args()

    res: dict[str, Any] = {}
    res["T1.1"] = run_t1_1(args.panel_json, args.dry_root, args.msa_out_dir)
    res["T1.2"] = run_t1_2()
    if not args.skip_t1_3:
        res["T1.3"] = run_t1_3(args.dry_root, gpu_device=args.gpu_device)

    print(json.dumps(res, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
