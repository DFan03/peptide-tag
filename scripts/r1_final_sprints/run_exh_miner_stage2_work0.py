#!/usr/bin/env python3
"""Stage-2 MD for exh_miner natural-split survivors on work:0: 3x2ns TI (dt_fs=1.0) + 2x5ns apo (310K/350K)."""
from __future__ import annotations

import argparse
import csv
import json
import sys
import traceback
from pathlib import Path

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
for p in (
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_cloud_md_r2 import run_system


def _top_cif_for_seed(holo_dir: Path, seed: int) -> Path:
    """Return the top-ranked CIF for a given AF3 seed using ranking_scores.csv."""
    rfile = next(holo_dir.glob("*ranking_scores.csv"), None)
    best_sample = 0
    if rfile and rfile.exists():
        best_score = float("-inf")
        with open(rfile, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if int(row["seed"]) == int(seed):
                    sc = float(row["ranking_score"])
                    if sc > best_score:
                        best_score = sc
                        best_sample = int(row["sample"])
    cand = holo_dir / f"seed-{seed}_sample-{best_sample}" / f"{holo_dir.name}_seed-{seed}_sample-{best_sample}_model.cif"
    if cand.exists():
        return cand
    return next(holo_dir.glob(f"seed-{seed}_sample-*/*_model.cif"))


def _extract_chain_a_cif(src_cif: Path, dst_cif: Path) -> Path:
    """Extract chain A from apo2x CIF into a clean single-chain apo1x CIF."""
    import gemmi

    if dst_cif.exists() and dst_cif.stat().st_size > 1000:
        return dst_cif
    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    doc = gemmi.cif.read_file(str(src_cif))
    st = gemmi.make_structure_from_block(doc.sole_block())
    for m in st:
        to_del = [ch.name for ch in m if ch.name != "A"]
        for cname in to_del:
            m.remove_chain(cname)
    st.make_mmcif_document().write_file(str(dst_cif))
    return dst_cif


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument(
        "--cids",
        nargs="+",
        default=["A0A9X2H4H0_402", "A0A1B2JLC7_493", "A0AAW8EST4_348", "A0AAV5P8C5_374"],
    )
    ap.add_argument(
        "--exh-root",
        type=Path,
        default=REPO_ROOT / "runs" / "exh_miner_af3_2026-12-16",
    )
    args = ap.parse_args()

    s1a_man = {r["catcher_id"]: r for r in json.loads((args.exh_root / "exh_miner_stage1a_manifest.json").read_text())}
    preds_dir = args.exh_root / "af3_preds"
    md_root = args.exh_root / "stage2_micro_md"
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"
    model_roots = [preds_dir, md_root / "inputs"]

    for cid in args.cids:
        s1a = s1a_man[cid]
        chem = str(s1a["chemistry"])
        ti_variant = "TI_ASP_4H" if chem == "Lys-Asp" else "TI_ASN"
        lys = (str(s1a["lys"][0]), str(s1a["lys"][1]))
        asx = (str(s1a["asx"][0]), str(s1a["asx"][1]))
        glu = (str(s1a["glu"][0]), str(s1a["glu"][1]))

        holo_dir = preds_dir / f"{cid}__holo_paired"
        apo2x_cif = preds_dir / f"{cid}__apo2x" / f"{cid}__apo2x_model.cif"
        apo1x_cif = _extract_chain_a_cif(apo2x_cif, md_root / "inputs" / f"{cid}_apo1x_chainA.cif")

        sys_name = f"{cid}__ti_2ns"
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            run_tag = f"{sys_name}_rep{rep}"
            summary_path = md_root / run_tag / f"{run_tag}_summary.json"
            if summary_path.exists():
                print(f"[SKIP] {run_tag}", flush=True)
                continue
            holo_cif = _top_cif_for_seed(holo_dir, seed)
            spec_ti = {
                "mode": "b2_ti",
                "chemistry": chem,
                "variant": ti_variant,
                "source": f"CIF_{holo_cif}",
                "default_ns": 2.0,
                "default_temp_K": 300.0,
                "lys": lys,
                "asx": asx,
                "glu": glu,
                "oxyanion_donor": None,
                "glu_var": "GLH",
                "max_t0_d_nz_cg_A": 4.5,
            }
            try:
                run_system(
                    sys_name,
                    md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=rep,
                    duration_ns=2.0,
                    temp_k=300.0,
                    dt_fs=1.0,
                    eq_dt_fs=1.0,
                    platform_name="CUDA",
                    spec_override=spec_ti,
                    box_shape="dodecahedron",
                    hmr_amu=None,
                    eq_preset="standard",
                    direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()

        apo_base = f"{cid}_apo_pH74"
        for temp_k in (310.0, 350.0):
            apo_dir = f"{apo_base}_{int(temp_k)}K"
            summary_path = md_root / apo_dir / f"{apo_dir}_summary.json"
            if summary_path.exists():
                print(f"[SKIP] {apo_dir}", flush=True)
                continue
            spec_apo = {
                "mode": "b1_apo",
                "chemistry": "apo",
                "variant": "APO",
                "source": f"CIF_{apo1x_cif}",
                "default_ns": 5.0,
                "default_temp_K": temp_k,
                "lys": lys,
                "asx": None,
                "glu": glu,
                "glu_var": None,
            }
            try:
                run_system(
                    apo_base,
                    md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=1,
                    duration_ns=5.0,
                    temp_k=temp_k,
                    dt_fs=2.0,
                    eq_dt_fs=1.0,
                    platform_name="CUDA",
                    spec_override=spec_apo,
                    box_shape="dodecahedron",
                    hmr_amu=None,
                    eq_preset="standard",
                    direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {apo_dir}: {exc}", flush=True)
                traceback.print_exc()

    print("DONE exh_miner Stage-2 MD", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
