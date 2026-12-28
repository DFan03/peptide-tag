#!/usr/bin/env python3
"""Stage 3 unapproximated MD (3x20 ns 1.0 fs TI + 2x50 ns NO-HMR apo pH 7.4/5.5 310K) for exh_miner Stage-2 survivors on cloud."""
from __future__ import annotations

import argparse
import csv
import json
import os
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

DEFAULT_CIDS = ["A0A9X2H4H0_402", "A0AAW8EST4_348", "A0AAV5P8C5_374"]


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


def _is_done(md_root: Path, run_tag: str) -> bool:
    rdir = md_root / run_tag
    return (rdir / f"{run_tag}_summary.json").exists() and (rdir / f".done_{run_tag}").exists()


def _try_claim(md_root: Path, run_tag: str) -> Path | None:
    claim_dir = md_root / f".claim_{run_tag}"
    try:
        os.mkdir(claim_dir)
        return claim_dir
    except FileExistsError:
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpu-device", type=int, required=True)
    ap.add_argument("--cids", nargs="+", default=DEFAULT_CIDS)
    ap.add_argument("--dt-fs", type=float, default=1.0)
    ap.add_argument(
        "--exh-root",
        type=Path,
        default=REPO_ROOT / "runs" / "exh_miner_af3_2026-12-16",
    )
    ap.add_argument(
        "--ph55-variants-json",
        type=Path,
        default=None,
    )
    ap.add_argument("--lean", action=argparse.BooleanOptionalAction, default=True, help="Lean Finalist Lock: 1x 10/20ns b1_holo_neut + 1x50ns apo pH7.4 (default True).")
    ap.add_argument("--holo-neut-ns", type=float, default=20.0, help="Duration (ns) for Lean b1_holo_neut (10.0 or 20.0, default: 20.0).")
    ap.add_argument("--ph55-cids", nargs="*", default=[], help="Optional CIDs with buried His / borderline pI needing cheap 5 ns pH 5.5 apo.")
    args = ap.parse_args()

    s1a_man = {r["catcher_id"]: r for r in json.loads((args.exh_root / "exh_miner_stage1a_manifest.json").read_text())}
    ph55_path = args.ph55_variants_json or (args.exh_root / "exh_miner_apo_ph55_variants.json")
    ph55_map = json.loads(ph55_path.read_text()) if ph55_path.exists() else {}

    preds_dir = args.exh_root / "af3_preds"
    md_root = args.exh_root / "stage3_md"
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"
    model_roots = [preds_dir, md_root / "inputs"]

    # Build flattened task queue so multiple GPUs dynamically claim individual runs with zero tail idle
    tasks: list[tuple[str, str, dict]] = []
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

        if args.lean:
            holo_cif = _top_cif_for_seed(holo_dir, 101)
            sys_neut = f"b1_holo_neut_{cid}"
            spec_neut = {
                "mode": "b1_holo_neut",
                "chemistry": chem,
                "variant": "HOLO_NEUT_ASP_4H" if chem == "Lys-Asp" else "HOLO_NEUT_ASN_5H",
                "source": f"CIF_{holo_cif}",
                "default_ns": float(args.holo_neut_ns),
                "default_temp_K": 310.0,
                "lys": lys,
                "asx": asx,
                "glu": glu,
                "glu_var": "GLH",
            }
            tasks.append((
                f"{sys_neut}_rep1",
                "neut",
                {"sys_name": sys_neut, "rep": 1, "spec": spec_neut, "duration_ns": float(args.holo_neut_ns)},
            ))
        else:
            sys_name = f"{cid}__ti_20ns"
            for rep, seed in ((1, 101), (2, 202), (3, 303)):
                run_tag = f"{sys_name}_rep{rep}"
                holo_cif = _top_cif_for_seed(holo_dir, seed)
                spec_ti = {
                    "mode": "b2_ti",
                    "chemistry": chem,
                    "variant": ti_variant,
                    "source": f"CIF_{holo_cif}",
                    "default_ns": 20.0,
                    "default_temp_K": 300.0,
                    "lys": lys,
                    "asx": asx,
                    "glu": glu,
                    "oxyanion_donor": None,
                    "glu_var": "GLH",
                    "max_t0_d_nz_cg_A": 4.5,
                }
                tasks.append((
                    run_tag,
                    "ti",
                    {
                        "sys_name": sys_name,
                        "rep": rep,
                        "spec": spec_ti,
                    },
                ))

        ph55_vars = ph55_map.get(cid)
        if ph55_vars is None:
            ph55_vars = {f"{glu[0]}:{glu[1]}": "GLH"}

        if args.lean:
            apo_list = [(7.4, "pH74", None, 50.0)]
            if cid in set(args.ph55_cids):
                apo_list.append((5.5, "pH55", ph55_vars, 5.0))
        else:
            apo_list = [(7.4, "pH74", None, 50.0), (5.5, "pH55", ph55_vars, 50.0)]

        for ph_val, ph_tag, apo_vars, apo_ns in apo_list:
            apo_base = f"{cid}_apo_{ph_tag}"
            run_tag = f"{apo_base}_310K"
            spec_apo = {
                "mode": "b1_apo",
                "chemistry": "apo",
                "variant": "APO",
                "source": f"CIF_{apo1x_cif}",
                "default_ns": apo_ns,
                "default_temp_K": 310.0,
                "lys": lys,
                "asx": None,
                "glu": glu,
                "glu_var": None,
                "ph": ph_val,
                "apo_variants": apo_vars,
            }
            tasks.append((
                run_tag,
                "apo",
                {
                    "sys_name": apo_base,
                    "rep": 1,
                    "spec": spec_apo,
                    "duration_ns": apo_ns,
                },
            ))

    for run_tag, kind, cfg in tasks:
        if _is_done(md_root, run_tag):
            print(f"[SKIP] {run_tag}", flush=True)
            continue
        claim_dir = _try_claim(md_root, run_tag)
        if claim_dir is None:
            print(f"[CLAIMED] {run_tag}", flush=True)
            continue
        try:
            if kind == "ti":
                run_system(
                    cfg["sys_name"],
                    md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=cfg["rep"],
                    duration_ns=20.0,
                    temp_k=300.0,
                    dt_fs=args.dt_fs,
                    eq_dt_fs=1.0,
                    platform_name="CUDA",
                    spec_override=cfg["spec"],
                    box_shape="dodecahedron",
                    hmr_amu=None,
                    eq_preset="standard",
                    direct_step=True,
                )
            elif kind == "neut":
                run_system(
                    cfg["sys_name"],
                    md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=cfg["rep"],
                    duration_ns=float(cfg.get("duration_ns", 20.0)),
                    temp_k=310.0,
                    dt_fs=2.0,
                    eq_dt_fs=1.0,
                    platform_name="CUDA",
                    spec_override=cfg["spec"],
                    box_shape="dodecahedron",
                    hmr_amu=None,
                    eq_preset="standard",
                    direct_step=True,
                )
            else:
                run_system(
                    cfg["sys_name"],
                    md_root,
                    pdb_cache=pdb_cache,
                    model_roots=model_roots,
                    params_dir=params_dir,
                    gpu_index=args.gpu_device,
                    replicate=cfg["rep"],
                    duration_ns=float(cfg.get("duration_ns", 50.0)),
                    temp_k=310.0,
                    dt_fs=2.0,
                    eq_dt_fs=1.0,
                    platform_name="CUDA",
                    spec_override=cfg["spec"],
                    box_shape="dodecahedron",
                    hmr_amu=0.0,
                    eq_preset="standard",
                    direct_step=True,
                )
        except Exception as exc:
            print(f"[FAIL] {run_tag}: {exc}", flush=True)
            traceback.print_exc()

    print("DONE exh_miner Stage-3 MD", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
