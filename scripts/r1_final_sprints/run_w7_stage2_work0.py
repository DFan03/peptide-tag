#!/usr/bin/env python3
"""Stage-2 MD (3x2 ns 1.0 fs TI + 2x5 ns NO-HMR apo 310K/350K) for Wave-7 & PF05738 leaders."""
from __future__ import annotations

import argparse
import csv
import json
import sys
import traceback
from pathlib import Path

PDBFIXER_SITE = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/lib/python3.12/site-packages"
if PDBFIXER_SITE not in sys.path:
    sys.path.append(PDBFIXER_SITE)

REPO_ROOT = Path("<DATA_ROOT>/peptide_tag")
for p in (
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_cloud_md_r2 import run_system

TARGETS = [
    {
        "name": "w7_L98_310x_1_s4",
        "cid": "w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4",
        "af3_out": REPO_ROOT / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "pre_af3_funnel" / "af3_out",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "48"),
        "asx": ("B", "8"),
        "glu": ("A", "87"),
    },
    {
        "name": "w7_L106_H78F_S42V",
        "cid": "w7_L106_H78F_S42V",
        "af3_out": REPO_ROOT / "runs" / "w7_rescue_af3_2026-12-17" / "af3_preds",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "8"),
        "asx": ("B", "8"),
        "glu": ("A", "58"),
    },
    {
        "name": "w8_L104_310x_48_s5",
        "cid": "w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5",
        "af3_out": REPO_ROOT / "r1_final_sprints" / "sprint3" / "track3b_wave8" / "pre_af3_funnel" / "af3_out",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
    },
    {
        "name": "E6MHV8_500",
        "cid": "E6MHV8_500",
        "af3_out": REPO_ROOT / "runs" / "exh_miner_batch2_af3_2026-12-17" / "af3_preds",
        "holo_suffix": "__holo_paired",
        "apo_mode": "apo2x_chainA",
        "chemistry": "Lys-Asn",
        "ti_variant": "TI_ASN",
        "lys": ("A", "5"),
        "asx": ("B", "10"),
        "glu": ("A", "75"),
    },
]


def _top_cif_for_seed(holo_dir: Path, seed: int) -> Path:
    rfile = next(holo_dir.glob("*ranking_scores.csv"), None)
    if rfile and rfile.exists():
        best_sc = float("-inf")
        best_sample = 0
        with open(rfile, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if int(row["seed"]) == int(seed):
                    sc = float(row["ranking_score"])
                    if sc > best_sc:
                        best_sc = sc
                        best_sample = int(row["sample"])
        cand = holo_dir / f"seed-{seed}_sample-{best_sample}" / f"{holo_dir.name}_seed-{seed}_sample-{best_sample}_model.cif"
        if cand.exists():
            return cand
    best_sc = -1.0
    best_cif: Path | None = None
    for sp in sorted(holo_dir.glob(f"seed-{seed}_sample-*/*_summary_confidences.json")):
        sc = float(json.loads(sp.read_text()).get("ranking_score", -1.0))
        cif = sp.parent / sp.name.replace("_summary_confidences.json", "_model.cif")
        if cif.exists() and sc > best_sc:
            best_sc = sc
            best_cif = cif
    if best_cif is None:
        cands = sorted(holo_dir.glob(f"seed-{seed}_sample-*/*_model.cif"))
        if not cands:
            raise FileNotFoundError(f"Missing seed-{seed} model CIF in {holo_dir}")
        best_cif = cands[0]
    return best_cif


def _extract_chain_a_cif(src_cif: Path, dst_cif: Path) -> Path:
    import gemmi

    if dst_cif.exists() and dst_cif.stat().st_size > 1000:
        return dst_cif
    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    doc = gemmi.cif.read_file(str(src_cif))
    st = gemmi.make_structure_from_block(doc.sole_block())
    for m in st:
        for cname in [ch.name for ch in m if ch.name != "A"]:
            m.remove_chain(cname)
    st.make_mmcif_document().write_file(str(dst_cif))
    return dst_cif


def _is_done(md_root: Path, run_tag: str) -> bool:
    rdir = md_root / run_tag
    return ((rdir / f"{run_tag}_summary.json").exists() and (rdir / f".done_{run_tag}").exists()) or (md_root / f".done_{run_tag}").exists()


def _try_claim(md_root: Path, run_tag: str) -> Path | None:
    cdir = md_root / f".claim_{run_tag}"
    try:
        cdir.mkdir(exist_ok=False)
        return cdir
    except FileExistsError:
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dt-fs", type=float, default=1.0)
    ap.add_argument("--names", nargs="+", default=None)
    ap.add_argument(
        "--md-root",
        type=Path,
        default=REPO_ROOT / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage2_micro_md",
    )
    args = ap.parse_args()

    md_root = args.md_root
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = REPO_ROOT / "scripts" / "r2_calibration"
    pdb_cache = REPO_ROOT / "reference" / "structures"

    for tgt in TARGETS:
        name = tgt["name"]
        if args.names and name not in args.names:
            continue
        cid = tgt["cid"]
        af3_out = tgt["af3_out"]
        model_roots = [af3_out, md_root / "inputs"]
        holo_dir = af3_out / f"{cid}{tgt['holo_suffix']}"
        if tgt["apo_mode"] == "apo2x_chainA":
            apo2x_cif = af3_out / f"{cid}__apo2x" / f"{cid}__apo2x_model.cif"
            apo1x_cif = _extract_chain_a_cif(apo2x_cif, md_root / "inputs" / f"{name}_apo1x_chainA.cif")
        else:
            apo1x_cif = _top_cif_for_seed(af3_out / f"{cid}__apo1x", 101)

        sys_name = f"{name}__ti_2ns"
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            run_tag = f"{sys_name}_rep{rep}"
            if _is_done(md_root, run_tag):
                print(f"[SKIP] {run_tag}", flush=True)
                continue
            claim_dir = _try_claim(md_root, run_tag)
            if claim_dir is None:
                print(f"[SKIP_CLAIMED] {run_tag}", flush=True)
                continue
            holo_cif = _top_cif_for_seed(holo_dir, seed)
            spec_ti = {
                "mode": "b2_ti",
                "chemistry": tgt["chemistry"],
                "variant": tgt["ti_variant"],
                "source": f"CIF_{holo_cif}",
                "default_ns": 2.0,
                "default_temp_K": 300.0,
                "lys": tgt["lys"],
                "asx": tgt["asx"],
                "glu": tgt["glu"],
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
                    dt_fs=args.dt_fs,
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
            finally:
                try:
                    claim_dir.rmdir()
                except OSError:
                    pass

        apo_base = f"{name}_apo_pH74"
        for temp_k in (310.0, 350.0):
            run_tag = f"{apo_base}_{int(temp_k)}K"
            if _is_done(md_root, run_tag):
                print(f"[SKIP] {run_tag}", flush=True)
                continue
            claim_dir = _try_claim(md_root, run_tag)
            if claim_dir is None:
                print(f"[SKIP_CLAIMED] {run_tag}", flush=True)
                continue
            spec_apo = {
                "mode": "b1_apo",
                "chemistry": "apo",
                "variant": "APO",
                "source": f"CIF_{apo1x_cif}",
                "default_ns": 5.0,
                "default_temp_K": temp_k,
                "lys": tgt["lys"],
                "asx": None,
                "glu": tgt["glu"],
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
                    hmr_amu=0.0,
                    eq_preset="standard",
                    direct_step=True,
                )
            except Exception as exc:
                print(f"[FAIL] {run_tag}: {exc}", flush=True)
                traceback.print_exc()
            finally:
                try:
                    claim_dir.rmdir()
                except OSError:
                    pass

    print("DONE Wave-7 & PF05738 Stage-2 MD", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
