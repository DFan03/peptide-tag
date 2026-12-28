#!/usr/bin/env python3
"""
Stage-Resumable Boltz-2 Runner & Metrics Extractor for Tier-0 Controls.
Dry-test mode runs ctl_spy003_holo (1 sample) and verifies CIF + confidence JSON,
ipTM > 0.70, and d(Lys NZ - Asp CG) < 5.0 A.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser


def write_yaml(path: Path, chains: list[tuple[str | list[str], str]]) -> None:
    lines = ["version: 1", "sequences:"]
    for cid, seq in chains:
        lines.append("  - protein:")
        if isinstance(cid, list):
            lines.append(f"      id: [{', '.join(cid)}]")
        else:
            lines.append(f"      id: {cid}")
        lines.append(f"      sequence: {seq}")
    path.write_text("\n".join(lines) + "\n")


def find_atom_coord(structure, chain_id: str, res_idx_1based: int, atom_names: list[str]) -> np.ndarray | None:
    model = structure[0]
    if chain_id not in model:
        return None
    chain = model[chain_id]
    residues = list(chain.get_residues())
    if res_idx_1based < 1 or res_idx_1based > len(residues):
        return None
    res = residues[res_idx_1based - 1]
    for name in atom_names:
        if name in res:
            return res[name].get_coord()
    return None


def parse_boltz_output(
    out_dir: Path,
    target_name: str,
    lys_info: tuple[str, int] | None = None,
    glu_info: tuple[str, int] | None = None,
    asx_info: tuple[str, int] | None = None,
) -> dict:
    pred_dir = out_dir / f"boltz_results_{target_name}" / "predictions" / target_name
    if not pred_dir.exists():
        # Fallback search
        cifs = list(out_dir.rglob(f"{target_name}_model_*.cif"))
        assert cifs, f"No CIF found under {out_dir} for {target_name}"
        pred_dir = cifs[0].parent

    conf_files = sorted(pred_dir.glob(f"confidence_{target_name}_model_*.json"))
    cif_files = sorted(pred_dir.glob(f"{target_name}_model_*.cif"))
    assert conf_files and cif_files, f"Missing confidence/cif in {pred_dir}"

    parser = MMCIFParser(QUIET=True)
    best_conf = None
    best_iptm = None
    sample_metrics = []
    for cf in conf_files:
        idx = cf.stem.split("_model_")[-1]
        cif = pred_dir / f"{target_name}_model_{idx}.cif"
        conf = json.loads(cf.read_text())
        iptm = conf.get("iptm", float("nan"))
        ptm = conf.get("ptm", float("nan"))
        cplddt = conf.get("complex_plddt", float("nan"))
        conf_score = conf.get("confidence_score", float("nan"))

        d_ka = float("nan")
        d_ea = float("nan")
        if cif.exists() and lys_info and asx_info:
            st = parser.get_structure(target_name, str(cif))
            k_xyz = find_atom_coord(st, lys_info[0], lys_info[1], ["NZ"])
            a_xyz = find_atom_coord(st, asx_info[0], asx_info[1], ["CG", "CB"])
            if k_xyz is not None and a_xyz is not None:
                d_ka = float(np.linalg.norm(k_xyz - a_xyz))
            if glu_info:
                e_xyzs = [find_atom_coord(st, glu_info[0], glu_info[1], [an]) for an in ("OE1", "OE2")]
                ao_xyzs = [find_atom_coord(st, asx_info[0], asx_info[1], [an]) for an in ("OD1", "OD2", "ND2")]
                dists = [
                    float(np.linalg.norm(ex - ax))
                    for ex in e_xyzs
                    for ax in ao_xyzs
                    if ex is not None and ax is not None
                ]
                if dists:
                    d_ea = min(dists)

        rec = {
            "model": idx,
            "confidence_score": conf_score,
            "ptm": ptm,
            "iptm": iptm,
            "complex_plddt": cplddt,
            "d_lys_asx_A": d_ka,
            "d_glu_asx_A": d_ea,
            "cif": str(cif),
        }
        sample_metrics.append(rec)
        if best_conf is None or conf_score > best_conf["confidence_score"]:
            best_conf = rec
        if best_iptm is None or (iptm, conf_score) > (best_iptm["iptm"], best_iptm["confidence_score"]):
            best_iptm = rec

    assert best_conf is not None and best_iptm is not None
    valid_d = [s["d_lys_asx_A"] for s in sample_metrics if not math.isnan(s["d_lys_asx_A"])]
    min_d = min(valid_d) if valid_d else float("nan")
    n_cat = sum(1 for d in valid_d if d < 5.0)
    return {
        "best_conf": best_conf,
        "best_iptm": best_iptm,
        "min_d_lys_asx_A": min_d,
        "n_catalytic_samples": n_cat,
        "n_samples": len(sample_metrics),
        "samples": sample_metrics,
    }


def build_jobs(controls: list[dict], include_halo: bool = True) -> list[dict]:
    jobs = []
    for c in controls:
        cid = c["control_id"]
        # 1. apo monomer
        jobs.append({
            "name": f"{cid}_apo",
            "control_id": cid,
            "state": "apo_monomer",
            "chains": [("A", c["catcher_seq"])],
            "lys": None, "glu": None, "asx": None,
        })
        # 2. apo 2x homodimer
        jobs.append({
            "name": f"{cid}_apo2x",
            "control_id": cid,
            "state": "apo_homodimer",
            "chains": [(["A", "B"], c["catcher_seq"])],
            "lys": None, "glu": None, "asx": None,
        })
        # 3. holo complex
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        jobs.append({
            "name": f"{cid}_holo",
            "control_id": cid,
            "state": "holo_complex",
            "chains": [("A", c["catcher_seq"]), ("B", c["tag_seq"])],
            "lys": (k_ch, c["lys_idx"]),
            "glu": (e_ch, c["glu_idx"]),
            "asx": (a_ch, c["asx_idx"]),
        })
        # 4. HaloTag7SS loop complex (for Spy003 & Dog)
        if include_halo and c.get("halo_loop_seq"):
            halo_seq = c["halo_loop_seq"]
            tag_start = halo_seq.index(c["tag_seq"])  # 0-based
            asx_in_halo = tag_start + c["asx_idx"]   # 1-based
            jobs.append({
                "name": f"{cid}_halo_loop",
                "control_id": cid,
                "state": "halo_loop_complex",
                "chains": [("A", c["catcher_seq"]), ("B", halo_seq)],
                "lys": (k_ch, c["lys_idx"]),
                "glu": (e_ch, c["glu_idx"]),
                "asx": ("B", asx_in_halo),
            })
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--controls-json", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--cache", default="<DATA_ROOT>/pd/weights/boltz2")
    ap.add_argument("--boltz-bin", default="<DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz")
    ap.add_argument("--diffusion-samples", type=int, default=5)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    controls = json.loads(Path(args.controls_json).read_text())
    outdir = Path(args.outdir).resolve()
    yaml_dir = outdir / "yamls"
    pred_root = outdir / "preds"
    yaml_dir.mkdir(parents=True, exist_ok=True)
    pred_root.mkdir(parents=True, exist_ok=True)

    jobs = build_jobs(controls, include_halo=True)
    if args.dry_test:
        jobs = [j for j in jobs if j["name"] == "ctl_spy003_holo"]
        assert len(jobs) == 1

    tsv_path = outdir / ("dry_summary.tsv" if args.dry_test else "summary.tsv")
    if not tsv_path.exists() or args.dry_test:
        tsv_path.write_text(
            "target\tcontrol_id\tstate\tn_samples\tbest_conf_score\tbest_conf_iptm\tbest_conf_d_lys_asx_A\t"
            "best_iptm_score\tbest_iptm_ptm\tbest_iptm_cplddt\tbest_iptm_d_lys_asx_A\tbest_iptm_d_glu_asx_A\t"
            "min_d_lys_asx_A\tn_cat_lt5A\twall_s\tbest_iptm_cif\n"
        )

    for job in jobs:
        name = job["name"]
        done_marker = outdir / f".done_{name}"
        if done_marker.exists() and not args.dry_test:
            print(f"SKIP {name}: {done_marker} exists", flush=True)
            continue

        yml = yaml_dir / f"{name}.yaml"
        write_yaml(yml, job["chains"])
        cmd = [
            args.boltz_bin,
            "predict",
            str(yml),
            "--out_dir",
            str(pred_root),
            "--cache",
            args.cache,
            "--diffusion_samples",
            str(args.diffusion_samples),
            "--output_format",
            "mmcif",
            "--use_msa_server",
            "--no_kernels",
            "--seed",
            "42",
        ]
        if args.dry_test:
            cmd.append("--override")

        print(f"RUN {name}: {' '.join(cmd)}", flush=True)
        t0 = time.time()
        subprocess.run(cmd, check=True)
        wall = time.time() - t0

        parsed = parse_boltz_output(
            pred_root, name, job["lys"], job["glu"], job["asx"]
        )
        bc = parsed["best_conf"]
        bi = parsed["best_iptm"]

        if args.dry_test:
            assert bi["iptm"] > 0.70, f"Dry test failed: best_iptm={bi['iptm']:.3f} <= 0.70"
            assert not math.isnan(bi["d_lys_asx_A"]) and bi["d_lys_asx_A"] < 5.0, (
                f"Dry test failed: best_iptm d(Lys-Asp)={bi['d_lys_asx_A']}"
            )

        with open(tsv_path, "a") as tf:
            tf.write(
                f"{name}\t{job['control_id']}\t{job['state']}\t{parsed['n_samples']}\t"
                f"{bc['confidence_score']:.4f}\t{bc['iptm']:.4f}\t{bc['d_lys_asx_A']:.3f}\t"
                f"{bi['iptm']:.4f}\t{bi['ptm']:.4f}\t{bi['complex_plddt']:.4f}\t"
                f"{bi['d_lys_asx_A']:.3f}\t{bi['d_glu_asx_A']:.3f}\t"
                f"{parsed['min_d_lys_asx_A']:.3f}\t{parsed['n_catalytic_samples']}\t"
                f"{wall:.1f}\t{bi['cif']}\n"
            )
        print(
            f"DONE {name}: best_iptm={bi['iptm']:.4f} ptm={bi['ptm']:.4f} "
            f"d_KA={bi['d_lys_asx_A']:.2f}A d_EA={bi['d_glu_asx_A']:.2f}A "
            f"n_cat={parsed['n_catalytic_samples']}/{parsed['n_samples']} wall={wall:.1f}s",
            flush=True,
        )
        if not args.dry_test:
            done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
