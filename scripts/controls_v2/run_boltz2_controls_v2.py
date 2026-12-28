#!/usr/bin/env python3
"""
Stage-Resumable Boltz-2 Expansion Runner for Round 1C 16-Control Calibration (v2).
Runs all newly verified controls (apo, apo2x, apo3x, holo, tag2x),
missing v1 states (apo3x, tag2x), and sfGFP LoopA complexes (--no_kernels, 5 samples).
Logs best_iptm, best_conf, n_cat_lt5A, d(Lys_NZ-Asx_CG), d(Glu_OE-Asx) to summary.tsv.
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import time
from pathlib import Path


def write_yaml(
    path: Path,
    chains: list[tuple[str | list[str], str]],
    force_empty_all: bool = False,
    short_len_cutoff: int = 25,
) -> bool:
    """Write Boltz-2 input YAML. Sets msa: empty for <25 aa peptides to avoid ColabFold 404."""
    lines = ["version: 1", "sequences:"]
    needs_msa_server = False
    for cid, seq in chains:
        lines.append("  - protein:")
        if isinstance(cid, list):
            lines.append(f"      id: [{', '.join(cid)}]")
        else:
            lines.append(f"      id: {cid}")
        lines.append(f"      sequence: {seq}")
        if force_empty_all or len(seq) < short_len_cutoff:
            lines.append("      msa: empty")
        else:
            needs_msa_server = True
    path.write_text("\n".join(lines) + "\n")
    return needs_msa_server


def find_atom_coord(structure, chain_id: str, res_idx_1based: int, atom_names: list[str]):
    model = structure[0]
    if chain_id not in model:
        return None
    residues = list(model[chain_id].get_residues())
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
    import numpy as np
    from Bio.PDB import MMCIFParser
    pred_dir = out_dir / f"boltz_results_{target_name}" / "predictions" / target_name
    if not pred_dir.exists():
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
    }


SPY001_DN1DC2_SEQ = (
    "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
)


def build_jobs(controls: list[dict]) -> list[dict]:
    jobs = []
    seen_apo_catchers: set[str] = set()
    seen_tag2x: set[str] = set()

    controls_with_dn1dc2 = list(controls)
    if not any(c["control_id"] == "ctl_spy001_dN1dC2" for c in controls_with_dn1dc2):
        controls_with_dn1dc2.append({
            "control_id": "ctl_spy001_dN1dC2",
            "batch_group": "v2_new",
            "catcher_seq": SPY001_DN1DC2_SEQ,
            "tag_seq": "AHIVMVDAYKPTK",
            "lys_chain": "catcher",
            "lys_idx": 11,
            "glu_chain": "catcher",
            "glu_idx": 57,
            "asx_chain": "tag",
            "asx_idx": 7,
        })

    for c in controls_with_dn1dc2:
        cid = c["control_id"]
        c_seq = c["catcher_seq"]
        t_seq = c["tag_seq"]
        is_v1 = c["batch_group"] == "v1_baseline"

        # 1. apo monomer, apo 2x dimer, apo 3x trimer (deduplicate identical Catcher seqs)
        if c_seq not in seen_apo_catchers:
            seen_apo_catchers.add(c_seq)
            if not is_v1:
                jobs.append({
                    "name": f"{cid}_apo", "control_id": cid, "state": "apo_monomer",
                    "chains": [("A", c_seq)], "lys": None, "glu": None, "asx": None,
                })
                jobs.append({
                    "name": f"{cid}_apo2x", "control_id": cid, "state": "apo_homodimer",
                    "chains": [(["A", "B"], c_seq)], "lys": None, "glu": None, "asx": None,
                })
            # apo3x needed for BOTH v1 and v2
            jobs.append({
                "name": f"{cid}_apo3x", "control_id": cid, "state": "apo_homotrimer",
                "chains": [(["A", "B", "C"], c_seq)], "lys": None, "glu": None, "asx": None,
            })

        # 2. holo complex (skip v1_baseline already run in controls_v1)
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        if not is_v1:
            lys_arg = (k_ch, c["lys_idx"])
            glu_arg = (e_ch, c["glu_idx"])
            asx_arg = None if cid == "ctl_snoopjr_dogc_nonreactive" else (a_ch, c["asx_idx"])
            jobs.append({
                "name": f"{cid}_holo", "control_id": cid, "state": "holo_complex",
                "chains": [("A", c_seq), ("B", t_seq)],
                "lys": lys_arg, "glu": glu_arg, "asx": asx_arg,
            })

        # 3. 2x Tag amyloid/homodimer screen (all unique Tags across v1 & v2)
        if t_seq not in seen_tag2x:
            seen_tag2x.add(t_seq)
            jobs.append({
                "name": f"{cid}_tag2x", "control_id": cid, "state": "tag_homodimer",
                "chains": [(["A", "B"], t_seq)], "lys": None, "glu": None, "asx": None,
            })

        # 4. sfGFP LoopA complexes (SpyTag003 vs DogTag)
        if c.get("sfgfp_loopA_seq"):
            gfp_seq = c["sfgfp_loopA_seq"]
            tag_start = gfp_seq.index(t_seq)
            asx_in_gfp = tag_start + c["asx_idx"]
            jobs.append({
                "name": f"{cid}_sfgfp_loopA", "control_id": cid, "state": "sfgfp_loopA_complex",
                "chains": [("A", c_seq), ("B", gfp_seq)],
                "lys": (k_ch, c["lys_idx"]), "glu": (e_ch, c["glu_idx"]), "asx": ("B", asx_in_gfp),
            })

    return jobs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--controls-json", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--cache", default="<DATA_ROOT>/pd/weights/boltz2")
    ap.add_argument("--boltz-bin", default="<DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz")
    ap.add_argument("--diffusion-samples", type=int, default=5)
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()

    controls = json.loads(Path(args.controls_json).read_text())
    jobs = build_jobs(controls)
    if args.plan_only:
        print(f"Planned {len(jobs)} Boltz-2 jobs:")
        for i, j in enumerate(jobs, 1):
            print(f"  {i:2d}. {j['name']:36s} | {j['state']}")
        return 0

    outdir = Path(args.outdir).resolve()
    yaml_dir = outdir / "yamls"
    pred_root = outdir / "preds"
    yaml_dir.mkdir(parents=True, exist_ok=True)
    pred_root.mkdir(parents=True, exist_ok=True)

    tsv_path = outdir / "summary.tsv"
    if not tsv_path.exists():
        tsv_path.write_text(
            "target\tcontrol_id\tstate\tn_samples\tbest_conf_score\tbest_conf_iptm\tbest_conf_d_lys_asx_A\t"
            "best_iptm_score\tbest_iptm_ptm\tbest_iptm_cplddt\tbest_iptm_d_lys_asx_A\tbest_iptm_d_glu_asx_A\t"
            "min_d_lys_asx_A\tn_cat_lt5A\twall_s\tbest_iptm_cif\n"
        )

    for job in jobs:
        name = job["name"]
        done_marker = outdir / f".done_{name}"
        if done_marker.exists():
            print(f"SKIP {name}: {done_marker} exists", flush=True)
            continue

        yml = yaml_dir / f"{name}.yaml"
        needs_msa = write_yaml(yml, job["chains"], force_empty_all=False)
        cmd = [
            args.boltz_bin, "predict", str(yml),
            "--out_dir", str(pred_root),
            "--cache", args.cache,
            "--diffusion_samples", str(args.diffusion_samples),
            "--output_format", "mmcif",
            "--no_kernels",
            "--seed", "42",
        ]
        if needs_msa:
            cmd.append("--use_msa_server")

        print(f"RUN {name}: {' '.join(cmd)}", flush=True)
        t0 = time.time()
        try:
            proc = subprocess.run(cmd, check=False)
            cifs_ok = list(pred_root.rglob(f"{name}_model_*.cif"))
            if (proc.returncode != 0 or not cifs_ok) and needs_msa:
                print(f"WARN {name}: MSA server run failed/missing CIF; retrying with msa: empty fallback...", flush=True)
                write_yaml(yml, job["chains"], force_empty_all=True)
                cmd_fb = [c for c in cmd if c != "--use_msa_server"]
                subprocess.run(cmd_fb, check=True)
            elif proc.returncode != 0:
                raise subprocess.CalledProcessError(proc.returncode, cmd)

            wall = time.time() - t0
            parsed = parse_boltz_output(pred_root, name, job["lys"], job["glu"], job["asx"])
            bc = parsed["best_conf"]
            bi = parsed["best_iptm"]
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
            done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
        except Exception as exc:
            wall = time.time() - t0
            print(f"ERROR {name} after {wall:.1f}s: {exc}", flush=True)
            with open(tsv_path, "a") as tf:
                tf.write(
                    f"{name}\t{job['control_id']}\t{job['state']}\t0\t"
                    f"nan\tnan\tnan\tnan\tnan\tnan\tnan\tnan\tnan\t0\t{wall:.1f}\tFAILED\n"
                )
            continue

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
