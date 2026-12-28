#!/usr/bin/env python3
"""
Aggregate Tier-A Boltz-2 control results across controls_v1 (20 runs) and controls_v2 (59 runs) on work.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import MMCIFParser


STATE_TO_MODE = {
    "apo_monomer": "apo",
    "apo_homodimer": "apo2x",
    "apo_homotrimer": "apo3x",
    "holo_complex": "holo",
    "tag_homodimer": "tag2x",
    "halo_loop_complex": "halotag_loop",
    "sfgfp_loopA_complex": "sfgfp_loop",
}


def find_atom_coord(structure, chain_id: str, res_idx_1based: int, atom_names: list[str]) -> np.ndarray | None:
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


def build_v1_jobs(controls: list[dict]) -> list[dict]:
    jobs = []
    for c in controls:
        cid = c["control_id"]
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        jobs.append({"run_id": f"{cid}_apo", "control_name": cid, "state": "apo_monomer", "lys": None, "glu": None, "asx": None})
        jobs.append({"run_id": f"{cid}_apo2x", "control_name": cid, "state": "apo_homodimer", "lys": None, "glu": None, "asx": None})
        jobs.append({
            "run_id": f"{cid}_holo", "control_name": cid, "state": "holo_complex",
            "lys": (k_ch, c["lys_idx"]), "glu": (e_ch, c["glu_idx"]), "asx": (a_ch, c["asx_idx"]),
        })
        if c.get("halo_loop_seq"):
            halo_seq = c["halo_loop_seq"]
            tag_start = halo_seq.index(c["tag_seq"])
            asx_in_halo = tag_start + c["asx_idx"]
            jobs.append({
                "run_id": f"{cid}_halo_loop", "control_name": cid, "state": "halo_loop_complex",
                "lys": (k_ch, c["lys_idx"]), "glu": (e_ch, c["glu_idx"]), "asx": ("B", asx_in_halo),
            })
    return jobs


def build_v2_jobs(controls: list[dict]) -> list[dict]:
    jobs = []
    seen_apo: set[str] = set()
    seen_tag2x: set[str] = set()
    for c in controls:
        cid = c["control_id"]
        c_seq = c["catcher_seq"]
        t_seq = c["tag_seq"]
        is_v1 = c["batch_group"] == "v1_baseline"
        if c_seq not in seen_apo:
            seen_apo.add(c_seq)
            if not is_v1:
                jobs.append({"run_id": f"{cid}_apo", "control_name": cid, "state": "apo_monomer", "lys": None, "glu": None, "asx": None})
                jobs.append({"run_id": f"{cid}_apo2x", "control_name": cid, "state": "apo_homodimer", "lys": None, "glu": None, "asx": None})
            jobs.append({"run_id": f"{cid}_apo3x", "control_name": cid, "state": "apo_homotrimer", "lys": None, "glu": None, "asx": None})
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        if not is_v1:
            asx_arg = None if cid == "ctl_snoopjr_dogc_nonreactive" else (a_ch, c["asx_idx"])
            jobs.append({
                "run_id": f"{cid}_holo", "control_name": cid, "state": "holo_complex",
                "lys": (k_ch, c["lys_idx"]), "glu": (e_ch, c["glu_idx"]), "asx": asx_arg,
            })
        if t_seq not in seen_tag2x:
            seen_tag2x.add(t_seq)
            jobs.append({"run_id": f"{cid}_tag2x", "control_name": cid, "state": "tag_homodimer", "lys": None, "glu": None, "asx": None})
        if c.get("sfgfp_loopA_seq"):
            gfp_seq = c["sfgfp_loopA_seq"]
            tag_start = gfp_seq.index(t_seq)
            asx_in_gfp = tag_start + c["asx_idx"]
            jobs.append({
                "run_id": f"{cid}_sfgfp_loopA", "control_name": cid, "state": "sfgfp_loopA_complex",
                "lys": (k_ch, c["lys_idx"]), "glu": (e_ch, c["glu_idx"]), "asx": ("B", asx_in_gfp),
            })
    return jobs


def evaluate_batch(batch_name: str, jobs: list[dict], run_root: Path) -> list[dict]:
    pred_root = run_root / "preds"
    parser = MMCIFParser(QUIET=True)
    rows = []

    for job in jobs:
        rid = job["run_id"]
        mode = STATE_TO_MODE.get(job["state"], job["state"])
        done_marker = run_root / f".done_{rid}"
        res_dir = pred_root / f"boltz_results_{rid}"
        pred_dir = res_dir / "predictions" / rid

        conf_files = sorted(pred_dir.glob(f"confidence_{rid}_model_*.json")) if pred_dir.exists() else []
        cif_files = sorted(pred_dir.glob(f"{rid}_model_*.cif")) if pred_dir.exists() else []

        if done_marker.exists() and conf_files and cif_files:
            status = "DONE"
        elif res_dir.exists():
            status = "FAILED"
        else:
            status = "PENDING"

        if status != "DONE":
            rows.append({
                "run_id": rid,
                "batch": batch_name,
                "control_name": job["control_name"],
                "mode": mode,
                "n_samples": len(cif_files),
                "best_iptm": float("nan"),
                "best_conf": float("nan"),
                "best_ptm": float("nan"),
                "mean_plddt": float("nan"),
                "best_iptm_cplddt": float("nan"),
                "d_cat_min": float("nan"),
                "d_cat_best_iptm": float("nan"),
                "n_cat_lt5A": 0,
                "d_glu_cat": float("nan"),
                "d_glu_lys": float("nan"),
                "status": status,
                "best_iptm_cif": "",
            })
            continue

        sample_metrics = []
        for cf in conf_files:
            idx = cf.stem.split("_model_")[-1]
            cif = pred_dir / f"{rid}_model_{idx}.cif"
            conf = json.loads(cf.read_text())
            iptm = float(conf.get("iptm", float("nan")))
            ptm = float(conf.get("ptm", float("nan")))
            cplddt = float(conf.get("complex_plddt", float("nan")))
            conf_score = float(conf.get("confidence_score", float("nan")))

            d_ka = float("nan")
            d_ea = float("nan")
            d_ek = float("nan")
            if cif.exists() and job["lys"]:
                st = parser.get_structure(rid, str(cif))
                k_xyz = find_atom_coord(st, job["lys"][0], job["lys"][1], ["NZ"])
                if job["asx"]:
                    a_xyz = find_atom_coord(st, job["asx"][0], job["asx"][1], ["CG", "CB"])
                    if k_xyz is not None and a_xyz is not None:
                        d_ka = float(np.linalg.norm(k_xyz - a_xyz))
                if job["glu"]:
                    e_xyzs = [find_atom_coord(st, job["glu"][0], job["glu"][1], [an]) for an in ("OE1", "OE2")]
                    if k_xyz is not None:
                        ek_dists = [float(np.linalg.norm(ex - k_xyz)) for ex in e_xyzs if ex is not None]
                        if ek_dists:
                            d_ek = min(ek_dists)
                    if job["asx"]:
                        ao_xyzs = [find_atom_coord(st, job["asx"][0], job["asx"][1], [an]) for an in ("OD1", "OD2", "ND2")]
                        ea_dists = [
                            float(np.linalg.norm(ex - ax))
                            for ex in e_xyzs
                            for ax in ao_xyzs
                            if ex is not None and ax is not None
                        ]
                        if ea_dists:
                            d_ea = min(ea_dists)

            sample_metrics.append({
                "model": idx,
                "conf": conf_score,
                "ptm": ptm,
                "iptm": iptm,
                "cplddt": cplddt,
                "d_ka": d_ka,
                "d_ea": d_ea,
                "d_ek": d_ek,
                "cif": str(cif),
            })

        best_iptm_rec = max(sample_metrics, key=lambda s: (s["iptm"], s["conf"]))
        best_conf_val = max(s["conf"] for s in sample_metrics)
        best_ptm_val = max(s["ptm"] for s in sample_metrics)
        mean_plddt_val = float(np.mean([s["cplddt"] for s in sample_metrics]))
        valid_d = [s["d_ka"] for s in sample_metrics if not math.isnan(s["d_ka"])]
        d_cat_min = min(valid_d) if valid_d else float("nan")
        n_cat_lt5A = sum(1 for d in valid_d if d < 5.0)

        rows.append({
            "run_id": rid,
            "batch": batch_name,
            "control_name": job["control_name"],
            "mode": mode,
            "n_samples": len(sample_metrics),
            "best_iptm": best_iptm_rec["iptm"],
            "best_conf": best_conf_val,
            "best_ptm": best_ptm_val,
            "mean_plddt": mean_plddt_val,
            "best_iptm_cplddt": best_iptm_rec["cplddt"],
            "d_cat_min": d_cat_min,
            "d_cat_best_iptm": best_iptm_rec["d_ka"],
            "n_cat_lt5A": n_cat_lt5A,
            "d_glu_cat": best_iptm_rec["d_ea"],
            "d_glu_lys": best_iptm_rec["d_ek"],
            "status": status,
            "best_iptm_cif": best_iptm_rec["cif"],
        })
    return rows


def write_tsv(path: Path, rows: list[dict]) -> None:
    cols = [
        "run_id", "batch", "control_name", "mode", "n_samples",
        "best_iptm", "best_conf", "best_ptm", "mean_plddt", "best_iptm_cplddt",
        "d_cat_min", "d_cat_best_iptm", "n_cat_lt5A", "d_glu_cat", "d_glu_lys",
        "status", "best_iptm_cif",
    ]
    lines = ["\t".join(cols)]
    for r in rows:
        vals = []
        for c in cols:
            v = r[c]
            if isinstance(v, float):
                vals.append("nan" if math.isnan(v) else f"{v:.4f}")
            else:
                vals.append(str(v))
        lines.append("\t".join(vals))
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--v1-json", default="<DATA_ROOT>/peptide_tag/scripts/controls_v1/controls_verified.json")
    ap.add_argument("--v2-json", default="<DATA_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json")
    ap.add_argument("--v1-root", default="<DATA_ROOT>/peptide_tag/controls_v1/boltz2")
    ap.add_argument("--v2-root", default="<DATA_ROOT>/peptide_tag/controls_v2/boltz2")
    ap.add_argument("--outdir", default="<DATA_ROOT>/peptide_tag/results_controls_r1")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    v1_controls = json.loads(Path(args.v1_json).read_text())
    v2_controls = json.loads(Path(args.v2_json).read_text())

    v1_jobs = build_v1_jobs(v1_controls)
    v2_jobs = build_v2_jobs(v2_controls)

    v1_rows = evaluate_batch("controls_v1", v1_jobs, Path(args.v1_root))
    v2_rows = evaluate_batch("controls_v2", v2_jobs, Path(args.v2_root))

    write_tsv(outdir / "controls_v1_boltz2_summary.tsv", v1_rows)
    write_tsv(outdir / "controls_v2_boltz2_summary.tsv", v2_rows)
    write_tsv(outdir / "controls_boltz2_all_summary.tsv", v1_rows + v2_rows)

    for label, rows in [("v1", v1_rows), ("v2", v2_rows)]:
        n_done = sum(1 for r in rows if r["status"] == "DONE")
        n_fail = sum(1 for r in rows if r["status"] == "FAILED")
        n_pend = sum(1 for r in rows if r["status"] == "PENDING")
        print(f"{label}: total={len(rows)} DONE={n_done} FAILED={n_fail} PENDING={n_pend}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
