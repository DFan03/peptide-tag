#!/usr/bin/env python3
"""
Option 1A-v3 (Spec A.3) Sidecar Scorer:
  1. Tag-Stem Clearance head-to-head (bare16 vs stem20 / loop22 / GP20, zero extra linkers)
  2. Fixed turn-breaking negative control (`tag_scr_v2`, 3-seed)
  3. Single-Cys dye-handle verification (`E61C` + `D37C`, 3-seed holo + apo1x + apo2x)
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5C_DIR),
    str(WAVE4C_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import DEFAULT_CAL_JSON  # noqa: E402
from common_wave5c import compute_flank_aligned_host_metrics_v5c, score_af3_loop_v5c  # noqa: E402
from run_af3_controls_r2 import compute_dunbrack_ipsae, find_sample_dirs, parse_mmcif_chains, pick_output_file  # noqa: E402
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd  # noqa: E402
from run_af3_stageAB_reanchor import compute_strict_triad_metrics  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402
from score_bakeoff_filters import MAX_ASA, THREE_TO_ONE, parse_structure_atoms  # noqa: E402
from score_opt1a_antizip import CORE_RES_1BASED, _eval_holo_bb08_triad  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402


def _min_host_body_to_catcher_dist(
    cif_path: Path,
    host_chain: str,
    catcher_chain: str,
    insert_range: Tuple[int, int],
) -> Tuple[float, int]:
    """Compute minimum heavy-atom distance and <2.2 A clash count between non-tag host body and Catcher."""
    atoms = parse_structure_atoms(cif_path)
    lo, hi = insert_range
    h_pts = np.asarray(
        [a["xyz"] for a in atoms if a["chain"] == host_chain and not a["is_het"] and not (lo <= int(a["resseq"]) <= hi)],
        dtype=float,
    )
    c_pts = np.asarray(
        [a["xyz"] for a in atoms if a["chain"] == catcher_chain and not a["is_het"]],
        dtype=float,
    )
    if len(h_pts) == 0 or len(c_pts) == 0:
        return 99.0, 0
    dmat = np.linalg.norm(h_pts[:, None, :] - c_pts[None, :, :], axis=-1)
    min_d = float(np.min(dmat))
    n_clashes = int(np.sum(np.min(dmat, axis=1) < 2.2))
    return round(min_d, 3), n_clashes


def _eval_any_b_asx_triad(cif_path: Path) -> bool:
    """Return True if ANY Asp/Glu on chain B passes strict triad geometry with A:K95 and A:E87/A:Y66."""
    cs = parse_mmcif_chains(cif_path)
    b_list = cs.get("B", [])
    for idx, res in enumerate(b_list, 1):
        if res["resname"] in ("ASP", "GLU", "ASN"):
            tri = compute_strict_triad_metrics(cs, ("A", 95), ("B", idx), ("A", 87))
            if (
                tri["triad_valid"]
                and float(tri["d_lys_asx_A"]) <= 4.0
                and float(tri["d_glu_asx_A"]) <= 3.5
                and 35.0 <= float(tri["burgi_dunitz_deg"]) <= 115.0
            ):
                return True
    return False


def _core_ca_rmsd(cif_a: Path, cif_b: Path) -> float:
    ca_a = _extract_chain_ca(parse_mmcif_chains(cif_a), "A")
    ca_b = _extract_chain_ca(parse_mmcif_chains(cif_b), "A")
    if len(ca_a) < max(CORE_RES_1BASED) or len(ca_b) < max(CORE_RES_1BASED):
        return float("nan")
    idx = [r - 1 for r in CORE_RES_1BASED]
    return float(kabsch_ca_rmsd(ca_a[idx], ca_b[idx]))


def _cys_rasa_and_apo2x_dist(cif_path: Path, cys_pos1: int, is_apo2x: bool = False) -> Tuple[float, float]:
    atoms = [a for a in parse_structure_atoms(cif_path) if not a["is_het"]]
    c_a = [a for a in atoms if a["chain"] == "A" and a["resname"] in THREE_TO_ONE]
    sa = compute_fast_atom_sasa(c_a)
    cys_sasa = sum(float(s) for a, s in zip(c_a, sa) if int(a["resseq"]) == cys_pos1)
    rasa = cys_sasa / MAX_ASA.get("C", 148.0)

    min_cc = 99.0
    if is_apo2x:
        pts_a = [a["xyz"] for a in atoms if a["chain"] == "A" and int(a["resseq"]) == cys_pos1 and a["atom"] in ("SG", "CB")]
        pts_b = [a["xyz"] for a in atoms if a["chain"] == "B" and int(a["resseq"]) == cys_pos1 and a["atom"] in ("SG", "CB")]
        if pts_a and pts_b:
            min_cc = float(np.min(np.linalg.norm(np.asarray(pts_a)[:, None, :] - np.asarray(pts_b)[None, :, :], axis=-1)))
    return round(rasa, 3), round(min_cc, 3)


def score_a3_sidecar(out_root: Path) -> Dict[str, Any]:
    sc_root = out_root / "sidecar_af3"
    meta = json.loads((sc_root / "sidecar_jobs_meta.json").read_text())
    pred_dir = sc_root / "preds"
    host_ref_cache: Dict[str, Any] = {}

    # 1. Tag-Stem Clearance
    stem_rows: List[Dict[str, Any]] = []
    for job in meta["stem_jobs"]:
        jid = job["job_id"]
        job_dir = pred_dir / jid
        if not job_dir.exists():
            continue
        samples: List[Dict[str, Any]] = []
        for s_lbl, sdir in find_sample_dirs(job_dir):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            cs = parse_mmcif_chains(cif_f)
            lpad = tuple(job.get("linker_pad", (0, 0)))
            hm = compute_flank_aligned_host_metrics_v5c(
                cs, job["host"], job["host_chain"], job["catcher_chain"], tuple(job["insert_range"]), lpad, host_ref_cache
            )
            lm = score_af3_loop_v5c(
                conf_f, cif_f, host=job["host"], host_chain=job["host_chain"], catcher_chain=job["catcher_chain"],
                tag_range_1based=tuple(job["insert_range"]), linker_pad=lpad, cal_json=DEFAULT_CAL_JSON,
            )
            tri = compute_strict_triad_metrics(cs, tuple(job["lys"]), tuple(job["asx"]), tuple(job["glu"]))
            min_bd, body_clashes = _min_host_body_to_catcher_dist(
                cif_f, job["host_chain"], job["catcher_chain"], tuple(job["insert_range"])
            )
            samples.append({
                "sample": s_lbl,
                "ranking_score": float(sc.get("ranking_score", 0.0)),
                "ipsae_tag": float(lm["ipsae_tag"]),
                "ipsae_nontag_cargo": float(lm["ipsae_nontag_cargo"]),
                "heavy_clashes_lt2p2A": int(hm["heavy_clashes_lt2p2A"]),
                "min_body_dist_A": min_bd,
                "body_clashes_lt2p2A": body_clashes,
                "d_K95_D13_A": round(float(tri["d_lys_asx_A"]), 3) if math.isfinite(float(tri["d_lys_asx_A"])) else 99.0,
            })
        if not samples:
            continue
        best = max(samples, key=lambda x: x["ranking_score"])
        med_ip = statistics.median(x["ipsae_tag"] for x in samples)
        all_tri = all(x["d_K95_D13_A"] <= 4.0 for x in samples)
        floor = float(job.get("ipsae_floor", 0.75))
        passed = (
            best["body_clashes_lt2p2A"] == 0
            and best["heavy_clashes_lt2p2A"] == 0
            and best["min_body_dist_A"] >= 2.6
            and best["ipsae_tag"] >= floor
            and all_tri
        )
        stem_rows.append({
            "design_id": job["design_id"],
            "construct": job["eval_mode"],
            "n_models": len(samples),
            "best_ipsae_tag": round(best["ipsae_tag"], 4),
            "med_ipsae_tag": round(med_ip, 4),
            "best_ipsae_nontag": round(best["ipsae_nontag_cargo"], 4),
            "min_body_dist_A": best["min_body_dist_A"],
            "body_clashes_lt2p2A": best["body_clashes_lt2p2A"],
            "best_d_K95_D13_A": best["d_K95_D13_A"],
            "all_triad_le_4A": int(all_tri),
            "stem_pass": int(passed),
        })

    # 2. tag_scr_v2 Negative Control
    scr_rows: List[Dict[str, Any]] = []
    for job in [j for j in meta["scr_cys_jobs"] if j["sidecar_group"] == "tag_scr_v2"]:
        jid = job["job_id"]
        job_dir = pred_dir / jid
        if not job_dir.exists():
            continue
        ips: List[float] = []
        n_cat = 0
        for _, sdir in find_sample_dirs(job_dir):
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (conf_f and cif_f):
                continue
            cf = json.loads(conf_f.read_text())
            ips.append(compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0))
            if _eval_any_b_asx_triad(cif_f):
                n_cat += 1
        med_ip = statistics.median(ips) if ips else 99.0
        max_ip = max(ips, default=99.0)
        passed = len(ips) == 15 and med_ip < 0.15 and n_cat == 0
        scr_rows.append({
            "design_id": job["design_id"],
            "n_models": len(ips),
            "med_ipsae": round(med_ip, 4),
            "max_ipsae": round(max_ip, 4),
            "n_cat_pass": n_cat,
            "scr_pass": int(passed),
        })

    # 3. Single-Cys E61C + D37C
    wt_holo_map: Dict[str, Path] = {}
    for wt_id in {j["wt_design_id"] for j in meta["scr_cys_jobs"] if j["sidecar_group"] == "single_cys"}:
        for base_dir in (out_root / "tier1_af3" / "preds", Path("<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds")):
            cand_dir = base_dir / f"{wt_id}__holo"
            if cand_dir.exists():
                best_rs = -1.0
                for _, sd in find_sample_dirs(cand_dir):
                    sf = pick_output_file(sd, "summary_confidences.json")
                    cf = pick_output_file(sd, "model.cif")
                    if sf and cf:
                        rs = float(json.loads(sf.read_text()).get("ranking_score", 0.0))
                        if rs > best_rs:
                            best_rs = rs
                            wt_holo_map[wt_id] = cf
                break

    by_mut: Dict[str, Dict[str, List[Dict[str, Any]]]] = {}
    cys_meta: Dict[str, Dict[str, Any]] = {}
    for job in [j for j in meta["scr_cys_jobs"] if j["sidecar_group"] == "single_cys"]:
        mut_id = job["design_id"]
        cys_meta[mut_id] = {"wt_design_id": job["wt_design_id"], "mut_label": job["mut_label"], "cys_pos1": job["cys_pos1"]}
        by_mut.setdefault(mut_id, {"holo": [], "apo1x": [], "apo2x": []})
        job_dir = pred_dir / job["job_id"]
        if not job_dir.exists():
            continue
        for _, sdir in find_sample_dirs(job_dir):
            sf = pick_output_file(sdir, "summary_confidences.json")
            cf_p = pick_output_file(sdir, "confidences.json")
            cif_p = pick_output_file(sdir, "model.cif")
            if not (sf and cf_p and cif_p):
                continue
            sc = json.loads(sf.read_text())
            cf = json.loads(cf_p.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            tc = list(cf["token_chain_ids"])
            ip = compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0
            rec: Dict[str, Any] = {
                "ranking_score": float(sc.get("ranking_score", 0.0)),
                "iptm": float(sc.get("iptm", 0.0) or 0.0),
                "ipsae": ip,
                "cif_path": str(cif_p),
            }
            if job["eval_mode"] == "holo":
                rec.update(_eval_holo_bb08_triad(cif_p))
            elif job["eval_mode"] == "apo1x":
                rasa, _ = _cys_rasa_and_apo2x_dist(cif_p, job["cys_pos1"], is_apo2x=False)
                rec["cys_rasa"] = rasa
            elif job["eval_mode"] == "apo2x":
                _, min_cc = _cys_rasa_and_apo2x_dist(cif_p, job["cys_pos1"], is_apo2x=True)
                rec["min_cys_cys_A"] = min_cc
            by_mut[mut_id][job["eval_mode"]].append(rec)

    cys_rows: List[Dict[str, Any]] = []
    for mut_id, modes_d in sorted(by_mut.items()):
        h_list = modes_d["holo"]
        a1_list = modes_d["apo1x"]
        a2_list = modes_d["apo2x"]
        wt_id = cys_meta[mut_id]["wt_design_id"]
        med_h_ip = statistics.median(r["ipsae"] for r in h_list) if h_list else 0.0
        n_cat = sum(1 for r in h_list if r.get("cat_strict_pass"))
        best_h = max(h_list, key=lambda r: r["ranking_score"]) if h_list else None
        wt_rmsd = _core_ca_rmsd(Path(best_h["cif_path"]), wt_holo_map[wt_id]) if (best_h and wt_id in wt_holo_map) else float("nan")
        max_a2_ip = max((r["ipsae"] for r in a2_list), default=99.0)
        min_cc = min((r["min_cys_cys_A"] for r in a2_list), default=0.0)
        med_rasa = statistics.median(r["cys_rasa"] for r in a1_list) if a1_list else 0.0
        passed = (
            len(h_list) == 15
            and med_h_ip >= 0.85
            and n_cat >= 13
            and (not math.isfinite(wt_rmsd) or wt_rmsd <= 0.5)
            and max_a2_ip < 0.15
            and min_cc >= 6.0
            and med_rasa >= 0.35
        )
        cys_rows.append({
            "design_id": mut_id,
            "wt_design_id": wt_id,
            "mut_label": cys_meta[mut_id]["mut_label"],
            "holo_n": len(h_list),
            "holo_med_ipsae": round(med_h_ip, 4),
            "holo_n_cat": n_cat,
            "wt_vs_cys_core_rmsd_A": round(wt_rmsd, 3) if math.isfinite(wt_rmsd) else float("nan"),
            "apo2x_max_ipsae": round(max_a2_ip, 4),
            "apo2x_min_cys_cys_A": round(min_cc, 3),
            "apo1x_med_cys_rasa": round(med_rasa, 3),
            "cys_pass": int(passed),
        })

    _write_tsv(out_root / "sidecar_tag_stem_summary.tsv", stem_rows)
    _write_tsv(out_root / "sidecar_tag_scr_v2_summary.tsv", scr_rows)
    _write_tsv(out_root / "sidecar_single_cys_summary.tsv", cys_rows)
    bundle = {
        "pbs_winner_id": meta["pbs_winner_id"],
        "tag_stem_clearance": stem_rows,
        "tag_scr_v2": scr_rows,
        "single_cys": cys_rows,
    }
    (out_root / "sidecar_summary.json").write_text(json.dumps(bundle, indent=2) + "\n")
    (out_root / ".done_opt1a_sidecar").write_text("DONE\n")
    return bundle


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/option1/partA_v3"))
    args = ap.parse_args()
    res = score_a3_sidecar(args.out_root)
    print(json.dumps(res, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
