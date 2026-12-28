#!/usr/bin/env python3
"""
Spec D Part D1 Scorer:
  1. D1.1 Calibrated Peptide Selectivity Matrix (`specD_selectivity_summary.tsv`)
  2. D1.2 Chimeric-MSA Tag-Stem Clearance (`specD_tag_stem_summary.tsv`) with
     mandatory `host_body_med_pLDDT >= 80.0` (`host_folded_valid`) Assay-Validity Gate.
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(WAVE5C_DIR), str(WAVE4C_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import DEFAULT_CAL_JSON  # noqa: E402
from common_wave5c import compute_flank_aligned_host_metrics_v5c, score_af3_loop_v5c  # noqa: E402
from run_af3_controls_r2 import compute_dunbrack_ipsae, find_sample_dirs, parse_mmcif_chains, pick_output_file  # noqa: E402
from run_af3_stageAB_reanchor import compute_strict_triad_metrics, parse_cif_atom_plddt_by_residue  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402
from score_opt1a_v3_sidecar import _min_host_body_to_catcher_dist  # noqa: E402


def _eval_any_b_asx_triad_for_catcher(
    cs: Dict[str, List[Dict[str, Any]]],
    lys_pos: Tuple[str, int],
    glu_pos: Tuple[str, int],
) -> bool:
    """Return True if ANY Asp/Glu/Asn on Chain B passes catalytic triad geometry with Catcher (Lys, Glu)."""
    b_list = cs.get("B", [])
    for idx, res in enumerate(b_list, 1):
        if res["resname"] in ("ASP", "GLU", "ASN"):
            tri = compute_strict_triad_metrics(cs, lys_pos, ("B", idx), glu_pos)
            if (
                tri["triad_valid"]
                and math.isfinite(float(tri["d_lys_asx_A"])) and float(tri["d_lys_asx_A"]) <= 4.0
                and math.isfinite(float(tri["d_glu_asx_A"])) and float(tri["d_glu_asx_A"]) <= 3.5
                and math.isfinite(float(tri["burgi_dunitz_deg"])) and 35.0 <= float(tri["burgi_dunitz_deg"]) <= 115.0
            ):
                return True
    return False


def _count_interchain_bb_hbonds(
    cs: Dict[str, List[Dict[str, Any]]],
    b3_rng: Tuple[int, int],
    b4_rng: Tuple[int, int],
) -> Tuple[int, int, int]:
    """Count Chain B vs Chain A backbone N-O <= 3.5 A H-bonds (b3-edge, b4-strand, total)."""
    a_list = cs.get("A", [])
    b_list = cs.get("B", [])
    hb_b3 = 0
    hb_b4 = 0
    hb_tot = 0
    b3_lo, b3_hi = b3_rng
    b4_lo, b4_hi = b4_rng
    for idx_a, ra in enumerate(a_list, 1):
        aa = ra["atoms"]
        in_b3 = b3_lo <= idx_a <= b3_hi
        in_b4 = b4_lo <= idx_a <= b4_hi
        for rb in b_list:
            ab = rb["atoms"]
            cnt = 0
            if "N" in aa and "O" in ab and float(np.linalg.norm(aa["N"][0] - ab["O"][0])) <= 3.5:
                cnt += 1
            if "O" in aa and "N" in ab and float(np.linalg.norm(aa["O"][0] - ab["N"][0])) <= 3.5:
                cnt += 1
            if cnt > 0:
                hb_tot += cnt
                if in_b3:
                    hb_b3 += cnt
                if in_b4:
                    hb_b4 += cnt
    return hb_b3, hb_b4, hb_tot


def score_selectivity_matrix(out_root: Path) -> List[Dict[str, Any]]:
    sel_root = out_root / "selectivity_af3"
    meta_path = sel_root / "selectivity_jobs_meta.json"
    if not meta_path.exists():
        return []
    jobs = json.loads(meta_path.read_text())
    pred_dir = sel_root / "preds"

    raw_rows: List[Dict[str, Any]] = []
    for job in jobs:
        jid = job["job_id"]
        job_dir = pred_dir / jid
        if not job_dir.exists():
            continue
        ips: List[float] = []
        iptms: List[float] = []
        hb_b3s: List[int] = []
        hb_b4s: List[int] = []
        hb_tots: List[int] = []
        n_cat = 0
        lys_pos = (str(job["lys"][0]), int(job["lys"][1]))
        glu_pos = (str(job["glu"][0]), int(job["glu"][1]))
        b3_rng = (int(job["edge_b3_res"][0]), int(job["edge_b3_res"][1]))
        b4_rng = (int(job["edge_b4_res"][0]), int(job["edge_b4_res"][1]))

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
            ips.append(compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0)
            iptms.append(float(sc.get("iptm", 0.0) or 0.0))
            cs = parse_mmcif_chains(cif_p)
            if _eval_any_b_asx_triad_for_catcher(cs, lys_pos, glu_pos):
                n_cat += 1
            hb3, hb4, hbt = _count_interchain_bb_hbonds(cs, b3_rng, b4_rng)
            hb_b3s.append(hb3)
            hb_b4s.append(hb4)
            hb_tots.append(hbt)

        if not ips:
            continue
        raw_rows.append({
            "catcher_id": job["catcher_id"],
            "slot": job["slot"],
            "peptide_id": job["peptide_id"],
            "peptide_seq": job["peptide_seq"],
            "msa_mode": job["msa_mode"],
            "n_models": len(ips),
            "med_ipsae": round(float(statistics.median(ips)), 4),
            "max_ipsae": round(float(max(ips)), 4),
            "med_iptm": round(float(statistics.median(iptms)), 4),
            "n_any_asx_cat_pass": n_cat,
            "med_hb_b3": round(float(statistics.median(hb_b3s)), 2),
            "med_hb_b4": round(float(statistics.median(hb_b4s)), 2),
            "med_hb_total": round(float(statistics.median(hb_tots)), 2),
        })

    cog_by_c = {r["catcher_id"]: r["med_ipsae"] for r in raw_rows if r["slot"] == "cognate"}
    nat_floor_by_slot: Dict[str, float] = {}
    for r in raw_rows:
        if r["catcher_id"] in ("SpyCatcher003", "DogCatcher"):
            sl = r["slot"]
            nat_floor_by_slot[sl] = max(nat_floor_by_slot.get(sl, 0.0), r["med_ipsae"])

    for r in raw_rows:
        cid = r["catcher_id"]
        sl = r["slot"]
        cog_ip = cog_by_c.get(cid, float("nan"))
        delta = round(cog_ip - r["med_ipsae"], 4) if math.isfinite(cog_ip) else float("nan")
        nat_fl = nat_floor_by_slot.get(sl, float("nan"))
        r["cognate_med_ipsae"] = cog_ip
        r["delta_ipsae_vs_cognate"] = delta
        r["natural_floor_max_ipsae"] = nat_fl

        if sl == "cognate":
            r["selectivity_status"] = "COG_OK" if r["n_any_asx_cat_pass"] >= 6 else "COG_WEAK"
        elif cid in ("SpyCatcher003", "DogCatcher"):
            r["selectivity_status"] = "REF_BASELINE" if r["n_any_asx_cat_pass"] == 0 else "REF_CAT_HIT"
        else:
            if r["n_any_asx_cat_pass"] > 0:
                r["selectivity_status"] = "FAIL_CAT_OFFTARGET"
            elif sl in ("GS_linker16", "FLAG_2x"):
                ok = (r["med_ipsae"] <= 0.25) or (math.isfinite(nat_fl) and r["med_ipsae"] <= nat_fl + 0.10)
                r["selectivity_status"] = "PASS" if ok else "TUNE_B3_R2"
            else:
                if math.isfinite(nat_fl) and r["med_ipsae"] > nat_fl + 0.20:
                    r["selectivity_status"] = "TUNE_B3_R2"
                elif math.isfinite(nat_fl) and math.isfinite(delta) and r["med_ipsae"] <= nat_fl + 0.15 and delta >= 0.20:
                    r["selectivity_status"] = "PASS"
                else:
                    r["selectivity_status"] = "WARN_STICKY"

    return raw_rows


def _host_body_mean_plddt(
    cif_f: Path,
    cf: Dict[str, Any],
    host_chain: str,
    insert_range: Tuple[int, int],
) -> float:
    """Mean pLDDT of Chain A (host_chain) excluding insert_range."""
    rmap = parse_cif_atom_plddt_by_residue(cif_f, cf)
    lo, hi = insert_range
    vals = [v for (ch, r_idx), v in rmap.items() if ch == host_chain and not (lo <= r_idx <= hi)]
    if not vals:
        return float("nan")
    return float(sum(vals) / len(vals))


def score_single_tag_stem_dir(
    job_pred_dir: Path,
    job: Dict[str, Any],
    host_ref_cache: Optional[Dict[str, Any]] = None,
) -> Optional[Dict[str, Any]]:
    """Score one tag-stem prediction directory with host_body_med_pLDDT validity gate."""
    if not job_pred_dir.exists():
        return None
    if host_ref_cache is None:
        host_ref_cache = {}
    samples: List[Dict[str, Any]] = []
    ins_rng = (int(job["insert_range"][0]), int(job["insert_range"][1]))
    lpad = (int(job.get("linker_pad", [0, 0])[0]), int(job.get("linker_pad", [0, 0])[1]))
    lys_pos = (str(job["lys"][0]), int(job["lys"][1]))
    asx_pos = (str(job["asx"][0]), int(job["asx"][1]))
    glu_pos = (str(job["glu"][0]), int(job["glu"][1]))

    for s_lbl, sdir in find_sample_dirs(job_pred_dir):
        sum_f = pick_output_file(sdir, "summary_confidences.json")
        conf_f = pick_output_file(sdir, "confidences.json")
        cif_f = pick_output_file(sdir, "model.cif")
        if not (sum_f and conf_f and cif_f):
            continue
        sc = json.loads(sum_f.read_text())
        cf = json.loads(conf_f.read_text())
        cs = parse_mmcif_chains(cif_f)
        hm = compute_flank_aligned_host_metrics_v5c(
            cs, job["host"], job["host_chain"], job["catcher_chain"], ins_rng, lpad, host_ref_cache
        )
        lm = score_af3_loop_v5c(
            conf_f,
            cif_f,
            host=job["host"],
            host_chain=job["host_chain"],
            catcher_chain=job["catcher_chain"],
            tag_range_1based=ins_rng,
            linker_pad=lpad,
            cal_json=DEFAULT_CAL_JSON,
        )
        tri = compute_strict_triad_metrics(cs, lys_pos, asx_pos, glu_pos)
        min_bd, body_clashes = _min_host_body_to_catcher_dist(
            cif_f, job["host_chain"], job["catcher_chain"], ins_rng
        )
        host_body_plddt = _host_body_mean_plddt(cif_f, cf, job["host_chain"], ins_rng)
        d_ka = float(tri["d_lys_asx_A"])
        samples.append({
            "sample": s_lbl,
            "ranking_score": float(sc.get("ranking_score", 0.0)),
            "ptm": float(sc.get("ptm", 0.0) or 0.0),
            "host_body_pLDDT": host_body_plddt,
            "host_core_rmsd_A": float(hm.get("host_core_rmsd_A", float("nan"))),
            "ipsae_tag": float(lm["ipsae_tag"]),
            "ipsae_nontag_cargo": float(lm["ipsae_nontag_cargo"]),
            "heavy_clashes_lt2p2A": int(hm["heavy_clashes_lt2p2A"]),
            "min_body_dist_A": min_bd,
            "body_clashes_lt2p2A": body_clashes,
            "d_K95_D13_A": round(d_ka, 3) if math.isfinite(d_ka) else 99.0,
        })

    if not samples:
        return None
    best = max(samples, key=lambda x: x["ranking_score"])
    med_ip = statistics.median(x["ipsae_tag"] for x in samples)
    body_plddts = [x["host_body_pLDDT"] for x in samples if math.isfinite(x["host_body_pLDDT"])]
    host_body_med_plddt = statistics.median(body_plddts) if body_plddts else float("nan")
    host_folded_valid = int(math.isfinite(host_body_med_plddt) and host_body_med_plddt >= 80.0)
    all_tri = all(x["d_K95_D13_A"] <= 4.0 for x in samples)
    floor = float(job.get("ipsae_floor", 0.65 if job["host"] == "igg_fc" else 0.75))
    stem_pass = int(
        host_folded_valid == 1
        and best["body_clashes_lt2p2A"] == 0
        and best["heavy_clashes_lt2p2A"] == 0
        and best["min_body_dist_A"] >= 2.6
        and all_tri
        and best["ipsae_tag"] >= floor
    )
    if host_folded_valid == 0:
        status = "ASSAY_INVALID"
    elif stem_pass == 1:
        status = "PASS"
    else:
        status = "FAIL"

    return {
        "job_id": job["job_id"],
        "design_id": job["design_id"],
        "construct": job["eval_mode"],
        "host": job["host"],
        "n_models": len(samples),
        "host_body_med_pLDDT": round(host_body_med_plddt, 2) if math.isfinite(host_body_med_plddt) else float("nan"),
        "host_folded_valid": host_folded_valid,
        "best_ptm": round(best["ptm"], 4),
        "best_host_core_rmsd_A": round(best["host_core_rmsd_A"], 3) if math.isfinite(best["host_core_rmsd_A"]) else float("nan"),
        "best_ipsae_tag": round(best["ipsae_tag"], 4),
        "med_ipsae_tag": round(med_ip, 4),
        "ipsae_floor": floor,
        "best_ipsae_nontag": round(best["ipsae_nontag_cargo"], 4),
        "min_body_dist_A": best["min_body_dist_A"],
        "body_clashes_lt2p2A": best["body_clashes_lt2p2A"],
        "heavy_clashes_lt2p2A": best["heavy_clashes_lt2p2A"],
        "best_d_K95_D13_A": best["d_K95_D13_A"],
        "all_triad_le_4A": int(all_tri),
        "stem_pass": stem_pass,
        "status": status,
    }


def score_tag_stem(out_root: Path) -> List[Dict[str, Any]]:
    stem_root = out_root / "tag_stem_af3"
    meta_path = stem_root / "tag_stem_jobs_meta.json"
    if not meta_path.exists():
        return []
    jobs = json.loads(meta_path.read_text())
    pred_dir = stem_root / "preds"
    host_ref_cache: Dict[str, Any] = {}
    rows: List[Dict[str, Any]] = []
    for job in jobs:
        r = score_single_tag_stem_dir(pred_dir / job["job_id"], job, host_ref_cache=host_ref_cache)
        if r is not None:
            rows.append(r)

    bare_by_key = {
        (r["design_id"], r["construct"].replace("_bare16", "")): r["best_ipsae_nontag"]
        for r in rows
        if r["construct"].endswith("_bare16")
    }
    for r in rows:
        base_c = r["construct"].replace("_stem20", "").replace("_loop22", "").replace("_GP20", "")
        bare_val = bare_by_key.get((r["design_id"], base_c))
        if bare_val is not None and not r["construct"].endswith("_bare16"):
            ratio = bare_val / max(float(r["best_ipsae_nontag"]), 1e-4)
            r["nontag_clearance_vs_bare16"] = round(ratio, 2)
        else:
            r["nontag_clearance_vs_bare16"] = float("nan")
    return rows


def score_part_d1(out_root: Path) -> Dict[str, Any]:
    sel_rows = score_selectivity_matrix(out_root)
    stem_rows = score_tag_stem(out_root)
    _write_tsv(out_root / "specD_selectivity_summary.tsv", sel_rows)
    _write_tsv(out_root / "specD_tag_stem_summary.tsv", stem_rows)
    summary = {
        "n_selectivity_rows": len(sel_rows),
        "n_tag_stem_rows": len(stem_rows),
        "selectivity": sel_rows,
        "tag_stem": stem_rows,
    }
    (out_root / "specD_partD1_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    (out_root / ".done_specD_partD1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} sel={len(sel_rows)} stem={len(stem_rows)}\n"
    )
    return summary


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/option1/specD_partD1"))
    args = ap.parse_args()
    res = score_part_d1(args.out_root)
    print(
        json.dumps(
            {
                "status": "DONE",
                "n_selectivity_rows": res["n_selectivity_rows"],
                "n_tag_stem_rows": res["n_tag_stem_rows"],
            },
            indent=2,
        ),
        flush=True,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
