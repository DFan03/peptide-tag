#!/usr/bin/env python3
"""Wave-5C Arm 1: 5-aa GGGGS sfGFP-172/22 + 1HZH Fc CH3_S428/HC_C + 3-seed AF3 + tag_scrambled."""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"

for p in (str(SCRIPT_DIR), str(WAVE5_DIR), str(WAVE4C_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import DEFAULT_CAL_JSON, DEFAULT_JAX_CACHE, H2_TEMPLATE_META  # noqa: E402
from common_wave5 import _compute_catalytic_counts  # noqa: E402
from common_wave5c import (  # noqa: E402
    WAVE5C_MSA_CACHE,
    _execute_and_score_af3_jobs_v5c,
    build_wave5c_af3_jobs,
)
from run_af3_controls_r2 import parse_mmcif_chains  # noqa: E402
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd, parse_design_pdb  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402

WAVE5B_MANIFESTS = (
    Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA1/stepA1_manifest.json"),
    Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/stepA2_manifest.json"),
    Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackB/trackB_manifest.json"),
)

ARM1_TOP9_WAVE5B_IDS = (
    "tA2_v43_L106_340x__bb08_s2_T_std_2",
    "tA2_v43_L106_340x__bb08_s1_T_std_2",
    "tA2_v43_L106_340x__bb08_s2_T_std_1",
    "tA2_v43_L106_340x__bb08_s1_T_std_1",
    "tB_B2_s3_T_inv_2_v03",
    "tB_B2_s3_T_inv_2_v04",
    "tB_B2_s3_T_inv_2_v01",
    "tB_B2_s3_T_inv_1_v02",
    "t0_v43_L106_340x__bb08__surfMPNN_v2_s01",
)

ARM1_PROMOTED_ARM2_IDS = (
    "w5c_arm2B_s1_mpnn3_E86_Q91_T2",
    "w5c_arm2B_s1_res3_E86_Q91_T2",
    "w5c_arm2B_s1_res1_T86_E91_T2",
)


def load_arm1_panel(arm2_root: Optional[Path] = None, max_arm2_add: int = 3) -> List[Dict[str, Any]]:
    by_id: Dict[str, Dict[str, Any]] = {}
    for mp in WAVE5B_MANIFESTS:
        if mp.exists():
            for rec in json.loads(mp.read_text()):
                by_id[str(rec["design_id"])] = rec

    panel: List[Dict[str, Any]] = []
    seen_ids: set[str] = set()
    for did in ARM1_TOP9_WAVE5B_IDS:
        assert did in by_id, f"Missing Top-9 Wave-5B design {did} in manifests"
        rec = dict(by_id[did])
        rec["arm1_source"] = "Wave5B_Top9"
        if "tag_template_meta" not in rec:
            rec["tag_template_meta"] = H2_TEMPLATE_META
        parsed = parse_design_pdb(Path(rec.get("ab_pdb") or rec.get("pdb_path") or rec["file"]))
        rec["catcher_seq"] = parsed["catcher_seq"]
        rec["tag_seq"] = parsed["tag_seq"]
        panel.append(rec)
        seen_ids.add(did)

    if arm2_root is not None:
        win_p = arm2_root / "arm2_winners.json"
        man_p = arm2_root / "arm2_manifest.json"
        if man_p.exists():
            winners = json.loads(win_p.read_text()) if win_p.exists() else []
            arm2_man = {str(x["design_id"]): x for x in json.loads(man_p.read_text())}
            added = 0
            for w in winners:
                if added >= max_arm2_add:
                    break
                did = str(w["design_id"])
                if did in seen_ids or did not in arm2_man:
                    continue
                rec = dict(arm2_man[did])
                rec["arm1_source"] = "Wave5C_Arm2_FullPass"
                panel.append(rec)
                seen_ids.add(did)
                added += 1
            for did in ARM1_PROMOTED_ARM2_IDS:
                if added >= max_arm2_add:
                    break
                if did in seen_ids or did not in arm2_man:
                    continue
                rec = dict(arm2_man[did])
                rec["arm1_source"] = "Wave5C_Arm2_PromotedSuperstar"
                panel.append(rec)
                seen_ids.add(did)
                added += 1

    return panel


def _finite_vals(rows: Sequence[Dict[str, Any]], key: str) -> List[float]:
    out: List[float] = []
    for r in rows:
        v = r.get(key)
        if v in (None, ""):
            continue
        fv = float(v)
        if math.isfinite(fv):
            out.append(fv)
    return out


def run_arm1(
    out_root: Path,
    arm2_root: Optional[Path] = None,
    gpu_device: int = 0,
    max_arm2_add: int = 3,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    panel = load_arm1_panel(arm2_root=arm2_root, max_arm2_add=max_arm2_add)
    (out_root / "arm1_manifest.json").write_text(json.dumps(panel, indent=2) + "\n")
    print(f"[Wave-5C Arm 1] Loaded {len(panel)} designs (9 Wave-5B + {len(panel)-9} Arm-2)", flush=True)

    # 3-seed AF3 on holo, apo1x, apo2x
    jobs_3seed = build_wave5c_af3_jobs(panel, modes=("holo", "apo1x", "apo2x"))
    rows_3seed = _execute_and_score_af3_jobs_v5c(
        jobs_3seed,
        af3_root=out_root / "af3_3seed",
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        seeds=[101, 202, 303],
        num_samples=5,
        write_msa_dir=WAVE5C_MSA_CACHE,
    )

    apo1x_rg_ref: Dict[str, float] = {}
    by_dm_3s: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in rows_3seed:
        by_dm_3s[(r["design_id"], r["eval_mode"])].append(r)
    for d in panel:
        did = str(d["design_id"])
        apo1_l = by_dm_3s.get((did, "apo1x"), [])
        if apo1_l:
            b_apo = max(apo1_l, key=lambda r: float(r["ranking_score"]))
            if math.isfinite(float(b_apo.get("rg_core_A", float("nan")))):
                apo1x_rg_ref[did] = float(b_apo["rg_core_A"])

    # 1-seed AF3 on 5-aa GGGGS sfGFP-172/22, 1HZH Fc CH3_S428/HC_C, and tag_scrambled
    jobs_1seed = build_wave5c_af3_jobs(
        panel,
        modes=("loop_gfp_172_GGGGS", "loop_gfp_22_GGGGS", "igg_ch3_s428_GGGGS", "igg_hc_c", "tag_scrambled"),
    )
    rows_1seed = _execute_and_score_af3_jobs_v5c(
        jobs_1seed,
        af3_root=out_root / "af3_hosts",
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        seeds=[101],
        num_samples=5,
        apo1x_rg_ref=apo1x_rg_ref,
        write_msa_dir=WAVE5C_MSA_CACHE,
    )

    all_rows = rows_3seed + rows_1seed
    _write_tsv(out_root / "summary_arm1_af3.tsv", all_rows)

    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in all_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    design_rows: List[Dict[str, Any]] = []
    for d in panel:
        did = str(d["design_id"])
        holo_l = by_dm.get((did, "holo"), [])
        apo1_l = by_dm.get((did, "apo1x"), [])
        apo2_l = by_dm.get((did, "apo2x"), [])
        g172_l = by_dm.get((did, "loop_gfp_172_GGGGS"), [])
        g22_l = by_dm.get((did, "loop_gfp_22_GGGGS"), [])
        ch3_l = by_dm.get((did, "igg_ch3_s428_GGGGS"), [])
        hcc_l = by_dm.get((did, "igg_hc_c"), [])
        scr_l = by_dm.get((did, "tag_scrambled"), [])

        best_holo = max(holo_l, key=lambda r: float(r["ranking_score"])) if holo_l else None
        best_apo = max(apo1_l, key=lambda r: float(r["ranking_score"])) if apo1_l else None
        apo_holo_rmsd = 99.0
        if best_apo and best_holo and Path(best_apo["cif_path"]).exists() and Path(best_holo["cif_path"]).exists():
            ca_a = _extract_chain_ca(parse_mmcif_chains(Path(best_apo["cif_path"])), "A")
            ca_h = _extract_chain_ca(parse_mmcif_chains(Path(best_holo["cif_path"])), "A")
            apo_holo_rmsd = kabsch_ca_rmsd(ca_a, ca_h)

        n_cat_strict, n_cat_near, min_dka, min_dak, min_daa = _compute_catalytic_counts(holo_l)
        bd_vals = _finite_vals(holo_l, "burgi_dunitz_deg")

        def _host_stats(lst: List[Dict[str, Any]], tag_floor: float = 0.45, check_igg: bool = False) -> Dict[str, Any]:
            if not lst:
                return {
                    "max_ip_tag": 0.0,
                    "med_ip_tag": 0.0,
                    "max_nt": 99.0,
                    "max_nt_bsa": 999.0,
                    "min_clashes": 99,
                    "med_host_rmsd": float("nan"),
                    "min_d_cdr": float("nan"),
                    "min_d_fcrn": float("nan"),
                    "max_pg_clashes": -1,
                    "n_joint_pass": 0,
                    "best_joint_sample": "",
                }
            cl = [int(r["heavy_clashes_lt2p2A"]) for r in lst if int(r.get("heavy_clashes_lt2p2A", -1)) >= 0]
            rmsds = _finite_vals(lst, "host_core_rmsd_A")
            cdrs = _finite_vals(lst, "igg_d_cdr_A")
            fcrns = _finite_vals(lst, "igg_d_fcrn_A")
            pgs = [int(r["igg_partner_glycan_clashes"]) for r in lst if int(r.get("igg_partner_glycan_clashes", -1)) >= 0]
            joint_pass_rows = []
            for r in lst:
                ip_t = float(r.get("ipsae_tag", 0.0) or 0.0)
                nt = float(r.get("ipsae_nontag_cargo", 99.0) or 99.0)
                hcl = int(r.get("heavy_clashes_lt2p2A", -1))
                ok = math.isfinite(ip_t) and ip_t >= tag_floor and math.isfinite(nt) and nt <= 0.10 and hcl == 0
                if check_igg:
                    d_cdr = float(r.get("igg_d_cdr_A", float("nan")))
                    d_fcrn = float(r.get("igg_d_fcrn_A", float("nan")))
                    pg = int(r.get("igg_partner_glycan_clashes", -1))
                    ok = ok and math.isfinite(d_cdr) and d_cdr >= 10.0 and math.isfinite(d_fcrn) and d_fcrn >= 10.0 and pg == 0
                if ok:
                    joint_pass_rows.append(r)
            best_joint = max(joint_pass_rows, key=lambda r: float(r.get("ipsae_tag", 0.0))) if joint_pass_rows else None
            return {
                "max_ip_tag": round(max(_finite_vals(lst, "ipsae_tag") or [0.0]), 4),
                "med_ip_tag": round(statistics.median(_finite_vals(lst, "ipsae_tag") or [0.0]), 4),
                "max_nt": round(max(_finite_vals(lst, "ipsae_nontag_cargo") or [99.0]), 4),
                "max_nt_bsa": round(max(_finite_vals(lst, "nontag_bsa_1sided_A2") or [999.0]), 1),
                "min_clashes": min(cl) if cl else 99,
                "med_host_rmsd": round(statistics.median(rmsds), 3) if rmsds else float("nan"),
                "min_d_cdr": round(min(cdrs), 2) if cdrs else float("nan"),
                "min_d_fcrn": round(min(fcrns), 2) if fcrns else float("nan"),
                "max_pg_clashes": max(pgs) if pgs else -1,
                "n_joint_pass": len(joint_pass_rows),
                "best_joint_sample": str(best_joint.get("sample", "")) if best_joint else "",
            }

        s_g172 = _host_stats(g172_l, tag_floor=0.45, check_igg=False)
        s_g22 = _host_stats(g22_l, tag_floor=0.45, check_igg=False)
        s_ch3 = _host_stats(ch3_l, tag_floor=0.35, check_igg=True)
        s_hcc = _host_stats(hcc_l, tag_floor=0.45, check_igg=True)

        scr_vals = _finite_vals(scr_l, "ipsae")
        scr_med = statistics.median(scr_vals) if scr_vals else float("nan")

        igg_ch3_pass = bool(s_ch3["n_joint_pass"] >= 1)
        igg_hcc_pass = bool(s_hcc["n_joint_pass"] >= 1)
        gfp_ggggs_pass = bool(s_g172["n_joint_pass"] >= 1 and s_g22["n_joint_pass"] >= 1)

        design_rows.append({
            "design_id": did,
            "arm": "arm1",
            "arm1_source": d.get("arm1_source", ""),
            "scaffold_id": d.get("scaffold_id", d.get("bb_id", "")),
            "chemistry": d.get("chemistry", "NONE"),
            "L_c": len(d.get("catcher_seq", "")),
            "catcher_seq": d.get("catcher_seq", ""),
            "tag_seq": d.get("tag_seq", ""),
            "ab_pdb": str(d.get("ab_pdb") or d.get("pdb_path") or d.get("file", "")),
            "meta_json": str(d.get("meta_json", "")),
            "best_holo_cif": str(best_holo["cif_path"]) if best_holo else "",
            "holo_3s_n_samples": len(holo_l),
            "holo_3s_max_ipsae": round(max(_finite_vals(holo_l, "ipsae") or [0.0]), 4),
            "holo_3s_med_ipsae": round(statistics.median(_finite_vals(holo_l, "ipsae") or [0.0]), 4),
            "holo_3s_max_iptm": round(max(_finite_vals(holo_l, "iptm") or [0.0]), 4),
            "holo_3s_med_ca_rmsd_A": round(statistics.median(_finite_vals(holo_l, "catcher_ca_rmsd_A") or [99.0]), 3),
            "holo_3s_n_cat_strict": n_cat_strict,
            "holo_3s_n_cat_near": n_cat_near,
            "holo_3s_min_d_ka_A": round(min_dka, 3),
            "holo_3s_min_d_ak_A": round(min_dak, 3),
            "holo_3s_min_d_aa_A": round(min_daa, 3),
            "holo_3s_bd_med_deg": round(statistics.median(bd_vals), 2) if bd_vals else float("nan"),
            "apo1x_3s_med_ptm": round(statistics.median(_finite_vals(apo1_l, "ptm") or [0.0]), 4),
            "apo1x_3s_med_plddt": round(statistics.median(_finite_vals(apo1_l, "catcher_plddt") or [0.0]), 2),
            "apo_vs_holo_rmsd_A": round(apo_holo_rmsd, 3),
            "apo2x_3s_max_ipsae": round(max(_finite_vals(apo2_l, "ipsae") or [99.0]), 4),
            "apo2x_3s_max_iptm": round(max(_finite_vals(apo2_l, "iptm") or [99.0]), 4),
            "gfp172_5g_max_ipsae_tag": s_g172["max_ip_tag"],
            "gfp172_5g_max_nontag": s_g172["max_nt"],
            "gfp172_5g_max_nt_bsa": s_g172["max_nt_bsa"],
            "gfp172_5g_min_clashes": s_g172["min_clashes"],
            "gfp172_5g_med_host_rmsd": s_g172["med_host_rmsd"],
            "gfp22_5g_max_ipsae_tag": s_g22["max_ip_tag"],
            "gfp22_5g_max_nontag": s_g22["max_nt"],
            "gfp22_5g_max_nt_bsa": s_g22["max_nt_bsa"],
            "gfp22_5g_min_clashes": s_g22["min_clashes"],
            "gfp22_5g_med_host_rmsd": s_g22["med_host_rmsd"],
            "igg_ch3_max_ipsae_tag": s_ch3["max_ip_tag"],
            "igg_ch3_max_nontag": s_ch3["max_nt"],
            "igg_ch3_min_clashes": s_ch3["min_clashes"],
            "igg_ch3_min_d_cdr_A": s_ch3["min_d_cdr"],
            "igg_ch3_min_d_fcrn_A": s_ch3["min_d_fcrn"],
            "igg_ch3_pg_clashes": s_ch3["max_pg_clashes"],
            "igg_ch3_n_joint_pass": s_ch3["n_joint_pass"],
            "igg_hcc_max_ipsae_tag": s_hcc["max_ip_tag"],
            "igg_hcc_max_nontag": s_hcc["max_nt"],
            "igg_hcc_min_clashes": s_hcc["min_clashes"],
            "igg_hcc_min_d_cdr_A": s_hcc["min_d_cdr"],
            "igg_hcc_min_d_fcrn_A": s_hcc["min_d_fcrn"],
            "igg_hcc_pg_clashes": s_hcc["max_pg_clashes"],
            "igg_hcc_n_joint_pass": s_hcc["n_joint_pass"],
            "tag_scr_med_ipsae": round(scr_med, 4) if math.isfinite(scr_med) else float("nan"),
            "gfp_ggggs_pass": int(gfp_ggggs_pass),
            "igg_ch3_pass": int(igg_ch3_pass),
            "igg_hcc_pass": int(igg_hcc_pass),
        })

    _write_tsv(out_root / "summary_arm1_design_level.tsv", design_rows)
    (out_root / ".done_wave5c_arm1_af3").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"designs={len(design_rows)} jobs_3s={len(jobs_3seed)} jobs_1s={len(jobs_1seed)} "
        f"wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Wave-5C Arm 1 AF3 COMPLETE] {len(design_rows)} designs in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1"))
    ap.add_argument("--arm2-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--max-arm2-add", type=int, default=3)
    args = ap.parse_args()
    return run_arm1(args.out_root, arm2_root=args.arm2_root, gpu_device=args.gpu_device, max_arm2_add=args.max_arm2_add)


if __name__ == "__main__":
    raise SystemExit(main())
