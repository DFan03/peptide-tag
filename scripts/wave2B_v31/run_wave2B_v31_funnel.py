#!/usr/bin/env python3
"""Wave-2B v3.1 Two-Stage Orthogonal AF3 Funnel (36 Designs = 12 Arm A + 12 Arm B + 12 Arm C).

Stage 1 (72 fast single-seq AF3 jobs = 36 x [apo1x, holo], 1 seed x 5 samples):
  -> summary_wave2B_stage1_af3.tsv + .done_wave2B_stage1
Stage 2 (auto-chained on all Stage-1 survivors with apo1x pTM >= 0.70 AND holo dKA <= 5.0 A,
         with top-6 fallback if < 6 pass: [apo2x, loop_halo, loop_gfp]):
  -> summary_wave2B_stage2_af3.tsv + .done_wave2B_v31
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(SCRIPT_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR), str(R2_CAL_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from score_wave2_v31 import score_af3_wave2_v31  # noqa: E402

DEFAULT_MSA_CACHE = Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache")
DEFAULT_JAX_CACHE = Path("<DATA_ROOT>/peptide_tag/af3_jax_cache")
DEFAULT_CAL_JSON = Path("<DATA_ROOT>/peptide_tag/results/controls_r2/round4c_calibrations.json")


def _write_tsv(path: Path, rows: List[Dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
    cols = list(rows[0].keys())
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            out_r = {}
            for k in cols:
                v = r[k]
                if isinstance(v, float):
                    out_r[k] = "nan" if math.isnan(v) else f"{v:.4f}"
                else:
                    out_r[k] = v
            w.writerow(out_r)


def _build_af3_jobs_for_designs(
    designs: List[Dict[str, Any]],
    modes: Sequence[str],
) -> List[Dict[str, Any]]:
    from run_af3_controls_r2 import (
        HALOTAG7SS_PREFIX,
        HALOTAG7SS_SUFFIX,
        SFGFP_LOOPA_PREFIX,
        SFGFP_LOOPA_SUFFIX,
    )
    from run_af3_pilot40_validation import _map_triad_for_mode, parse_design_pdb

    jobs: List[Dict[str, Any]] = []
    for idx, row in enumerate(designs, 1):
        did = str(row["design_id"])
        pdb_path = Path(row["file"] if "file" in row else row["pdb_path"])
        meta = json.loads(Path(row["meta_json"]).read_text())
        parsed = parse_design_pdb(pdb_path)
        c_ch = parsed["catcher_chain"]
        t_ch = parsed["tag_chain"]
        c_map = parsed["catcher_res_to_1based"]
        t_map = parsed["tag_res_to_1based"]
        chains_res = parsed["chains_res"]

        triad_c = [int(x) for x in meta["triad_catcher_res"]]
        cat_tag_r = int(meta["cat_tag_res"])
        chem = str(meta["chemistry"])

        if chem == "MC_4H_std":
            lys_raw = (c_ch, triad_c[0])
            glu_raw = (c_ch, triad_c[1])
            asx_raw = (t_ch, cat_tag_r)
            lys_pos = ("catcher", c_map[lys_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])
            asx_pos = ("tag", t_map[asx_raw[1]])
        else:
            asx_raw = (c_ch, triad_c[0])
            glu_raw = (c_ch, triad_c[1])
            lys_raw = (t_ch, cat_tag_r)
            asx_pos = ("catcher", c_map[asx_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])
            lys_pos = ("tag", t_map[lys_raw[1]])

        k_res = chains_res[lys_raw[0]][lys_raw[1]]
        a_res = chains_res[asx_raw[0]][asx_raw[1]]
        e_res = chains_res[glu_raw[0]][glu_raw[1]]
        assert k_res["resname"] == "LYS", f"{did}: {lys_raw} is {k_res['resname']}"
        assert a_res["resname"] in ("ASP", "ASN"), f"{did}: {asx_raw} is {a_res['resname']}"
        assert e_res["resname"] == "GLU", f"{did}: {glu_raw} is {e_res['resname']}"

        c_seq = parsed["catcher_seq"]
        t_seq = parsed["tag_seq"]
        base_meta = {
            "design_idx": idx,
            "design_id": did,
            "arm": row.get("arm", ""),
            "branch": row.get("branch", ""),
            "generator": row.get("generator", meta.get("generator", "")),
            "subtrack": row.get("subtrack", meta.get("subtrack", "")),
            "chemistry": chem,
            "mode": row.get("mode", meta.get("mode", "")),
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": parsed["catcher_ca"],
            "pass_all_pre_af3": bool(row.get("PASS_ALL", False)),
        }

        if "holo" in modes:
            jobs.append({
                **base_meta,
                "job_id": f"{did}__holo",
                "eval_mode": "holo",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", t_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": _map_triad_for_mode(lys_pos, "A", "B", 0),
                "asx": _map_triad_for_mode(asx_pos, "A", "B", 0),
                "glu": _map_triad_for_mode(glu_pos, "A", "B", 0),
                "host": None,
                "host_chain": None,
                "catcher_chain": "A",
                "insert_range": None,
            })
        if "apo1x" in modes:
            jobs.append({
                **base_meta,
                "job_id": f"{did}__apo1x",
                "eval_mode": "apo1x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq)],
                "chain_msa_modes": ["single_seq"],
                "lys": None,
                "asx": None,
                "glu": None,
                "host": None,
                "host_chain": None,
                "catcher_chain": "A",
                "insert_range": None,
            })
        if "apo2x" in modes:
            jobs.append({
                **base_meta,
                "job_id": f"{did}__apo2x",
                "eval_mode": "apo2x",
                "msa_mode": "single_seq",
                "chains": [("A", c_seq), ("B", c_seq)],
                "chain_msa_modes": ["single_seq", "single_seq"],
                "lys": None,
                "asx": None,
                "glu": None,
                "host": None,
                "host_chain": None,
                "catcher_chain": "A",
                "insert_range": None,
            })
        for host, pref, suff in (
            ("halo", HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX),
            ("gfp", SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX),
        ):
            if f"loop_{host}" not in modes:
                continue
            host_seq = pref + t_seq + suff
            tag_start = len(pref)
            tag_end = tag_start + len(t_seq)
            jobs.append({
                **base_meta,
                "job_id": f"{did}__loop_{host}",
                "eval_mode": f"loop_{host}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", host_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": pref + suff,
                "prefix_len": tag_start,
                "tag_len": len(t_seq),
                "lys": _map_triad_for_mode(lys_pos, "B", "A", tag_start),
                "asx": _map_triad_for_mode(asx_pos, "B", "A", tag_start),
                "glu": _map_triad_for_mode(glu_pos, "B", "A", tag_start),
                "host": host,
                "host_chain": "A",
                "catcher_chain": "B",
                "insert_range": (tag_start + 1, tag_end),
            })
    return jobs


def _execute_and_score_af3_jobs(
    jobs: List[Dict[str, Any]],
    af3_root: Path,
    msa_root: Path,
    jax_cache_dir: Path,
    cal_json: Path,
    gpu_device: int = 0,
    seeds: Optional[List[int]] = None,
    num_samples: int = 5,
    apo1x_rg_ref: Optional[Dict[str, float]] = None,
) -> List[Dict[str, Any]]:
    from run_af3_controls_r2 import (
        compute_dunbrack_ipsae,
        find_sample_dirs,
        parse_mmcif_chains,
        pick_output_file,
    )
    from run_af3_pilot40_validation import (
        _extract_chain_ca,
        assemble_pilot40_jsons,
        kabsch_ca_rmsd,
        run_pending_inference,
    )
    from run_af3_stageAB_reanchor import (
        compute_core_rg_and_plddt,
        compute_flank_aligned_host_metrics,
        compute_strict_triad_metrics,
        compute_two_chain_bsa,
        parse_cif_atom_plddt_by_residue,
        prepare_wt_host_msas,
    )

    if seeds is None:
        seeds = [101]
    af3_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = af3_root / "assembled_jsons"
    pending_dir = af3_root / "pending_jsons"
    pred_dir = af3_root / "preds"

    wt_msas = prepare_wt_host_msas(jobs, msa_root, jackhmmer_cpus=8)
    assemble_pilot40_jsons(jobs, wt_msas, assembled_dir, seeds=seeds)
    run_pending_inference(
        jobs,
        assembled_dir,
        pending_dir,
        pred_dir,
        jax_cache_dir,
        seeds=seeds,
        num_samples=num_samples,
        gpu_device=gpu_device,
        skip_existing=True,
    )

    host_ref_cache: Dict[str, Tuple[str, np.ndarray]] = {}
    af3_rows: List[Dict[str, Any]] = []
    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            token_chains = list(cf["token_chain_ids"])
            atom_plddts = np.asarray(cf["atom_plddts"], dtype=float)

            ptm = float(sc.get("ptm", float("nan")))
            iptm_raw = sc.get("iptm", None)
            iptm = float(iptm_raw) if iptm_raw is not None else 0.0
            ranking_score = float(sc.get("ranking_score", float("nan")))
            frac_dis = float(sc.get("fraction_disordered", float("nan")))
            has_clash = bool(sc.get("has_clash", False))
            mean_plddt = float(np.mean(atom_plddts)) if len(atom_plddts) > 0 else float("nan")

            chains_uniq = sorted(set(token_chains))
            if len(chains_uniq) >= 2:
                ch_arr = np.array(token_chains)
                inter_mask = ch_arr[:, None] != ch_arr[None, :]
                min_pae_inter = float(np.min(pae[inter_mask]))
                ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            chains_struct = parse_mmcif_chains(cif_f)
            res_plddt_map = parse_cif_atom_plddt_by_residue(cif_f, cf)
            rg_map, ch_plddt_map = compute_core_rg_and_plddt(
                chains_struct, res_plddt_map, plddt_thresh=70.0
            )
            catcher_ch = job["catcher_chain"]
            catcher_plddt = ch_plddt_map.get(catcher_ch, float("nan"))
            rg_core_a = rg_map.get("A", float("nan"))
            rg_core_b = rg_map.get("B", float("nan"))
            af3_catcher_ca = _extract_chain_ca(chains_struct, catcher_ch)
            catcher_ca_rmsd = kabsch_ca_rmsd(af3_catcher_ca, job["design_ca"])

            bsa_total, hyd_bsa = (
                compute_two_chain_bsa(chains_struct)
                if len(chains_uniq) >= 2
                else (float("nan"), float("nan"))
            )
            triad = (
                compute_strict_triad_metrics(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {
                    "triad_valid": False,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                }
            )

            host_rmsd = float("nan")
            heavy_clashes = -1
            ipsae_tag = ipsae if job["eval_mode"] == "holo" else float("nan")
            ipsae_tag_floor = float("nan")
            ipsae_nontag_cargo = float("nan")
            nontag_bsa_1sided = float("nan")
            af3_loop_pass: Any = ""

            if job["host"] is not None and job["insert_range"] is not None:
                host_rmsd, heavy_clashes = compute_flank_aligned_host_metrics(
                    chains_struct,
                    job["host"],
                    job["host_chain"],
                    catcher_ch,
                    job["insert_range"],
                    host_ref_cache,
                )
                loop_m = score_af3_wave2_v31(
                    conf_f,
                    cif_f,
                    host=job["host"],
                    host_chain=job["host_chain"],
                    catcher_chain=catcher_ch,
                    tag_range_1based=job["insert_range"],
                    cal_json=cal_json,
                )
                ipsae_tag = float(loop_m["ipsae_tag"])
                ipsae_tag_floor = float(loop_m["ipsae_tag_floor"])
                ipsae_nontag_cargo = float(loop_m["ipsae_nontag_cargo"])
                nontag_bsa_1sided = float(loop_m["nontag_bsa_1sided_A2"])
                af3_loop_pass = int(bool(loop_m["af3_loop_pass"]))

            rg_ratio = float("nan")
            if job["eval_mode"] == "apo2x" and apo1x_rg_ref is not None:
                denom = apo1x_rg_ref.get(job["design_id"], float("nan"))
                num = max(rg_core_a, rg_core_b)
                if math.isfinite(denom) and denom > 0 and math.isfinite(num):
                    rg_ratio = num / denom

            af3_rows.append({
                "design_idx": job["design_idx"],
                "design_id": job["design_id"],
                "arm": job["arm"],
                "branch": job["branch"],
                "generator": job["generator"],
                "subtrack": job["subtrack"],
                "chemistry": job["chemistry"],
                "mode": job["mode"],
                "pass_all_pre_af3": int(job["pass_all_pre_af3"]),
                "eval_mode": job["eval_mode"],
                "msa_mode": job["msa_mode"],
                "job_id": jid,
                "sample": sample_label,
                "catcher_len": job["catcher_len"],
                "tag_len": job["tag_len"],
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ipsae_tag": ipsae_tag,
                "ipsae_tag_floor": ipsae_tag_floor,
                "ipsae_nontag_cargo": ipsae_nontag_cargo,
                "nontag_bsa_1sided_A2": nontag_bsa_1sided,
                "af3_loop_pass": af3_loop_pass,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "catcher_plddt": catcher_plddt,
                "catcher_ca_rmsd_A": catcher_ca_rmsd,
                "min_pae_inter": min_pae_inter,
                "triad_valid": int(triad["triad_valid"]),
                "d_lys_asx_A": triad["d_lys_asx_A"],
                "d_glu_lys_A": triad["d_glu_lys_A"],
                "d_glu_asx_A": triad["d_glu_asx_A"],
                "glu_reach_min_A": triad["glu_reach_min_A"],
                "glu_reach_max_A": triad["glu_reach_max_A"],
                "burgi_dunitz_deg": triad["burgi_dunitz_deg"],
                "n_cat_lt5A": triad["n_cat_lt5A"],
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "bsa_total_A2": bsa_total,
                "interchain_hyd_bsa_A2": hyd_bsa,
                "rg_core_A": rg_core_a,
                "rg_core_B": rg_core_b,
                "rg_ratio_core": rg_ratio,
                "cif_path": str(cif_f),
            })
    return af3_rows


def select_stage2_survivors(
    designs: List[Dict[str, Any]],
    s1_rows: List[Dict[str, Any]],
    min_fallback: int = 6,
) -> Tuple[List[Dict[str, Any]], Dict[str, float]]:
    """Select ALL designs with apo1x pTM >= 0.70 AND holo dKA <= 5.0 A (top-6 fallback if < 6 pass)."""
    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for r in s1_rows:
        by_dm[(r["design_id"], r["eval_mode"])].append(r)

    apo1x_rg_ref: Dict[str, float] = {}
    scored_d: List[Tuple[bool, float, Dict[str, Any]]] = []

    for d in designs:
        did = d["design_id"]
        apo_list = by_dm.get((did, "apo1x"), [])
        holo_list = by_dm.get((did, "holo"), [])

        best_apo = max(apo_list, key=lambda r: float(r["ranking_score"])) if apo_list else None
        apo_ptm = float(best_apo["ptm"]) if best_apo else 0.0
        apo_rmsd = float(best_apo["catcher_ca_rmsd_A"]) if best_apo else 99.0
        if best_apo and math.isfinite(float(best_apo["rg_core_A"])):
            apo1x_rg_ref[did] = float(best_apo["rg_core_A"])

        holo_dkas = [float(r["d_lys_asx_A"]) for r in holo_list if math.isfinite(float(r["d_lys_asx_A"]))]
        min_dka = min(holo_dkas) if holo_dkas else 99.0
        max_ipsae = max([float(r["ipsae"]) for r in holo_list], default=0.0)

        passed = (apo_ptm >= 0.70) and (min_dka <= 5.0)
        rank_val = apo_ptm + max_ipsae - 0.1 * min(min_dka, 20.0) - 0.02 * min(apo_rmsd, 20.0)
        scored_d.append((passed, rank_val, d))

    scored_d.sort(key=lambda x: (int(x[0]), x[1]), reverse=True)
    survivors = [x[2] for x in scored_d if x[0]]
    if len(survivors) < min_fallback:
        survivors = [x[2] for x in scored_d[:min(min_fallback, len(scored_d))]]
    return survivors, apo1x_rg_ref


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave2B_v31"))
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--cal-json", type=Path, default=DEFAULT_CAL_JSON)
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()

    t0 = time.time()
    out_root = args.out_root
    out_root.mkdir(parents=True, exist_ok=True)

    armA = json.loads((out_root / "armAC" / "armA_top12.json").read_text())
    armB = json.loads((out_root / "armB" / "armB_top12.json").read_text())
    armC = json.loads((out_root / "armAC" / "armC_top12.json").read_text())
    all_36 = armA + armB + armC
    (out_root / "wave2B_top36_manifest.json").write_text(json.dumps(all_36, indent=2) + "\n")
    print(
        f"[Funnel] Loaded {len(all_36)} designs: ArmA={len(armA)}, ArmB={len(armB)}, ArmC={len(armC)}",
        flush=True,
    )

    # Stage 1: 72 fast single-seq AF3 jobs (apo1x + holo)
    s1_jobs = _build_af3_jobs_for_designs(all_36, modes=("apo1x", "holo"))
    s1_rows = _execute_and_score_af3_jobs(
        s1_jobs,
        af3_root=out_root / "af3_stage1",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
    )
    s1_tsv = out_root / "summary_wave2B_stage1_af3.tsv"
    _write_tsv(s1_tsv, s1_rows)
    (out_root / ".done_wave2B_stage1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} designs={len(all_36)} rows={len(s1_rows)}\n"
    )
    print(f"[Stage 1] COMPLETE ({len(s1_rows)} rows) -> {s1_tsv}", flush=True)

    # Stage 2: auto-chained on Stage-1 survivors (apo1x pTM >= 0.70 & holo dKA <= 5.0 A, top-6 fallback)
    survivors, apo1x_rg_ref = select_stage2_survivors(all_36, s1_rows, min_fallback=6)
    (out_root / "wave2B_stage2_survivors.json").write_text(json.dumps(survivors, indent=2) + "\n")
    print(f"[Stage 2] Advancing {len(survivors)}/{len(all_36)} designs to [apo2x, loop_halo, loop_gfp]...", flush=True)

    s2_jobs = _build_af3_jobs_for_designs(survivors, modes=("apo2x", "loop_halo", "loop_gfp"))
    s2_rows = _execute_and_score_af3_jobs(
        s2_jobs,
        af3_root=out_root / "af3_stage2",
        msa_root=args.msa_root,
        jax_cache_dir=args.jax_cache_dir,
        cal_json=args.cal_json,
        gpu_device=args.gpu_device,
        seeds=[101],
        num_samples=5,
        apo1x_rg_ref=apo1x_rg_ref,
    )
    s2_tsv = out_root / "summary_wave2B_stage2_af3.tsv"
    _write_tsv(s2_tsv, s2_rows)
    (out_root / ".done_wave2B_v31").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"s1_rows={len(s1_rows)} s2_designs={len(survivors)} s2_rows={len(s2_rows)} wall_s={round(time.time()-t0,1)}\n"
    )
    print(f"[Stage 2] COMPLETE ({len(s2_rows)} rows) in {time.time()-t0:.1f}s -> {s2_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
