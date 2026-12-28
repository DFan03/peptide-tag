#!/usr/bin/env python3
"""Wave-4B Step 0: 3-Mode AF3 Self-Consistency Gate (sfGFP-LoopA Chimeric-MSA 258-aa, Free-Tag 1x, Free-Tag 2x) -> Lock H_win."""

from __future__ import annotations

import argparse
import json
import statistics
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"

for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR), str(WAVE4_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import WT_SFGFP_238, count_kabsch_sander_beta_e  # noqa: E402
from run_af3_controls_r2 import (  # noqa: E402
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
)
from run_af3_pilot40_validation import (  # noqa: E402
    assemble_pilot40_jsons,
    kabsch_ca_rmsd,
    run_pending_inference,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    _load_crystal_host_seq_ca,
    _nw_align_pairs,
    compute_flank_aligned_host_metrics,
    prepare_wt_host_msas,
)
from run_wave2B_v31_funnel import DEFAULT_JAX_CACHE, DEFAULT_MSA_CACHE, _write_tsv  # noqa: E402
from run_wave4_funnel import parse_cif_ca_plddt_by_resseq  # noqa: E402
from score_bakeoff_filters import parse_structure_atoms  # noqa: E402


def _compute_core_host_rmsd_plddt70(
    chains_struct: Dict[str, Any],
    cif_path: Path,
    insert_range: Tuple[int, int],
    host_ref_cache: Dict[str, Tuple[str, np.ndarray]],
) -> float:
    from run_af3_controls_r2 import AA3TO1
    if "gfp" not in host_ref_cache:
        host_ref_cache["gfp"] = _load_crystal_host_seq_ca("gfp")
    ref_seq, ref_ca = host_ref_cache["gfp"]
    if not ref_seq or "A" not in chains_struct:
        return 99.0
    pl = parse_cif_ca_plddt_by_resseq(cif_path, "A")
    h_res = chains_struct["A"]
    mob_chars = [AA3TO1.get(r["resname"].strip().upper(), "X") for r in h_res]
    mob_ca = np.asarray([r["atoms"]["CA"][0] for r in h_res], dtype=np.float64)
    pairs = _nw_align_pairs(ref_seq, "".join(mob_chars))
    excl_lo, excl_hi = insert_range[0] - 7, insert_range[1] + 7
    ref_pts, mob_pts = [], []
    for ri, mi in pairs:
        r1 = mi + 1
        if excl_lo <= r1 <= excl_hi or pl.get(r1, 0.0) < 70.0:
            continue
        if ref_seq[ri] == mob_chars[mi]:
            ref_pts.append(ref_ca[ri])
            mob_pts.append(mob_ca[mi])
    if len(ref_pts) < 20:
        return 99.0
    return kabsch_ca_rmsd(np.asarray(mob_pts, dtype=np.float64), np.asarray(ref_pts, dtype=np.float64))
from score_wave2_v30 import compute_secondary_structure_summary  # noqa: E402


def _extract_tag_geom_from_cif(
    cif_path: Path,
    chain_id: str,
    start_1: int,
    end_1: int,
    ref_tag_ca: np.ndarray,
) -> Dict[str, Any]:
    atoms = [a for a in parse_structure_atoms(cif_path) if a["chain"] == chain_id and not a["is_het"]]
    by_r: Dict[int, Dict[str, np.ndarray]] = {}
    for a in atoms:
        rn = int(a["resseq"])
        if start_1 <= rn <= end_1:
            by_r.setdefault(rn, {})[str(a["atom"])] = np.asarray(a["xyz"], dtype=np.float64)

    rnums = list(range(start_1, end_1 + 1))
    assert all(r in by_r and "CA" in by_r[r] for r in rnums), f"Missing Tag res in {cif_path}"
    ca_arr = np.asarray([by_r[r]["CA"] for r in rnums], dtype=np.float64)
    ca_rmsd = kabsch_ca_rmsd(ca_arr, ref_tag_ca)
    d_nc = float(np.linalg.norm(by_r[rnums[0]]["N"] - by_r[rnums[-1]]["C"]))

    # Cross-strand backbone H-bonds (both N_i..O_j <= 3.5 and O_i..N_j <= 3.5, |i-j| >= 3)
    hbs = 0
    for i, r1 in enumerate(rnums):
        d1 = by_r[r1]
        for r2 in rnums[i + 3 :]:
            d2 = by_r[r2]
            if {"N", "O"}.issubset(d1) and {"N", "O"}.issubset(d2):
                if float(np.linalg.norm(d1["N"] - d2["O"])) <= 3.5:
                    hbs += 1
                if float(np.linalg.norm(d1["O"] - d2["N"])) <= 3.5:
                    hbs += 1

    # Exact Kabsch-Sander DSSP on Tag slice
    dssp_e_cnt, _, dssp_h_cnt = count_kabsch_sander_beta_e([by_r[r] for r in rnums])

    # Strand residues in beta H-bond ladder (excluding 2-aa turn)
    ladder_res: set[int] = set()
    strand_r = rnums[:7] + rnums[9:]
    for i, r1 in enumerate(strand_r):
        d1 = by_r[r1]
        for r2 in strand_r[i + 1 :]:
            if abs(r1 - r2) < 4:
                continue
            d2 = by_r[r2]
            if {"N", "O"}.issubset(d1) and {"N", "O"}.issubset(d2):
                d_no = min(float(np.linalg.norm(d1["N"] - d2["O"])), float(np.linalg.norm(d1["O"] - d2["N"])))
                if d_no <= 3.5:
                    ladder_res.add(r1)
                    ladder_res.add(r2)

    # Strictly CA pLDDT from _atom_site.B_iso_or_equiv
    plddt_map = parse_cif_ca_plddt_by_resseq(cif_path, target_chain=chain_id)
    tag_plddt = float(np.mean([plddt_map[r] for r in rnums if r in plddt_map]))

    return {
        "tag_ca_rmsd_A": round(ca_rmsd, 3),
        "d_nc_A": round(d_nc, 3),
        "intra_tag_bb_hbs": hbs,
        "dssp_e_count": dssp_e_cnt,
        "dssp_e_pct": round(100.0 * dssp_e_cnt / max(1, len(rnums)), 1),
        "ladder_strand_res": len(ladder_res),
        "helix_res_count": dssp_h_cnt,
        "tag_ca_plddt": round(tag_plddt, 2),
    }


def run_step0_af3_gate(
    targets_manifest_path: Path,
    out_root: Path,
    msa_root: Path = DEFAULT_MSA_CACHE,
    jax_cache_dir: Path = DEFAULT_JAX_CACHE,
    gpu_device: int = 0,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(targets_manifest_path.read_text())

    jobs: List[Dict[str, Any]] = []
    ref_ca_by_tid: Dict[str, np.ndarray] = {}
    for tmpl in manifest:
        tid = tmpl["template_id"]
        tseq = tmpl["tag_seq"]
        tag_atoms = parse_structure_atoms(Path(tmpl["free_tag_pdb"]))
        ref_ca_by_tid[tid] = np.asarray(
            [a["xyz"] for a in tag_atoms if a["atom"] == "CA" and not a["is_het"]], dtype=np.float64
        )
        assert len(ref_ca_by_tid[tid]) == 16

        # Mode 1: sfGFP-LoopA Chimeric-MSA (258 aa: 2-aa GS + 16-aa Tag + 2-aa SG -> msa_insert_len=20, Tag 175..190)
        full_258_seq = WT_SFGFP_238[:172] + "GS" + tseq + "SG" + WT_SFGFP_238[172:]
        assert len(full_258_seq) == 258 and full_258_seq[174:190] == tseq
        jobs.append({
            "template_id": tid,
            "job_id": f"step0_{tid}__sfgfp_loopA",
            "eval_mode": "sfgfp_loopA",
            "msa_mode": "chimeric_msa",
            "chains": [("A", full_258_seq)],
            "chain_msa_modes": ["chimeric"],
            "wt_host_seq": WT_SFGFP_238,
            "prefix_len": 172,
            "tag_len": len(tseq),
            "msa_insert_len": len(full_258_seq) - len(WT_SFGFP_238),  # 20
            "insert_range": (175, 190),
        })
        # Mode 2: Free-Tag 1x (AF3_1seq)
        jobs.append({
            "template_id": tid,
            "job_id": f"step0_{tid}__free_tag_1x",
            "eval_mode": "free_tag_1x",
            "msa_mode": "single_seq",
            "chains": [("A", tseq)],
            "chain_msa_modes": ["single_seq"],
            "insert_range": (1, 16),
        })
        # Mode 3: Free-Tag 2x homodimer (AF3_1seq)
        jobs.append({
            "template_id": tid,
            "job_id": f"step0_{tid}__free_tag_2x",
            "eval_mode": "free_tag_2x",
            "msa_mode": "single_seq",
            "chains": [("A", tseq), ("B", tseq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "insert_range": None,
        })

    af3_root = out_root / "step0_af3"
    assembled_dir = af3_root / "assembled_jsons"
    pending_dir = af3_root / "pending_jsons"
    pred_dir = af3_root / "preds"
    wt_msas = prepare_wt_host_msas(jobs, msa_root, jackhmmer_cpus=8)
    assemble_pilot40_jsons(jobs, wt_msas, assembled_dir, seeds=[101])
    run_pending_inference(
        jobs, assembled_dir, pending_dir, pred_dir, jax_cache_dir,
        seeds=[101], num_samples=5, gpu_device=gpu_device, skip_existing=True,
    )

    host_ref_cache: Dict[str, Tuple[str, np.ndarray]] = {}
    sample_rows: List[Dict[str, Any]] = []
    by_tm: Dict[Tuple[str, str], List[Dict[str, Any]]] = {}

    for job in jobs:
        tid = job["template_id"]
        jid = job["job_id"]
        mode = job["eval_mode"]
        job_out = pred_dir / jid
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            tc = list(cf["token_chain_ids"])
            ptm = float(sc.get("ptm", 0.0))
            iptm = float(sc.get("iptm", 0.0) or 0.0)
            ipsae = compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0

            rec: Dict[str, Any] = {
                "template_id": tid,
                "eval_mode": mode,
                "job_id": jid,
                "sample": sample_label,
                "ptm": round(ptm, 4),
                "iptm": round(iptm, 4),
                "ipsae": round(ipsae, 4),
                "host_core_rmsd_A": float("nan"),
                "core_host_rmsd_plddt70_A": float("nan"),
                "intra_tag_offdiag_pae": float("nan"),
                "tag_ca_rmsd_A": float("nan"),
                "d_nc_A": float("nan"),
                "intra_tag_bb_hbs": 0,
                "dssp_e_count": 0,
                "dssp_e_pct": 0.0,
                "ladder_strand_res": 0,
                "helix_res_count": 0,
                "tag_ca_plddt": float("nan"),
                "cif_path": str(cif_f),
            }
            if mode in ("sfgfp_loopA", "free_tag_1x"):
                lo, hi = job["insert_range"]
                geom = _extract_tag_geom_from_cif(cif_f, "A", lo, hi, ref_ca_by_tid[tid])
                rec.update(geom)
            if mode == "sfgfp_loopA":
                chains_struct = parse_mmcif_chains(cif_f)
                h_rmsd, _ = compute_flank_aligned_host_metrics(
                    chains_struct, "gfp", "A", "A", job["insert_range"], host_ref_cache
                )
                rec["host_core_rmsd_A"] = round(h_rmsd, 3)
                rec["core_host_rmsd_plddt70_A"] = round(
                    _compute_core_host_rmsd_plddt70(chains_struct, cif_f, job["insert_range"], host_ref_cache), 3
                )
                lo, hi = job["insert_range"]
                sub_pae = pae[lo - 1 : hi, lo - 1 : hi]
                offdiag = sub_pae[~np.eye(sub_pae.shape[0], dtype=bool)]
                rec["intra_tag_offdiag_pae"] = round(float(np.mean(offdiag)), 3)

            sample_rows.append(rec)
            by_tm.setdefault((tid, mode), []).append(rec)

    _write_tsv(out_root / "step0_af3_samples.tsv", sample_rows)

    summary_rows: List[Dict[str, Any]] = []
    passers: List[Tuple[float, Dict[str, Any], Dict[str, Any]]] = []
    for tmpl in manifest:
        tid = tmpl["template_id"]
        gfp_l = by_tm.get((tid, "sfgfp_loopA"), [])
        f1_l = by_tm.get((tid, "free_tag_1x"), [])
        f2_l = by_tm.get((tid, "free_tag_2x"), [])

        gfp_rmsd = statistics.median([r["tag_ca_rmsd_A"] for r in gfp_l])
        gfp_dnc = statistics.median([r["d_nc_A"] for r in gfp_l])
        gfp_hbs = statistics.median([r["intra_tag_bb_hbs"] for r in gfp_l])
        gfp_epct = statistics.median([r["dssp_e_pct"] for r in gfp_l])
        gfp_lad = statistics.median([r["ladder_strand_res"] for r in gfp_l])
        gfp_helix = statistics.median([r["helix_res_count"] for r in gfp_l])
        gfp_plddt = statistics.median([r["tag_ca_plddt"] for r in gfp_l])
        gfp_host_rmsd = statistics.median([r["host_core_rmsd_A"] for r in gfp_l])
        gfp_core_host_rmsd = statistics.median([r["core_host_rmsd_plddt70_A"] for r in gfp_l])
        gfp_intra_pae = statistics.median([r["intra_tag_offdiag_pae"] for r in gfp_l])
        # Neon sign-off calibrated sfGFP-LoopA gate (replaces global pLDDT>=75 on unbound MSA-gapped hinge)
        gfp_pass = bool(
            gfp_rmsd <= 1.75
            and gfp_hbs >= 6.0
            and gfp_helix == 0.0
            and (gfp_epct >= 75.0 or gfp_lad >= 10.0)
            and gfp_core_host_rmsd <= 1.2
            and gfp_intra_pae <= 8.0
        )

        f1_med_rmsd = statistics.median([r["tag_ca_rmsd_A"] for r in f1_l])
        f1_best_rmsd = min([r["tag_ca_rmsd_A"] for r in f1_l])
        f1_dnc = statistics.median([r["d_nc_A"] for r in f1_l])
        f1_hbs = statistics.median([r["intra_tag_bb_hbs"] for r in f1_l])
        f1_helix = statistics.median([r["helix_res_count"] for r in f1_l])
        f1_plddt = statistics.median([r["tag_ca_plddt"] for r in f1_l])
        f1_pass = bool(
            f1_med_rmsd <= 1.8
            and f1_best_rmsd <= 1.5
            and f1_dnc <= 6.0
            and f1_hbs >= 4.0
            and f1_helix == 0.0
            and f1_plddt >= 62.0
        )

        f2_max_ipsae = max([r["ipsae"] for r in f2_l])
        f2_max_iptm = max([r["iptm"] for r in f2_l])
        f2_pass = bool(f2_max_ipsae < 0.20 and f2_max_iptm < 0.30)

        all_pass = gfp_pass and f1_pass and f2_pass
        row = {
            "template_id": tid,
            "tag_seq": tmpl["tag_seq"],
            "gfp_med_tag_rmsd_A": round(gfp_rmsd, 3),
            "gfp_med_d_nc_A": round(gfp_dnc, 3),
            "gfp_med_bb_hbs": round(gfp_hbs, 2),
            "gfp_med_dssp_e_pct": round(gfp_epct, 1),
            "gfp_med_ladder_res": round(gfp_lad, 1),
            "gfp_med_tag_plddt": round(gfp_plddt, 2),
            "gfp_med_host_rmsd_A": round(gfp_host_rmsd, 3),
            "gfp_med_core_host_rmsd_A": round(gfp_core_host_rmsd, 3),
            "gfp_med_intra_tag_pae": round(gfp_intra_pae, 3),
            "gfp_pass": int(gfp_pass),
            "free1x_med_rmsd_A": round(f1_med_rmsd, 3),
            "free1x_best_rmsd_A": round(f1_best_rmsd, 3),
            "free1x_med_d_nc_A": round(f1_dnc, 3),
            "free1x_med_bb_hbs": round(f1_hbs, 2),
            "free1x_med_helix": round(f1_helix, 1),
            "free1x_med_plddt": round(f1_plddt, 2),
            "free1x_pass": int(f1_pass),
            "free2x_max_ipsae": round(f2_max_ipsae, 4),
            "free2x_max_iptm": round(f2_max_iptm, 4),
            "free2x_pass": int(f2_pass),
            "step0_all_pass": int(all_pass),
        }
        summary_rows.append(row)
        if all_pass:
            score = gfp_plddt - 10.0 * f1_med_rmsd
            passers.append((score, row, tmpl))

    _write_tsv(out_root / "step0_af3_summary.tsv", summary_rows)
    print("[Step 0 AF3 Summary]", json.dumps(summary_rows, indent=2), flush=True)

    if not passers:
        (out_root / "step0_af3_gate.json").write_text(json.dumps({"passed": False, "rows": summary_rows}, indent=2) + "\n")
        print("[Step 0 FAIL] 0/3 candidates passed all 3 AF3 self-consistency modes!", flush=True)
        return 2

    passers.sort(key=lambda x: x[0], reverse=True)
    _, win_row, win_tmpl = passers[0]
    (out_root / "targets" / "h_win_manifest.json").write_text(json.dumps(win_tmpl, indent=2) + "\n")
    (out_root / "step0_af3_gate.json").write_text(
        json.dumps({"passed": True, "h_win": win_row["template_id"], "rows": summary_rows}, indent=2) + "\n"
    )
    (out_root / ".done_wave4b_step0").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} h_win={win_row['template_id']} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Step 0 PASS] Locked H_win={win_row['template_id']} ({win_tmpl['tag_seq']})", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/targets_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42"))
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=DEFAULT_JAX_CACHE)
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_step0_af3_gate(args.targets_manifest, args.out_root, args.msa_root, args.jax_cache_dir, args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
