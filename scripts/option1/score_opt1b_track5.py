#!/usr/bin/env python3
"""
Option 1 — PART B Scorer & Neon Dry-Test #3 (Track-5 Linear Backups t5_r9..t5_r22).

Implements:
  - Tier-1 AF3 Triage (holo, apo1x, apo2x; dry-triad rASA, rigid-Tag clashes, autoinhibitory beta-zip trap,
    apo2x domain-swap gate, hydrophobic patch & FTO blacklist gates)
  - Real-Artifact Calibration Dry Test B.3 #3 on t5_r8_A0A016QLI0_478 (PASS) vs t5_r2_A0A016QLI0_593 (FAIL)
  - Tier-2 5-Host (sfGFP_Nterm, sfGFP_Cterm, sfGFP_LoopA, HaloTag7SS, 1HZH_HC_C) + Exit/Cys + single-Cys check
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5C_DIR),
    str(WAVE4C_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_opt1b_track5_inputs import DEFAULT_OUT_ROOT, _resolve_summary_track5_tsv  # noqa: E402
from common_wave4c import DEFAULT_CAL_JSON, MTGASE_PREP_PYTHON  # noqa: E402
from common_wave5c import compute_flank_aligned_host_metrics_v5c, score_af3_loop_v5c  # noqa: E402
from run_af3_controls_r2 import (  # noqa: E402
    _get_res_atom_coords,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
)
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    MAX_ASA,
    THREE_TO_ONE,
    compute_charge_and_pi,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import compute_bounded_interface_and_apo, compute_fast_atom_sasa  # noqa: E402


def _eval_track5_triad(
    cs: Dict[str, List[Dict[str, Any]]],
    lys_pos: Tuple[str, int],
    asx_pos: Tuple[str, int],
    glu_pos: Tuple[str, int],
) -> Dict[str, Any]:
    kz = _get_res_atom_coords(cs, lys_pos[0], lys_pos[1], ["NZ"])
    cg = _get_res_atom_coords(cs, asx_pos[0], asx_pos[1], ["CG"])
    ao = [_get_res_atom_coords(cs, asx_pos[0], asx_pos[1], [an]) for an in ("OD1", "ND2", "OD2")]
    eo = [_get_res_atom_coords(cs, glu_pos[0], glu_pos[1], [an]) for an in ("OD1", "OD2", "OE1", "OE2")]
    ao_pts = [x for x in ao if x is not None]
    eo_pts = [x for x in eo if x is not None]

    d_ka = float(np.linalg.norm(kz - cg)) if (kz is not None and cg is not None) else float("nan")
    d_ea = min((float(np.linalg.norm(e - a)) for e in eo_pts for a in ao_pts), default=float("nan"))
    d_ek = min((float(np.linalg.norm(e - kz)) for e in eo_pts), default=float("nan")) if kz is not None else float("nan")
    ok = bool(
        math.isfinite(d_ka) and d_ka <= 4.0
        and math.isfinite(d_ea) and d_ea <= 3.8
        and math.isfinite(d_ek) and d_ek <= 4.2
    )
    return {"d_lys_asx_A": d_ka, "d_glu_asx_A": d_ea, "d_glu_lys_A": d_ek, "triad_pass": ok}


def _apo_closure_trap_metrics(best_holo_cif: Path, apo_cifs: Sequence[Path]) -> Tuple[float, int]:
    """Compute median rigid-Tag bb clashes (< 2.5 A) and max new cross-cleft HBs in apo1x."""
    if not best_holo_cif.exists() or not apo_cifs:
        return 999.0, 99

    holo_cs = parse_mmcif_chains(best_holo_cif)
    if "A" not in holo_cs or "B" not in holo_cs:
        return 999.0, 99
    h_ca = _extract_chain_ca(holo_cs, "A")
    t_bb = np.asarray(
        [res["atoms"][an][0] for res in holo_cs["B"] for an in ("N", "CA", "C", "O") if an in res["atoms"]],
        dtype=float,
    )
    t_all = np.asarray(
        [xyz for res in holo_cs["B"] for _, (xyz, el) in res["atoms"].items() if el != "H"],
        dtype=float,
    )

    # Cleft residues in holo within 6.0 A of Tag
    cleft_idxs: List[int] = []
    for idx_1, res in enumerate(holo_cs["A"], 1):
        pts = np.asarray([xyz for _, (xyz, el) in res["atoms"].items() if el != "H"], dtype=float)
        if len(pts) and float(np.linalg.norm(pts[:, None, :] - t_all[None, :, :], axis=-1).min()) <= 6.0:
            cleft_idxs.append(idx_1)

    holo_far_pairs: List[Tuple[int, int]] = []
    for i_idx, r1 in enumerate(cleft_idxs):
        for r2 in cleft_idxs[i_idx + 1:]:
            if r2 - r1 < 4:
                continue
            a1, a2 = holo_cs["A"][r1 - 1]["atoms"], holo_cs["A"][r2 - 1]["atoms"]
            if "CA" in a1 and "CA" in a2 and float(np.linalg.norm(a1["CA"][0] - a2["CA"][0])) >= 7.0:
                holo_far_pairs.append((r1, r2))

    clashes_list: List[int] = []
    max_new_hbs = 0
    for acif in apo_cifs:
        acs = parse_mmcif_chains(acif)
        if "A" not in acs or len(acs["A"]) != len(holo_cs["A"]):
            continue
        a_ca = _extract_chain_ca(acs, "A")
        p_mean = a_ca.mean(axis=0)
        q_mean = h_ca.mean(axis=0)
        pc, qc = a_ca - p_mean, h_ca - q_mean
        u, _, vt = np.linalg.svd(pc.T @ qc)
        rot = vt.T @ u.T
        if np.linalg.det(rot) < 0:
            vt[-1, :] *= -1.0
            rot = vt.T @ u.T

        a_hvy = np.asarray(
            [(xyz - p_mean) @ rot.T + q_mean for res in acs["A"] for _, (xyz, el) in res["atoms"].items() if el != "H"],
            dtype=float,
        )
        n_cl = int(np.sum(np.linalg.norm(a_hvy[:, None, :] - t_bb[None, :, :], axis=-1).min(axis=1) < 2.5))
        clashes_list.append(n_cl)

        new_hbs = 0
        for r1, r2 in holo_far_pairs:
            a1, a2 = acs["A"][r1 - 1]["atoms"], acs["A"][r2 - 1]["atoms"]
            if {"N", "O"}.issubset(a1) and {"N", "O"}.issubset(a2):
                d_no = min(float(np.linalg.norm(a1["N"][0] - a2["O"][0])), float(np.linalg.norm(a1["O"][0] - a2["N"][0])))
                d_ca = float(np.linalg.norm(a1["CA"][0] - a2["CA"][0]))
                if d_no <= 3.5 and d_ca <= 5.8:
                    new_hbs += 1
        max_new_hbs = max(max_new_hbs, new_hbs)

    med_clashes = float(statistics.median(clashes_list)) if clashes_list else 999.0
    return round(med_clashes, 2), max_new_hbs


def eval_track5_candidate_tier1(
    item: Dict[str, Any],
    holo_dir: Path,
    apo_dir: Path,
    apo2x_dir: Path,
) -> Dict[str, Any]:
    sid = item["short_id"]
    lys_pos = tuple(item["lys"])
    asx_pos = tuple(item["asx"])
    glu_pos = tuple(item["glu"])

    # 1. Holo
    holo_models: List[Dict[str, Any]] = []
    if holo_dir.exists():
        for s_lbl, sdir in find_sample_dirs(holo_dir):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0)
            cs = parse_mmcif_chains(cif_f)
            tri = _eval_track5_triad(cs, lys_pos, asx_pos, glu_pos)  # type: ignore[arg-type]
            holo_models.append({
                "sample": s_lbl,
                "ranking_score": float(sc.get("ranking_score", 0.0)),
                "ptm": float(sc.get("ptm", 0.0)),
                "iptm": float(sc.get("iptm", 0.0) or 0.0),
                "ipsae": ipsae,
                "cif_path": str(cif_f),
                **tri,
            })

    best_holo = max(holo_models, key=lambda m: m["ranking_score"]) if holo_models else None
    holo_max_ip = max((m["ipsae"] for m in holo_models), default=0.0)
    holo_max_iptm = max((m["iptm"] for m in holo_models), default=0.0)
    holo_med_iptm = statistics.median(m["iptm"] for m in holo_models) if holo_models else 0.0
    n_triad_pass = sum(1 for m in holo_models if m["triad_pass"])
    min_dka = min((m["d_lys_asx_A"] for m in holo_models if math.isfinite(m["d_lys_asx_A"])), default=99.0)

    # Dry-triad rASA + largest hydrophobic patch on best holo
    mean_triad_rasa = 1.0
    max_hyd_patch = 999.0
    if best_holo and Path(best_holo["cif_path"]).exists():
        atoms = parse_structure_atoms(Path(best_holo["cif_path"]))
        iface = compute_bounded_interface_and_apo(atoms, "A", "B")
        max_hyd_patch = float(iface["max_apo_hyd_patch_A2"])
        nonhet = [a for a in atoms if not a["is_het"]]
        sa_all = compute_fast_atom_sasa(nonhet)
        rasas = []
        for ch_id, ridx in (lys_pos, asx_pos, glu_pos):
            rs = sum(float(s) for a, s in zip(nonhet, sa_all) if a["chain"] == ch_id and int(a["resseq"]) == int(ridx))
            aa = next((THREE_TO_ONE[a["resname"]] for a in nonhet if a["chain"] == ch_id and int(a["resseq"]) == int(ridx)), "A")
            rasas.append(rs / MAX_ASA.get(aa, 180.0))
        mean_triad_rasa = sum(rasas) / len(rasas)

    # 2. Apo1x
    apo_ptms: List[float] = []
    apo_plddts: List[float] = []
    apo_cifs: List[Path] = []
    if apo_dir.exists():
        for _, sdir in find_sample_dirs(apo_dir):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            apo_ptms.append(float(json.loads(sum_f.read_text()).get("ptm", 0.0)))
            apo_plddts.append(float(np.mean(np.asarray(json.loads(conf_f.read_text())["atom_plddts"], dtype=float))))
            apo_cifs.append(cif_f)
    apo_med_ptm = statistics.median(apo_ptms) if apo_ptms else 0.0
    apo_med_plddt = statistics.median(apo_plddts) if apo_plddts else 0.0

    med_clashes, max_new_hbs = (
        _apo_closure_trap_metrics(Path(best_holo["cif_path"]), apo_cifs)
        if best_holo and apo_cifs
        else (999.0, 99)
    )

    # 3. Apo2x
    apo2_ipsaes: List[float] = []
    apo2_iptms: List[float] = []
    if apo2x_dir.exists():
        for _, sdir in find_sample_dirs(apo2x_dir):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            if not (sum_f and conf_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            apo2_ipsaes.append(compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0))
            apo2_iptms.append(float(sc.get("iptm", 0.0) or 0.0))
    apo2_max_ip = max(apo2_ipsaes, default=99.0)
    apo2_med_iptm = statistics.median(apo2_iptms) if apo2_iptms else 99.0
    apo2_max_iptm = max(apo2_iptms, default=99.0)

    c_seq = item["catcher_seq"]
    t_seq = item["tag_seq"]
    _, pI_calc = compute_charge_and_pi(c_seq)
    blk_c = max(needleman_wunsch_identity(c_seq, b) for b in BLACKLIST_CATCHERS.values())
    blk_t = max(needleman_wunsch_identity(t_seq, b) for b in BLACKLIST_TAGS.values())
    cys_ok = ("C" not in c_seq) and ("C" not in t_seq)
    fto_ok = (blk_c < 0.30) and (blk_t <= 0.35)
    pi_ok = 4.1 <= pI_calc <= 5.5

    tier1_pass = bool(
        len(holo_models) >= 10
        and holo_max_ip >= 0.70
        and holo_max_iptm >= 0.75
        and n_triad_pass >= 8
        and apo_med_ptm >= 0.80
        and apo_med_plddt >= 85.0
        and med_clashes <= 15.0
        and max_new_hbs < 4
        and apo2_max_ip < 0.30
        and apo2_med_iptm < 0.25
        and mean_triad_rasa <= 0.10
        and max_hyd_patch <= 350.0
        and cys_ok
        and pi_ok
        and fto_ok
    )
    tier1_strict_pass = bool(tier1_pass and holo_max_ip >= 0.72 and apo2_max_iptm < 0.25)

    return {
        "short_id": sid,
        "L_c": len(c_seq),
        "L_t": len(t_seq),
        "holo_n": len(holo_models),
        "holo_max_ipsae": round(holo_max_ip, 4),
        "holo_med_iptm": round(holo_med_iptm, 4),
        "holo_max_iptm": round(holo_max_iptm, 4),
        "holo_n_triad_pass": n_triad_pass,
        "holo_min_d_nz_cg_A": round(min_dka, 3),
        "holo_mean_triad_rasa": round(mean_triad_rasa, 4),
        "holo_max_hyd_patch_A2": round(max_hyd_patch, 2),
        "apo1x_med_ptm": round(apo_med_ptm, 4),
        "apo1x_med_plddt": round(apo_med_plddt, 2),
        "apo1x_med_tag_clashes": med_clashes,
        "apo1x_max_new_cleft_hbs": max_new_hbs,
        "apo2x_max_ipsae": round(apo2_max_ip, 4),
        "apo2x_med_iptm": round(apo2_med_iptm, 4),
        "apo2x_max_iptm": round(apo2_max_iptm, 4),
        "pI": round(pI_calc, 2),
        "max_blacklist_catcher_id": round(blk_c, 4),
        "max_blacklist_tag_id": round(blk_t, 4),
        "fto_ok": int(fto_ok),
        "tier1_pass": int(tier1_pass),
        "tier1_strict_pass": int(tier1_strict_pass),
        "best_holo_cif": best_holo["cif_path"] if best_holo else "",
    }


def run_dry_test_3(out_root: Path) -> Dict[str, Any]:
    """Neon Dry Test B.3 #3: Real-artifact calibration on t5_r8 (PASS) vs t5_r2 (FAIL)."""
    sum_tsv = _resolve_summary_track5_tsv()
    with sum_tsv.open(newline="") as fh:
        sum_rows = list(csv.DictReader(fh, delimiter="\t"))
    assert len(sum_rows) > 0, f"Empty {sum_tsv}"

    man_p = Path("<DATA_ROOT>/peptide_tag/r2_track5_af3/track5_top8_manifest.json")
    preds_root = Path("<DATA_ROOT>/peptide_tag/r2_track5_af3/preds")
    man = {r["short_id"]: r for r in json.loads(man_p.read_text())}

    r8_eval = eval_track5_candidate_tier1(
        man["t5_r8_A0A016QLI0_478"],
        preds_root / "t5_r8_A0A016QLI0_478_holo",
        preds_root / "t5_r8_A0A016QLI0_478_apo",
        preds_root / "t5_r8_A0A016QLI0_478_apo2x",
    )
    r2_eval = eval_track5_candidate_tier1(
        man["t5_r2_A0A016QLI0_593"],
        preds_root / "t5_r2_A0A016QLI0_593_holo",
        preds_root / "t5_r2_A0A016QLI0_593_apo",
        preds_root / "t5_r2_A0A016QLI0_593_apo2x",
    )

    assert r8_eval["tier1_pass"] == 1, f"Expected t5_r8 to PASS Tier 1, got {r8_eval}"
    assert r8_eval["holo_min_d_nz_cg_A"] <= 3.5, f"Expected t5_r8 d_NZ_CG <= 3.5, got {r8_eval['holo_min_d_nz_cg_A']}"
    assert r8_eval["apo1x_med_ptm"] >= 0.87
    assert r8_eval["apo2x_med_iptm"] <= 0.20

    assert r2_eval["tier1_pass"] == 0, f"Expected t5_r2 to FAIL Tier 1, got {r2_eval}"
    assert r2_eval["holo_med_iptm"] <= 0.35
    assert r2_eval["apo2x_med_iptm"] >= 0.35

    rep = {
        "dry_test": "PartB_DryTest_3_t5r8_vs_t5r2_Calibration",
        "status": "PASS",
        "summary_track5_af3_rows": len(sum_rows),
        "t5_r8_A0A016QLI0_478": r8_eval,
        "t5_r2_A0A016QLI0_593": r2_eval,
    }
    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "dry_test_b3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def score_tier1(out_root: Path, max_tier2: int = 6) -> List[Dict[str, Any]]:
    manifest = json.loads((out_root / "opt1b_manifest.json").read_text())
    preds_dir = out_root / "tier1_af3" / "preds"
    rows: List[Dict[str, Any]] = []
    passers: List[Dict[str, Any]] = []
    for item in manifest:
        sid = item["short_id"]
        ev = eval_track5_candidate_tier1(
            item, preds_dir / f"{sid}_holo", preds_dir / f"{sid}_apo1x", preds_dir / f"{sid}_apo2x"
        )
        merged = {**item, **ev}
        rows.append(merged)
        if ev["tier1_pass"] == 1:
            passers.append(merged)

    _write_tsv(out_root / "tier1_summary.tsv", rows)
    passers.sort(
        key=lambda r: (
            -r["tier1_strict_pass"],
            r["holo_mean_triad_rasa"],
            r["apo2x_med_iptm"],
            -r["holo_max_ipsae"],
        )
    )
    selected = passers[:max_tier2]
    (out_root / "tier1_winners.json").write_text(json.dumps(selected, indent=2) + "\n")
    (out_root / ".done_opt1b_tier1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(rows)} passers={len(passers)} promoted={len(selected)}\n"
    )
    print(f"[Opt1B Tier-1] total={len(rows)} passers={len(passers)} promoted={len(selected)}", flush=True)
    return selected


def score_tier2_hosts_and_cys(out_root: Path) -> None:
    winners = json.loads((out_root / "tier1_winners.json").read_text())
    t2_root = out_root / "tier2_af3"
    jobs = json.loads((t2_root / "tier2_jobs_meta.json").read_text()) if (t2_root / "tier2_jobs_meta.json").exists() else []
    if not winners or not jobs:
        (out_root / "tier2_exit_cys.json").write_text("[]\n")
        (out_root / ".done_opt1b_tier2_exit_cys").write_text("DONE empty=0\n")
        return

    pred_dir = t2_root / "preds"
    host_ref_cache: Dict[str, Any] = {}
    by_dm: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)

    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for s_lbl, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            cs = parse_mmcif_chains(cif_f)
            lpad = tuple(job.get("linker_pad", (5, 5)))
            hm = compute_flank_aligned_host_metrics_v5c(
                cs, job["host"], job["host_chain"], job["catcher_chain"], tuple(job["insert_range"]), lpad, host_ref_cache  # type: ignore[arg-type]
            )
            lm = score_af3_loop_v5c(
                conf_f, cif_f, host=job["host"], host_chain=job["host_chain"], catcher_chain=job["catcher_chain"],
                tag_range_1based=tuple(job["insert_range"]), linker_pad=lpad, cal_json=DEFAULT_CAL_JSON,  # type: ignore[arg-type]
            )
            by_dm[(job["design_id"], job["eval_mode"])].append({**hm, **lm, "sample": s_lbl})

    exit_manifest = []
    for w in winners:
        sid = w["short_id"]
        exit_manifest.append({
            "id": sid,
            "catcher_chain": "A",
            "tag_chain": "B",
            "holo_path": str(out_root / "tier1_af3" / "preds" / f"{sid}_holo"),
            "apo_path": str(out_root / "tier1_af3" / "preds" / f"{sid}_apo1x"),
            "af3_chimeric_loop_status": "PASS",
            "af3_loop_0clash": True,
            "triad": {
                "lys": ["B", int(w["k_in_tag"])],
                "asx": ["A", int(w["n_in_cat"])],
                "acid_base": ["A", int(w["e_in_cat"])],
            },
        })
    ec_json = out_root / "tier2_exit_cys.json"
    ec_man = t2_root / "exit_cys_manifest.json"
    ec_man.write_text(json.dumps(exit_manifest, indent=2) + "\n")
    subprocess.run(
        [str(MTGASE_PREP_PYTHON), str(WAVE4_DIR / "score_universal_exit_and_cys.py"),
         "--input-manifest", str(ec_man),
         "--out-tsv", str(out_root / "tier2_exit_cys.tsv"),
         "--out-json", str(ec_json),
         "--max-rigid-graze-nch", "2"],
        check=True,
    )
    (t2_root / "tier2_host_metrics.json").write_text(json.dumps({f"{k[0]}__{k[1]}": v for k, v in by_dm.items()}, indent=2) + "\n")
    (out_root / ".done_opt1b_tier2_exit_cys").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n"
    )


def score_tier2_final(out_root: Path) -> None:
    winners = json.loads((out_root / "tier1_winners.json").read_text()) if (out_root / "tier1_winners.json").exists() else []
    t2_root = out_root / "tier2_af3"
    cys_root = out_root / "tier2_cys_af3"
    if not winners:
        (out_root / "opt1b_final_winners.json").write_text("[]\n")
        (out_root / ".done_opt1b_tier2").write_text("DONE empty=0\n")
        return

    host_metrics = json.loads((t2_root / "tier2_host_metrics.json").read_text()) if (t2_root / "tier2_host_metrics.json").exists() else {}
    ec_map = {r["id"]: r for r in json.loads((out_root / "tier2_exit_cys.json").read_text())} if (out_root / "tier2_exit_cys.json").exists() else {}
    cys_jobs = json.loads((cys_root / "tier2_cys_jobs_meta.json").read_text()) if (cys_root / "tier2_cys_jobs_meta.json").exists() else []

    by_cys: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    for job in cys_jobs:
        job_out = cys_root / "preds" / job["job_id"]
        if not job_out.exists():
            continue
        for _, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0) if len(set(cf["token_chain_ids"])) >= 2 else 0.0
            tri_ok = _eval_track5_triad(parse_mmcif_chains(cif_f), tuple(job["lys"]), tuple(job["asx"]), tuple(job["glu"]))["triad_pass"] if job["eval_mode"] == "holo" else False  # type: ignore[arg-type]
            by_cys[(job["wt_design_id"], job["eval_mode"])].append({
                "ipsae": ipsae,
                "iptm": float(sc.get("iptm", 0.0) or 0.0),
                "triad_pass": tri_ok,
            })

    rows: List[Dict[str, Any]] = []
    final_winners: List[Dict[str, Any]] = []
    for w in winners:
        sid = w["short_id"]
        def _hm(mode: str, floor: float) -> Tuple[bool, float, int]:
            lst = host_metrics.get(f"{sid}__{mode}", [])
            ok = [r for r in lst if r.get("ipsae_tag", 0.0) >= floor and r.get("ipsae_nontag_cargo", 99.0) <= 0.10 and r.get("heavy_clashes_lt2p2A", -1) == 0]
            max_ip = max((r.get("ipsae_tag", 0.0) for r in lst), default=0.0)
            min_cl = min((r.get("heavy_clashes_lt2p2A", 99) for r in lst if r.get("heavy_clashes_lt2p2A", -1) >= 0), default=99)
            return bool(ok), round(max_ip, 4), min_cl

        ok_n, ip_n, cl_n = _hm("sfGFP_Nterm", 0.60)
        ok_c, ip_c, cl_c = _hm("sfGFP_Cterm", 0.60)
        ok_la, ip_la, cl_la = _hm("sfGFP_LoopA", 0.45)
        ok_ha, ip_ha, cl_ha = _hm("HaloTag7SS", 0.60)
        ok_hc, ip_hc, cl_hc = _hm("1HZH_HC_C", 0.55)

        ec = ec_map.get(sid, {})
        cys_tier = ec.get("cys_top1_tier", "NONE")
        ch_l = by_cys.get((sid, "holo"), [])
        ca2_l = by_cys.get((sid, "apo2x"), [])
        cys_h_ip = max((r["ipsae"] for r in ch_l), default=0.0)
        cys_a2_ip = max((r["ipsae"] for r in ca2_l), default=99.0)
        cys_a2_iptm = max((r["iptm"] for r in ca2_l), default=99.0)

        t2_pass = bool(
            ok_n and ok_c and ok_hc
            and cys_tier in ("GOLD_RK", "SILVER_RK")
            and cys_h_ip >= 0.65 and cys_a2_ip < 0.30 and cys_a2_iptm < 0.25
        )
        rec = {
            "short_id": sid,
            "sfgfp_nterm_ipsae": ip_n, "sfgfp_nterm_clash": cl_n,
            "sfgfp_cterm_ipsae": ip_c, "sfgfp_cterm_clash": cl_c,
            "sfgfp_loopA_ipsae": ip_la, "sfgfp_loopA_clash": cl_la,
            "halo_ipsae": ip_ha, "halo_clash": cl_ha,
            "igg_hcc_ipsae": ip_hc, "igg_hcc_clash": cl_hc,
            "cys_top1_res": ec.get("cys_top1_res", ""),
            "cys_top1_tier": cys_tier,
            "cys_n_gold_rk": int(ec.get("cys_n_gold_rk", 0)) if ec else 0,
            "cys_holo_max_ipsae": round(cys_h_ip, 4),
            "cys_apo2x_max_ipsae": round(cys_a2_ip, 4),
            "cys_apo2x_max_iptm": round(cys_a2_iptm, 4),
            "tier2_pass": int(t2_pass),
        }
        rows.append(rec)
        if t2_pass:
            final_winners.append({**w, **rec})

    _write_tsv(out_root / "tier2_summary.tsv", rows)
    (out_root / "opt1b_final_winners.json").write_text(json.dumps(final_winners, indent=2) + "\n")
    (out_root / ".done_opt1b_tier2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} final_winners={len(final_winners)}\n"
    )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--stage", choices=["tier1", "tier2_exit_cys", "tier2_final"], default="tier1")
    ap.add_argument("--max-tier2", type=int, default=6)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    if args.dry_test:
        rep = run_dry_test_3(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0
    if args.stage == "tier1":
        score_tier1(args.out_root, max_tier2=args.max_tier2)
        return 0
    if args.stage == "tier2_exit_cys":
        score_tier2_hosts_and_cys(args.out_root)
        return 0
    if args.stage == "tier2_final":
        score_tier2_final(args.out_root)
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
