#!/usr/bin/env python3
"""
P2 Final Pre-Wet-Lab Verification (BCO-14B-3 & BCO-14B-4):
  1. Dimeric 1HZH Fc (Chain A tagged WT_1HZH_FC_217 + Chain B untagged WT_1HZH_FC_217 + Chain C Catcher)
     across Top-6 leads x {CH3_S428 (5aa GGGGS), HC_C (10aa (GGGGS)2)} = 12 AF3 jobs (1 seed x 5 samples).
     Scores per-sample joint pass: (A+B -> 1HZH H+K) Fc dimer CA RMSD <= 2.5 A, direct clashes <2.2 A
     against BOTH Chain A (non-tag/linker) AND Chain B == 0, Kabsch 1HZH N297 glycan clashes == 0,
     dCDR >= 10.0 A, dFcRn >= 10.0 A, ipSAE_tag >= 0.45, ipSAE_nontag <= 0.10.
  2. Single-Cys AF3 WT-vs-Cys Verification (holo + apo1x + apo2x, 1 seed x 5 samples = 24 jobs):
     - D37C on mpnn3_E86_Q91_T2, res1_T86_E91_T2, res3_E86_Q91_T2, bb08_s1_T_std_2
     - E53C (#1 GOLD_RK) & E56C (#2 GOLD_RK) on tB_B2_s3_T_inv_2_v04
     - S50C & E60C on t5_r8_A0A016QLI0_478
"""

from __future__ import annotations

import argparse
import json
import math
import shutil
import statistics
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4C_DIR), str(WAVE2B_DIR), str(R2_CAL_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import DEFAULT_CAL_JSON, DEFAULT_JAX_CACHE, DEFAULT_MSA_CACHE, _map_triad_for_mode, _map_triad_positions  # noqa: E402
from common_wave5c import (  # noqa: E402
    DEFAULT_1HZH_PDB,
    GLYCAN_RESNAMES,
    WAVE5C_MSA_CACHE,
    WT_1HZH_FC_217,
    prepare_wt_host_msas_v5c,
)
from run_af3_controls_r2 import (  # noqa: E402
    AA3TO1,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
    seq_sha12,
)
from run_af3_pilot40_validation import (  # noqa: E402
    _extract_chain_ca,
    kabsch_ca_rmsd,
    parse_design_pdb,
    run_pending_inference,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    _nw_align_pairs,
    build_chimeric_a3m,
    compute_core_rg_and_plddt,
    compute_two_chain_bsa,
    parse_cif_atom_plddt_by_residue,
)
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402

TOP6_IGG_LEADS = (
    "w5c_arm2B_s1_mpnn3_E86_Q91_T2",
    "w5c_arm2B_s1_res1_T86_E91_T2",
    "w5c_arm2B_s1_res3_E86_Q91_T2",
    "tA2_v43_L106_340x__bb08_s1_T_std_2",
    "tB_B2_s3_T_inv_2_v04",
    "t0_v43_L106_340x__bb08__surfMPNN_v2_s01",
)

# (design_id, 1based_pos, expected_wt_aa, mut_label)
CYS_MUTATION_SPECS = (
    ("w5c_arm2B_s1_mpnn3_E86_Q91_T2", 37, "D", "D37C"),
    ("w5c_arm2B_s1_res1_T86_E91_T2", 37, "D", "D37C"),
    ("w5c_arm2B_s1_res3_E86_Q91_T2", 37, "D", "D37C"),
    ("tA2_v43_L106_340x__bb08_s1_T_std_2", 37, "D", "D37C"),
    ("tB_B2_s3_T_inv_2_v04", 53, "E", "E53C"),
    ("tB_B2_s3_T_inv_2_v04", 56, "E", "E56C"),
    ("t5_r8_A0A016QLI0_478", 50, "S", "S50C"),
    ("t5_r8_A0A016QLI0_478", 60, "E", "E60C"),
)

DEFAULT_ARM1_MANIFEST = Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/arm1_manifest.json")
DEFAULT_TRACK5_MANIFEST = Path("<DATA_ROOT>/peptide_tag/r2_track5_af3/track5_top8_manifest.json")
DEFAULT_ARM1_PREDS = Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds")
DEFAULT_TRACK5_PREDS = Path("<DATA_ROOT>/peptide_tag/r2_track5_af3/preds")


def _load_designs_by_id(arm1_manifest: Path, track5_manifest: Path) -> Dict[str, Dict[str, Any]]:
    by_id: Dict[str, Dict[str, Any]] = {}
    for rec in json.loads(arm1_manifest.read_text()):
        did = str(rec["design_id"])
        ab_path = Path(rec.get("ab_pdb") or rec.get("pdb_path") or rec["file"])
        parsed = parse_design_pdb(ab_path)
        lys_pos, asx_pos, glu_pos, _ = _map_triad_positions(rec, parsed)
        rec = dict(rec)
        rec["catcher_seq"] = parsed["catcher_seq"]
        rec["tag_seq"] = parsed["tag_seq"]
        rec["catcher_ca"] = parsed["catcher_ca"]
        rec["lys_pos"] = lys_pos
        rec["asx_pos"] = asx_pos
        rec["glu_pos"] = glu_pos
        rec["wt_pred_dir"] = DEFAULT_ARM1_PREDS
        by_id[did] = rec

    if track5_manifest.exists():
        for rec in json.loads(track5_manifest.read_text()):
            sid = str(rec["short_id"])
            if sid != "t5_r8_A0A016QLI0_478":
                continue
            r = dict(rec)
            r["design_id"] = sid
            r["chemistry"] = "TI_ASN_5H"
            r["lys_pos"] = ("tag" if rec["lys"][0] == "B" else "catcher", int(rec["lys"][1]))
            r["asx_pos"] = ("tag" if rec["asx"][0] == "B" else "catcher", int(rec["asx"][1]))
            r["glu_pos"] = ("tag" if rec["glu"][0] == "B" else "catcher", int(rec["glu"][1]))
            r["wt_pred_dir"] = DEFAULT_TRACK5_PREDS
            by_id[sid] = r
    return by_id


def _load_1hzh_dimer_reference(pdb_path: Path = DEFAULT_1HZH_PDB) -> Dict[str, Any]:
    """Load 1HZH.pdb Chain H (244..478, 217 aa) + Chain K (244..475, 214 aa) + CDR/FcRn/glycan pts."""
    st = PDBParser(QUIET=True).get_structure("1hzh", str(pdb_path))[0]
    h_chars: List[str] = []
    h_ca: List[np.ndarray] = []
    k_chars: List[str] = []
    k_ca: List[np.ndarray] = []
    cdr_pts: List[np.ndarray] = []
    fcrn_pts: List[np.ndarray] = []
    glycan_pts: List[np.ndarray] = []

    for ch in st:
        cname = ch.id
        if cname not in ("H", "K", "L", "M", "A", "B"):
            continue
        for res in ch:
            het_flag, resnum, _ = res.id
            rname = res.resname.strip()
            is_aa = (het_flag == " ") and (rname in AA3TO1)
            is_gly = (cname in ("A", "B")) and (rname in GLYCAN_RESNAMES)
            if not (is_aa or is_gly):
                continue
            heavy = np.asarray(
                [a.get_coord() for a in res if (a.element or a.get_name()[0]).strip().upper() != "H"],
                dtype=float,
            )
            if len(heavy) == 0:
                continue
            if cname == "H" and is_aa and 244 <= int(resnum) <= 478 and "CA" in res:
                h_chars.append(AA3TO1[rname])
                h_ca.append(np.asarray(res["CA"].get_coord(), dtype=float))
            if cname == "K" and is_aa and 244 <= int(resnum) <= 475 and "CA" in res:
                k_chars.append(AA3TO1[rname])
                k_ca.append(np.asarray(res["CA"].get_coord(), dtype=float))
            if cname in ("H", "K") and is_aa:
                if (31 <= resnum <= 35) or (50 <= resnum <= 65) or (95 <= resnum <= 102):
                    cdr_pts.append(heavy)
                if (265 <= resnum <= 269) or (329 <= resnum <= 333) or (462 <= resnum <= 467):
                    fcrn_pts.append(heavy)
            elif cname in ("L", "M") and is_aa:
                if (24 <= resnum <= 34) or (50 <= resnum <= 56) or (89 <= resnum <= 97):
                    cdr_pts.append(heavy)
            if is_gly:
                glycan_pts.append(heavy)

    h_seq = "".join(h_chars)
    k_seq = "".join(k_chars)
    assert len(h_seq) == 217 and len(k_seq) == 214, f"Unexpected 1HZH Fc lengths: H={len(h_seq)}, K={len(k_seq)}"
    return {
        "h_seq": h_seq,
        "h_ca": np.asarray(h_ca, dtype=float),
        "k_seq": k_seq,
        "k_ca": np.asarray(k_ca, dtype=float),
        "cdr_xyz": np.vstack(cdr_pts),
        "fcrn_xyz": np.vstack(fcrn_pts),
        "glycan_xyz": np.vstack(glycan_pts),
    }


def _compute_triad_any_acid(
    chains_struct: Dict[str, List[Dict[str, Any]]],
    lys_pos: Tuple[str, int],
    asx_pos: Tuple[str, int],
    acid_pos: Tuple[str, int],
) -> Dict[str, Any]:
    """Triad metric scorer supporting BOTH GLU (OE1/OE2) and ASP (OD1/OD2) acid_base."""
    nan = float("nan")
    out = {
        "triad_valid": False,
        "d_lys_asx_A": nan,
        "d_glu_lys_A": nan,
        "d_glu_asx_A": nan,
        "burgi_dunitz_deg": nan,
        "n_cat_lt5A": 0,
    }

    def _res(ch: str, idx1: int) -> Optional[Dict[str, Any]]:
        rl = chains_struct.get(ch, [])
        return rl[idx1 - 1] if 1 <= idx1 <= len(rl) else None

    rk = _res(*lys_pos)
    ra = _res(*asx_pos)
    re_ = _res(*acid_pos)
    if rk is None or ra is None or re_ is None:
        return out
    kn = rk["resname"].strip().upper()
    an = ra["resname"].strip().upper()
    en = re_["resname"].strip().upper()
    if kn != "LYS" or "NZ" not in rk["atoms"]:
        return out
    if an not in ("ASP", "ASN") or "CG" not in ra["atoms"]:
        return out
    nz = rk["atoms"]["NZ"][0]
    cg = ra["atoms"]["CG"][0]
    d_ka = float(np.linalg.norm(nz - cg))
    out["d_lys_asx_A"] = d_ka
    if d_ka < 5.0:
        out["n_cat_lt5A"] = 1
    if "OD1" in ra["atoms"]:
        od1 = ra["atoms"]["OD1"][0]
        v1, v2 = nz - cg, od1 - cg
        n1, n2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if n1 > 1e-8 and n2 > 1e-8:
            out["burgi_dunitz_deg"] = float(np.degrees(np.arccos(np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0))))
    ax_names = ("OD1", "OD2") if an == "ASP" else ("OD1", "ND2")
    ax_pts = [ra["atoms"][nm][0] for nm in ax_names if nm in ra["atoms"]]
    if len(ax_pts) < 2 or en not in ("GLU", "ASP"):
        return out
    e_onames = ("OE1", "OE2") if en == "GLU" else ("OD1", "OD2")
    e_pts = [re_["atoms"][nm][0] for nm in e_onames if nm in re_["atoms"]]
    if not e_pts:
        return out
    out["d_glu_lys_A"] = min(float(np.linalg.norm(eo - nz)) for eo in e_pts)
    out["d_glu_asx_A"] = min(float(np.linalg.norm(eo - ax)) for eo in e_pts for ax in ax_pts)
    out["triad_valid"] = True
    return out


def build_p2_jobs(by_id: Dict[str, Dict[str, Any]]) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    igg_jobs: List[Dict[str, Any]] = []
    for idx, did in enumerate(TOP6_IGG_LEADS, 1):
        d = by_id[did]
        c_seq = d["catcher_seq"]
        t_seq = d["tag_seq"]
        chem = str(d.get("chemistry", "NONE"))
        lys_pos, asx_pos, glu_pos = d["lys_pos"], d["asx_pos"], d["glu_pos"]

        # 1. Dimeric 1HZH Fc CH3_S428 (5-aa GGGGS flanks)
        ch3_seq = WT_1HZH_FC_217[:170] + "GGGGS" + t_seq + "GGGGS" + WT_1HZH_FC_217[170:]
        tag_off_ch3 = 175
        igg_jobs.append({
            "job_group": "dimeric_igg",
            "design_idx": idx,
            "design_id": did,
            "chemistry": chem,
            "job_id": f"{did}__dimer_igg_ch3_s428_GGGGS",
            "eval_mode": "dimer_igg_ch3_s428_GGGGS",
            "chains": [("A", ch3_seq), ("B", WT_1HZH_FC_217), ("C", c_seq)],
            "chain_specs": [
                {"mode": "chimeric", "wt_host_seq": WT_1HZH_FC_217, "prefix_len": 170, "msa_insert_len": 10 + len(t_seq)},
                {"mode": "chimeric", "wt_host_seq": WT_1HZH_FC_217, "prefix_len": 0, "msa_insert_len": 0},
                {"mode": "single_seq"},
            ],
            "wt_host_seq": WT_1HZH_FC_217,
            "catcher_chain": "C",
            "host_chain": "A",
            "partner_chain": "B",
            "insert_range": (tag_off_ch3 + 1, tag_off_ch3 + len(t_seq)),
            "linker_pad": (5, 5),
            "lys": _map_triad_for_mode(lys_pos, "C", "A", tag_off_ch3) if chem != "NONE" else None,
            "asx": _map_triad_for_mode(asx_pos, "C", "A", tag_off_ch3) if chem != "NONE" else None,
            "glu": _map_triad_for_mode(glu_pos, "C", "A", tag_off_ch3) if chem != "NONE" else None,
            "design_ca": d["catcher_ca"],
        })

        # 2. Dimeric 1HZH Fc HC_C (10-aa (GGGGS)2 linker)
        hcc_seq = WT_1HZH_FC_217 + "GGGGSGGGGS" + t_seq
        tag_off_hcc = 227
        igg_jobs.append({
            "job_group": "dimeric_igg",
            "design_idx": idx,
            "design_id": did,
            "chemistry": chem,
            "job_id": f"{did}__dimer_igg_hc_c_10aa",
            "eval_mode": "dimer_igg_hc_c_10aa",
            "chains": [("A", hcc_seq), ("B", WT_1HZH_FC_217), ("C", c_seq)],
            "chain_specs": [
                {"mode": "chimeric", "wt_host_seq": WT_1HZH_FC_217, "prefix_len": 217, "msa_insert_len": 10 + len(t_seq)},
                {"mode": "chimeric", "wt_host_seq": WT_1HZH_FC_217, "prefix_len": 0, "msa_insert_len": 0},
                {"mode": "single_seq"},
            ],
            "wt_host_seq": WT_1HZH_FC_217,
            "catcher_chain": "C",
            "host_chain": "A",
            "partner_chain": "B",
            "insert_range": (tag_off_hcc + 1, tag_off_hcc + len(t_seq)),
            "linker_pad": (10, 0),
            "lys": _map_triad_for_mode(lys_pos, "C", "A", tag_off_hcc) if chem != "NONE" else None,
            "asx": _map_triad_for_mode(asx_pos, "C", "A", tag_off_hcc) if chem != "NONE" else None,
            "glu": _map_triad_for_mode(glu_pos, "C", "A", tag_off_hcc) if chem != "NONE" else None,
            "design_ca": d["catcher_ca"],
        })

    cys_jobs: List[Dict[str, Any]] = []
    for midx, (did, pos1, exp_wt, mut_lbl) in enumerate(CYS_MUTATION_SPECS, 1):
        d = by_id[did]
        c_wt = d["catcher_seq"]
        t_seq = d["tag_seq"]
        assert "C" not in c_wt, f"{did} WT catcher already contains Cys!"
        assert "C" not in t_seq, f"{did} WT tag already contains Cys!"
        assert 1 <= pos1 <= len(c_wt), f"{did} mut {mut_lbl} pos {pos1} out of range 1..{len(c_wt)}"
        actual_wt = c_wt[pos1 - 1]
        assert actual_wt == exp_wt, f"{did} 1-based pos {pos1} is {actual_wt!r}, expected {exp_wt!r} for {mut_lbl}!"
        c_mut = c_wt[: pos1 - 1] + "C" + c_wt[pos1:]
        assert c_mut.count("C") == 1 and len(c_mut) == len(c_wt)

        # Preserve WT MSA protocol: single_seq for de novo leads; cached WT MSA (row 0 mutated) for natural t5_r8
        is_t5_r8 = (did == "t5_r8_A0A016QLI0_478")
        c_spec = (
            {"mode": "chimeric", "wt_host_seq": c_wt, "prefix_len": 0, "msa_insert_len": 0}
            if is_t5_r8
            else {"mode": "single_seq"}
        )
        mut_id = f"{did}__{mut_lbl}"
        chem = str(d.get("chemistry", "NONE"))
        lys_pos, asx_pos, glu_pos = d["lys_pos"], d["asx_pos"], d["glu_pos"]

        common = {
            "job_group": "single_cys",
            "mut_idx": midx,
            "mut_id": mut_id,
            "wt_design_id": did,
            "mut_label": mut_lbl,
            "mut_pos_1based": pos1,
            "wt_aa": exp_wt,
            "chemistry": chem,
            "wt_catcher_seq": c_wt,
            "cys_catcher_seq": c_mut,
            "tag_seq": t_seq,
            "wt_pred_dir": str(d["wt_pred_dir"]),
            "lys_pos": lys_pos,
            "asx_pos": asx_pos,
            "glu_pos": glu_pos,
        }

        cys_jobs.append({
            **common,
            "job_id": f"{mut_id}__holo",
            "eval_mode": "holo",
            "chains": [("A", c_mut), ("B", t_seq)],
            "chain_specs": [c_spec, {"mode": "single_seq"}],
            "catcher_chain": "A",
            "lys": _map_triad_for_mode(lys_pos, "A", "B", 0),
            "asx": _map_triad_for_mode(asx_pos, "A", "B", 0),
            "glu": _map_triad_for_mode(glu_pos, "A", "B", 0),
        })
        cys_jobs.append({
            **common,
            "job_id": f"{mut_id}__apo1x",
            "eval_mode": "apo1x",
            "chains": [("A", c_mut)],
            "chain_specs": [c_spec],
            "catcher_chain": "A",
            "lys": None, "asx": None, "glu": None,
        })
        cys_jobs.append({
            **common,
            "job_id": f"{mut_id}__apo2x",
            "eval_mode": "apo2x",
            "chains": [("A", c_mut), ("B", c_mut)],
            "chain_specs": [c_spec, c_spec],
            "catcher_chain": "A",
            "lys": None, "asx": None, "glu": None,
        })

    return igg_jobs, cys_jobs


def assemble_p2_jsons(
    jobs: Sequence[Dict[str, Any]],
    wt_msas: Dict[str, str],
    assembled_dir: Path,
    seeds: Sequence[int],
) -> Dict[str, Any]:
    """Assemble AF3 v2 JSONs with per-chain chimeric/single_seq support and strict A3M column assertions."""
    assembled_dir.mkdir(parents=True, exist_ok=True)
    n_json = 0
    checked_a3ms: List[Dict[str, Any]] = []
    for job in jobs:
        sequences: List[Dict[str, Any]] = []
        for (ch_id, seq), spec in zip(job["chains"], job["chain_specs"]):
            mode = spec["mode"]
            if mode == "chimeric":
                wt_sha = seq_sha12(spec["wt_host_seq"])
                if wt_sha not in wt_msas:
                    raise KeyError(f"Missing WT MSA for sha={wt_sha} in {job['job_id']} chain {ch_id}")
                unpaired = build_chimeric_a3m(
                    wt_msas[wt_sha],
                    int(spec["prefix_len"]),
                    int(spec["msa_insert_len"]),
                    seq,
                )
                lines = unpaired.splitlines()
                assert len(lines) >= 2 and lines[0].startswith(">") and lines[1] == seq, (
                    f"Row 0 A3M query mismatch in {job['job_id']} chain {ch_id}"
                )
                # Strict A3M column count check on EVERY homolog row
                n_homologs = 0
                for li in range(2, len(lines), 2):
                    if li + 1 >= len(lines):
                        break
                    rseq = lines[li + 1].strip()
                    ncols = sum(1 for c in rseq if not c.islower())
                    if ncols != len(seq):
                        raise ValueError(
                            f"A3M column count mismatch in {job['job_id']} chain {ch_id} row {li//2}: {ncols} != {len(seq)}"
                        )
                    n_homologs += 1
                checked_a3ms.append({
                    "job_id": job["job_id"],
                    "chain": ch_id,
                    "seq_len": len(seq),
                    "n_homologs": n_homologs,
                })
            elif mode == "single_seq":
                unpaired = ""
            else:
                raise ValueError(f"Unknown chain mode {mode}")

            sequences.append({
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": unpaired,
                    "pairedMsa": "",
                    "templates": [],
                }
            })

        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": list(seeds),
            "sequences": sequences,
        }
        (assembled_dir / f"{job['job_id']}.json").write_text(json.dumps(payload) + "\n")
        n_json += 1

    return {"n_json": n_json, "n_checked_a3ms": len(checked_a3ms), "a3m_sample": checked_a3ms[:6]}


def score_dimeric_igg_jobs(
    igg_jobs: Sequence[Dict[str, Any]],
    pred_dir: Path,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    ref = _load_1hzh_dimer_reference()
    sample_rows: List[Dict[str, Any]] = []

    for job in igg_jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        ins_lo, ins_hi = job["insert_range"]
        pad_l, pad_r = job["linker_pad"]
        excl_clash_lo = ins_lo - int(pad_l)
        excl_clash_hi = ins_hi + int(pad_r)
        excl_rmsd_lo = excl_clash_lo - 2
        excl_rmsd_hi = excl_clash_hi + 2

        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            tc = np.asarray(cf["token_chain_ids"])
            tr = np.asarray(cf["token_res_ids"], dtype=int)

            c_idx = np.where(tc == "C")[0]
            t_idx = np.where((tc == "A") & (tr >= ins_lo) & (tr <= ins_hi))[0]
            ab_nontag_idx = np.where(
                ((tc == "A") & ((tr < excl_clash_lo) | (tr > excl_clash_hi))) | (tc == "B")
            )[0]

            def _dir_ipsae(src: np.ndarray, dst: np.ndarray, cutoff: float = 10.0) -> float:
                if len(src) == 0 or len(dst) == 0:
                    return 0.0
                sub = pae[np.ix_(src, dst)]
                best = 0.0
                for row in sub:
                    mask = row < cutoff
                    n_i = int(np.sum(mask))
                    if n_i == 0:
                        continue
                    d0 = max(1.0, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else 1.0
                    best = max(best, float(np.mean(1.0 / (1.0 + (row[mask] / d0) ** 2))))
                return best

            ipsae_tag = max(_dir_ipsae(c_idx, t_idx), _dir_ipsae(t_idx, c_idx))
            ipsae_nontag = max(_dir_ipsae(c_idx, ab_nontag_idx), _dir_ipsae(ab_nontag_idx, c_idx))

            chains_struct = parse_mmcif_chains(cif_f)
            c_heavy = np.asarray(
                [coord for res in chains_struct["C"] for _, (coord, elem) in res["atoms"].items() if elem != "H"],
                dtype=float,
            )
            a_nontag_heavy = np.asarray(
                [
                    coord
                    for idx_1, res in enumerate(chains_struct["A"], 1)
                    if not (excl_clash_lo <= idx_1 <= excl_clash_hi)
                    for _, (coord, elem) in res["atoms"].items()
                    if elem != "H"
                ],
                dtype=float,
            )
            b_heavy = np.asarray(
                [coord for res in chains_struct["B"] for _, (coord, elem) in res["atoms"].items() if elem != "H"],
                dtype=float,
            )

            clashes_vs_a = int(np.sum(np.linalg.norm(c_heavy[:, None, :] - a_nontag_heavy[None, :, :], axis=2) < 2.2))
            clashes_vs_b = int(np.sum(np.linalg.norm(c_heavy[:, None, :] - b_heavy[None, :, :], axis=2) < 2.2))
            clashes_ab = clashes_vs_a + clashes_vs_b

            # Joint (A+B -> 1HZH H+K) Kabsch alignment
            def _seq_ca(res_list: List[Dict[str, Any]], excl: Optional[Tuple[int, int]] = None) -> Tuple[str, np.ndarray, List[int]]:
                chars, cas, idxs = [], [], []
                for idx_1, res in enumerate(res_list, 1):
                    if excl is not None and excl[0] <= idx_1 <= excl[1]:
                        continue
                    if "CA" not in res["atoms"]:
                        continue
                    chars.append(AA3TO1.get(res["resname"].strip().upper(), "X"))
                    cas.append(res["atoms"]["CA"][0])
                    idxs.append(idx_1)
                return "".join(chars), np.asarray(cas, dtype=float), idxs

            a_seq, a_ca, _ = _seq_ca(chains_struct["A"], excl=(excl_rmsd_lo, excl_rmsd_hi))
            b_seq, b_ca, _ = _seq_ca(chains_struct["B"], excl=None)
            pairs_ah = _nw_align_pairs(ref["h_seq"], a_seq)
            pairs_bk = _nw_align_pairs(ref["k_seq"], b_seq)

            ref_pts = [ref["h_ca"][ri] for ri, mi in pairs_ah if ref["h_seq"][ri] == a_seq[mi]] + [
                ref["k_ca"][ri] for ri, mi in pairs_bk if ref["k_seq"][ri] == b_seq[mi]
            ]
            mob_pts = [a_ca[mi] for ri, mi in pairs_ah if ref["h_seq"][ri] == a_seq[mi]] + [
                b_ca[mi] for ri, mi in pairs_bk if ref["k_seq"][ri] == b_seq[mi]
            ]
            p = np.asarray(mob_pts, dtype=float)
            q = np.asarray(ref_pts, dtype=float)
            p_mean = p.mean(axis=0)
            q_mean = q.mean(axis=0)
            p_c = p - p_mean
            q_c = q - q_mean
            u, _, vt = np.linalg.svd(p_c.T @ q_c)
            r_mat = vt.T @ u.T
            if np.linalg.det(r_mat) < 0:
                vt[-1, :] *= -1.0
                r_mat = vt.T @ u.T
            fc_dimer_rmsd = float(np.sqrt(np.mean(np.sum((p_c @ r_mat.T - q_c) ** 2, axis=1))))

            c_on_1hzh = (c_heavy - p_mean[None, :]) @ r_mat.T + q_mean[None, :]
            d_cdr = float(np.min(np.linalg.norm(c_on_1hzh[:, None, :] - ref["cdr_xyz"][None, :, :], axis=2)))
            d_fcrn = float(np.min(np.linalg.norm(c_on_1hzh[:, None, :] - ref["fcrn_xyz"][None, :, :], axis=2)))
            glycan_clashes = int(np.sum(np.linalg.norm(c_on_1hzh[:, None, :] - ref["glycan_xyz"][None, :, :], axis=2) < 2.2))

            triad = (
                _compute_triad_any_acid(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {"triad_valid": False, "d_lys_asx_A": float("nan")}
            )
            catcher_ca_rmsd = kabsch_ca_rmsd(_extract_chain_ca(chains_struct, "C"), job["design_ca"])

            joint_pass = bool(
                fc_dimer_rmsd <= 2.5
                and clashes_ab == 0
                and glycan_clashes == 0
                and d_cdr >= 10.0
                and d_fcrn >= 10.0
                and ipsae_tag >= 0.45
                and ipsae_nontag <= 0.10
            )
            sample_rows.append({
                "design_id": job["design_id"],
                "eval_mode": job["eval_mode"],
                "job_id": jid,
                "sample": sample_label,
                "ptm": round(float(sc.get("ptm", float("nan"))), 4),
                "iptm": round(float(sc.get("iptm", 0.0) or 0.0), 4),
                "ranking_score": round(float(sc.get("ranking_score", float("nan"))), 4),
                "ipsae_tag": round(ipsae_tag, 4),
                "ipsae_nontag_ab": round(ipsae_nontag, 4),
                "fc_dimer_ca_rmsd_A": round(fc_dimer_rmsd, 3),
                "catcher_ca_rmsd_A": round(catcher_ca_rmsd, 3),
                "clashes_C_vs_A": clashes_vs_a,
                "clashes_C_vs_B": clashes_vs_b,
                "clashes_AB_total": clashes_ab,
                "glycan_clashes": glycan_clashes,
                "d_cdr_A": round(d_cdr, 2),
                "d_fcrn_A": round(d_fcrn, 2),
                "d_lys_asx_A": round(float(triad["d_lys_asx_A"]), 3) if math.isfinite(float(triad["d_lys_asx_A"])) else float("nan"),
                "joint_pass": int(joint_pass),
                "cif_path": str(cif_f),
            })

    by_job: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    for r in sample_rows:
        by_job[r["job_id"]].append(r)

    summary_rows: List[Dict[str, Any]] = []
    for job in igg_jobs:
        lst = by_job.get(job["job_id"], [])
        passing = [r for r in lst if r["joint_pass"] == 1]
        best = (
            max(passing, key=lambda r: float(r["ipsae_tag"]))
            if passing
            else (max(lst, key=lambda r: float(r["ipsae_tag"])) if lst else None)
        )
        summary_rows.append({
            "design_id": job["design_id"],
            "eval_mode": job["eval_mode"],
            "n_samples": len(lst),
            "n_joint_pass": len(passing),
            "dimer_igg_pass": int(len(passing) >= 1),
            "dimer_igg_robust_3of5": int(len(passing) >= 3),
            "best_sample": best["sample"] if best else "",
            "best_ipsae_tag": best["ipsae_tag"] if best else 0.0,
            "best_ipsae_nontag_ab": best["ipsae_nontag_ab"] if best else 99.0,
            "best_fc_dimer_rmsd_A": best["fc_dimer_ca_rmsd_A"] if best else 99.0,
            "best_clashes_C_vs_A": best["clashes_C_vs_A"] if best else 99,
            "best_clashes_C_vs_B": best["clashes_C_vs_B"] if best else 99,
            "best_glycan_clashes": best["glycan_clashes"] if best else 99,
            "best_d_cdr_A": best["d_cdr_A"] if best else 0.0,
            "best_d_fcrn_A": best["d_fcrn_A"] if best else 0.0,
            "med_fc_dimer_rmsd_A": round(statistics.median([r["fc_dimer_ca_rmsd_A"] for r in lst]), 3) if lst else 99.0,
            "max_ipsae_tag": round(max([r["ipsae_tag"] for r in lst], default=0.0), 4),
        })
    return sample_rows, summary_rows


def _eval_wt_dir(
    wt_dir: Path,
    mode: str,
    lys_pos: Tuple[str, int],
    asx_pos: Tuple[str, int],
    glu_pos: Tuple[str, int],
) -> Dict[str, Any]:
    """Load WT best CIF and summary stats from existing AF3 prediction directory."""
    rows: List[Dict[str, Any]] = []
    for s_lbl, sdir in find_sample_dirs(wt_dir):
        sum_f = pick_output_file(sdir, "summary_confidences.json")
        conf_f = pick_output_file(sdir, "confidences.json")
        cif_f = pick_output_file(sdir, "model.cif")
        if not (sum_f and conf_f and cif_f):
            continue
        sc = json.loads(sum_f.read_text())
        cf = json.loads(conf_f.read_text())
        pae = np.asarray(cf["pae"], dtype=float)
        tc = list(cf["token_chain_ids"])
        ipsae = compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0
        iptm = float(sc.get("iptm", 0.0) or 0.0)
        ptm = float(sc.get("ptm", float("nan")))
        rs = float(sc.get("ranking_score", float("nan")))
        d_ka = float("nan")
        if mode == "holo":
            cs = parse_mmcif_chains(cif_f)
            tm = _compute_triad_any_acid(
                cs,
                ("A" if lys_pos[0] == "catcher" else "B", lys_pos[1]),
                ("A" if asx_pos[0] == "catcher" else "B", asx_pos[1]),
                ("A" if glu_pos[0] == "catcher" else "B", glu_pos[1]),
            )
            d_ka = float(tm["d_lys_asx_A"])
        rows.append({
            "sample": s_lbl,
            "cif_path": cif_f,
            "ranking_score": rs,
            "ptm": ptm,
            "iptm": iptm,
            "ipsae": ipsae,
            "d_lys_asx_A": d_ka,
        })
    if not rows:
        raise FileNotFoundError(f"No AF3 outputs in WT dir {wt_dir}")
    best = max(rows, key=lambda r: float(r["ranking_score"]))
    best_ca = _extract_chain_ca(parse_mmcif_chains(best["cif_path"]), "A")
    dka_vals = [r["d_lys_asx_A"] for r in rows if math.isfinite(r["d_lys_asx_A"])]
    return {
        "best_ca": best_ca,
        "max_ipsae": max(r["ipsae"] for r in rows),
        "max_iptm": max(r["iptm"] for r in rows),
        "med_ptm": statistics.median(r["ptm"] for r in rows),
        "min_d_ka": min(dka_vals) if dka_vals else float("nan"),
    }


def score_single_cys_jobs(
    cys_jobs: Sequence[Dict[str, Any]],
    pred_dir: Path,
) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    wt_cache: Dict[Tuple[str, str], Dict[str, Any]] = {}
    sample_rows: List[Dict[str, Any]] = []
    by_mut_mode: Dict[Tuple[str, str], List[Dict[str, Any]]] = defaultdict(list)
    mut_meta: Dict[str, Dict[str, Any]] = {}

    for job in cys_jobs:
        did = job["wt_design_id"]
        mut_id = job["mut_id"]
        mode = job["eval_mode"]
        mut_meta[mut_id] = job
        wt_root = Path(job["wt_pred_dir"])
        wt_mode_suffix = "apo" if (did == "t5_r8_A0A016QLI0_478" and mode == "apo1x") else mode
        sep = "_" if did == "t5_r8_A0A016QLI0_478" else "__"
        wt_dir = wt_root / f"{did}{sep}{wt_mode_suffix}"
        if (did, mode) not in wt_cache:
            wt_cache[(did, mode)] = _eval_wt_dir(
                wt_dir, mode, job["lys_pos"], job["asx_pos"], job["glu_pos"]
            )
        wt_ref = wt_cache[(did, mode)]

        job_out = pred_dir / job["job_id"]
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
            tc = list(cf["token_chain_ids"])
            ipsae = compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0
            iptm = float(sc.get("iptm", 0.0) or 0.0)
            ptm = float(sc.get("ptm", float("nan")))
            rs = float(sc.get("ranking_score", float("nan")))
            cs = parse_mmcif_chains(cif_f)
            ca_mut = _extract_chain_ca(cs, "A")
            wt_vs_cys_rmsd = kabsch_ca_rmsd(ca_mut, wt_ref["best_ca"])
            d_ka = float("nan")
            triad_ok = False
            if mode == "holo" and job["lys"] is not None:
                tm = _compute_triad_any_acid(cs, job["lys"], job["asx"], job["glu"])
                d_ka = float(tm["d_lys_asx_A"])
                triad_ok = bool(tm["triad_valid"])
            row = {
                "mut_id": mut_id,
                "wt_design_id": did,
                "mut_label": job["mut_label"],
                "eval_mode": mode,
                "sample": sample_label,
                "ranking_score": round(rs, 4),
                "ptm": round(ptm, 4),
                "iptm": round(iptm, 4),
                "ipsae": round(ipsae, 4),
                "wt_vs_cys_ca_rmsd_A": round(wt_vs_cys_rmsd, 3),
                "d_lys_asx_A": round(d_ka, 3) if math.isfinite(d_ka) else float("nan"),
                "triad_valid": int(triad_ok),
                "cif_path": str(cif_f),
            }
            sample_rows.append(row)
            by_mut_mode[(mut_id, mode)].append(row)

    summary_rows: List[Dict[str, Any]] = []
    for mut_id, job in mut_meta.items():
        did = job["wt_design_id"]
        hl = by_mut_mode.get((mut_id, "holo"), [])
        a1 = by_mut_mode.get((mut_id, "apo1x"), [])
        a2 = by_mut_mode.get((mut_id, "apo2x"), [])
        wt_h = wt_cache[(did, "holo")]
        wt_a1 = wt_cache[(did, "apo1x")]
        wt_a2 = wt_cache[(did, "apo2x")]

        best_h = max(hl, key=lambda r: float(r["ranking_score"])) if hl else None
        best_a1 = max(a1, key=lambda r: float(r["ranking_score"])) if a1 else None
        cys_h_ip = max([r["ipsae"] for r in hl], default=0.0)
        d_ipsae = cys_h_ip - wt_h["max_ipsae"]
        h_dka_vals = [r["d_lys_asx_A"] for r in hl if math.isfinite(r["d_lys_asx_A"])]
        cys_min_dka = min(h_dka_vals) if h_dka_vals else float("nan")
        delta_dka = abs(cys_min_dka - wt_h["min_d_ka"]) if (math.isfinite(cys_min_dka) and math.isfinite(wt_h["min_d_ka"])) else float("nan")

        cys_a2_ip = max([r["ipsae"] for r in a2], default=99.0)
        cys_a2_iptm = max([r["iptm"] for r in a2], default=99.0)
        h_rmsd = best_h["wt_vs_cys_ca_rmsd_A"] if best_h else 99.0
        a1_rmsd = best_a1["wt_vs_cys_ca_rmsd_A"] if best_a1 else 99.0

        cys_pass = bool(
            h_rmsd <= 0.50
            and a1_rmsd <= 0.50
            and d_ipsae >= -0.03
            and (math.isfinite(delta_dka) and delta_dka <= 0.30)
            and cys_a2_ip < 0.30
            and cys_a2_iptm < 0.25
        )
        cys_pass_soft_iptm30 = bool(
            h_rmsd <= 0.50
            and a1_rmsd <= 0.50
            and d_ipsae >= -0.03
            and (math.isfinite(delta_dka) and delta_dka <= 0.30)
            and cys_a2_ip < 0.30
            and cys_a2_iptm < 0.30
        )
        summary_rows.append({
            "mut_id": mut_id,
            "wt_design_id": did,
            "mut_label": job["mut_label"],
            "wt_holo_max_ipsae": round(wt_h["max_ipsae"], 4),
            "cys_holo_max_ipsae": round(cys_h_ip, 4),
            "delta_holo_ipsae": round(d_ipsae, 4),
            "holo_wt_vs_cys_rmsd_A": h_rmsd,
            "wt_min_d_ka_A": round(wt_h["min_d_ka"], 3) if math.isfinite(wt_h["min_d_ka"]) else float("nan"),
            "cys_min_d_ka_A": round(cys_min_dka, 3) if math.isfinite(cys_min_dka) else float("nan"),
            "abs_delta_d_ka_A": round(delta_dka, 3) if math.isfinite(delta_dka) else float("nan"),
            "wt_apo1x_med_ptm": round(wt_a1["med_ptm"], 4),
            "cys_apo1x_med_ptm": round(statistics.median([r["ptm"] for r in a1]), 4) if a1 else 0.0,
            "apo1x_wt_vs_cys_rmsd_A": a1_rmsd,
            "wt_apo2x_max_ipsae": round(wt_a2["max_ipsae"], 4),
            "wt_apo2x_max_iptm": round(wt_a2["max_iptm"], 4),
            "cys_apo2x_max_ipsae": round(cys_a2_ip, 4),
            "cys_apo2x_max_iptm": round(cys_a2_iptm, 4),
            "cys_verify_pass_lt0p25": int(cys_pass),
            "cys_verify_pass_lt0p30": int(cys_pass_soft_iptm30),
        })
    return sample_rows, summary_rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/final_verification/p2_igg_cys"))
    ap.add_argument("--arm1-manifest", type=Path, default=DEFAULT_ARM1_MANIFEST)
    ap.add_argument("--track5-manifest", type=Path, default=DEFAULT_TRACK5_MANIFEST)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test-only", action="store_true", help="Build and verify all 36 AF3 JSONs & A3M column counts without running AF3")
    args = ap.parse_args()

    t0 = time.time()
    args.out_root.mkdir(parents=True, exist_ok=True)
    by_id = _load_designs_by_id(args.arm1_manifest, args.track5_manifest)
    igg_jobs, cys_jobs = build_p2_jobs(by_id)
    all_jobs = igg_jobs + cys_jobs
    assert len(igg_jobs) == 12, f"Expected 12 Dimeric IgG jobs, got {len(igg_jobs)}"
    assert len(cys_jobs) == 24, f"Expected 24 Single-Cys jobs, got {len(cys_jobs)}"

    # Load cached WT MSAs (WT_1HZH_FC_217 in wave5c_v52/msa_cache; t5_r8 in r2_af3/msa_cache)
    wt_msas = prepare_wt_host_msas_v5c(
        [{"wt_host_seq": WT_1HZH_FC_217}, {"wt_host_seq": by_id["t5_r8_A0A016QLI0_478"]["catcher_seq"]}],
        msa_roots=[WAVE5C_MSA_CACHE, DEFAULT_MSA_CACHE],
        write_cache_dir=WAVE5C_MSA_CACHE,
        jackhmmer_cpus=8,
    )

    assembled_dir = args.out_root / "assembled_jsons"
    pending_dir = args.out_root / "pending_jsons"
    pred_dir = args.out_root / "preds"
    asm_diag = assemble_p2_jsons(all_jobs, wt_msas, assembled_dir, seeds=[101])

    if args.dry_test_only:
        print(json.dumps({
            "dry_test": "PASS",
            "n_igg_jobs": len(igg_jobs),
            "n_cys_jobs": len(cys_jobs),
            "cys_muts_verified": [f"{d}:{lbl}" for d, _, _, lbl in CYS_MUTATION_SPECS],
            **asm_diag,
        }, indent=2), flush=True)
        return 0

    run_pending_inference(
        all_jobs,
        assembled_dir=assembled_dir,
        pending_dir=pending_dir,
        pred_dir=pred_dir,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        seeds=[101],
        num_samples=5,
        gpu_device=args.gpu_device,
        skip_existing=True,
    )

    igg_samples, igg_summary = score_dimeric_igg_jobs(igg_jobs, pred_dir)
    cys_samples, cys_summary = score_single_cys_jobs(cys_jobs, pred_dir)

    _write_tsv(args.out_root / "summary_p2_dimeric_igg_samples.tsv", igg_samples)
    _write_tsv(args.out_root / "summary_p2_dimeric_igg.tsv", igg_summary)
    _write_tsv(args.out_root / "summary_p2_single_cys_samples.tsv", cys_samples)
    _write_tsv(args.out_root / "summary_p2_single_cys.tsv", cys_summary)

    (args.out_root / ".done_p2_igg_cys").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"igg_jobs={len(igg_jobs)} cys_jobs={len(cys_jobs)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[P2 Dimeric-IgG + Single-Cys COMPLETE] wall={time.time()-t0:.1f}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
