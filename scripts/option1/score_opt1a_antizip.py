#!/usr/bin/env python3
"""
Option 1 — PART A Scorer & Neon Dry-Tests #2/#3 (`bb08_s1` Anti-Zip Variants az01..az12).

Implements:
  - Calibrated Anti-Zip scorer (`d_wall` + `n_HB_cross_NO <= 3.5 A` across all 3 registers)
  - Strict 4-atom catalytic triad scorer (K95:NZ, E87:OE*, Y66:OH, Tag D13:CG/OD*, BD angle)
  - PROPKA3 E87 pKa shift check vs mpnn3 holo (`|delta_pKa| <= 0.8`)
  - Tier-1 Hard Pass Gates + Soft-Rescue fallback -> `tier1_winners.json`
  - Tier-2 5-Host + Universal Exit/Cys + D37C single-Cys scoring -> `opt1a_final_winners.json`
  - Neon Dry Tests A.6 #2 (Real-Artifact Calibration) and #3 (Register-Shift Coverage)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import MMCIFParser, PDBIO

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5C_DIR),
    str(WAVE5_DIR),
    str(WAVE4C_DIR),
    str(WAVE4_DIR),
    str(WAVE2B_DIR),
    str(WAVE2_V30_DIR),
    str(R2_CAL_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_opt1a_antizip_inputs import DEFAULT_OUT_ROOT, OPT1A_VARIANTS  # noqa: E402
from common_wave4c import DEFAULT_CAL_JSON, MTGASE_PREP_PYTHON  # noqa: E402
from common_wave5c import (  # noqa: E402
    compute_flank_aligned_host_metrics_v5c,
    score_af3_loop_v5c,
)
from run_af3_controls_r2 import (  # noqa: E402
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
)
from run_af3_pilot40_validation import _extract_chain_ca, kabsch_ca_rmsd  # noqa: E402
from run_af3_stageAB_reanchor import compute_strict_triad_metrics  # noqa: E402
from run_wave2B_v31_funnel import _write_tsv  # noqa: E402
from score_bakeoff_filters import parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_bounded_interface_and_apo, compute_fast_atom_sasa  # noqa: E402

PROPKA3_BIN = Path("<DATA_ROOT>/miniforge3/envs/qm_dft/bin/propka3")
MPNN3_REF_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/"
    "w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo/seed-101_sample-0/"
    "w5c_arm2B_s1_mpnn3_E86_Q91_T2__holo_seed-101_sample-0_model.cif"
)
RES3_REF_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/"
    "w5c_arm2B_s1_res3_E86_Q91_T2__holo/seed-101_sample-0/"
    "w5c_arm2B_s1_res3_E86_Q91_T2__holo_seed-101_sample-0_model.cif"
)
CORE_RES_1BASED: Tuple[int, ...] = tuple(list(range(2, 49)) + list(range(60, 75)) + list(range(89, 106)))
B34_RES_1BASED: Tuple[int, ...] = tuple(range(76, 88))


def _load_ref_holo_ca(ref_cif: Path = RES3_REF_HOLO_CIF) -> Optional[np.ndarray]:
    if not ref_cif.exists():
        return None
    return _extract_chain_ca(parse_mmcif_chains(ref_cif), "A")


def compute_core_and_b34_rmsd(
    mob_cif: Path,
    ref_ca: Optional[np.ndarray],
    core_res: Sequence[int] = CORE_RES_1BASED,
    b34_res: Sequence[int] = B34_RES_1BASED,
) -> Tuple[float, float]:
    """Compute core CA RMSD and C_beta3-C_beta4 (76-87) CA RMSD after core Kabsch alignment."""
    if ref_ca is None or len(ref_ca) < max(max(core_res), max(b34_res)):
        return float("nan"), float("nan")
    mob_ca = _extract_chain_ca(parse_mmcif_chains(mob_cif), "A")
    if len(mob_ca) < max(max(core_res), max(b34_res)):
        return float("nan"), float("nan")

    core_idx = [r - 1 for r in core_res]
    b34_idx = [r - 1 for r in b34_res]
    p_core = mob_ca[core_idx]
    q_core = ref_ca[core_idx]
    p_mean = p_core.mean(axis=0)
    q_mean = q_core.mean(axis=0)
    pc = p_core - p_mean
    qc = q_core - q_mean
    u, _, vt = np.linalg.svd(pc.T @ qc)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1.0
        rot = vt.T @ u.T
    core_rmsd = float(np.sqrt(np.mean(np.sum((pc @ rot.T - qc) ** 2, axis=1))))

    p_b34_al = (mob_ca[b34_idx] - p_mean) @ rot.T + q_mean
    b34_rmsd = float(np.sqrt(np.mean(np.sum((p_b34_al - ref_ca[b34_idx]) ** 2, axis=1))))
    return core_rmsd, b34_rmsd


def score_apo_zip_cif(
    cif_path: Path,
    w1: Tuple[int, int] = (51, 57),
    w2: Tuple[int, int] = (82, 87),
    h1: Tuple[int, int] = (49, 59),
    h2: Tuple[int, int] = (75, 89),
) -> Dict[str, Any]:
    """Compute wall-to-wall d_wall and cross-cleft backbone N-O H-bond count (<= 3.5 A)."""
    ch = parse_mmcif_chains(cif_path)["A"]
    ca1 = np.asarray([ch[i - 1]["atoms"]["CA"][0] for i in range(w1[0], w1[1] + 1)], dtype=float)
    ca2 = np.asarray([ch[i - 1]["atoms"]["CA"][0] for i in range(w2[0], w2[1] + 1)], dtype=float)
    d_wall = float(np.linalg.norm(ca1.mean(axis=0) - ca2.mean(axis=0)))

    n_hb_atom = 0
    n_hb_res = 0
    for i in range(h1[0], h1[1] + 1):
        ai = ch[i - 1]["atoms"]
        for j in range(h2[0], h2[1] + 1):
            aj = ch[j - 1]["atoms"]
            hit = False
            if "N" in ai and "O" in aj and float(np.linalg.norm(ai["N"][0] - aj["O"][0])) <= 3.5:
                n_hb_atom += 1
                hit = True
            if "O" in ai and "N" in aj and float(np.linalg.norm(ai["O"][0] - aj["N"][0])) <= 3.5:
                n_hb_atom += 1
                hit = True
            if hit:
                n_hb_res += 1

    hb_zipped = bool(n_hb_atom >= 2)
    narrow = bool(d_wall < 11.0)
    zipped = bool(hb_zipped or narrow)
    return {
        "d_wall_A": round(d_wall, 3),
        "n_hb_cross_NO": n_hb_atom,
        "n_hb_res_pairs": n_hb_res,
        "hb_zipped": hb_zipped,
        "narrow": narrow,
        "zipped": zipped,
    }


def compute_apo_surface_and_b34_metrics(
    cif_path: Path,
    conf_obj: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Compute apo max contiguous hydrophobic patch, apolar SASA%, 75-88 apolar SASA, b34HB, and b3/b4 pLDDT."""
    c_atoms = [a for a in parse_structure_atoms(cif_path) if a["chain"] == "A" and not a["is_het"]]
    iface = compute_bounded_interface_and_apo(c_atoms, "A", None)
    sa = compute_fast_atom_sasa(c_atoms)
    tot_sasa = float(sa.sum()) if len(sa) else 0.0
    apolar_sasa = float(sum(float(s) for a, s in zip(c_atoms, sa) if a["elem"] in ("C", "S")))
    apolar_frac = (100.0 * apolar_sasa / tot_sasa) if tot_sasa > 0.0 else float("nan")
    b34_apolar_sasa = float(
        sum(float(s) for a, s in zip(c_atoms, sa) if 75 <= int(a["resseq"]) <= 88 and a["elem"] in ("C", "S"))
    )

    ch_a = parse_mmcif_chains(cif_path).get("A", [])
    b34_hb = 0
    if len(ch_a) >= 88:
        for i in range(75, 81):
            ai = ch_a[i - 1]["atoms"]
            for j in range(81, 89):
                aj = ch_a[j - 1]["atoms"]
                if "N" in ai and "O" in aj and float(np.linalg.norm(ai["N"][0] - aj["O"][0])) <= 3.5:
                    b34_hb += 1
                if "O" in ai and "N" in aj and float(np.linalg.norm(ai["O"][0] - aj["N"][0])) <= 3.5:
                    b34_hb += 1

    b3_plddt = float("nan")
    b4_plddt = float("nan")
    if conf_obj is not None and len(ch_a) >= 87:
        ap = conf_obj["atom_plddts"]
        ca_p: Dict[int, float] = {}
        idx = 0
        for r_i, res in enumerate(ch_a, 1):
            atom_keys = list(res["atoms"].keys())
            n_at = len(atom_keys)
            if "CA" in res["atoms"] and idx + n_at <= len(ap):
                ca_p[r_i] = float(ap[idx + atom_keys.index("CA")])
            idx += n_at
        b3_vals = [ca_p[r] for r in range(75, 80) if r in ca_p]
        b4_vals = [ca_p[r] for r in range(82, 88) if r in ca_p]
        if b3_vals:
            b3_plddt = float(np.mean(b3_vals))
        if b4_vals:
            b4_plddt = float(np.mean(b4_vals))

    return {
        "max_hyd_patch_A2": round(float(iface["max_apo_hyd_patch_A2"]), 2),
        "apolar_sasa_frac": round(apolar_frac, 2) if math.isfinite(apolar_frac) else float("nan"),
        "b34_apolar_SASA": round(b34_apolar_sasa, 2),
        "b34HB": b34_hb,
        "b3_plddt": round(b3_plddt, 2) if math.isfinite(b3_plddt) else float("nan"),
        "b4_plddt": round(b4_plddt, 2) if math.isfinite(b4_plddt) else float("nan"),
    }


def score_apo_zip_dir(
    pred_dir: Path,
    is_chai1: bool = False,
    w1: Tuple[int, int] = (51, 57),
    w2: Tuple[int, int] = (82, 87),
    h1: Tuple[int, int] = (49, 59),
    h2: Tuple[int, int] = (75, 89),
    ref_holo_ca: Optional[np.ndarray] = None,
) -> Dict[str, Any]:
    """Score all AF3 (15) or Chai-1 (5) apo1x models in pred_dir with anti-misfold RMSDs & SASA/b34 metrics."""
    if ref_holo_ca is None:
        ref_holo_ca = _load_ref_holo_ca()

    models: List[Dict[str, Any]] = []
    if is_chai1:
        cifs = sorted(pred_dir.glob("pred.model_idx_*.cif"))
        for idx, cif_f in enumerate(cifs):
            zm = score_apo_zip_cif(cif_f, w1=w1, w2=w2, h1=h1, h2=h2)
            core_r, b34_r = compute_core_and_b34_rmsd(cif_f, ref_holo_ca)
            surf = compute_apo_surface_and_b34_metrics(cif_f, conf_obj=None)
            npz_f = pred_dir / f"scores.model_idx_{idx}.npz"
            ptm = float(np.asarray(np.load(npz_f)["ptm"]).item()) if npz_f.exists() else float("nan")
            models.append({
                "sample": cif_f.stem,
                "ptm": ptm,
                "plddt": float("nan"),
                "core_plddt": float("nan"),
                "core_rmsd_A": round(core_r, 3) if math.isfinite(core_r) else float("nan"),
                "b34_rmsd_A": round(b34_r, 3) if math.isfinite(b34_r) else float("nan"),
                **zm,
                **surf,
                "cif_path": str(cif_f),
            })
    else:
        for s_lbl, sdir in find_sample_dirs(pred_dir):
            cif_f = pick_output_file(sdir, "model.cif")
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            if cif_f is None:
                continue
            zm = score_apo_zip_cif(cif_f, w1=w1, w2=w2, h1=h1, h2=h2)
            core_r, b34_r = compute_core_and_b34_rmsd(cif_f, ref_holo_ca)
            ptm = float(json.loads(sum_f.read_text()).get("ptm", float("nan"))) if sum_f else float("nan")
            plddt = float("nan")
            core_plddt = float("nan")
            cf_obj = json.loads(conf_f.read_text()) if conf_f else None
            if cf_obj is not None:
                ap = cf_obj["atom_plddts"]
                plddt = float(np.mean(np.asarray(ap, dtype=float)))
                ch_a = parse_mmcif_chains(cif_f).get("A", [])
                core_set = set(CORE_RES_1BASED)
                ca_ap: List[float] = []
                idx = 0
                for r_i, res in enumerate(ch_a, 1):
                    atom_keys = list(res["atoms"].keys())
                    n_at = len(atom_keys)
                    if r_i in core_set and "CA" in res["atoms"] and idx + n_at <= len(ap):
                        ca_ap.append(float(ap[idx + atom_keys.index("CA")]))
                    idx += n_at
                if ca_ap:
                    core_plddt = float(np.mean(ca_ap))
            surf = compute_apo_surface_and_b34_metrics(cif_f, conf_obj=cf_obj)
            models.append({
                "sample": s_lbl,
                "ptm": ptm,
                "plddt": plddt,
                "core_plddt": core_plddt,
                "core_rmsd_A": round(core_r, 3) if math.isfinite(core_r) else float("nan"),
                "b34_rmsd_A": round(b34_r, 3) if math.isfinite(b34_r) else float("nan"),
                **zm,
                **surf,
                "cif_path": str(cif_f),
            })

    d_walls = [m["d_wall_A"] for m in models]
    ptms = [m["ptm"] for m in models if math.isfinite(m["ptm"])]
    plddts = [m["plddt"] for m in models if math.isfinite(m["plddt"])]
    core_plddts = [m["core_plddt"] for m in models if math.isfinite(m["core_plddt"])]
    core_rmsds = [m["core_rmsd_A"] for m in models if math.isfinite(m["core_rmsd_A"])]
    b34_rmsds = [m["b34_rmsd_A"] for m in models if math.isfinite(m["b34_rmsd_A"])]
    patches = [m["max_hyd_patch_A2"] for m in models if math.isfinite(m["max_hyd_patch_A2"])]
    ap_fracs = [m["apolar_sasa_frac"] for m in models if math.isfinite(m["apolar_sasa_frac"])]
    b34_sasa = [m["b34_apolar_SASA"] for m in models if math.isfinite(m["b34_apolar_SASA"])]
    b34_hbs = [m["b34HB"] for m in models]
    b3_ps = [m["b3_plddt"] for m in models if math.isfinite(m["b3_plddt"])]
    b4_ps = [m["b4_plddt"] for m in models if math.isfinite(m["b4_plddt"])]
    return {
        "n_models": len(models),
        "n_hb_zipped": sum(1 for m in models if m["hb_zipped"]),
        "n_narrow": sum(1 for m in models if m["narrow"]),
        "n_zipped": sum(1 for m in models if m["zipped"]),
        "min_d_wall_A": round(min(d_walls), 3) if d_walls else float("nan"),
        "med_d_wall_A": round(statistics.median(d_walls), 3) if d_walls else float("nan"),
        "max_d_wall_A": round(max(d_walls), 3) if d_walls else float("nan"),
        "med_ptm": round(statistics.median(ptms), 4) if ptms else float("nan"),
        "med_plddt": round(statistics.median(plddts), 2) if plddts else float("nan"),
        "med_core_plddt": round(statistics.median(core_plddts), 2) if core_plddts else float("nan"),
        "med_core_rmsd_A": round(statistics.median(core_rmsds), 3) if core_rmsds else float("nan"),
        "med_b34_rmsd_A": round(statistics.median(b34_rmsds), 3) if b34_rmsds else float("nan"),
        "med_max_hyd_patch_A2": round(statistics.median(patches), 2) if patches else float("nan"),
        "med_apolar_sasa_frac": round(statistics.median(ap_fracs), 2) if ap_fracs else float("nan"),
        "med_b34_apolar_SASA": round(statistics.median(b34_sasa), 2) if b34_sasa else float("nan"),
        "med_b34HB": round(float(statistics.median(b34_hbs)), 2) if b34_hbs else float("nan"),
        "med_b3_plddt": round(statistics.median(b3_ps), 2) if b3_ps else float("nan"),
        "med_b4_plddt": round(statistics.median(b4_ps), 2) if b4_ps else float("nan"),
        "models": models,
    }


def _eval_holo_bb08_triad(cif_path: Path) -> Dict[str, Any]:
    """Strict bb08_s1 catalytic triad check (K95:NZ, E87:OE*, Y66:OH, Tag D13:CG/OD*)."""
    cs = parse_mmcif_chains(cif_path)
    triad = compute_strict_triad_metrics(cs, ("A", 95), ("B", 13), ("A", 87))
    a_list = cs.get("A", [])
    b_list = cs.get("B", [])
    d_y66_d13 = float("nan")
    if len(a_list) >= 66 and len(b_list) >= 13:
        y66 = a_list[65]["atoms"]
        d13 = b_list[12]["atoms"]
        if "OH" in y66:
            oh = y66["OH"][0]
            od_pts = [d13[an][0] for an in ("OD1", "OD2") if an in d13]
            if od_pts:
                d_y66_d13 = min(float(np.linalg.norm(oh - od)) for od in od_pts)

    d_ka = float(triad["d_lys_asx_A"])
    d_ea = float(triad["d_glu_asx_A"])
    bd = float(triad["burgi_dunitz_deg"])
    cat_pass = bool(
        triad["triad_valid"]
        and math.isfinite(d_ka) and d_ka <= 4.0
        and math.isfinite(d_ea) and d_ea <= 3.5
        and math.isfinite(d_y66_d13) and d_y66_d13 <= 3.8
        and math.isfinite(bd) and 35.0 <= bd <= 115.0
    )
    return {
        **triad,
        "d_y66_d13_A": round(d_y66_d13, 3) if math.isfinite(d_y66_d13) else float("nan"),
        "cat_strict_pass": cat_pass,
    }


def compute_propka_e87_pka(cif_path: Path) -> float:
    """Compute PROPKA3 predicted pKa for catalytic GLU 87 Chain A."""
    if not PROPKA3_BIN.exists() or not cif_path.exists():
        return float("nan")
    st = MMCIFParser(QUIET=True).get_structure("m", str(cif_path))
    with tempfile.TemporaryDirectory() as td:
        pdb = Path(td) / "model.pdb"
        io = PDBIO()
        io.set_structure(st)
        io.save(str(pdb))
        subprocess.run([str(PROPKA3_BIN), str(pdb)], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        pka_file = Path(td) / "model.pka"
        if not pka_file.exists():
            return float("nan")
        in_summary = False
        for ln in pka_file.read_text().splitlines():
            if "SUMMARY OF THIS PREDICTION" in ln:
                in_summary = True
                continue
            if in_summary:
                parts = ln.split()
                if len(parts) >= 4 and parts[0] == "GLU" and parts[1] == "87" and parts[2] == "A":
                    return float(parts[3])
    return float("nan")


def check_register_shift_coverage(c0_cif: Path, c2_cif: Path, c4_cif: Path, holo_cif: Path) -> Dict[str, Any]:
    """Dry Test A.6 #3: Verify opposing CB-CB <= 6.0 A clashes across c0, c2, c4 vs >= 12.3 A in holo."""
    structs = {
        "c0": parse_mmcif_chains(c0_cif)["A"],
        "c2": parse_mmcif_chains(c2_cif)["A"],
        "c4": parse_mmcif_chains(c4_cif)["A"],
        "holo": parse_mmcif_chains(holo_cif)["A"],
    }
    table_a2_pairs = [(53, 86), (55, 84), (57, 82), (53, 84), (55, 82), (51, 84), (53, 82)]
    holo_dists = {}
    for i, j in table_a2_pairs:
        d = float(np.linalg.norm(structs["holo"][i - 1]["atoms"]["CB"][0] - structs["holo"][j - 1]["atoms"]["CB"][0]))
        holo_dists[f"{i}-{j}"] = round(d, 2)
    holo_min = min(holo_dists.values())
    assert round(holo_min, 1) >= 12.3, f"Holo opposing CB-CB min {holo_min} < 12.3 A"

    cb2_sites = (51, 53, 55, 57)
    cb4_sites = (82, 84, 86)
    per_variant: List[Dict[str, Any]] = []
    for v in OPT1A_VARIANTS:
        did = v["design_id"]
        mut_set = set(v["muts"].keys())
        seq = v["catcher_seq"]
        reg_counts: Dict[str, Dict[str, Any]] = {}
        for rname in ("c0", "c2", "c4"):
            ch = structs[rname]
            any_mut_hits: List[str] = []
            neg_neg_hits: List[str] = []
            for i in cb2_sites:
                for j in cb4_sites:
                    d = float(np.linalg.norm(ch[i - 1]["atoms"]["CB"][0] - ch[j - 1]["atoms"]["CB"][0]))
                    if d <= 6.0:
                        if (i in mut_set) or (j in mut_set):
                            any_mut_hits.append(f"{seq[i-1]}{i}-{seq[j-1]}{j}:{d:.2f}")
                        if seq[i - 1] == "E" and seq[j - 1] == "E":
                            neg_neg_hits.append(f"E{i}-E{j}:{d:.2f}")
            reg_counts[rname] = {
                "n_mut_clashes": len(any_mut_hits),
                "n_neg_neg": len(neg_neg_hits),
                "pairs": any_mut_hits,
            }
        min_reg = min(reg_counts[r]["n_mut_clashes"] for r in ("c0", "c2", "c4"))
        if did[:4] in ("az01", "az02", "az03", "az04", "az05", "az10", "az11", "az12"):
            assert min_reg >= 2, f"{did}: expected >=2 across all 3 registers, got {reg_counts}"
        else:
            assert min_reg >= 1, f"{did}: expected >=1 across all 3 registers, got {reg_counts}"
        per_variant.append({
            "design_id": did,
            "c0_clashes": reg_counts["c0"]["n_mut_clashes"],
            "c2_clashes": reg_counts["c2"]["n_mut_clashes"],
            "c4_clashes": reg_counts["c4"]["n_mut_clashes"],
            "c0_neg_neg": reg_counts["c0"]["n_neg_neg"],
            "c2_neg_neg": reg_counts["c2"]["n_neg_neg"],
            "c4_neg_neg": reg_counts["c4"]["n_neg_neg"],
        })

    return {"holo_opposing_min_A": holo_min, "holo_pairs_A": holo_dists, "variants": per_variant}


def run_dry_tests_2_and_3(out_root: Path) -> Dict[str, Any]:
    """Execute Neon Dry Tests A.6 #2 and #3 on real CIFs on work."""
    base_af3 = Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds")
    base_ch = Path("<DATA_ROOT>/peptide_tag/wave5c_v52/chai1/preds")

    # Dry Test #2: Real-artifact calibration
    specs = [
        ("mpnn3", "w5c_arm2B_s1_mpnn3_E86_Q91_T2", (51, 57), (82, 87), (49, 59), (80, 89), 10, 5),
        ("res3", "w5c_arm2B_s1_res3_E86_Q91_T2", (51, 57), (82, 87), (49, 59), (80, 89), 12, 0),
        ("res1", "w5c_arm2B_s1_res1_T86_E91_T2", (51, 57), (82, 87), (49, 59), (80, 89), 15, 5),
        ("bb04_v04", "tB_B2_s3_T_inv_2_v04", (43, 46), (78, 81), (41, 48), (76, 83), 0, 0),
    ]
    dt2_rows: Dict[str, Any] = {}
    for label, did, w1, w2, h1, h2, exp_af3, exp_ch in specs:
        af3_res = score_apo_zip_dir(base_af3 / f"{did}__apo1x", is_chai1=False, w1=w1, w2=w2, h1=h1, h2=h2)
        ch_res = score_apo_zip_dir(base_ch / f"{did}__apo1x", is_chai1=True, w1=w1, w2=w2, h1=h1, h2=h2)
        assert af3_res["n_models"] == 15 and af3_res["n_zipped"] == exp_af3, f"AF3 {label}: {af3_res['n_zipped']}/{af3_res['n_models']}"
        assert ch_res["n_models"] == 5 and ch_res["n_zipped"] == exp_ch, f"Chai1 {label}: {ch_res['n_zipped']}/{ch_res['n_models']}"
        dt2_rows[label] = {
            "af3_zipped": f"{af3_res['n_zipped']}/{af3_res['n_models']}",
            "af3_d_wall_range_A": [af3_res["min_d_wall_A"], af3_res["max_d_wall_A"]],
            "chai1_zipped": f"{ch_res['n_zipped']}/{ch_res['n_models']}",
            "chai1_d_wall_range_A": [ch_res["min_d_wall_A"], ch_res["max_d_wall_A"]],
        }

    # Dry Test #3: Register-shift coverage on mpnn3 c0, c2, c4, holo
    c0_cif = base_af3 / "w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x/seed-101_sample-0/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_seed-101_sample-0_model.cif"
    c2_cif = base_af3 / "w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x/seed-202_sample-2/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_seed-202_sample-2_model.cif"
    c4_cif = base_af3 / "w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x/seed-101_sample-4/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_seed-101_sample-4_model.cif"
    dt3_res = check_register_shift_coverage(c0_cif, c2_cif, c4_cif, MPNN3_REF_HOLO_CIF)

    rep = {
        "status": "PASS",
        "DryTest_2_AntiZip_Calibration": dt2_rows,
        "DryTest_3_Register_Shift_Coverage": dt3_res,
    }
    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "dry_test_a2_a3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def _score_panel_tier1(
    out_root: Path,
    panel: Sequence[Dict[str, Any]],
    ref_e87_pka: float,
    ref_holo_ca: Optional[np.ndarray],
    profile: str = "legacy",
) -> List[Dict[str, Any]]:
    af3_preds = out_root / "tier1_af3" / "preds"
    ch_preds = out_root / "tier1_chai1" / "preds"
    summary_rows: List[Dict[str, Any]] = []

    for row in panel:
        did = str(row["design_id"])
        apo1_res = score_apo_zip_dir(af3_preds / f"{did}__apo1x", is_chai1=False, h2=(75, 89), ref_holo_ca=ref_holo_ca)
        ch_apo1_res = score_apo_zip_dir(ch_preds / f"{did}__apo1x", is_chai1=True, h2=(75, 89), ref_holo_ca=ref_holo_ca)

        # AF3 holo
        holo_models: List[Dict[str, Any]] = []
        for s_lbl, sdir in find_sample_dirs(af3_preds / f"{did}__holo"):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            ipsae = compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0)
            tri = _eval_holo_bb08_triad(cif_f)
            holo_models.append({
                "sample": s_lbl,
                "ranking_score": float(sc.get("ranking_score", 0.0)),
                "iptm": float(sc.get("iptm", 0.0) or 0.0),
                "ipsae": ipsae,
                "cif_path": str(cif_f),
                **tri,
            })

        best_holo = max(holo_models, key=lambda m: m["ranking_score"]) if holo_models else None
        holo_max_ip = max((m["ipsae"] for m in holo_models), default=0.0)
        holo_med_ip = statistics.median(m["ipsae"] for m in holo_models) if holo_models else 0.0
        holo_max_iptm = max((m["iptm"] for m in holo_models), default=0.0)
        holo_n_cat = sum(1 for m in holo_models if m["cat_strict_pass"])

        # AF3 apo2x
        apo2_ipsaes: List[float] = []
        apo2_iptms: List[float] = []
        for _, sdir in find_sample_dirs(af3_preds / f"{did}__apo2x"):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            if not (sum_f and conf_f):
                continue
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            apo2_ipsaes.append(compute_dunbrack_ipsae(np.asarray(cf["pae"], dtype=float), list(cf["token_chain_ids"]), cutoff=10.0))
            apo2_iptms.append(float(sc.get("iptm", 0.0) or 0.0))
        apo2_max_ip = max(apo2_ipsaes, default=99.0)
        apo2_max_iptm = max(apo2_iptms, default=99.0)
        apo2_med_iptm = statistics.median(apo2_iptms) if apo2_iptms else 99.0

        # Chai-1 holo C-alpha RMSD vs best AF3 holo
        ch_holo_rmsds: List[float] = []
        ch_holo_dir = ch_preds / f"{did}__holo"
        if best_holo and ch_holo_dir.exists():
            af3_ca = _extract_chain_ca(parse_mmcif_chains(Path(best_holo["cif_path"])), "A")
            for cif_f in sorted(ch_holo_dir.glob("pred.model_idx_*.cif")):
                ch_ca = _extract_chain_ca(parse_mmcif_chains(cif_f), "A")
                ch_holo_rmsds.append(kabsch_ca_rmsd(ch_ca, af3_ca))
        ch_holo_min_rmsd = min(ch_holo_rmsds) if ch_holo_rmsds else float("nan")

        # PROPKA E87 pKa on best AF3 holo
        e87_pka = compute_propka_e87_pka(Path(best_holo["cif_path"])) if best_holo else float("nan")
        dpka_e87 = abs(e87_pka - ref_e87_pka) if (math.isfinite(e87_pka) and math.isfinite(ref_e87_pka)) else float("nan")
        pka_ok = (not math.isfinite(dpka_e87)) or (dpka_e87 <= 0.8)

        # Anti-misfold guard in BOTH AF3 and Chai-1
        af3_core_r = apo1_res["med_core_rmsd_A"]
        af3_b34_r = apo1_res["med_b34_rmsd_A"]
        ch_core_r = ch_apo1_res["med_core_rmsd_A"]
        ch_b34_r = ch_apo1_res["med_b34_rmsd_A"]
        fold_guard_ok = bool(
            math.isfinite(af3_core_r) and af3_core_r <= 1.8
            and math.isfinite(af3_b34_r) and af3_b34_r <= 12.0
            and math.isfinite(ch_core_r) and ch_core_r <= 1.8
            and math.isfinite(ch_b34_r) and ch_b34_r <= 12.0
        )

        # Calibrated Tier-1 pass gates (legacy vs Spec A PBS-balanced gates)
        apo2_ok = bool(apo2_max_ip < 0.15 and apo2_max_iptm <= 0.42 and apo2_med_iptm <= 0.35)
        q74_val = float(row.get("q74", 0.0))
        struct_open_bonus = int(
            math.isfinite(apo1_res["med_b34HB"]) and apo1_res["med_b34HB"] >= 4.0
            and math.isfinite(apo1_res["med_b3_plddt"]) and apo1_res["med_b3_plddt"] >= 55.0
            and math.isfinite(apo1_res["med_b4_plddt"]) and apo1_res["med_b4_plddt"] >= 55.0
            and apo1_res["n_hb_zipped"] <= 1
        )
        if profile == "spec_a":
            base_ok = bool(
                fold_guard_ok
                and apo1_res["n_models"] == 15
                and ch_apo1_res["n_models"] == 5
                and ch_apo1_res["n_hb_zipped"] == 0
                and apo1_res["med_d_wall_A"] >= 12.0
                and math.isfinite(apo1_res["med_core_plddt"]) and apo1_res["med_core_plddt"] >= 80.0
                and len(holo_models) == 15
                and holo_med_ip >= 0.86
                and holo_n_cat == 15
                and pka_ok
                and apo2_max_ip < 0.15
                and apo2_med_iptm <= 0.35
                and math.isfinite(apo1_res["med_max_hyd_patch_A2"]) and apo1_res["med_max_hyd_patch_A2"] <= 300.0
                and (-14.0 <= q74_val <= -7.0)
            )
            strict_ok = base_ok and (apo1_res["n_hb_zipped"] == 0)
            rescue_ok = base_ok and (apo1_res["n_hb_zipped"] <= 1)
        else:
            base_ok = bool(
                fold_guard_ok
                and apo1_res["n_models"] == 15
                and ch_apo1_res["n_models"] == 5
                and ch_apo1_res["n_hb_zipped"] == 0
                and apo1_res["med_d_wall_A"] >= 12.5
                and apo1_res["med_ptm"] >= 0.65
                and math.isfinite(apo1_res["med_core_plddt"]) and apo1_res["med_core_plddt"] >= 80.0
                and math.isfinite(apo1_res["med_plddt"]) and apo1_res["med_plddt"] >= 72.0
                and len(holo_models) == 15
                and holo_max_ip >= 0.88
                and holo_med_ip >= 0.86
                and holo_max_iptm >= 0.90
                and holo_n_cat == 15
                and apo2_ok
                and pka_ok
            )
            strict_ok = base_ok and (apo1_res["n_hb_zipped"] == 0)
            rescue_ok = base_ok and (apo1_res["n_hb_zipped"] <= 2)

        summary_rows.append({
            **row,
            "af3_apo1x_hb_zipped": apo1_res["n_hb_zipped"],
            "af3_apo1x_narrow": apo1_res["n_narrow"],
            "af3_apo1x_zipped": apo1_res["n_zipped"],
            "af3_apo1x_n": apo1_res["n_models"],
            "af3_apo1x_med_d_wall_A": apo1_res["med_d_wall_A"],
            "af3_apo1x_min_d_wall_A": apo1_res["min_d_wall_A"],
            "af3_apo1x_med_ptm": apo1_res["med_ptm"],
            "af3_apo1x_med_core_plddt": apo1_res["med_core_plddt"],
            "af3_apo1x_med_plddt": apo1_res["med_plddt"],
            "af3_apo1x_med_core_rmsd_A": af3_core_r,
            "af3_apo1x_med_b34_rmsd_A": af3_b34_r,
            "apo_max_hyd_patch_A2": apo1_res["med_max_hyd_patch_A2"],
            "apo_apolar_sasa_frac": apo1_res["med_apolar_sasa_frac"],
            "apo_b34_apolar_SASA": apo1_res["med_b34_apolar_SASA"],
            "apo_b34HB_med": apo1_res["med_b34HB"],
            "apo_b3_plddt": apo1_res["med_b3_plddt"],
            "apo_b4_plddt": apo1_res["med_b4_plddt"],
            "struct_open_bonus": struct_open_bonus,
            "chai1_apo1x_hb_zipped": ch_apo1_res["n_hb_zipped"],
            "chai1_apo1x_zipped": ch_apo1_res["n_zipped"],
            "chai1_apo1x_n": ch_apo1_res["n_models"],
            "chai1_apo1x_med_d_wall_A": ch_apo1_res["med_d_wall_A"],
            "chai1_apo1x_med_ptm": ch_apo1_res["med_ptm"],
            "chai1_apo1x_med_core_rmsd_A": ch_core_r,
            "chai1_apo1x_med_b34_rmsd_A": ch_b34_r,
            "fold_guard_pass": int(fold_guard_ok),
            "chai1_holo_min_ca_rmsd_A": round(ch_holo_min_rmsd, 3) if math.isfinite(ch_holo_min_rmsd) else float("nan"),
            "af3_holo_max_ipsae": round(holo_max_ip, 4),
            "af3_holo_med_ipsae": round(holo_med_ip, 4),
            "af3_holo_max_iptm": round(holo_max_iptm, 4),
            "af3_holo_n_cat_pass": holo_n_cat,
            "af3_apo2x_max_ipsae": round(apo2_max_ip, 4),
            "af3_apo2x_max_iptm": round(apo2_max_iptm, 4),
            "af3_apo2x_med_iptm": round(apo2_med_iptm, 4),
            "apo2x_gold_bonus": int(apo2_max_iptm < 0.25),
            "propka_e87_pka": round(e87_pka, 2) if math.isfinite(e87_pka) else float("nan"),
            "propka_ref_mpnn3_pka": round(ref_e87_pka, 2) if math.isfinite(ref_e87_pka) else float("nan"),
            "abs_dpka_e87": round(dpka_e87, 2) if math.isfinite(dpka_e87) else float("nan"),
            "tier1_strict_pass": int(strict_ok),
            "tier1_soft_rescue_pass": int(rescue_ok),
            "best_holo_cif": best_holo["cif_path"] if best_holo else "",
        })
    return summary_rows


def run_dry_test_antiflip_regression(parta_root: Path) -> Dict[str, Any]:
    """Neon Real-Artifact Regression Dry Test on completed Opt1A az01..az12 CIFs on work."""
    panel = json.loads((parta_root / "opt1a_manifest.json").read_text())
    ref_e87_pka = compute_propka_e87_pka(MPNN3_REF_HOLO_CIF)
    ref_holo_ca = _load_ref_holo_ca()
    assert ref_holo_ca is not None and len(ref_holo_ca) == 106, "Missing RES3_REF_HOLO_CIF"

    rows = _score_panel_tier1(parta_root, panel, ref_e87_pka, ref_holo_ca)
    by_id = {r["design_id"]: r for r in rows}

    az04 = by_id["az04_mpnn3_combE_E86Q"]
    assert az04["fold_guard_pass"] == 0, f"az04 unexpectedly passed fold_guard: {az04}"
    assert az04["af3_apo1x_med_core_rmsd_A"] >= 3.5, f"az04 AF3 coreR={az04['af3_apo1x_med_core_rmsd_A']}"
    assert az04["af3_apo1x_med_b34_rmsd_A"] > 12.0, f"az04 AF3 b34R={az04['af3_apo1x_med_b34_rmsd_A']}"
    assert az04["chai1_apo1x_med_core_rmsd_A"] >= 3.3, f"az04 Chai1 coreR={az04['chai1_apo1x_med_core_rmsd_A']}"
    assert az04["chai1_apo1x_med_b34_rmsd_A"] > 12.0, f"az04 Chai1 b34R={az04['chai1_apo1x_med_b34_rmsd_A']}"
    assert az04["af3_apo1x_hb_zipped"] >= 14, f"az04 AF3 n_hb_zipped={az04['af3_apo1x_hb_zipped']}"
    assert az04["tier1_strict_pass"] == 0 and az04["tier1_soft_rescue_pass"] == 0

    for mpnn_id in (
        "az02_mpnn3_combE_K79",
        "az04_mpnn3_combE_E86Q",
        "az07_mpnn3_farcat_T82E_S84Q",
        "az09_mpnn3_wedgeYQ_T82E",
        "az11_mpnn3_buttress_IL_combE",
    ):
        assert by_id[mpnn_id]["fold_guard_pass"] == 0, f"{mpnn_id} passed fold_guard!"

    az01 = by_id["az01_res3_combE_K79"]
    assert az01["fold_guard_pass"] == 1, f"az01 failed fold_guard: {az01}"
    assert az01["af3_apo1x_med_core_rmsd_A"] <= 0.7, f"az01 AF3 coreR={az01['af3_apo1x_med_core_rmsd_A']}"
    assert az01["af3_apo1x_med_b34_rmsd_A"] <= 12.0, f"az01 AF3 b34R={az01['af3_apo1x_med_b34_rmsd_A']}"
    assert az01["chai1_apo1x_med_core_rmsd_A"] <= 0.8, f"az01 Chai1 coreR={az01['chai1_apo1x_med_core_rmsd_A']}"
    assert az01["chai1_apo1x_med_b34_rmsd_A"] <= 12.0, f"az01 Chai1 b34R={az01['chai1_apo1x_med_b34_rmsd_A']}"
    assert az01["af3_apo1x_hb_zipped"] == 3, f"az01 AF3 n_hb_zipped={az01['af3_apo1x_hb_zipped']}"
    assert az01["chai1_apo1x_hb_zipped"] == 0, f"az01 Chai1 n_hb_zipped={az01['chai1_apo1x_hb_zipped']}"
    assert az01["af3_apo2x_max_ipsae"] == 0.0, f"az01 apo2x max_ipsae={az01['af3_apo2x_max_ipsae']}"
    assert az01["af3_apo2x_max_iptm"] <= 0.42, f"az01 apo2x max_iptm={az01['af3_apo2x_max_iptm']}"
    assert az01["af3_apo2x_med_iptm"] <= 0.35, f"az01 apo2x med_iptm={az01['af3_apo2x_med_iptm']}"
    assert az01["af3_apo1x_med_core_plddt"] >= 80.0, f"az01 core_plddt={az01['af3_apo1x_med_core_plddt']}"
    assert az01["af3_apo1x_med_plddt"] >= 72.0, f"az01 med_plddt={az01['af3_apo1x_med_plddt']}"

    cols = (
        "design_id",
        "fold_guard_pass",
        "af3_apo1x_hb_zipped",
        "af3_apo1x_narrow",
        "af3_apo1x_med_d_wall_A",
        "af3_apo1x_med_ptm",
        "af3_apo1x_med_core_plddt",
        "af3_apo1x_med_plddt",
        "af3_apo1x_med_core_rmsd_A",
        "af3_apo1x_med_b34_rmsd_A",
        "chai1_apo1x_hb_zipped",
        "chai1_apo1x_med_core_rmsd_A",
        "chai1_apo1x_med_b34_rmsd_A",
        "af3_holo_max_ipsae",
        "af3_holo_med_ipsae",
        "af3_holo_n_cat_pass",
        "af3_apo2x_max_ipsae",
        "af3_apo2x_max_iptm",
        "af3_apo2x_med_iptm",
        "abs_dpka_e87",
    )
    compact = [{c: r[c] for c in cols} for r in rows]
    rep = {
        "status": "PASS",
        "az04_failed_antiflip": True,
        "az01_passed_native_fold_and_calibrated_gates": True,
        "az04": {c: az04[c] for c in cols},
        "az01": {c: az01[c] for c in cols},
        "all_12_variants": compact,
    }
    (parta_root / "dry_test_antiflip_regression.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def run_dry_test_spec_a_sasa(out_root: Path) -> Dict[str, Any]:
    """Neon Dry Test A.4 #2: Real-artifact SASA/patch & b34HB/fold-guard calibration on Spy003, az13, az16."""
    spy_cif = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_apo_spy003/af3_apo_spy003_model.cif")
    spy_surf = compute_apo_surface_and_b34_metrics(spy_cif, conf_obj=None)
    assert 300.0 <= spy_surf["max_hyd_patch_A2"] <= 380.0, f"Spy003 max_hyd_patch_A2={spy_surf['max_hyd_patch_A2']}"
    assert 42.0 <= spy_surf["apolar_sasa_frac"] <= 47.0, f"Spy003 apolar_frac={spy_surf['apolar_sasa_frac']}"

    ref_holo_ca = _load_ref_holo_ca()
    v2_af3 = Path("<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_af3/preds")
    v2_ch = Path("<DATA_ROOT>/peptide_tag/option1/partA_v2/tier1_chai1/preds")

    az13_af3 = score_apo_zip_dir(v2_af3 / "az13_res3_combE_I76_K79__apo1x", is_chai1=False, h2=(75, 89), ref_holo_ca=ref_holo_ca)
    az13_ch = score_apo_zip_dir(v2_ch / "az13_res3_combE_I76_K79__apo1x", is_chai1=True, h2=(75, 89), ref_holo_ca=ref_holo_ca)
    az13_fg = (
        az13_af3["med_core_rmsd_A"] <= 1.8 and az13_af3["med_b34_rmsd_A"] <= 12.0
        and az13_ch["med_core_rmsd_A"] <= 1.8 and az13_ch["med_b34_rmsd_A"] <= 12.0
    )
    assert az13_af3["med_b34HB"] == 4.0, f"az13 med_b34HB={az13_af3['med_b34HB']}"
    assert az13_af3["med_max_hyd_patch_A2"] <= 180.0, f"az13 patch={az13_af3['med_max_hyd_patch_A2']}"
    assert az13_fg, f"az13 failed fold_guard: af3=({az13_af3['med_core_rmsd_A']},{az13_af3['med_b34_rmsd_A']})"

    az16_af3 = score_apo_zip_dir(v2_af3 / "az16_res3_combE_I76_K77_Q78_K79__apo1x", is_chai1=False, h2=(75, 89), ref_holo_ca=ref_holo_ca)
    az16_ch = score_apo_zip_dir(v2_ch / "az16_res3_combE_I76_K77_Q78_K79__apo1x", is_chai1=True, h2=(75, 89), ref_holo_ca=ref_holo_ca)
    az16_fg = (
        az16_af3["med_core_rmsd_A"] <= 1.8 and az16_af3["med_b34_rmsd_A"] <= 12.0
        and az16_ch["med_core_rmsd_A"] <= 1.8 and az16_ch["med_b34_rmsd_A"] <= 12.0
    )
    assert not az16_fg, "az16 unexpectedly passed fold_guard"
    assert az16_af3["med_core_rmsd_A"] >= 2.5, f"az16 coreR={az16_af3['med_core_rmsd_A']}"
    assert az16_af3["med_b34_rmsd_A"] >= 18.0, f"az16 b34R={az16_af3['med_b34_rmsd_A']}"

    rep = {
        "dry_test": "SpecA_A4_2_RealArtifact_SASA_Patch_And_FoldGuard",
        "status": "PASS",
        "Spy003_apo": {
            "max_hyd_patch_A2": spy_surf["max_hyd_patch_A2"],
            "apolar_sasa_frac": spy_surf["apolar_sasa_frac"],
        },
        "az13_apo1x": {
            "med_b34HB": az13_af3["med_b34HB"],
            "med_max_hyd_patch_A2": az13_af3["med_max_hyd_patch_A2"],
            "med_core_rmsd_A": az13_af3["med_core_rmsd_A"],
            "med_b34_rmsd_A": az13_af3["med_b34_rmsd_A"],
            "fold_guard_pass": az13_fg,
        },
        "az16_apo1x": {
            "med_core_rmsd_A": az16_af3["med_core_rmsd_A"],
            "med_b34_rmsd_A": az16_af3["med_b34_rmsd_A"],
            "fold_guard_pass": az16_fg,
        },
    }
    out_root.mkdir(parents=True, exist_ok=True)
    (out_root / "dry_test_spec_a_sasa.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def score_tier1(out_root: Path, max_tier2: int = 4, profile: str = "legacy") -> List[Dict[str, Any]]:
    panel = json.loads((out_root / "opt1a_manifest.json").read_text())
    ref_e87_pka = compute_propka_e87_pka(MPNN3_REF_HOLO_CIF)
    ref_holo_ca = _load_ref_holo_ca()
    summary_rows = _score_panel_tier1(out_root, panel, ref_e87_pka, ref_holo_ca, profile=profile)
    strict_winners = [r for r in summary_rows if r["tier1_strict_pass"]]
    rescue_winners = [r for r in summary_rows if (not r["tier1_strict_pass"]) and r["tier1_soft_rescue_pass"]]

    _write_tsv(out_root / "tier1_summary.tsv", summary_rows)
    if profile == "spec_a":
        selected = strict_winners + rescue_winners
        selected.sort(
            key=lambda r: (
                r["af3_apo1x_hb_zipped"],
                -r["struct_open_bonus"],
                -r["af3_apo1x_med_d_wall_A"],
                -r["af3_holo_med_ipsae"],
            )
        )
    else:
        selected = strict_winners if strict_winners else rescue_winners
        selected.sort(key=lambda r: (r["af3_apo1x_hb_zipped"], -r["af3_apo1x_med_d_wall_A"], -r["af3_holo_med_ipsae"]))
    selected = selected[:max_tier2]
    (out_root / "tier1_winners.json").write_text(json.dumps(selected, indent=2) + "\n")
    (out_root / ".done_opt1a_tier1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} strict={len(strict_winners)} rescue={len(rescue_winners)} promoted={len(selected)}\n"
    )
    print(f"[Opt1A Tier-1 ({profile})] strict={len(strict_winners)} rescue={len(rescue_winners)} promoted={len(selected)}", flush=True)
    return selected


def score_tier2(out_root: Path, winners_json: Optional[Path] = None) -> List[Dict[str, Any]]:
    t2_root = out_root / "tier2_af3"
    jobs = json.loads((t2_root / "tier2_jobs_meta.json").read_text()) if (t2_root / "tier2_jobs_meta.json").exists() else []
    win_p = winners_json or (out_root / "tier1_winners.json")
    winners = json.loads(win_p.read_text()) if win_p.exists() else []
    if not winners or not jobs:
        (out_root / "opt1a_final_winners.json").write_text("[]\n")
        (out_root / ".done_opt1a_tier2").write_text("DONE empty=0\n")
        return []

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
            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            tc = list(cf["token_chain_ids"])
            ipsae = compute_dunbrack_ipsae(pae, tc, cutoff=10.0) if len(set(tc)) >= 2 else 0.0
            iptm = float(sc.get("iptm", 0.0) or 0.0)
            ptm = float(sc.get("ptm", float("nan")))
            rs = float(sc.get("ranking_score", 0.0))
            cs = parse_mmcif_chains(cif_f)
            row = {"job_id": jid, "sample": s_lbl, "ptm": ptm, "iptm": iptm, "ipsae": ipsae, "ranking_score": rs, "cif_path": str(cif_f)}
            if job.get("host") is not None and job.get("insert_range") is not None:
                lpad = tuple(job.get("linker_pad", (2, 2)))
                hm = compute_flank_aligned_host_metrics_v5c(
                    cs, job["host"], job["host_chain"], job["catcher_chain"], tuple(job["insert_range"]), lpad, host_ref_cache  # type: ignore[arg-type]
                )
                lm = score_af3_loop_v5c(
                    conf_f, cif_f, host=job["host"], host_chain=job["host_chain"], catcher_chain=job["catcher_chain"],
                    tag_range_1based=tuple(job["insert_range"]), linker_pad=lpad, cal_json=DEFAULT_CAL_JSON,  # type: ignore[arg-type]
                )
                row.update(hm)
                row.update(lm)
            if job.get("tier2_group") == "single_cys" and job["eval_mode"] == "holo":
                row.update(_eval_holo_bb08_triad(cif_f))
            by_dm[(job["design_id"], job["eval_mode"])].append(row)

    # Run universal exit & Cys on WT Tier-1 winners
    exit_manifest = []
    for w in winners:
        did = w["design_id"]
        apo_dir = out_root / "tier1_af3" / "preds" / f"{did}__apo1x"
        holo_dir = out_root / "tier1_af3" / "preds" / f"{did}__holo"
        exit_manifest.append({
            "id": did,
            "catcher_chain": "A",
            "tag_chain": "B",
            "holo_path": str(holo_dir),
            "apo_path": str(apo_dir),
            "af3_chimeric_loop_status": "PASS",
            "af3_loop_0clash": True,
            "triad": {"lys": ["A", 95], "asx": ["B", 13], "acid_base": ["A", 87]},
        })
    ec_map: Dict[str, Any] = {}
    if exit_manifest and MTGASE_PREP_PYTHON.exists():
        ec_man_p = t2_root / "exit_cys_manifest.json"
        ec_tsv_p = t2_root / "exit_cys.tsv"
        ec_json_p = t2_root / "exit_cys.json"
        ec_man_p.write_text(json.dumps(exit_manifest, indent=2) + "\n")
        subprocess.run(
            [str(MTGASE_PREP_PYTHON), str(WAVE4_DIR / "score_universal_exit_and_cys.py"),
             "--input-manifest", str(ec_man_p), "--out-tsv", str(ec_tsv_p), "--out-json", str(ec_json_p),
             "--max-rigid-graze-nch", "2"],
            check=True,
        )
        if ec_json_p.exists():
            ec_map = {r["id"]: r for r in json.loads(ec_json_p.read_text())}

    t2_rows: List[Dict[str, Any]] = []
    final_winners: List[Dict[str, Any]] = []
    for w in winners:
        did = w["design_id"]
        def _host_pass(mode: str, floor: float) -> Tuple[bool, float, int]:
            lst = by_dm.get((did, mode), [])
            ok_rows = [r for r in lst if r.get("ipsae_tag", 0.0) >= floor and r.get("ipsae_nontag_cargo", 99.0) <= 0.10 and r.get("heavy_clashes_lt2p2A", -1) == 0]
            max_ip = max((r.get("ipsae_tag", 0.0) for r in lst), default=0.0)
            min_cl = min((r.get("heavy_clashes_lt2p2A", 99) for r in lst if r.get("heavy_clashes_lt2p2A", -1) >= 0), default=99)
            return bool(ok_rows), round(max_ip, 4), min_cl

        ok_g172, ip_g172, cl_g172 = _host_pass("loop_gfp_172_GGGGS", 0.70)
        ok_g22, ip_g22, cl_g22 = _host_pass("loop_gfp_22_GGGGS", 0.70)
        ok_halo, ip_halo, cl_halo = _host_pass("loop_halo", 0.70)
        ok_ch3, ip_ch3, cl_ch3 = _host_pass("igg_ch3_s428_GGGGS", 0.70)
        ok_hcc, ip_hcc, cl_hcc = _host_pass("igg_hc_c", 0.60)
        scr_med = statistics.median(r["ipsae"] for r in by_dm.get((did, "tag_scrambled"), [])) if by_dm.get((did, "tag_scrambled")) else 99.0

        mut_id = f"{did}__D37C"
        cys_h = by_dm.get((mut_id, "holo"), [])
        cys_a2 = by_dm.get((mut_id, "apo2x"), [])
        cys_h_ip = max((r["ipsae"] for r in cys_h), default=0.0)
        cys_a2_ip = max((r["ipsae"] for r in cys_a2), default=99.0)
        cys_a2_iptm = max((r["iptm"] for r in cys_a2), default=99.0)
        cys_a2_med_iptm = statistics.median(r["iptm"] for r in cys_a2) if cys_a2 else 99.0
        cys_n_cat = sum(1 for r in cys_h if r.get("cat_strict_pass"))

        ec = ec_map.get(did, {})
        cys_tier = ec.get("cys_top1_tier", "NONE")
        dye_az = int(ec.get("cys_top1_metrics", {}).get("dye65_min_open_az", 0)) if ec else 0

        t2_pass = bool(
            ok_g172 and ok_g22 and ok_halo and ok_ch3 and ok_hcc
            and scr_med < 0.15
            and cys_h_ip >= 0.80 and cys_n_cat >= 4
            and cys_a2_ip < 0.15 and cys_a2_iptm <= 0.42 and cys_a2_med_iptm <= 0.35
        )
        rec = {
            "design_id": did,
            "gfp172_ipsae": ip_g172, "gfp172_clashes": cl_g172,
            "gfp22_ipsae": ip_g22, "gfp22_clashes": cl_g22,
            "halo_ipsae": ip_halo, "halo_clashes": cl_halo,
            "ch3_ipsae": ip_ch3, "ch3_clashes": cl_ch3,
            "hcc_ipsae": ip_hcc, "hcc_clashes": cl_hcc,
            "tag_scr_med_ipsae": round(scr_med, 4),
            "d37c_holo_max_ipsae": round(cys_h_ip, 4),
            "d37c_holo_n_cat": cys_n_cat,
            "d37c_apo2x_max_ipsae": round(cys_a2_ip, 4),
            "d37c_apo2x_max_iptm": round(cys_a2_iptm, 4),
            "cys_top1_res": ec.get("cys_top1_res", ""),
            "cys_top1_tier": cys_tier,
            "dye65_min_open_az": dye_az,
            "tier2_pass": int(t2_pass),
        }
        t2_rows.append(rec)
        if t2_pass:
            final_winners.append({**w, **rec})

    _write_tsv(out_root / "tier2_summary.tsv", t2_rows)
    (out_root / "opt1a_final_winners.json").write_text(json.dumps(final_winners, indent=2) + "\n")
    (out_root / ".done_opt1a_tier2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} winners={len(final_winners)}\n"
    )
    return final_winners


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--stage", choices=["tier1", "tier2"], default="tier1")
    ap.add_argument("--max-tier2", type=int, default=4)
    ap.add_argument("--profile", choices=["legacy", "spec_a"], default="legacy")
    ap.add_argument("--winners-json", type=Path, default=None)
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--dry-test-spec-a", action="store_true")
    ap.add_argument("--regression-test", action="store_true")
    args = ap.parse_args()

    if args.dry_test_spec_a:
        rep = run_dry_test_spec_a_sasa(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0
    if args.regression_test:
        rep = run_dry_test_antiflip_regression(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0
    if args.dry_test:
        rep = run_dry_tests_2_and_3(args.out_root)
        if (args.out_root / "opt1a_manifest.json").exists() and (args.out_root / "tier1_af3" / "preds").exists():
            rep["DryTest_4_AntiMisfold_Regression"] = run_dry_test_antiflip_regression(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0
    if args.stage == "tier1":
        score_tier1(args.out_root, max_tier2=args.max_tier2, profile=args.profile)
        return 0
    if args.stage == "tier2":
        score_tier2(args.out_root, winners_json=args.winners_json)
        return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
