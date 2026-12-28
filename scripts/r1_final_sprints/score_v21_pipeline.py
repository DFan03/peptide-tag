#!/usr/bin/env python3
"""
Locked Calibrated 4-Pillar v2.1 Scoring & Gating Pipeline (2026-12-16).

Implements all 5 locked v2.1 modules:
  (a) 3-seed averaged Rosetta InterfaceAnalyzerMover with -packstat::oversample 100
      (Tier-1 dG <= -65.0, packstat >= 0.675, sc >= 0.755 + BORDERLINE_REVIEW for L_tag <= 13 aa).
  (b) Pillar 0b de novo apo1x cleft-wall core-masked delta-gap (|mean| <= 2.5, p10 >= -3.0, p90 <= +4.0,
      wHB_core < 2, core_nnHB < 5, fail-closed NaN) + Pillar 0 hard sequence bans.
  (c) PROPKA3 de-double-counted cycA = intK - intA + W_KA <= 3.8 & intA >= 5.5 (Lys-Asp)
      + chemistry-stratified dpka = pKa_Lys - pKa_Acid (<= 3.5 Lys-Asp; <= 2.5 & pKa_Lys <= 8.5 Lys-Asn)
      + catalytic acid shift >= +2.0 (>= 6.5 Glu, >= 5.8 Asp).
  (d) Patched AIMNet2 Check A (RC_neut 2/1/1, fmax=0.02, 200 steps, post-opt nH==(2,1,1),
      d(Glu-Lys) >= 3.1 A, d(GLH_HE2, K_NZ) >= 3.0 A) + Check B (Hookean rt=1.08 A, k=30 eV/A^2
      proton-tether ddE_PT vs Spy003).
  (e) MD Pillar 3b (>= 2/3 AF3-started replicates passing individually; fail-closed on missing
      directional HE2->OD2 when hbTri < 0.25 for Lys-Asp; fallback mean_d_glu_leave_rank_A).
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

REPO_ROOT = Path(__file__).resolve().parent.parent.parent
if str(REPO_ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(REPO_ROOT / "scripts"))
from v3_gates import (
    chem_key,
    eval_stage2b_ti_v3,
    eval_stage2c_apo_v3,
    load_gates_v3,
)

ROSETTA_BIN = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/rosetta_scripts.mpi.linuxgccrelease"
SCORE_JD2_BIN = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/score_jd2.mpi.linuxgccrelease"
ROSETTA_DB = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/database"
_QM_DFT_PY_CANDIDATES: tuple[str, ...] = (
    "<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python",
    "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python",
    "/data/miniforge3/envs/mtgase_prep/bin/python",
)


def _first_existing_path(candidates: tuple[str, ...]) -> str:
    for cand in candidates:
        if Path(cand).exists():
            return cand
    return candidates[0]


QM_DFT_PY = _first_existing_path(_QM_DFT_PY_CANDIDATES)
MD_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python" if Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python").exists() else sys.executable
AIMNET_PY = "<DATA_ROOT>/miniforge3/envs/torch/bin/python"
TORCH_DEPS = "<DATA_ROOT>/peptide_tag/_sota_pydeps_torch"

ROSETTA_IA_V21_XML = """<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref15" weights="ref2015"/>
    <ScoreFunction name="ref15_cst" weights="ref2015">
      <Reweight scoretype="coordinate_constraint" weight="1.0"/>
    </ScoreFunction>
  </SCOREFXNS>
  <MOVERS>
    <FastRelax name="relax" scorefxn="ref15_cst" repeats="1" ramp_down_constraints="false"/>
    <InterfaceAnalyzerMover name="ia" scorefxn="ref15" packstat="true" interface_sc="true"
                            pack_input="false" pack_separated="true" interface="A_B" tracer="false"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover_name="relax"/>
    <Add mover_name="ia"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
"""


# ---------------------------------------------------------------------------
# (b) Pillar 0 sequence hygiene + Pillar 0b cleft-wall core-masked delta-gap
# ---------------------------------------------------------------------------

_RE_NGLY = re.compile(r"N[^P][ST]")
_RE_FURIN = re.compile(r"R.[KR]R")


def check_p0_seq_hygiene_v21(
    catcher_seq: str,
    tag_seq: str,
    chem: str,
    lys_ref: tuple[str, int] | None = None,
    asx_ref: tuple[str, int] | None = None,
) -> tuple[bool, list[str]]:
    """Hard v2.1 sequence hygiene: 0-Cys, 0 N-glycan, 0 furin, 0 NG on Tag, 0 NG/NS +-2 of reactive Asn, 0 DG at reactive Asp."""
    fails: list[str] = []
    if "C" in catcher_seq or "C" in tag_seq:
        fails.append("HAS_CYS")
    if _RE_NGLY.search(catcher_seq) or _RE_NGLY.search(tag_seq):
        fails.append("HAS_NGLYCAN")
    if _RE_FURIN.search(catcher_seq) or _RE_FURIN.search(tag_seq):
        fails.append("HAS_FURIN")
    if "NG" in tag_seq:
        fails.append("TAG_NG_DEAMID")
    if asx_ref is not None:
        ch, pos = asx_ref
        seq = catcher_seq if ch == "A" else tag_seq
        i0 = pos - 1
        if 0 <= i0 < len(seq):
            if chem == "Lys-Asp":
                if i0 + 1 < len(seq) and seq[i0 : i0 + 2] == "DG":
                    fails.append("REACTIVE_DG")
            else:
                for st in (i0 - 2, i0 - 1, i0, i0 + 1):
                    if 0 <= st and st + 2 <= len(seq) and seq[st : st + 2] in ("NG", "NS"):
                        fails.append("REACTIVE_ASN_NG_NS")
                        break
    return len(fails) == 0, fails


def check_p0_seq_soft_flags_v21(
    catcher_seq: str,
    tag_seq: str,
    chem: str,
    asx_ref: tuple[str, int] | None = None,
) -> list[str]:
    """Soft developability flags: reactive DS@Asx, total DG count, and Tag dibasic motifs (KK/KR/RK/RR)."""
    flags: list[str] = []
    if asx_ref is not None and chem == "Lys-Asp":
        ch, pos = asx_ref
        seq = catcher_seq if ch == "A" else tag_seq
        i0 = pos - 1
        if 0 <= i0 and i0 + 2 <= len(seq) and seq[i0 : i0 + 2] == "DS":
            flags.append("REACTIVE_DS")
    total_dg = catcher_seq.count("DG") + tag_seq.count("DG")
    if total_dg > 0:
        flags.append(f"TOTAL_DG:{total_dg}")
    if any(m in tag_seq for m in ("KK", "KR", "RK", "RR")):
        flags.append("TAG_DIBASIC")
    return flags


def _ca_and_plddt_by_res(cif_path: Path, chain_id: str = "A") -> tuple[dict[int, np.ndarray], dict[int, float]]:
    st = gemmi.read_structure(str(cif_path))
    ch = st[0][chain_id]
    ca: dict[int, np.ndarray] = {}
    plddt: dict[int, float] = {}
    for r in ch:
        if "CA" in r:
            at = r.sole_atom("CA")
            ca[int(r.seqid.num)] = np.array([at.pos.x, at.pos.y, at.pos.z], dtype=float)
            plddt[int(r.seqid.num)] = float(at.b_iso)
    return ca, plddt


def _backbone_hb_pairs(cif_path: Path, chain_id: str = "A", allowed_res: set[int] | None = None) -> set[tuple[int, int]]:
    st = gemmi.read_structure(str(cif_path))
    ch = st[0][chain_id]
    n_pts, o_pts = {}, {}
    for r in ch:
        rn = int(r.seqid.num)
        if allowed_res is not None and rn not in allowed_res:
            continue
        if "N" in r:
            at = r.sole_atom("N")
            n_pts[rn] = np.array([at.pos.x, at.pos.y, at.pos.z], dtype=float)
        if "O" in r:
            at = r.sole_atom("O")
            o_pts[rn] = np.array([at.pos.x, at.pos.y, at.pos.z], dtype=float)
    hbs: set[tuple[int, int]] = set()
    for i, pn in n_pts.items():
        for j, po in o_pts.items():
            if abs(i - j) >= 3 and float(np.linalg.norm(pn - po)) <= 3.5:
                hbs.add((min(i, j), max(i, j)))
    return hbs


def _cleft_wall_pairs(holo_cif: Path, plddt_min: float = 75.0, min_seq_sep: int = 8) -> tuple[list[tuple[int, int, float]], set[int]]:
    """Def A: Catcher residues A_i contacting Tag Chain B at d_heavy <= 5.0 A, paired with |i-j|>=8 & d_CA in [7.5, 18.0] A."""
    st = gemmi.read_structure(str(holo_cif))
    mdl = st[0]
    ch_a = mdl["A"]
    ch_b = mdl["B"]
    b_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in ch_b for a in r if a.element.name != "H"], dtype=float)
    wall_res: list[tuple[int, np.ndarray]] = []
    for r in ch_a:
        if "CA" not in r:
            continue
        ca_at = r.sole_atom("CA")
        if float(ca_at.b_iso) < plddt_min:
            continue
        a_pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H"], dtype=float)
        if len(a_pts) == 0 or len(b_pts) == 0:
            continue
        d_ab = float(np.linalg.norm(a_pts[:, None, :] - b_pts[None, :, :], axis=-1).min())
        if d_ab <= 5.0:
            wall_res.append((int(r.seqid.num), np.array([ca_at.pos.x, ca_at.pos.y, ca_at.pos.z], dtype=float)))

    pairs: list[tuple[int, int, float]] = []
    for i in range(len(wall_res)):
        for j in range(i + 1, len(wall_res)):
            ri, pi = wall_res[i]
            rj, pj = wall_res[j]
            if abs(rj - ri) < min_seq_sep:
                continue
            d_ca = float(np.linalg.norm(pi - pj))
            if 7.5 <= d_ca <= 18.0:
                pairs.append((ri, rj, d_ca))
    return pairs, {r for r, _ in wall_res}


def compute_pillar0b_apo1x_deltagap(
    apo1x_pred_dir: Path,
    holo_top1_cif: Path,
    triad_catcher_res: list[int] | None = None,
    check_core_nnhb: bool = True,
) -> dict[str, Any]:
    """Compute Pillar 0b (v3.1) cleft-wall core-masked delta-gap across apo1x AF3 models vs holo top-1.

    v3.1 fix (p0b_v31): Compute apo_hb4 on holo-defined core_res (apo_core_hb),
    dropping the legacy apo_hi_res pLDDT>=75 double-mask that deleted intact H-bonds
    when empty-cleft rim residues dipped to pLDDT 65-74.
    """
    g_all = load_gates_v3()
    s1a_cfg = g_all["stage1a_post_af3"]
    p0b_cfg = g_all.get("p0b_v31", {})
    ptm_min = float(p0b_cfg.get("ptm_min", s1a_cfg["apo1x_ptm_mean_min"]))
    abs_dgap_max = float(p0b_cfg.get("abs_dgap_mean_max", 2.5))
    dgap_p10_min = float(p0b_cfg.get("dgap_p10_min", -3.5))
    dgap_p90_max = float(p0b_cfg.get("dgap_p90_max", 4.0))
    core_pl_min = float(p0b_cfg.get("core_plddt_min", 75.0))
    tri_pl_min = float(p0b_cfg.get("triad_win_plddt_min", 68.0))
    whb_lt = int(p0b_cfg.get("wHB_core_lt", 2))
    max_nnhb = int(p0b_cfg.get("core_nnHB_max", s1a_cfg["p0b_max_nnHB"]))
    hb_frac_min = float(p0b_cfg.get("unmasked_core_hb_frac_min", 0.75))
    wall_ge75_min = float(p0b_cfg.get("frac_wall_ge75_min", 0.60))
    s1a_frac_min = float(p0b_cfg.get("s1a_pass_frac_min", 0.40))

    pairs, wall_set = _cleft_wall_pairs(holo_top1_cif, plddt_min=75.0, min_seq_sep=8)
    _, holo_plddt = _ca_and_plddt_by_res(holo_top1_cif, "A")
    core_res = {r for r, pl in holo_plddt.items() if pl >= 75.0}
    holo_core_hb = _backbone_hb_pairs(holo_top1_cif, "A", core_res)
    holo_hb4 = {(i, j) for (i, j) in holo_core_hb if abs(i - j) >= 4}

    apo1x_pred_dir = Path(apo1x_pred_dir)
    if not apo1x_pred_dir.is_dir():
        raise FileNotFoundError(f"Missing apo1x prediction directory: {apo1x_pred_dir}")
    model_cifs = sorted(apo1x_pred_dir.glob("seed-*_sample-*/*_model.cif"))
    if not model_cifs:
        top_cif = next(apo1x_pred_dir.glob("*_model.cif"), None)
        if top_cif is not None:
            model_cifs = [top_cif]
    if not model_cifs:
        raise FileNotFoundError(f"No *_model.cif files found in apo1x prediction directory: {apo1x_pred_dir}")

    n_pass = 0
    per_model: list[dict[str, Any]] = []
    for mc in model_cifs:
        sum_p = mc.parent / mc.name.replace("_model.cif", "_summary_confidences.json")
        ptm = float(json.loads(sum_p.read_text()).get("ptm", float("nan"))) if sum_p.exists() else float("nan")
        ca, plddt = _ca_and_plddt_by_res(mc, "A")
        dgaps = [float(np.linalg.norm(ca[i] - ca[j])) - d_h for i, j, d_h in pairs if i in ca and j in ca]
        if not dgaps or not core_res:
            per_model.append({
                "model_cif": str(mc),
                "ptm": round(ptm, 3) if math.isfinite(ptm) else float("nan"),
                "dgap_mean": float("nan"),
                "dgap_p10": float("nan"),
                "dgap_p90": float("nan"),
                "core_plddt": float("nan"),
                "triad_win_plddt": float("nan"),
                "wHB_core": 0,
                "core_nnHB": 0,
                "preformed_core_bb_hb": 0,
                "preformed_core_hb_frac": 0.0,
                "unmasked_core_hb_frac": 0.0,
                "frac_wall_plddt_ge75": 0.0,
                "ok_m": False,
                "pass": False,
                "reason": "empty_dgaps_or_core",
            })
            continue
        dg_arr = np.asarray(dgaps, dtype=float)
        dg_mean = float(np.mean(dg_arr))
        dg_p10 = float(np.percentile(dg_arr, 10))
        dg_p90 = float(np.percentile(dg_arr, 90))
        core_pl = float(np.mean([plddt[r] for r in core_res if r in plddt])) if all(r in plddt for r in core_res) else float("nan")
        tri_win_pl = float("nan")
        if triad_catcher_res:
            win_r = {r + off for r in triad_catcher_res for off in (-2, -1, 0, 1, 2)}
            vals = [plddt[r] for r in win_r if r in plddt]
            if vals:
                tri_win_pl = float(np.mean(vals))

        # p0b_v31: compute apo_hb4 on holo-defined core_res WITHOUT apo_hi_res pLDDT double-mask
        apo_core_hb = _backbone_hb_pairs(mc, "A", core_res)
        apo_hb4 = {(i, j) for (i, j) in apo_core_hb if abs(i - j) >= 4}
        preformed_core_bb_hb = len(apo_hb4 & holo_hb4)
        unmasked_core_hb_frac = preformed_core_bb_hb / max(1, len(holo_hb4))
        frac_wall_ge75 = (
            sum(1 for r in wall_set if plddt.get(r, 0.0) >= 75.0) / max(1, len(wall_set))
        ) if wall_set else 1.0
        nn_hb = apo_core_hb - holo_core_hb
        core_nnhb = len(nn_hb)
        whb_core = sum(1 for i, j in nn_hb if i in wall_set and j in wall_set and abs(i - j) >= 8)

        hb_ok = (unmasked_core_hb_frac >= hb_frac_min) if holo_hb4 else True
        ok_m = (
            math.isfinite(ptm) and ptm >= ptm_min
            and abs(dg_mean) <= abs_dgap_max
            and dg_p10 >= dgap_p10_min
            and dg_p90 <= dgap_p90_max
            and math.isfinite(core_pl) and core_pl >= core_pl_min
            and (not triad_catcher_res or (math.isfinite(tri_win_pl) and tri_win_pl >= tri_pl_min))
            and whb_core < whb_lt
            and (not check_core_nnhb or core_nnhb <= max_nnhb)
            and hb_ok
            and frac_wall_ge75 >= wall_ge75_min
        )
        if ok_m:
            n_pass += 1
        per_model.append({
            "ptm": round(ptm, 3) if math.isfinite(ptm) else float("nan"),
            "dgap_mean": round(dg_mean, 3),
            "dgap_p10": round(dg_p10, 3),
            "dgap_p90": round(dg_p90, 3),
            "core_plddt": round(core_pl, 2) if math.isfinite(core_pl) else float("nan"),
            "triad_win_plddt": round(tri_win_pl, 2) if math.isfinite(tri_win_pl) else float("nan"),
            "wHB_core": whb_core,
            "core_nnHB": core_nnhb,
            "preformed_core_bb_hb": preformed_core_bb_hb,
            "preformed_core_hb_frac": round(unmasked_core_hb_frac, 4),
            "unmasked_core_hb_frac": round(unmasked_core_hb_frac, 4),
            "frac_wall_plddt_ge75": round(frac_wall_ge75, 4),
            "pass": ok_m,
        })

    n_tot = len(model_cifs)
    p0b_pass_frac = (n_pass / n_tot) if n_tot else 0.0
    return {
        "n_models": n_tot,
        "n_pass": n_pass,
        "n_pairs": len(pairs),
        "p0b_pass_frac_v31": round(p0b_pass_frac, 4),
        "p0b_pass": (n_tot > 0 and p0b_pass_frac >= s1a_frac_min),
        "p0b_version": "p0b_v31",
        "dgap_mean_med": round(float(np.median([m["dgap_mean"] for m in per_model])), 3) if per_model else float("nan"),
        "dgap_p10_med": round(float(np.median([m["dgap_p10"] for m in per_model])), 3) if per_model else float("nan"),
        "dgap_p90_med": round(float(np.median([m["dgap_p90"] for m in per_model])), 3) if per_model else float("nan"),
        "wHB_core_med": round(float(np.median([m["wHB_core"] for m in per_model])), 1) if per_model else float("nan"),
        "core_nnHB_med": round(float(np.median([m["core_nnHB"] for m in per_model])), 1) if per_model else float("nan"),
        "preformed_core_bb_hb_med": round(float(np.median([m["preformed_core_bb_hb"] for m in per_model])), 1) if per_model else 0.0,
        "unmasked_core_hb_frac_med": round(float(np.median([m["unmasked_core_hb_frac"] for m in per_model])), 4) if per_model else float("nan"),
        "ptm_med": round(float(np.nanmedian([m["ptm"] for m in per_model])), 3) if per_model else float("nan"),
    }


# ---------------------------------------------------------------------------
# (a) 3-seed averaged Rosetta InterfaceAnalyzer with -packstat::oversample 100
# ---------------------------------------------------------------------------

def build_rosetta_ia_v21_xml(triad_refs: tuple[tuple[str, int], ...] | None = None) -> str:
    """Build RosettaScripts XML for FastRelax (optionally Arm B Triad-Cst sd=0.20 A + Shell1 sd=0.50 A) + InterfaceAnalyzer."""
    if not triad_refs:
        return ROSETTA_IA_V21_XML
    resnums = ",".join(f"{int(pos)}{ch}" for ch, pos in triad_refs)
    return f"""<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref15" weights="ref2015"/>
    <ScoreFunction name="ref15_cst" weights="ref2015">
      <Reweight scoretype="coordinate_constraint" weight="1.0"/>
    </ScoreFunction>
  </SCOREFXNS>
  <RESIDUE_SELECTORS>
    <Index name="sel_triad" resnums="{resnums}"/>
    <Neighborhood name="sel_shell1" selector="sel_triad" distance="5.5" include_focus_in_subset="false"/>
  </RESIDUE_SELECTORS>
  <MOVERS>
    <AddConstraints name="add_triad_cst">
      <CoordinateConstraintGenerator name="triad_cst" residue_selector="sel_triad" sidechain="true" sd="0.20"/>
      <CoordinateConstraintGenerator name="shell1_cst" residue_selector="sel_shell1" sidechain="true" sd="0.50"/>
    </AddConstraints>
    <FastRelax name="relax" scorefxn="ref15_cst" repeats="1" ramp_down_constraints="false"/>
    <ClearConstraintsMover name="clear_cst"/>
    <InterfaceAnalyzerMover name="ia" scorefxn="ref15" packstat="true" interface_sc="true"
                            pack_input="false" pack_separated="true" interface="A_B" tracer="false"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover_name="add_triad_cst"/>
    <Add mover_name="relax"/>
    <Add mover_name="clear_cst"/>
    <Add mover_name="ia"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
"""


def _parse_shell1_farep_from_table(
    pdb_path: Path,
    txt: str,
    triad_refs: tuple[tuple[str, int], ...],
) -> float:
    start = txt.find("#BEGIN_POSE_ENERGIES_TABLE")
    end = txt.find("#END_POSE_ENERGIES_TABLE")
    if start < 0 or end < 0:
        raise RuntimeError(f"Missing #BEGIN_POSE_ENERGIES_TABLE in Rosetta PDB: {pdb_path}")
    lines = txt[start:end].splitlines()
    if len(lines) < 5:
        raise RuntimeError(f"Malformed pose energies table ({len(lines)} lines) in {pdb_path}")
    labels = lines[1].split()
    weights = lines[2].split()
    if "fa_rep" not in labels:
        raise RuntimeError(f"Missing fa_rep column in pose energies table of {pdb_path}")
    fa_idx = labels.index("fa_rep")
    fa_w = float(weights[fa_idx])

    st = gemmi.read_structure(str(pdb_path))[0]
    pose_res: list[tuple[str, int, gemmi.Residue]] = []
    for ch in st:
        for r in ch:
            if gemmi.find_tabulated_residue(r.name).is_amino_acid():
                pose_res.append((ch.name, r.seqid.num, r))

    triad_keys = {(str(ch), int(rn)) for ch, rn in triad_refs}
    triad_pts: list[gemmi.Position] = []
    for ch_id, rn, r in pose_res:
        if (ch_id, rn) in triad_keys:
            for a in r:
                if a.element.name != "H":
                    triad_pts.append(a.pos)
    if not triad_pts:
        raise RuntimeError(f"No heavy triad atoms found for {sorted(triad_keys)} in {pdb_path}")

    shell_idx: set[int] = set()
    for idx1, (ch_id, rn, r) in enumerate(pose_res, start=1):
        if (ch_id, rn) in triad_keys:
            shell_idx.add(idx1)
            continue
        for a in r:
            if a.element.name == "H":
                continue
            if any(a.pos.dist(tp) <= 5.5 for tp in triad_pts):
                shell_idx.add(idx1)
                break

    shell_vals: list[float] = []
    res_counter = 0
    for ln in lines[4:]:
        if not ln.strip():
            continue
        res_counter += 1
        if res_counter in shell_idx:
            parts = ln.split()
            shell_vals.append(float(parts[fa_idx]) * fa_w)
    if not shell_vals:
        raise RuntimeError(f"Empty shell-1 fa_rep residue set for {sorted(triad_keys)} in {pdb_path}")
    return round(max(shell_vals), 4)


def _extract_shell1_farep_from_rosetta_pdb(
    relaxed_raw_pdb: Path,
    triad_refs: tuple[tuple[str, int], ...] | None,
) -> float | None:
    """Parse weighted per-residue fa_rep within 5.5 A heavy-atom shell of triad_refs from Rosetta PDB.

    If rosetta_scripts omitted #BEGIN_POSE_ENERGIES_TABLE from the saved FastRelaxed PDB,
    invoke score_jd2 on that saved FastRelaxed PDB in an isolated temp directory and fail closed
    if score_jd2 or pose-energy parsing fails.
    """
    if not triad_refs:
        return None
    if not relaxed_raw_pdb.is_file():
        raise FileNotFoundError(f"FastRelaxed PDB missing for max_shell1_farep extraction: {relaxed_raw_pdb}")
    txt = relaxed_raw_pdb.read_text(errors="replace")
    if "#BEGIN_POSE_ENERGIES_TABLE" in txt and "#END_POSE_ENERGIES_TABLE" in txt:
        return _parse_shell1_farep_from_table(relaxed_raw_pdb, txt, triad_refs)

    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="farep_jd2_", dir=str(relaxed_raw_pdb.parent)) as tmp_s:
        tmp_farep_dir = Path(tmp_s)
        cmd = [
            SCORE_JD2_BIN,
            "-database", ROSETTA_DB,
            "-in:file:s", str(relaxed_raw_pdb),
            "-out:pdb",
            "-out:path:all", str(tmp_farep_dir),
            "-ignore_unrecognized_res",
            "-no_optH", "false",
            "-mute", "all",
            "-overwrite",
        ]
        res = subprocess.run(cmd, cwd=str(tmp_farep_dir), env=env, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(
                f"score_jd2 failed (rc={res.returncode}) on {relaxed_raw_pdb}: "
                f"{(res.stderr or res.stdout)[-400:].strip()}"
            )
        scored_pdb = tmp_farep_dir / f"{relaxed_raw_pdb.stem}_0001.pdb"
        if not scored_pdb.is_file():
            cands = sorted(tmp_farep_dir.glob("*.pdb"))
            if not cands:
                raise RuntimeError(f"score_jd2 produced no output PDB for {relaxed_raw_pdb} in {tmp_farep_dir}")
            scored_pdb = cands[0]
        scored_txt = scored_pdb.read_text(errors="replace")
        return _parse_shell1_farep_from_table(scored_pdb, scored_txt, triad_refs)


def _run_rosetta_one_seed(args_tuple: tuple[Any, ...]) -> dict[str, Any] | None:
    cif_p, work_dir, uid, sd = args_tuple[:4]
    triad_refs = args_tuple[4] if len(args_tuple) > 4 else None
    rdir = work_dir / f"ia_v21_{uid}_s{sd}"
    rdir.mkdir(parents=True, exist_ok=True)
    pdb_p = rdir / "input.pdb"
    gemmi.read_structure(str(cif_p)).write_pdb(str(pdb_p))
    xml_p = rdir / "ia.xml"
    xml_p.write_text(build_rosetta_ia_v21_xml(triad_refs))
    sc_p = rdir / "score.sc"
    relaxed_raw = rdir / "input_0001.pdb"
    relaxed_noh = rdir / "relaxed_noh.pdb"
    if sc_p.exists():
        sc_p.unlink()
    cmd = [
        ROSETTA_BIN, "-database", ROSETTA_DB, "-s", str(pdb_p),
        "-parser:protocol", str(xml_p), "-packstat::oversample", "100",
        "-relax:constrain_relax_to_start_coords", "-relax:coord_constrain_sidechains", "false",
        "-nstruct", "1", "-out:path:pdb", str(rdir), "-out:file:scorefile", str(sc_p),
        "-ignore_unrecognized_res", "-constant_seed", "-jran", "12345", "-mute", "all", "-overwrite",
    ]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(cmd, cwd=str(rdir), env=env, capture_output=True, text=True)
    if sc_p.exists() and relaxed_raw.exists():
        max_shell1_farep = _extract_shell1_farep_from_rosetta_pdb(relaxed_raw, triad_refs)
        st_rel = gemmi.read_structure(str(relaxed_raw))
        st_rel.remove_hydrogens()
        st_rel.write_pdb(str(relaxed_noh))
        d_e_d_postrelax: float | None = None
        if triad_refs and len(triad_refs) == 3:
            try:
                cc_rel = check_cat_comp_v21(relaxed_noh, triad_refs[0], triad_refs[1], triad_refs[2])
                raw_ded = cc_rel.get("d_E_D")
                if raw_ded is not None and math.isfinite(float(raw_ded)):
                    d_e_d_postrelax = round(float(raw_ded), 4)
            except Exception:
                d_e_d_postrelax = None
        lines = [ln for ln in sc_p.read_text().splitlines() if ln.startswith("SCORE:")]
        if len(lines) >= 2:
            row = dict(zip(lines[0].split(), lines[-1].split()))
            try:
                return {
                    "seed": int(sd),
                    "dG_separated": float(row["dG_separated"]),
                    "packstat": float(row["packstat"]),
                    "sc_value": float(row["sc_value"]),
                    "dG_sep_dSASAx100": float(row["dG_separated/dSASAx100"]),
                    "dSASA_int": float(row["dSASA_int"]),
                    "max_shell1_farep": max_shell1_farep,
                    "d_E_D_postrelax": d_e_d_postrelax,
                    "relaxed_pdb": str(relaxed_noh),
                }
            except (KeyError, ValueError):
                return None
    return None


def run_rosetta_ia_3seed_v21(
    holo_pred_dir: Path,
    work_dir: Path,
    uid: str,
    l_tag: int,
    seeds: tuple[int, ...] = (101, 202, 303),
    triad_refs: tuple[tuple[str, int], ...] | None = None,
) -> dict[str, Any]:
    """Run Rosetta FastRelax + InterfaceAnalyzerMover (-packstat::oversample 100) across 3 AF3 seeds in parallel."""
    tasks = []
    best_overall_score = -1.0
    best_overall_seed = seeds[0]
    for sd in seeds:
        best_score = -1.0
        best_cif = None
        for sum_p in sorted(holo_pred_dir.glob(f"seed-{sd}_sample-*/*_summary_confidences.json")):
            sc_val = float(json.loads(sum_p.read_text()).get("ranking_score", -1.0))
            cif_c = sum_p.parent / sum_p.name.replace("_summary_confidences.json", "_model.cif")
            if cif_c.exists() and sc_val > best_score:
                best_score = sc_val
                best_cif = cif_c
        if best_score > best_overall_score:
            best_overall_score = best_score
            best_overall_seed = sd
        if best_cif is None:
            cands = sorted((holo_pred_dir / f"seed-{sd}_sample-0").glob("*_model.cif"))
            if cands:
                best_cif = cands[0]
        if best_cif is not None:
            tasks.append((best_cif, work_dir, uid, sd, triad_refs))
    seed_rows: list[dict[str, Any]] = []
    if tasks:
        with ThreadPoolExecutor(max_workers=len(tasks)) as ex:
            for r in ex.map(_run_rosetta_one_seed, tasks):
                if r is not None:
                    seed_rows.append(r)

    if len(seed_rows) < len(seeds):
        return {"n_seeds": len(seed_rows), "tier1_pass": False, "borderline_review": False}

    s1a = load_gates_v3()["stage1a_post_af3"]
    dg = float(np.mean([r["dG_separated"] for r in seed_rows]))
    pk = float(np.mean([r["packstat"] for r in seed_rows]))
    sc = float(np.mean([r["sc_value"] for r in seed_rows]))
    dens = float(np.mean([r["dG_sep_dSASAx100"] for r in seed_rows]))
    dsasa = float(np.mean([r["dSASA_int"] for r in seed_rows]))
    tier1 = (
        (dg <= float(s1a["ros_dG_max"]))
        and (pk >= float(s1a["ros_pack_min"]))
        and (sc >= float(s1a["ros_sc_min"]))
    )
    p2_denovo_triage = tier1
    best_rel = next((r["relaxed_pdb"] for r in seed_rows if r["seed"] == best_overall_seed), seed_rows[0]["relaxed_pdb"])
    farep_vals = [float(r["max_shell1_farep"]) for r in seed_rows if r.get("max_shell1_farep") is not None]
    ded_vals = [float(r["d_E_D_postrelax"]) for r in seed_rows if r.get("d_E_D_postrelax") is not None]
    return {
        "n_seeds": len(seed_rows),
        "dG_separated": round(dg, 3),
        "ia_packstat": round(pk, 4),
        "sc_value": round(sc, 4),
        "dG_sep_dSASAx100": round(dens, 3),
        "dSASA_int": round(dsasa, 1),
        "max_shell1_farep": round(float(np.mean(farep_vals)), 4) if farep_vals else None,
        "d_E_D_postrelax": round(float(np.mean(ded_vals)), 4) if ded_vals else None,
        "tier1_pass": tier1,
        "borderline_review": False,
        "p2_denovo_triage": p2_denovo_triage,
        "relaxed_pdbs": [r["relaxed_pdb"] for r in seed_rows],
        "best_relaxed_pdb": best_rel,
    }


# ---------------------------------------------------------------------------
# (c) PROPKA3 de-double-counted cycA + chemistry-stratified dpka (Lys-Acid)
# ---------------------------------------------------------------------------

_PROPKA_SUBPROC_CODE = r"""
import json, sys, propka.run
pdb, lys_s, asx_s, acid_s = sys.argv[1:5]
lys_t = tuple(json.loads(lys_s))
asx_t = tuple(json.loads(asx_s))
acid_t = tuple(json.loads(acid_s))
mol = propka.run.single(pdb, optargs=['--quiet'], write_pka=False)
conf = mol.conformations['AVR']

def find_grp(target, allowed_res):
    ch, rn = str(target[0]), int(target[1])
    for g in conf.groups:
        if str(g.atom.chain_id) == ch and int(g.atom.res_num) == rn and g.type not in ('N+', 'C-'):
            if g.atom.res_name in allowed_res:
                return g
    return None

gK = find_grp(lys_t, ('LYS',))
gA = find_grp(asx_t, ('ASP', 'ASN'))
gE = find_grp(acid_t, ('GLU', 'ASP'))
out = {}
for name, g in (('K', gK), ('A', gA), ('E', gE)):
    if g is not None:
        g.calculate_intrinsic_pka()
        out[name] = {
            'res': g.atom.res_name, 'pka': float(g.pka_value),
            'model_pka': float(g.model_pka), 'int_pka': float(g.intrinsic_pka),
            'burial_pct': float(g.buried) * 100.0, 'label': g.label,
        }
if gK is not None and gA is not None:
    out['W_KA'] = sum(
        float(d.value) for k in ('coulomb', 'sidechain', 'backbone')
        for d in gK.determinants.get(k, []) if d.label == gA.label
    )
if gK is not None and gE is not None:
    out['W_KE'] = sum(
        float(d.value) for k in ('coulomb', 'sidechain', 'backbone')
        for d in gK.determinants.get(k, []) if d.label == gE.label
    )
if gE is not None and gA is not None:
    out['W_EA'] = sum(
        float(d.value) for k in ('coulomb', 'sidechain', 'backbone')
        for d in gE.determinants.get(k, []) if d.label == gA.label
    )
    out['W_AE'] = sum(
        float(d.value) for k in ('coulomb', 'sidechain', 'backbone')
        for d in gA.determinants.get(k, []) if d.label == gE.label
    )
print(json.dumps(out))
"""


def run_propka_v21(
    struct_path: Path,
    lys_ref: tuple[str, int],
    asx_ref: tuple[str, int],
    acid_ref: tuple[str, int],
    chem: str,
    tmp_dir: Path,
    uid: str,
) -> dict[str, Any]:
    """Run PROPKA3 and compute de-double-counted cycA and chemistry-stratified gates (dpka = pKa_Lys - pKa_Acid)."""
    pdb_p = struct_path
    if struct_path.suffix.lower() == ".cif":
        pdb_p = tmp_dir / f"{uid}_propka.pdb"
        gemmi.read_structure(str(struct_path)).write_pdb(str(pdb_p))

    res = subprocess.run(
        [QM_DFT_PY, "-c", _PROPKA_SUBPROC_CODE, str(pdb_p), json.dumps(list(lys_ref)), json.dumps(list(asx_ref)), json.dumps(list(acid_ref))],
        check=True, capture_output=True, text=True,
    )
    raw = json.loads(res.stdout.strip().splitlines()[-1])
    k_info, a_info, e_info = raw.get("K", {}), raw.get("A", {}), raw.get("E", {})
    pka_k = float(k_info.get("pka", float("nan")))
    pka_a = float(a_info.get("pka", float("nan")))
    pka_e = float(e_info.get("pka", float("nan")))
    mod_e = float(e_info.get("model_pka", float("nan")))
    int_k = float(k_info.get("int_pka", float("nan")))
    int_a = float(a_info.get("int_pka", float("nan")))
    int_e = float(e_info.get("int_pka", float("nan")))
    w_ka = float(raw.get("W_KA", 0.0))
    w_ke = float(raw.get("W_KE", 0.0))
    w_ea_tot = abs(float(raw.get("W_EA", 0.0))) + abs(float(raw.get("W_AE", 0.0)))
    d_ea_o_min = float("nan")
    try:
        st_ea = gemmi.read_structure(str(pdb_p))[0]
        ra_g = next(r for r in st_ea[str(asx_ref[0])] if r.seqid.num == int(asx_ref[1]))
        re_g = next(r for r in st_ea[str(acid_ref[0])] if r.seqid.num == int(acid_ref[1]))
        a_ox = [ra_g.sole_atom(an).pos for an in ("OD1", "OD2", "ND2") if ra_g.find_atom(an, "*")]
        e_ox = [re_g.sole_atom(an).pos for an in ("OE1", "OE2", "OD1", "OD2") if re_g.find_atom(an, "*")]
        if a_ox and e_ox:
            d_ea_o_min = min(float(ep.dist(ap)) for ep in e_ox for ap in a_ox)
    except Exception:
        pass

    coupled = (w_ea_tot >= 0.25) and math.isfinite(d_ea_o_min) and (d_ea_o_min <= 4.0)
    if chem == "Lys-Asp" and coupled and math.isfinite(pka_e) and math.isfinite(pka_a):
        dyad_high = max(pka_e, pka_a)
        dyad_low = min(pka_e, pka_a)
    else:
        dyad_high = pka_e
        dyad_low = pka_a

    e_res = str(e_info.get("res", "")).upper()
    e_shift = (dyad_high - mod_e) if (math.isfinite(dyad_high) and math.isfinite(mod_e)) else float("nan")
    e_min = 5.8 if e_res == "ASP" else 6.5
    e_ok = math.isfinite(dyad_high) and math.isfinite(e_shift) and (dyad_high >= e_min) and (e_shift >= 2.0)

    dpka_raw = (pka_k - dyad_high) if (math.isfinite(pka_k) and math.isfinite(dyad_high)) else float("nan")
    if chem == "Lys-Asp":
        # Strip PROPKA 3.5.1 ghost-dianion W_KE double-counting from pKa(K) on Lys-Asp only:
        # dpka_kd_deghost = (intK + W_KA) - dyad_high
        dpka = ((int_k + w_ka) - dyad_high) if (math.isfinite(int_k) and math.isfinite(dyad_high)) else float("nan")
        cyc_a = (int_k - int_a + w_ka) if (math.isfinite(int_k) and math.isfinite(int_a)) else float("nan")
        dyad_low_ok = (not coupled) or (math.isfinite(dyad_low) and dyad_low <= 5.5)
        ka_ok = math.isfinite(dpka) and math.isfinite(cyc_a) and math.isfinite(int_a) and (dpka <= 3.5) and (cyc_a <= 3.8) and (int_a >= 5.5) and dyad_low_ok
    else:
        dpka = dpka_raw
        cyc_a = float("nan")
        ka_ok = math.isfinite(pka_k) and math.isfinite(dpka) and (pka_k <= 8.5) and (dpka <= 2.5)

    return {
        "pka_lys": round(pka_k, 3) if math.isfinite(pka_k) else float("nan"),
        "pka_asx": round(pka_a, 3) if math.isfinite(pka_a) else float("nan"),
        "pka_acid": round(pka_e, 3) if math.isfinite(pka_e) else float("nan"),
        "pka_dyad_high": round(dyad_high, 3) if math.isfinite(dyad_high) else float("nan"),
        "pka_dyad_low": round(dyad_low, 3) if math.isfinite(dyad_low) else float("nan"),
        "coupled_dyad": bool(coupled),
        "acid_shift": round(e_shift, 3) if math.isfinite(e_shift) else float("nan"),
        "intK": round(int_k, 3) if math.isfinite(int_k) else float("nan"),
        "intA": round(int_a, 3) if math.isfinite(int_a) else float("nan"),
        "intE": round(int_e, 3) if math.isfinite(int_e) else float("nan"),
        "modE": round(mod_e, 3) if math.isfinite(mod_e) else float("nan"),
        "W_KA": round(w_ka, 3),
        "W_KE": round(w_ke, 3),
        "w_ea_tot": round(w_ea_tot, 3),
        "d_ea_o_min": round(d_ea_o_min, 3) if math.isfinite(d_ea_o_min) else float("nan"),
        "cycA": round(cyc_a, 3) if math.isfinite(cyc_a) else float("nan"),
        "dpka": round(dpka, 3) if math.isfinite(dpka) else float("nan"),
        "dpka_raw": round(dpka_raw, 3) if math.isfinite(dpka_raw) else float("nan"),
        "acid_gate_pass": e_ok,
        "cycA_or_lys_gate_pass": ka_ok,
        "propka_v21_pass": bool(e_ok and ka_ok),
    }


def run_pkai_acid_v21(struct_path: Path, acid_ref: tuple[str, int], tmp_dir: Path, uid: str) -> float:
    """Run pKAI on top-1 holo structure to gate catalytic Asp (pKAI >= 4.5)."""
    pdb_p = struct_path
    if struct_path.suffix.lower() == ".cif":
        pdb_p = tmp_dir / f"{uid}_pkai.pdb"
        if not pdb_p.exists():
            gemmi.read_structure(str(struct_path)).write_pdb(str(pdb_p))
    code = (
        "import json, sys; from pkai.pKAI import pKAI; "
        "res = pKAI(sys.argv[1], model_name='pKAI', device='cpu', threads=1); "
        "ch, rn = sys.argv[2], int(sys.argv[3]); "
        "hit = [float(it[3]) for it in res if (str(it[0]).strip() or 'A') == ch and int(it[1]) == rn]; "
        "print(json.dumps({'pkai_acid': hit[0] if hit else None}))"
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = TORCH_DEPS + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"
    try:
        proc = subprocess.run([AIMNET_PY, "-c", code, str(pdb_p), str(acid_ref[0]), str(acid_ref[1])], env=env, capture_output=True, text=True, check=True)
        val = json.loads(proc.stdout.strip().splitlines()[-1]).get("pkai_acid")
        return float(val) if val is not None else float("nan")
    except Exception:
        return float("nan")


def run_propka_3seed_v30(
    holo_pred_dir: Path,
    lys_ref: tuple[str, int],
    asx_ref: tuple[str, int],
    acid_ref: tuple[str, int],
    chem: str,
    tmp_dir: Path,
    uid: str,
    seeds: tuple[int, ...] = (101, 202, 303),
    relaxed_pdbs: list[Path] | tuple[Path, ...] | None = None,
    lys_asp_dpka_max: float = 3.5,
) -> dict[str, Any]:
    """3-seed median PROPKA3 with coupled Lys-Asp dyad max/min fix & over-burial flag."""
    seed_cifs: list[tuple[int, Path]] = []
    if relaxed_pdbs:
        for idx, rp in enumerate(relaxed_pdbs):
            p = Path(rp)
            if p.exists():
                sd = seeds[idx] if idx < len(seeds) else (101 + idx)
                seed_cifs.append((sd, p))
    if not seed_cifs:
        for sd in seeds:
            best_c: Path | None = None
            best_rk = -1.0
            for sdir in sorted(holo_pred_dir.glob(f"seed-{sd}_sample-*")):
                if not sdir.is_dir():
                    continue
                c = next(sdir.glob("*_model.cif"), None)
                sc_j = next(sdir.glob("*_summary_confidences.json"), None)
                if c is None:
                    continue
                rk = 0.0
                if sc_j and sc_j.exists():
                    rk = float(json.loads(sc_j.read_text()).get("ranking_score", 0.0))
                if best_c is None or rk > best_rk:
                    best_rk = rk
                    best_c = c
            if best_c is None:
                best_c = next(holo_pred_dir.glob(f"*seed-{sd}_sample-*_model.cif"), None)
            if best_c is not None:
                seed_cifs.append((sd, best_c))
    if not seed_cifs:
        top_c = next(holo_pred_dir.glob("*_model.cif"), None)
        if top_c is not None:
            seed_cifs = [(101, top_c)]

    rows: list[dict[str, Any]] = []
    n_dyad_swaps = 0
    for sd, cpath in seed_cifs:
        r = run_propka_v21(cpath, lys_ref, asx_ref, acid_ref, chem, tmp_dir, f"{uid}_s{sd}")
        pa, pd = r["pka_acid"], r["pka_asx"]
        w_ea = float(r.get("w_ea_tot", 0.0))
        d_ea = float(r.get("d_ea_o_min", float("nan")))
        coupled = (w_ea >= 0.25) and math.isfinite(d_ea) and (d_ea <= 4.0)
        if chem == "Lys-Asp" and coupled and math.isfinite(pa) and math.isfinite(pd):
            r["pka_dyad_high"] = max(pa, pd)
            r["pka_dyad_low"] = min(pa, pd)
            if pd > pa:
                n_dyad_swaps += 1
        else:
            r["pka_dyad_high"] = pa
            r["pka_dyad_low"] = pd
        dh_r = float(r["pka_dyad_high"])
        pk_r = float(r["pka_lys"])
        intk_r = float(r["intK"])
        wka_r = float(r.get("W_KA", 0.0))
        r["dpka_raw"] = (pk_r - dh_r) if (math.isfinite(pk_r) and math.isfinite(dh_r)) else float("nan")
        if chem == "Lys-Asp":
            r["dpka"] = ((intk_r + wka_r) - dh_r) if (math.isfinite(intk_r) and math.isfinite(dh_r)) else float("nan")
        else:
            r["dpka"] = r["dpka_raw"]
        rows.append(r)

    if not rows:
        return {"propka_v30_pass": False, "pka_overburied_flag": False, "n_seeds": 0}

    def _med(k: str) -> float:
        vals = [float(x[k]) for x in rows if k in x and math.isfinite(float(x[k]))]
        return float(np.median(vals)) if vals else float("nan")

    high_med = _med("pka_dyad_high")
    low_med = _med("pka_dyad_low")
    acid_med = _med("pka_acid")
    lys_med = _med("pka_lys")
    int_a_med = _med("intA")
    cyc_a_med = _med("cycA")
    int_e_med = _med("intE")
    mod_e_med = _med("modE")
    w_ke_med = _med("W_KE")
    dpka_med = _med("dpka")
    dpka_raw_med = _med("dpka_raw")
    acid_vals = [float(x["pka_acid"]) for x in rows if math.isfinite(float(x["pka_acid"]))]
    high_vals = [float(x["pka_dyad_high"]) for x in rows if math.isfinite(float(x["pka_dyad_high"]))]
    span = (max(acid_vals) - min(acid_vals)) if acid_vals else float("nan")
    high_span = (max(high_vals) - min(high_vals)) if high_vals else float("nan")
    shift_med = (high_med - mod_e_med) if (math.isfinite(high_med) and math.isfinite(mod_e_med)) else float("nan")

    cat_asp_requires_md = bool(math.isfinite(mod_e_med) and mod_e_med < 4.1)
    pkai_acid = float("nan")
    if cat_asp_requires_md and seed_cifs:
        pkai_acid = run_pkai_acid_v21(seed_cifs[0][1], acid_ref, tmp_dir, uid)
    cat_asp_pkai_ok = (not cat_asp_requires_md) or (math.isfinite(pkai_acid) and pkai_acid >= 4.5)
    e_min = 5.8 if cat_asp_requires_md else 6.5
    if chem == "Lys-Asp":
        v30_ok = (
            math.isfinite(high_med) and high_med >= e_min
            and math.isfinite(shift_med) and shift_med >= 2.0
            and math.isfinite(low_med) and low_med <= 5.5
            and math.isfinite(cyc_a_med) and cyc_a_med <= 3.8
            and math.isfinite(int_a_med) and int_a_med >= 5.5
            and math.isfinite(dpka_med) and (dpka_med <= lys_asp_dpka_max)
            and cat_asp_pkai_ok
        )
    else:
        v30_ok = (
            math.isfinite(acid_med) and acid_med >= e_min
            and math.isfinite(shift_med) and shift_med >= 2.0
            and math.isfinite(lys_med) and lys_med <= 8.5 and (lys_med - acid_med <= 2.5)
        )

    overburied = (
        (math.isfinite(high_med) and high_med > 8.5)
        or (math.isfinite(int_e_med) and int_e_med > 8.5)
        or (chem == "Lys-Asp" and math.isfinite(cyc_a_med) and cyc_a_med < 1.0)
    )
    return {
        "n_seeds": len(rows),
        "n_dyad_swaps": n_dyad_swaps,
        "cat_asp_requires_md": cat_asp_requires_md,
        "pkai_acid": round(pkai_acid, 3) if math.isfinite(pkai_acid) else float("nan"),
        "pka_dyad_high_med": round(high_med, 3) if math.isfinite(high_med) else float("nan"),
        "pka_dyad_high_span": round(high_span, 3) if math.isfinite(high_span) else float("nan"),
        "pka_dyad_low_med": round(low_med, 3) if math.isfinite(low_med) else float("nan"),
        "pka_acid_med": round(acid_med, 3) if math.isfinite(acid_med) else float("nan"),
        "pka_lys_med": round(lys_med, 3) if math.isfinite(lys_med) else float("nan"),
        "W_KE_med": round(w_ke_med, 3) if math.isfinite(w_ke_med) else float("nan"),
        "dpka_med": round(dpka_med, 3) if math.isfinite(dpka_med) else float("nan"),
        "dpka_raw_med": round(dpka_raw_med, 3) if math.isfinite(dpka_raw_med) else float("nan"),
        "intA_med": round(int_a_med, 3) if math.isfinite(int_a_med) else float("nan"),
        "cycA_med": round(cyc_a_med, 3) if math.isfinite(cyc_a_med) else float("nan"),
        "int_pka_acid_med": round(int_e_med, 3) if math.isfinite(int_e_med) else float("nan"),
        "pka_acid_span": round(span, 3) if math.isfinite(span) else float("nan"),
        "propka_v30_pass": bool(v30_ok),
        "pka_overburied_flag": bool(overburied),
    }


def check_cat_comp_v21(
    struct_path: Path,
    lys_ref: tuple[str, int],
    asx_ref: tuple[str, int],
    acid_ref: tuple[str, int],
    max_d_k_cg: float = 4.5,
    max_d_e_d: float = 4.5,
) -> dict[str, Any]:
    """Hard catalytic competence gate on best AF3 holo: d(K.NZ, Asx.CG) <= 4.5 A and d(Acid.OE/OD, Asx.CG/OD/ND) <= 4.5 A."""
    st = gemmi.read_structure(str(struct_path))
    mdl = st[0]
    def _res(ref):
        ch = mdl[str(ref[0])]
        for r in ch:
            if r.seqid.num == int(ref[1]):
                return r
        raise KeyError(f"Missing {ref}")
    rk, ra, re_ = _res(lys_ref), _res(asx_ref), _res(acid_ref)
    if rk.name != "LYS" or ra.name not in ("ASP", "ASN") or re_.name not in ("GLU", "ASP"):
        return {"cat_comp_ok": False, "d_K_CG": float("nan"), "d_E_D": float("nan"), "bad_res": f"{rk.name}/{ra.name}/{re_.name}"}
    nz = rk.sole_atom("NZ").pos
    cg = ra.sole_atom("CG").pos
    d_k_cg = float(nz.dist(cg))
    a_pts = [ra.sole_atom(an).pos for an in ("CG", "OD1", "OD2", "ND2") if ra.find_atom(an, "*")]
    e_pts = [re_.sole_atom(an).pos for an in ("OE1", "OE2", "OD1", "OD2") if re_.find_atom(an, "*")]
    d_e_d = min(float(ep.dist(ap)) for ep in e_pts for ap in a_pts) if (a_pts and e_pts) else float("nan")
    ok = (d_k_cg <= max_d_k_cg) and math.isfinite(d_e_d) and (d_e_d <= max_d_e_d)
    return {"cat_comp_ok": bool(ok), "d_K_CG": round(d_k_cg, 3), "d_E_D": round(d_e_d, 3) if math.isfinite(d_e_d) else float("nan")}


# ---------------------------------------------------------------------------
# (d) Patched AIMNet2 Check A (RC_neut 2/1/1, fmax=0.02, 200) & Check B
# ---------------------------------------------------------------------------

_AIMNET_POCKET_PREP_CODE = r"""
import json, sys
import numpy as np
from openmm.app import Modeller, PDBFile, ForceField

cif_p, lys_s, asx_s, acid_s, out_json = sys.argv[1:6]
lys_t = tuple(json.loads(lys_s))
asx_t = tuple(json.loads(asx_s))
acid_t = tuple(json.loads(acid_s))

import gemmi
st = gemmi.read_structure(cif_p)
tmp_pdb = out_json + ".raw.pdb"
st.write_pdb(tmp_pdb)
pdb = PDBFile(tmp_pdb)
mod = Modeller(pdb.topology, pdb.positions)
term_ids = set()
for ch in mod.topology.chains():
    rs = list(ch.residues())
    if rs:
        term_ids.add(rs[0].index)
        term_ids.add(rs[-1].index)
variants = []
for r in mod.topology.residues():
    k = (r.chain.id, int(r.id))
    if k == lys_t:
        variants.append("LYN")
    elif k == asx_t:
        variants.append("ASH" if r.name == "ASP" else None)
    elif k == acid_t:
        variants.append("GLH" if r.name == "GLU" else ("ASH" if r.name == "ASP" else None))
    elif r.index in term_ids:
        variants.append(None)
    else:
        variants.append({"ASP": "ASH", "GLU": "GLH", "LYS": "LYN"}.get(r.name))
ff = ForceField("amber14-all.xml")
mod.addHydrogens(ff, pH=7.4, variants=variants)

pos_A = np.array([[p.x, p.y, p.z] for p in mod.positions]) * 10.0
tri_polar = {"NZ", "CG", "OE1", "OE2", "OD1", "OD2", "ND2", "NE2"}
tri_atoms = []
keep_res = set()
for r in mod.topology.residues():
    if (r.chain.id, int(r.id)) in (lys_t, asx_t, acid_t):
        keep_res.add(r.index)
        for a in r.atoms():
            if a.name in tri_polar:
                tri_atoms.append(pos_A[a.index])
tri_pts = np.asarray(tri_atoms, dtype=float)

shell_cands = []
for r in mod.topology.residues():
    k = (r.chain.id, int(r.id))
    if k in (lys_t, asx_t, acid_t):
        continue
    if r.name in ("ARG", "HIS", "PRO", "GLY"):
        continue
    if r.index in term_ids and r.name in ("ASP", "GLU", "LYS"):
        continue
    pts = np.array([pos_A[a.index] for a in r.atoms() if a.element is not None and a.element.symbol != "H" and a.name not in ("N", "CA", "C", "O", "OXT")])
    if len(pts) and len(tri_pts):
        dmin = float(np.linalg.norm(pts[:, None, :] - tri_pts[None, :, :], axis=-1).min())
        if dmin <= 4.5:
            shell_cands.append((dmin, r.index))
shell_cands.sort(key=lambda x: x[0])
for _, r_idx in shell_cands[:8]:
    keep_res.add(r_idx)

syms, coords, fixed_idx, tmap = [], [], [], {}
for r in mod.topology.residues():
    if r.index not in keep_res:
        continue
    key = (r.chain.id, int(r.id))
    role = "K" if key == lys_t else ("A" if key == asx_t else ("E" if key == acid_t else "S"))
    amap = {a.name: a for a in r.atoms()}
    if "CA" not in amap or "N" not in amap or "C" not in amap:
        continue
    ca_p = pos_A[amap["CA"].index]
    for cap_atom in ("N", "C"):
        v = pos_A[amap[cap_atom].index] - ca_p
        nv = float(np.linalg.norm(v))
        if nv > 1e-6:
            idx_out = len(syms)
            syms.append("H")
            coords.append((ca_p + 1.09 * v / nv).tolist())
            fixed_idx.append(idx_out)
    for a in r.atoms():
        an = a.name
        if an in ("N", "C", "O", "H", "HN", "H1", "H2", "H3", "OXT"):
            continue
        el = a.element.symbol if a.element else an[0]
        idx_out = len(syms)
        syms.append(el)
        coords.append(pos_A[a.index].tolist())
        if an in ("CA", "HA", "HA2", "HA3", "CB") and (role == "S" or an == "CA"):
            fixed_idx.append(idx_out)
        if role in ("K", "A", "E"):
            tmap[f"{role}_{an}"] = idx_out

open(out_json, "w").write(json.dumps({"syms": syms, "coords": coords, "fixed_idx": sorted(set(fixed_idx)), "tmap": tmap}))
"""

_AIMNET_RUN_CODE = r"""
import json, sys, warnings
warnings.filterwarnings("ignore")
import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms, Hookean
from ase.optimize import LBFGS
from aimnet.calculators import AIMNet2Calculator, AIMNet2ASE

EV_TO_KCAL = 23.060548
d = json.loads(open(sys.argv[1]).read())
syms, pos, fixed, tmap = d["syms"], np.array(d["coords"], dtype=float), d["fixed_idx"], d["tmap"]
calc = AIMNet2Calculator("aimnet2", device="cpu")

def run_opt(p0, extra_cons=None):
    atoms = Atoms(symbols=syms, positions=p0.copy())
    atoms.calc = AIMNet2ASE(calc, charge=0)
    cons = [FixAtoms(indices=fixed)] + (extra_cons or [])
    atoms.set_constraint(cons)
    dyn = LBFGS(atoms, logfile=None)
    dyn.run(fmax=0.02, steps=200)
    return float(atoms.get_potential_energy()) * EV_TO_KCAL, atoms.get_positions()

e_neut, p_neut = run_opt(pos)

def count_nh(p, atom_idx, thresh=1.22):
    return sum(1 for i, s in enumerate(syms) if s == "H" and float(np.linalg.norm(p[i] - p[atom_idx])) <= thresh)

k_nz = tmap["K_NZ"]
a_o = [tmap[k] for k in ("A_OD1", "A_OD2") if k in tmap]
e_o = [tmap[k] for k in ("E_OE1", "E_OE2", "E_OD1", "E_OD2") if k in tmap]
nh_k = count_nh(p_neut, k_nz)
nh_a = sum(count_nh(p_neut, oi) for oi in a_o)
nh_e = sum(count_nh(p_neut, oi) for oi in e_o)

d_ek = min(float(np.linalg.norm(p_neut[oi] - p_neut[k_nz])) for oi in e_o) if e_o else float("nan")
e_h = [i for i, s in enumerate(syms) if s == "H" and any(float(np.linalg.norm(p_neut[i] - p_neut[oi])) <= 1.25 for oi in e_o)]
d_eh_k = min(float(np.linalg.norm(p_neut[hi] - p_neut[k_nz])) for hi in e_h) if e_h else float("nan")

k_hzs = [i for i, s in enumerate(syms) if s == "H" and float(np.linalg.norm(p_neut[i] - p_neut[k_nz])) <= 1.35]
k_ce = tmap.get("K_CE")
if k_ce is not None and k_hzs:
    v_ce_nz = p_neut[k_nz] - p_neut[k_ce]
    v_ce_nz /= max(1e-6, float(np.linalg.norm(v_ce_nz)))
    v_hz = np.mean([p_neut[i] - p_neut[k_nz] for i in k_hzs], axis=0)
    u_lp = v_ce_nz - 0.5 * v_hz
    u_lp /= max(1e-6, float(np.linalg.norm(u_lp)))
else:
    u_lp = np.array([0.0, 0.0, 1.0])

a_h = [i for i, s in enumerate(syms) if s == "H" and any(float(np.linalg.norm(p_neut[i] - p_neut[oi])) <= 1.25 for oi in a_o)]

def run_ion_taut(h_idx, want_nh):
    p_ion = p_neut.copy()
    p_ion[h_idx] = p_neut[k_nz] + 1.08 * u_lp
    cons = [Hookean(a1=k_nz, a2=hi, rt=1.08, k=30.0) for hi in (k_hzs + [h_idx])]
    e_i, p_i = run_opt(p_ion, cons)
    got = (count_nh(p_i, k_nz), sum(count_nh(p_i, oi) for oi in a_o), sum(count_nh(p_i, oi) for oi in e_o))
    return e_i if got == want_nh else float("nan")

e_ion_a = run_ion_taut(a_h[0], (3, 0, 1)) if (a_h and nh_e == 1) else float("nan")
e_ion_e = run_ion_taut(e_h[0], (3, 1, 0) if nh_a == 1 else (3, 0, 0)) if e_h else float("nan")
valid_ions = [e for e in (e_ion_a, e_ion_e) if np.isfinite(e)]
e_ion_min = min(valid_ions) if valid_ions else float("nan")

is_asn = ("A_ND2" in tmap and "A_OD2" not in tmap)
nh_ok = ((nh_k, nh_a, nh_e) == (2, 0, 1) and count_nh(p_neut, tmap["A_ND2"]) == 2) if is_asn else ((nh_k, nh_a, nh_e) == (2, 1, 1))
print(json.dumps({
    "nH_K": nh_k, "nH_A": nh_a, "nH_E": nh_e,
    "nh_ok": bool(nh_ok),
    "d_glu_lys_A": round(d_ek, 3),
    "d_glh_he2_knz_A": round(d_eh_k, 3),
    "dE_PT_kcal": round(e_neut - e_ion_min, 3) if np.isfinite(e_ion_min) else None,
    "checkA_pass": bool(nh_ok and d_ek >= 3.1 and d_eh_k >= 3.0),
}))
"""


def run_aimnet2_v21(
    struct_path: Path,
    lys_ref: tuple[str, int],
    asx_ref: tuple[str, int],
    acid_ref: tuple[str, int],
    tmp_dir: Path,
    uid: str,
) -> dict[str, Any]:
    """Run patched AIMNet2 Check A (RC_neut 2/1/1, fmax=0.02, 200) & Check B (Hookean rt=1.08, k=30)."""
    pkt_json = tmp_dir / f"{uid}_aimnet_pkt.json"
    subprocess.run(
        [MD_PY, "-c", _AIMNET_POCKET_PREP_CODE, str(struct_path), json.dumps(list(lys_ref)), json.dumps(list(asx_ref)), json.dumps(list(acid_ref)), str(pkt_json)],
        check=True, capture_output=True, text=True,
    )
    env = dict(os.environ)
    env["PYTHONPATH"] = TORCH_DEPS + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["TORCH_NUM_THREADS"] = "1"
    res = subprocess.run([AIMNET_PY, "-c", _AIMNET_RUN_CODE, str(pkt_json)], env=env, check=True, capture_output=True, text=True)
    return json.loads(res.stdout.strip().splitlines()[-1])


# ---------------------------------------------------------------------------
# (e) MD Pillar 3b (>= 2/3 AF3-started replicates passing individually)
# ---------------------------------------------------------------------------

_DIR_HE2_TRAJ_CODE = r"""
import json, sys
import numpy as np
sys.path.insert(0, "<DATA_ROOT>/peptide_tag/scripts/option1")
from cv_common import iter_dcd_frames

pdb_p, dcd_p, acid_ch, acid_res, asx_ch, asx_res = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], int(sys.argv[6])
idx_map = {}
with open(pdb_p, "r", encoding="utf-8", errors="ignore") as fh:
    atom_idx = 0
    for ln in fh:
        if ln.startswith(("ATOM  ", "HETATM")):
            aname = ln[12:16].strip()
            ch = ln[21].strip()
            try:
                rnum = int(ln[22:26].strip())
            except ValueError:
                atom_idx += 1
                continue
            idx_map[(ch, rnum, aname)] = atom_idx
            atom_idx += 1
total_pdb_atoms = atom_idx

he2_idx = idx_map.get((acid_ch, acid_res, "HE2"))
if he2_idx is None:
    he2_idx = idx_map.get((acid_ch, acid_res, "HD2"))
oe_idx = idx_map.get((acid_ch, acid_res, "OE2"))
if oe_idx is None:
    oe_idx = idx_map.get((acid_ch, acid_res, "OD2"))
od_idx = idx_map.get((asx_ch, asx_res, "OD2"))

frames = list(iter_dcd_frames(dcd_p))
if not frames:
    raise ValueError(f"Empty DCD trajectory: {dcd_p}")
if len(frames[0][0]) != total_pdb_atoms:
    raise ValueError(f"Atom count mismatch: DCD {dcd_p} has {len(frames[0][0])} atoms, PDB {pdb_p} has {total_pdb_atoms} atoms")

if he2_idx is None or oe_idx is None or od_idx is None:
    print(json.dumps({"frac": None}))
else:
    hits = []
    for pos_A, box_A in frames:
        if len(pos_A) != total_pdb_atoms:
            raise ValueError(f"Atom count mismatch: DCD {dcd_p} has {len(pos_A)} atoms, PDB {pdb_p} has {total_pdb_atoms} atoms")
        p_oe = pos_A[oe_idx]
        p_he = pos_A[he2_idx]
        p_od = pos_A[od_idx]
        v1 = p_oe - p_he
        v2 = p_od - p_he
        if box_A is not None:
            v1 = v1 - box_A * np.round(v1 / box_A)
            v2 = v2 - box_A * np.round(v2 / box_A)
        d = float(np.linalg.norm(v2))
        n1 = float(np.linalg.norm(v1))
        n2 = float(np.linalg.norm(v2))
        if n1 > 1e-8 and n2 > 1e-8:
            cos_a = max(-1.0, min(1.0, float(np.dot(v1, v2) / (n1 * n2))))
            ang = float(np.degrees(np.arccos(cos_a)))
        else:
            ang = 0.0
        hits.append((d <= 2.6) and (ang >= 120.0))
    frac = float(np.mean(hits)) if hits else None
    print(json.dumps({"frac": round(frac, 4) if frac is not None else None}))
"""

_APO_FREESASA_CODE = r"""
import json, sys
from collections import deque
import freesasa
import numpy as np
sys.path.insert(0, "<DATA_ROOT>/peptide_tag/scripts/option1")
from cv_common import iter_dcd_frames

freesasa.setVerbosity(freesasa.nowarnings)
pdb_p, dcd_p = sys.argv[1], sys.argv[2]
HYD_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"}
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
ELEM_RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.10}
SOLVENT_RES = {"HOH", "WAT", "TIP3", "TIP4", "OPC", "NA", "CL", "K", "MG", "CA", "ZN", "SOD", "CLA", "NA+", "CL-"}

res_map = {}
res_order = []
heavy_indices, heavy_radii, heavy_res_idx, heavy_is_hyd = [], [], [], []
ca_idx_arr = []
with open(pdb_p, "r", encoding="utf-8", errors="ignore") as fh:
    atom_idx = 0
    for ln in fh:
        if ln.startswith(("ATOM  ", "HETATM")):
            resname = ln[17:20].strip()
            if resname in SOLVENT_RES:
                atom_idx += 1
                continue
            aname = ln[12:16].strip()
            ch = ln[21].strip()
            try:
                rnum = int(ln[22:26].strip())
            except ValueError:
                atom_idx += 1
                continue
            elem = ln[76:78].strip() or (aname[0] if aname else "C")
            key = (ch, rnum)
            if key not in res_map:
                res_map[key] = {"r_idx": len(res_order), "resname": resname, "ca": None}
                res_order.append(key)
            r = res_map[key]
            if aname == "CA":
                r["ca"] = atom_idx
            if not elem.startswith("H") and not aname.startswith("H"):
                heavy_indices.append(atom_idx)
                heavy_radii.append(ELEM_RADIUS.get(elem, 1.70))
                heavy_res_idx.append(r["r_idx"])
                heavy_is_hyd.append(resname in HYD_RES)
            atom_idx += 1
total_pdb_atoms = atom_idx

res_list = [res_map[k] for k in res_order]
n_res = len(res_list)
ca_idx_arr = [r["ca"] if r["ca"] is not None else 0 for r in res_list]
heavy_idx_arr = np.asarray(heavy_indices, dtype=int)
heavy_res_arr = np.asarray(heavy_res_idx, dtype=int)
heavy_hyd_arr = np.asarray(heavy_is_hyd, dtype=bool)

all_frames = [fr for fr, _ in iter_dcd_frames(dcd_p)]
if not all_frames:
    raise ValueError(f"Empty DCD trajectory: {dcd_p}")
if len(all_frames[0]) != total_pdb_atoms:
    raise ValueError(f"Atom count mismatch: DCD {dcd_p} has {len(all_frames[0])} atoms, PDB {pdb_p} has {total_pdb_atoms} atoms")
n_tot_frames = len(all_frames)
stride = max(1, n_tot_frames // 50)
sel_indices = list(range(0, n_tot_frames, stride))[:50]
hyd_sasa_vals, max_patch_vals = [], []
for fi in sel_indices:
    fr = all_frames[fi]
    if len(fr) != total_pdb_atoms:
        raise ValueError(f"Atom count mismatch at frame {fi}: DCD {dcd_p} has {len(fr)} atoms, PDB {pdb_p} has {total_pdb_atoms} atoms")
    hv_xyz = fr[heavy_idx_arr]
    res_sasa = freesasa.calcCoord(hv_xyz.reshape(-1).tolist(), heavy_radii)
    atom_areas = np.array([res_sasa.atomArea(ai) for ai in range(len(heavy_idx_arr))], dtype=np.float64)
    per_res_sasa = np.zeros(n_res, dtype=np.float64)
    np.add.at(per_res_sasa, heavy_res_arr, atom_areas)
    hyd_sasa_vals.append(float(np.sum(atom_areas[heavy_hyd_arr])) / max(1, n_res))
    exp_hyd_res = [
        r_i for r_i in range(n_res)
        if res_list[r_i]["resname"] in HYD_RES and (per_res_sasa[r_i] / MAX_ASA.get(res_list[r_i]["resname"], 180.0)) >= 0.15
    ]
    max_patch = 0.0
    if exp_hyd_res:
        ca_pts_exp = fr[[ca_idx_arr[r_i] for r_i in exp_hyd_res]]
        dmat_exp = np.linalg.norm(ca_pts_exp[:, None, :] - ca_pts_exp[None, :, :], axis=2)
        visited = [False] * len(exp_hyd_res)
        for s_i in range(len(exp_hyd_res)):
            if visited[s_i]:
                continue
            q = deque([s_i])
            visited[s_i] = True
            patch_area = 0.0
            while q:
                cur = q.popleft()
                patch_area += per_res_sasa[exp_hyd_res[cur]]
                for nxt in np.where(dmat_exp[cur] <= 7.5)[0]:
                    if not visited[nxt]:
                        visited[nxt] = True
                        q.append(int(nxt))
            max_patch = max(max_patch, patch_area)
    max_patch_vals.append(max_patch)

mid = len(hyd_sasa_vals) // 2
print(json.dumps({
    "n_frames_total": n_tot_frames,
    "n_frames_eval": len(hyd_sasa_vals),
    "dyn_hyd_sasa_per_res_A2": round(float(np.mean(hyd_sasa_vals)), 3) if hyd_sasa_vals else None,
    "dyn_max_hyd_patch_A2": round(float(np.mean(max_patch_vals)), 2) if max_patch_vals else None,
    "last_half_hyd_sasa_per_res_A2": round(float(np.mean(hyd_sasa_vals[mid:])), 3) if hyd_sasa_vals else None,
    "last_half_max_hyd_patch_A2": round(float(np.mean(max_patch_vals[mid:])), 2) if max_patch_vals else None,
}))
"""


def _select_matching_pdb_for_dcd(traj_dir: Path, dcd_path: Path, preferred_suffixes: tuple[str, ...]) -> Path:
    """Select an explicit solvated/final PDB matching dcd_path; never fall back to dry *_clean.pdb."""
    stem = dcd_path.stem
    for suf in preferred_suffixes:
        cand = traj_dir / f"{stem}{suf}"
        if cand.exists() and not cand.name.endswith("_clean.pdb"):
            return cand
    for suf in preferred_suffixes:
        for cand in sorted(traj_dir.glob(f"*{suf}")):
            if not cand.name.endswith("_clean.pdb"):
                return cand
    raise ValueError(f"No matching solvated/final PDB found in {traj_dir} for DCD {dcd_path.name} (refusing dry *_clean.pdb)")


def evaluate_md_pillar3b_v21(
    rep_summaries: list[dict[str, Any]],
    chem: str,
    apo_summaries_310k: list[dict[str, Any]] | None = None,
    apo_summaries_350k: list[dict[str, Any]] | None = None,
    rep_dirs: list[Path] | None = None,
    acid_ref: tuple[str, int] | None = None,
    asx_ref: tuple[str, int] | None = None,
    require_apo: bool = True,
) -> dict[str, Any]:
    """Evaluate MD Pillar 3b per replicate (>= 2/3 AF3-started reps passing individually; fail-closed)."""
    rep_results: list[bool] = []
    local_dcd_recomputed = False
    for idx, s in enumerate(rep_summaries):
        glu_res = str(s.get("glu_res_name", "")).upper()
        if glu_res and glu_res not in ("GLU", "GLH", "ASP", "ASH"):
            rep_results.append(False)
            continue
        d_raw = s.get("mean_d_glu_leave_A")
        if d_raw is None:
            d_raw = s.get("mean_d_glu_leave_rank_A")
        d_leave = float(d_raw) if d_raw is not None else float("nan")
        wat4 = float(s.get("mean_waters_4A_nz", float("nan")))
        hb_tri = float(s.get("mean_n_hb_od1_triad", 0.0))
        hb_prot = float(s.get("mean_n_hb_od1_prot", 0.0))
        hb_tot = hb_tri + hb_prot
        # v3.1.1: delegate TI evaluation directly to eval_stage2b_ti_v3 (legacy TI dir_ok cliff removed)
        ti_ev = eval_stage2b_ti_v3(
            chemistry=chem,
            ti_wat4_med=wat4,
            ti_d_leave_med=d_leave,
            ti_hb_tot_med=hb_tot,
        )
        ok = bool(ti_ev["pass"])
        rep_results.append(ok)

    s2b_cfg = load_gates_v3()["stage2b_ti_3x2ns"]
    n_reps = len(rep_results)
    n_pass = sum(rep_results)
    req = max(int(s2b_cfg["min_reps_pass"]), math.ceil(n_reps * 2 / 3)) if n_reps else int(s2b_cfg["min_reps_pass"])
    ti_pass = (n_reps >= int(s2b_cfg["min_reps_pass"])) and (n_pass >= req)

    apo_ok = bool(apo_summaries_310k or apo_summaries_350k) if require_apo else True
    for is_350k, apo_list in ((False, apo_summaries_310k), (True, apo_summaries_350k)):
        if apo_list:
            for a in apo_list:
                rmsd_v = float(a.get("core_rmsd_mean_A", a.get("mean_core_rmsd_A", float("nan"))))
                rmsd_lh_v = a.get("last_half_core_rmsd_A", rmsd_v)
                sasa_v = a.get("last_half_hyd_sasa_per_res_A2", a.get("dyn_hyd_sasa_per_res_A2", a.get("mean_dyn_hyd_sasa_per_res")))
                patch_v = a.get("last_half_max_hyd_patch_A2", a.get("dyn_max_hyd_patch_A2", a.get("mean_dyn_max_hyd_patch_A2")))
                if (sasa_v is None or patch_v is None) and a.get("_traj_dir"):
                    adir = Path(a["_traj_dir"])
                    fs_json = next(iter(sorted(adir.glob("*_freesasa.json"))), None)
                    if fs_json is not None:
                        fs_out = json.loads(fs_json.read_text(encoding="utf-8"))
                        if sasa_v is None:
                            sasa_v = fs_out.get("last_half_hyd_sasa_per_res_A2", fs_out.get("dyn_hyd_sasa_per_res_A2"))
                        if patch_v is None:
                            patch_v = fs_out.get("last_half_max_hyd_patch_A2", fs_out.get("dyn_max_hyd_patch_A2"))
                    else:
                        adcd = next(iter(sorted(adir.glob("*.dcd"))), None)
                        if adcd is not None:
                            apdb = _select_matching_pdb_for_dcd(adir, adcd, ("_solvated.pdb", "_final.pdb"))
                            ares = subprocess.run([MD_PY, "-c", _APO_FREESASA_CODE, str(apdb), str(adcd)], capture_output=True, text=True)
                            if ares.returncode != 0:
                                raise ValueError(f"FreeSASA DCD recompute failed for {apdb} + {adcd}: {ares.stderr.strip()}")
                            if ares.stdout.strip():
                                fs_out = json.loads(ares.stdout.strip().splitlines()[-1])
                                if sasa_v is None:
                                    sasa_v = fs_out.get("last_half_hyd_sasa_per_res_A2", fs_out.get("dyn_hyd_sasa_per_res_A2"))
                                if patch_v is None:
                                    patch_v = fs_out.get("last_half_max_hyd_patch_A2", fs_out.get("dyn_max_hyd_patch_A2"))
                                local_dcd_recomputed = True
                if not is_350k:
                    apo_ev = eval_stage2c_apo_v3(apo310_core_rmsd=rmsd_v)
                    if not (math.isfinite(rmsd_v) and apo_ev["pass"]):
                        apo_ok = False
                else:
                    sasa_f = float(sasa_v) if sasa_v is not None else float("nan")
                    patch_f = float(patch_v) if patch_v is not None else float("nan")
                    rmsd_lh_f = float(rmsd_lh_v) if rmsd_lh_v is not None else float("nan")
                    apo_ev = eval_stage2c_apo_v3(
                        apo350_last_half_core_rmsd=rmsd_lh_f,
                        apo350_last_half_hyd_sasa=sasa_f,
                        apo350_last_half_max_patch=patch_f,
                    )
                    if not (math.isfinite(rmsd_lh_f) and math.isfinite(sasa_f) and math.isfinite(patch_f) and apo_ev["pass"]):
                        apo_ok = False

    return {
        "n_reps": n_reps,
        "n_reps_pass": n_pass,
        "ti_md_pass": ti_pass,
        "apo_guard_pass": apo_ok,
        "pillar3b_pass": bool(ti_pass and apo_ok),
        "local_dcd_recomputed": local_dcd_recomputed,
    }


def run_dry_tests() -> int:
    tmp_dir = Path("<DATA_ROOT>/tmp/v21_dry_test")
    tmp_dir.mkdir(parents=True, exist_ok=True)
    results: dict[str, Any] = {}

    assert check_p0_seq_hygiene_v21("AAA", "AHIVMVDAYKPTK", "Lys-Asp", ("B", 10), ("A", 7))[0] is True
    assert check_p0_seq_hygiene_v21("AAA", "AHIVMVNSYKPTK", "Lys-Asn", ("A", 31), ("B", 7))[0] is False
    assert check_p0_seq_hygiene_v21("AAA", "AHIVMVDGYKPTK", "Lys-Asp", ("A", 31), ("B", 7))[0] is False
    results["p0_seq_hygiene"] = "PASS (clean=True, NS@Asn=False, DG@Asp=False)"

    controls = [
        {
            "id": "ctl_spy003", "chem": "Lys-Asp", "l_tag": 16,
            "holo_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_spy003"),
            "apo1x_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_apo_spy003"),
            "lys": ("A", 34), "asx": ("B", 10), "acid": ("A", 80),
            "md_glob": "<DATA_ROOT>/peptide_tag/xval_tier2/cloud_summaries/t2_ctl_spy003_cat_rep*/*_summary.json",
        },
        {
            "id": "ctl_spy001", "chem": "Lys-Asp", "l_tag": 13,
            "holo_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_spy001"),
            "apo1x_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_apo_spy001"),
            "lys": ("A", 34), "asx": ("B", 7), "acid": ("A", 80),
            "md_glob": "<DATA_ROOT>/peptide_tag/xval_tier2/cloud_summaries/t2_ctl_spy001_cat_rep*/*_summary.json",
        },
        {
            "id": "ctl_dnipb2_split", "chem": "Lys-Asn", "l_tag": 13,
            "holo_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_dnipb2"),
            "apo1x_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_apo_dnipb2"),
            "lys": ("A", 53), "asx": ("B", 20), "acid": ("A", 89),
            "md_glob": "<DATA_ROOT>/peptide_tag/xval_tier2/cloud_summaries/t2_ctl_dnipb2_split_cat_rep*/*_summary.json",
        },
        {
            "id": "ctl_snoop", "chem": "Lys-Asn", "l_tag": 12,
            "holo_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_holo_snoop"),
            "apo1x_dir": Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds/af3_apo_snoop"),
            "lys": ("B", 9), "asx": ("A", 107), "acid": ("A", 56),
            "md_glob": "<DATA_ROOT>/peptide_tag/xval_tier2/cloud_summaries/t2_ctl_snoop_cat_rep*/*_summary.json",
        },
        {
            "id": "bb08_res3_D41S_K43E", "chem": "Lys-Asp", "l_tag": 16,
            "holo_dir": Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__T2_E8Q_Q14K_Q16K__holo"),
            "apo1x_dir": Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__apo1x"),
            "lys": ("A", 95), "asx": ("B", 13), "acid": ("A", 87),
            "md_glob": "",
        },
    ]

    def _run_one_ctl(c: dict[str, Any]) -> tuple[str, dict[str, Any]]:
        cid, hdir = c["id"], c["holo_dir"]
        if not hdir.exists():
            return cid, {"error": f"missing {hdir}"}
        top_cif = next(hdir.glob("*_model.cif"), None) or next(hdir.glob("seed-101_sample-0/*_model.cif"), None)
        entry: dict[str, Any] = {}
        if c["apo1x_dir"].exists() and top_cif is not None:
            entry["pillar0b"] = compute_pillar0b_apo1x_deltagap(c["apo1x_dir"], top_cif, [pos for ch, pos in (c["lys"], c["asx"], c["acid"]) if ch == "A"])
        if top_cif is not None:
            entry["propka_v21"] = run_propka_v21(top_cif, c["lys"], c["asx"], c["acid"], c["chem"], tmp_dir, cid)
            entry["aimnet_v21"] = run_aimnet2_v21(top_cif, c["lys"], c["asx"], c["acid"], tmp_dir, cid)
        entry["rosetta_ia_3seed"] = run_rosetta_ia_3seed_v21(hdir, tmp_dir, cid, c["l_tag"])
        if c["md_glob"]:
            sfiles = sorted(glob.glob(c["md_glob"]))
            if sfiles:
                entry["md_pillar3b"] = evaluate_md_pillar3b_v21([json.loads(Path(sf).read_text()) for sf in sfiles], c["chem"], rep_dirs=[Path(sf).parent for sf in sfiles], acid_ref=c["acid"], asx_ref=c["asx"])
        return cid, entry

    with ThreadPoolExecutor(max_workers=len(controls)) as ex:
        for cid, entry in ex.map(_run_one_ctl, controls):
            results[cid] = entry

    out_p = tmp_dir / "v21_dry_test_results.json"
    out_p.write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-test", action="store_true", help="Run v2.1 dry test on real xval_tier2/sprint1 controls")
    args = ap.parse_args()
    if args.dry_test:
        return run_dry_tests()
    ap.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
