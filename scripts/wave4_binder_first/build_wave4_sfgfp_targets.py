#!/usr/bin/env python3
"""Wave-4 Step 0: Build Intact sfGFP (2B3P) Loop-A (Glu172-Asp173) + Soluble U-Hairpin Targets T1-T4 (v2).

Enforces ALL Round-7B/7C/8D specifications:
  - Intact 2B3P sfGFP (0 cut scars; CRO66 restored cleanly to S65-Y66-G67 so 0 chain breaks).
  - Pre-sized amphipathic U-hairpin templates T1-T4 v2 (16-18 aa + 2-aa GS/SG stems, q_int=+1, q74_sc=+1.0):
      T1 (16 aa, E-G Type I' turn):  RVTIRVTEGTQTIRYE
      T2 (16 aa, S-G Type I' turn):  RITVRQTSGTVTIQYE
      T3 (18 aa, G-T Type II' turn): RYTVRITQGTVTIQVQTE
      T4 (18 aa, G-S Type II' turn): RVQIRQTTGSVTIEVRYE
  - Scoped N-[^P]-[ST] and DG/NG/DS/DN/DP checks (R7C note a: WT sfGFP D173-G174 does not false-trip).
  - Mandatory Input-PDB Preflight Check:
      * 0 heavy-atom clashes < 2.4 A
      * Exact d_NC <= 5.0 A (hard cap 5.5 A)
      * Hairpin principal axis <= 15 deg from u_out = norm(mid(CA_172, CA_173) - COM_sfGFP)
      * d_min(Tag_heavy, sfGFP_heavy) >= 5.5 A
      * Apical 8-10 hotspot residues >= 12.0 A from sfGFP_heavy
      * 0 sfGFP atoms inside 14.0 A sphere centered 5.0 A off Tag amphipathic face centroid
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OPENMM_CPU_THREADS", "4")

import numpy as np
from Bio.PDB import MMCIFIO, PDBIO
from Bio.PDB.Atom import Atom
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Residue import Residue
from Bio.PDB.Structure import Structure
from scipy.optimize import minimize

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import (  # noqa: E402
    ONE_TO_THREE,
    THREE_TO_ONE,
    _norm,
    _rodrigues,
    add_sidechain_from_backbone,
    build_peptide_backbone,
    nerf_place,
)
from score_bakeoff_filters import BLACKLIST_TAGS, KD_HYDRO, compute_charge_and_pi  # noqa: E402


def _place_sidechain_with_bb(bb: Dict[str, np.ndarray], aa1: str, chi1: float = -65.0) -> Dict[str, np.ndarray]:
    if aa1 == "G":
        return {"N": bb["N"], "CA": bb["CA"], "C": bb["C"], "O": bb["O"]}
    if aa1 == "R":
        n, ca, c = bb["N"], bb["CA"], bb["C"]
        cb = bb["CB"] if "CB" in bb else nerf_place(c, n, ca, 1.522, 110.5, -122.7)
        cg = nerf_place(n, ca, cb, 1.521, 114.1, chi1)
        cd = nerf_place(ca, cb, cg, 1.521, 111.5, 180.0)
        ne = nerf_place(cb, cg, cd, 1.460, 112.0, 180.0)
        cz = nerf_place(cg, cd, ne, 1.329, 124.2, 180.0)
        nh1 = nerf_place(cd, ne, cz, 1.326, 120.0, 0.0)
        nh2 = nerf_place(cd, ne, cz, 1.326, 120.0, 180.0)
        return {"N": n, "CA": ca, "C": c, "O": bb["O"], "CB": cb, "CG": cg, "CD": cd, "NE": ne, "CZ": cz, "NH1": nh1, "NH2": nh2}
    return add_sidechain_from_backbone(ONE_TO_THREE[aa1], bb, chi1=chi1)

DEFAULT_2B3P_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb")
if not DEFAULT_2B3P_PDB.exists():
    local_2b3p = REPO_ROOT / "reference" / "structures" / "2B3P.pdb"
    if local_2b3p.exists():
        DEFAULT_2B3P_PDB = local_2b3p

HYDROPHOBIC_CAP_SET = set("VILFYM")
DEGRADATION_DIPEPTIDES = ("DG", "NG", "DS", "DN", "DP")

# Round 8D Control-Calibrated v2 Locked Templates (q_int=+1, q74_sc=+1.0, 0 Face-A perturbation)
WAVE4_TEMPLATES: List[Dict[str, Any]] = [
    {
        "template_id": "T1",
        "seq": "RVTIRVTEGTQTIRYE",
        "turn_type": "TypeIp_EG",
        "turn_idx0": (7, 8),
        "apical_idx0": list(range(3, 13)),
        "max_hyd": 5,
        "face_a_idx0": [1, 3, 5, 10, 12, 14],
        "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
        "turn_prox_thr_idx0": [6, 9],
        "staple_idx0": [0, 15],
        "unlocked_mid_arg_idx0": [4, 13],
    },
    {
        "template_id": "T2",
        "seq": "RITVRQTSGTVTIQYE",
        "turn_type": "TypeIp_SG",
        "turn_idx0": (7, 8),
        "apical_idx0": list(range(3, 13)),
        "max_hyd": 5,
        "face_a_idx0": [1, 3, 5, 10, 12, 14],
        "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
        "turn_prox_thr_idx0": [6, 9],
        "staple_idx0": [0, 15],
        "unlocked_mid_arg_idx0": [4],
    },
    {
        "template_id": "T3",
        "seq": "RYTVRITQGTVTIQVQTE",
        "turn_type": "TypeIIp_GT",
        "turn_idx0": (8, 9),
        "apical_idx0": list(range(4, 14)),
        "max_hyd": 6,
        "face_a_idx0": [1, 3, 5, 7, 10, 12, 14, 16],
        "face_b_idx0": [0, 2, 4, 6, 11, 13, 15, 17],
        "turn_prox_thr_idx0": [6, 11],
        "staple_idx0": [0, 17],
        "unlocked_mid_arg_idx0": [4],
    },
    {
        "template_id": "T4",
        "seq": "RVQIRQTTGSVTIEVRYE",
        "turn_type": "TypeIIp_GS",
        "turn_idx0": (8, 9),
        "apical_idx0": list(range(4, 14)),
        "max_hyd": 6,
        "face_a_idx0": [1, 3, 5, 7, 10, 12, 14, 16],
        "face_b_idx0": [0, 2, 4, 6, 11, 13, 15, 17],
        "turn_prox_thr_idx0": [6, 11],
        "staple_idx0": [0, 17],
        "unlocked_mid_arg_idx0": [15],
    },
]


def compute_tag_sc_charge_74(seq: str, ph: float = 7.4) -> float:
    """Sidechain-only Henderson-Hasselbalch charge at pH 7.4 (matches fused internal-loop / capped Tag)."""
    pka = {"D": 3.9, "E": 4.1, "H": 6.0, "C": 8.3, "Y": 10.1, "K": 10.5, "R": 12.5}
    q = sum(seq.count(a) / (1.0 + 10.0 ** (ph - pka[a])) for a in ("K", "R", "H"))
    q -= sum(seq.count(a) / (1.0 + 10.0 ** (pka[a] - ph)) for a in ("D", "E", "C", "Y"))
    return float(q)


def compute_gravy(seq: str) -> float:
    return sum(KD_HYDRO.get(a, 0.0) for a in seq) / max(1, len(seq))


def _max_exact_run(s1: str, s2: str) -> int:
    m = len(s2)
    dp = [0] * (m + 1)
    best = 0
    for c1 in s1:
        ndp = [0] * (m + 1)
        for j, c2 in enumerate(s2, 1):
            if c1 == c2:
                ndp[j] = dp[j - 1] + 1
                if ndp[j] > best:
                    best = ndp[j]
        dp = ndp
    return best


def validate_tag_developability(
    tag_seq: str,
    linker_l: str = "GS",
    linker_r: str = "SG",
    host_l: str = "RHNVE",
    host_r: str = "DGSVQL",
    allow_catalytic_lys: bool = False,
    max_hyd: Optional[int] = None,
    post_triad: bool = False,
) -> Dict[str, Any]:
    """Enforce Round-7B/7C/8D sequence, charge, and developability gates (pre- and post-triad)."""
    assert "C" not in tag_seq, f"Cys forbidden in Tag: {tag_seq}"
    assert "P" not in tag_seq, f"Pro forbidden in Tag: {tag_seq}"
    assert "W" not in tag_seq, f"Trp forbidden in Tag: {tag_seq}"
    assert (tag_seq.count("Y") + tag_seq.count("F")) <= 2, f"Too many aromatics (Y+F > 2) in Tag: {tag_seq}"

    n_arg, n_lys = tag_seq.count("R"), tag_seq.count("K")
    n_asp, n_glu = tag_seq.count("D"), tag_seq.count("E")
    q_int = n_arg + n_lys - n_asp - n_glu
    q74_sc = compute_tag_sc_charge_74(tag_seq)
    q74_free, _ = compute_charge_and_pi(tag_seq)

    assert n_arg <= 3, f"Tag n_Arg={n_arg} > 3: {tag_seq}"
    assert not re.search(r"RR|R.R|R..R", tag_seq), f"Forbidden RR/RXR/RXXR motif in Tag: {tag_seq}"

    if allow_catalytic_lys and post_triad:
        assert n_lys == 1, f"MC_4H_inv mature Tag must have exactly 1 catalytic Lys: {tag_seq}"
    elif allow_catalytic_lys:
        assert n_lys <= 1, f"At most 1 catalytic Lys allowed in inv Tag: {tag_seq}"
    else:
        assert n_lys == 0, f"Non-catalytic Lys forbidden in Tag: {tag_seq}"

    gravy = compute_gravy(tag_seq)
    n_hyd = sum(1 for a in tag_seq if a in HYDROPHOBIC_CAP_SET)
    cap_hyd = max_hyd if max_hyd is not None else (5 if len(tag_seq) <= 16 else 6)
    assert n_hyd <= cap_hyd, f"Tag hydrophobics {n_hyd} > {cap_hyd}: {tag_seq}"

    if not post_triad:
        assert 0.0 <= q74_free <= 1.0 and 0.0 <= q74_sc <= 1.05, (
            f"Pre-triad q74_free={q74_free:.3f}, q74_sc={q74_sc:.3f}: {tag_seq}"
        )
        assert -0.75 <= gravy <= -0.20, f"Pre-triad GRAVY={gravy:.3f}: {tag_seq}"
    else:
        assert -0.20 <= q74_sc <= 1.20 and 0 <= q_int <= 1, (
            f"Post-triad q74_sc={q74_sc:.3f}, q_int={q_int}: {tag_seq}"
        )
        assert -1.20 <= gravy <= -0.20 and n_hyd >= 3, (
            f"Post-triad GRAVY={gravy:.3f}, n_hyd={n_hyd}: {tag_seq}"
        )

    max_run = max((_max_exact_run(tag_seq, bt) for bt in BLACKLIST_TAGS.values()), default=0)
    assert max_run <= 3, f"Tag exact run {max_run} > 3 vs patented tags: {tag_seq}"

    # N-[^P]-[ST] across Host_L[-2:] + Linker_L + Tag + Linker_R + Host_R[:2]
    gly_window = host_l[-2:] + linker_l + tag_seq + linker_r + host_r[:2]
    ngly_hits = re.findall(r"(?=(N[^P][ST]))", gly_window)
    assert not ngly_hits, f"N-glycan sequon {ngly_hits} in {gly_window}"

    # R7C note (a) + R8D Stage-2 GGGGS/GSGSGS junction check: Scope DG/NG/DS/DN/DP strictly to insert & junctions
    core_insert = linker_l + tag_seq + linker_r
    junc_l = host_l[-1] + linker_l[0]
    junc_r = linker_r[-1] + host_r[0]
    junc_s2_r = tag_seq[-1] + "G"
    deg_hits: List[str] = []
    for seg_name, seg in (("insert", core_insert), ("junc_l", junc_l), ("junc_r", junc_r), ("junc_s2_r", junc_s2_r)):
        for dp in DEGRADATION_DIPEPTIDES:
            if dp in seg:
                deg_hits.append(f"{seg_name}:{dp}")
    assert not deg_hits, f"Degradation dipeptide(s) {deg_hits} in {core_insert}"

    return {
        "tag_len": len(tag_seq),
        "gravy": round(gravy, 3),
        "n_hyd": n_hyd,
        "q74_free": round(q74_free, 4),
        "q74_sc": round(q74_sc, 4),
        "q_int": q_int,
        "n_arg": n_arg,
        "n_lys": n_lys,
        "max_blacklist_run": max_run,
        "ngly_hits": 0,
        "deg_hits": 0,
    }


def _load_2b3p_intact_sfgfp(pdb_2b3p: Path) -> Tuple[List[Tuple[int, str, Dict[str, np.ndarray]]], Dict[str, np.ndarray]]:
    """Load 2B3P chain A and restore CRO66 -> SER65-TYR66-GLY67 so there are 0 chain breaks."""
    res_atoms: Dict[int, Dict[str, np.ndarray]] = {}
    res_names: Dict[int, str] = {}
    cro_atoms: Dict[str, np.ndarray] = {}

    for line in pdb_2b3p.read_text().splitlines():
        if line.startswith("ATOM  "):
            ch = line[21].strip() or "A"
            if ch != "A":
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            aname = line[12:16].strip()
            if aname.startswith("H") or (len(aname) >= 2 and aname[0].isdigit() and aname[1] == "H"):
                continue
            rnum = int(line[22:26])
            rname = line[17:20].strip()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            res_names[rnum] = rname
            res_atoms.setdefault(rnum, {})[aname] = xyz
        elif line.startswith("HETATM") and line[17:20].strip() == "CRO" and line[21].strip() == "A":
            aname = line[12:16].strip()
            xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=np.float64)
            cro_atoms[aname] = xyz

    # Restore S65-Y66-G67 inside 64..68 bridging L64.C -> V68.N smoothly
    if 64 in res_atoms and 68 in res_atoms and 65 not in res_atoms:
        c64 = res_atoms[64]["C"]
        ca64 = res_atoms[64]["CA"]
        n64 = res_atoms[64]["N"]
        n68 = res_atoms[68]["N"]
        ca68 = res_atoms[68]["CA"]
        # Use CRO anchors if present, else linear interpolation + peptide geometry
        n65 = cro_atoms.get("N1", c64 + 1.33 * _norm(n68 - c64))
        ca65 = cro_atoms.get("CA1", n65 + 1.46 * _norm(n68 - c64))
        c65 = cro_atoms.get("C1", ca65 + 1.52 * _norm(n68 - ca65))
        o65 = nerf_place(n65, ca65, c65, 1.23, 120.5, 150.0)
        cb65 = cro_atoms.get("CB1", nerf_place(n65, c65, ca65, 1.53, 110.5, -122.7))

        n66 = cro_atoms.get("N2", c65 + 1.33 * _norm(n68 - c65))
        ca66 = cro_atoms.get("CA2", n66 + 1.46 * _norm(n68 - n66))
        c66 = cro_atoms.get("C2", ca66 + 1.52 * _norm(n68 - ca66))
        o66 = cro_atoms.get("O2", nerf_place(n66, ca66, c66, 1.23, 120.5, 150.0))

        n67 = cro_atoms.get("N3", c66 + 1.33 * _norm(n68 - c66))
        ca67 = cro_atoms.get("CA3", n67 + 1.46 * _norm(n68 - n67))
        c67 = 0.5 * (ca67 + n68)
        o67 = nerf_place(n67, ca67, c67, 1.23, 120.5, 150.0)

        res_names[65], res_atoms[65] = "SER", {"N": n65, "CA": ca65, "C": c65, "O": o65, "CB": cb65}
        res_names[66], res_atoms[66] = "TYR", {"N": n66, "CA": ca66, "C": c66, "O": o66}
        res_atoms[66] = _place_sidechain_with_bb(res_atoms[66], "Y")
        res_names[67], res_atoms[67] = "GLY", {"N": n67, "CA": ca67, "C": c67, "O": o67}

    out: List[Tuple[int, str, Dict[str, np.ndarray]]] = []
    for rn in sorted(res_atoms):
        aa1 = THREE_TO_ONE.get(res_names[rn], "G")
        out.append((rn, ONE_TO_THREE[aa1], res_atoms[rn]))

    # Relax WT 2B3P once (chromophore 60..69 free, rest tightly restrained) so 0 internal clashes exist
    try:
        import openmm
        from openmm import app, unit
        from pdbfixer import PDBFixer
        import tempfile
        with tempfile.NamedTemporaryFile(suffix=".pdb") as tf:
            _save_chain_pdb([(r3, d) for _, r3, d in out], Path(tf.name))
            fixer = PDBFixer(filename=tf.name)
            fixer.findMissingResidues()
            fixer.missingResidues = {}
            fixer.findMissingAtoms()
            fixer.addMissingAtoms()
            fixer.addMissingHydrogens(7.2)
            ff = app.ForceField("amber14-all.xml")
            sys_wt = ff.createSystem(fixer.topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)
            ext = openmm.CustomExternalForce("0.5*k*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
            ext.addPerParticleParameter("k"); ext.addPerParticleParameter("x0"); ext.addPerParticleParameter("y0"); ext.addPerParticleParameter("z0")
            for a in fixer.topology.atoms():
                if a.element is None or a.element.symbol == "H":
                    continue
                if not (60 <= a.residue.index + 1 <= 69):
                    p = fixer.positions[a.index].value_in_unit(unit.nanometer)
                    ext.addParticle(a.index, [50000.0, p.x, p.y, p.z])
            sys_wt.addForce(ext)
            integ = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
            sim = app.Simulation(fixer.topology, sys_wt, integ, openmm.Platform.getPlatformByName("CPU"), {"Threads": os.environ.get("OPENMM_CPU_THREADS", "4")})
            sim.context.setPositions(fixer.positions)
            sim.minimizeEnergy(maxIterations=500)
            pos_nm = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.nanometer)
            relaxed_out: List[Tuple[int, str, Dict[str, np.ndarray]]] = []
            for (rn_orig, _, _), r_top in zip(out, fixer.topology.residues()):
                adict = {}
                for a in r_top.atoms():
                    if (a.element is not None and a.element.symbol == "H") or a.name == "OXT":
                        continue
                    adict[a.name] = np.asarray(pos_nm[a.index], dtype=np.float64) * 10.0
                relaxed_out.append((rn_orig, r_top.name, adict))
            out = relaxed_out
    except Exception:
        pass

    extra = {
        "CA_172": res_atoms[172]["CA"],
        "CA_173": res_atoms[173]["CA"],
    }
    return out, extra


def _build_canonical_uhairpin(tag_seq: str, turn_type: str) -> List[Dict[str, np.ndarray]]:
    """Build an ideal antiparallel beta-hairpin backbone in canonical coordinates, optimized for d_NC <= 5.2 A."""
    n = len(tag_seq)
    mid = n // 2  # turn residues are (mid-1, mid)
    is_t2 = "TypeIIp" in turn_type
    t1_init = (60.0, -120.0) if is_t2 else (60.0, 30.0)
    t2_init = (-80.0, 0.0) if is_t2 else (90.0, 0.0)

    def _assemble(p: np.ndarray) -> List[Dict[str, np.ndarray]]:
        phi_s1, psi_s1, phi_t1, psi_t1, phi_t2, psi_t2, phi_s2, psi_s2 = p
        n0 = np.array([0.0, 0.0, 0.0])
        ca0 = np.array([1.458, 0.0, 0.0])
        c0 = np.array([1.458 + 1.525 * math.cos(math.radians(69.0)), 1.525 * math.sin(math.radians(69.0)), 0.0])
        o0 = nerf_place(n0, ca0, c0, 1.231, 120.8, psi_s1 + 180.0)
        bb0 = {"N": n0, "CA": ca0, "C": c0, "O": o0}
        specs: List[Tuple[float, float, float]] = []
        for idx in range(1, n):
            if idx == mid - 1:
                specs.append((phi_t1, psi_t1, 180.0))
            elif idx == mid:
                specs.append((phi_t2, psi_t2, 180.0))
            elif idx < mid - 1:
                specs.append((phi_s1, psi_s1, 180.0))
            else:
                specs.append((phi_s2, psi_s2, 180.0))
        rest = build_peptide_backbone(n0, ca0, c0, psi_s1, specs)
        return [bb0] + rest

    def _loss(p: np.ndarray) -> float:
        bbs = _assemble(p)
        d_nc = float(np.linalg.norm(bbs[0]["N"] - bbs[-1]["C"]))
        d_ca_nc = float(np.linalg.norm(bbs[0]["CA"] - bbs[-1]["CA"]))
        loss = 0.0
        for d, lo, hi, w in ((d_nc, 4.4, 5.1, 40.0), (d_ca_nc, 4.5, 5.3, 40.0)):
            if d < lo:
                loss += w * (lo - d) ** 2
            elif d > hi:
                loss += w * (d - hi) ** 2
        # Cross-strand beta pairing
        for k in range(1, mid - 1):
            j = n - 1 - k
            d_pair = float(np.linalg.norm(bbs[k]["CA"] - bbs[j]["CA"]))
            if d_pair < 4.3:
                loss += 25.0 * (4.3 - d_pair) ** 2
            elif d_pair > 5.4:
                loss += 25.0 * (d_pair - 5.4) ** 2
        # Anti-clash
        pts = np.asarray([bb[a] for bb in bbs for a in ("N", "CA", "C", "O")], dtype=np.float64)
        for i in range(n):
            for j in range(i + 2, n):
                p1 = pts[4 * i : 4 * i + 4]
                p2 = pts[4 * j : 4 * j + 4]
                dmin = float(np.linalg.norm(p1[:, None, :] - p2[None, :, :], axis=-1).min())
                if dmin < 2.60:
                    loss += 80.0 * (2.60 - dmin) ** 2
        return loss

    x0 = np.array([-135.0, 140.0, t1_init[0], t1_init[1], t2_init[0], t2_init[1], -135.0, 140.0])
    bounds = [
        (-155.0, -100.0), (115.0, 165.0),
        (35.0, 115.0), (-150.0, 60.0),
        (-120.0, 115.0), (-45.0, 45.0),
        (-155.0, -100.0), (115.0, 165.0),
    ]
    res = minimize(_loss, x0, method="L-BFGS-B", bounds=bounds, options={"maxiter": 250})
    return _assemble(res.x)


def _graft_uhairpin_on_sfgfp(
    sfgfp_res: List[Tuple[int, str, Dict[str, np.ndarray]]],
    tag_seq: str,
    turn_type: str,
    linker_l: str = "GS",
    linker_r: str = "SG",
) -> Tuple[List[Tuple[str, Dict[str, np.ndarray]]], Dict[str, Any]]:
    """Mount 2-aa GS + Tag + 2-aa SG radially onto intact 2B3P between Glu172 and Asp173."""
    idx_172 = next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 172)
    idx_173 = next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 173)
    host_l = sfgfp_res[: idx_172 + 1]
    host_r = sfgfp_res[idx_173:]

    host_ca = np.asarray([d["CA"] for _, _, d in sfgfp_res], dtype=np.float64)
    com_sfgfp = host_ca.mean(axis=0)
    ca_172 = sfgfp_res[idx_172][2]["CA"]
    ca_173 = sfgfp_res[idx_173][2]["CA"]
    mid_172_173 = 0.5 * (ca_172 + ca_173)
    u_out = _norm(mid_172_173 - com_sfgfp)

    host_heavy = np.asarray([xyz for _, _, d in sfgfp_res for xyz in d.values()], dtype=np.float64)
    host_heavy_excl = np.asarray(
        [xyz for rn, _, d in sfgfp_res if rn not in (172, 173) for xyz in d.values()],
        dtype=np.float64,
    )

    canon_bb = _build_canonical_uhairpin(tag_seq, turn_type)
    canon_ca = np.asarray([b["CA"] for b in canon_bb], dtype=np.float64)
    mid_idx = len(tag_seq) // 2
    base_ca = 0.5 * (canon_ca[0] + canon_ca[-1])
    apex_ca = 0.5 * (canon_ca[mid_idx - 1] + canon_ca[mid_idx])
    axis_canon = _norm(apex_ca - base_ca)
    chord_canon = _norm(canon_ca[-1] - canon_ca[0])
    # Orthogonal frame on hairpin: e1 = hairpin axis (base -> apex), e2 = strand-to-strand, e3 = sheet normal
    e1 = axis_canon
    e2 = _norm(chord_canon - float(np.dot(chord_canon, e1)) * e1)
    e3 = _norm(np.cross(e1, e2))
    frame_canon = np.column_stack([e1, e2, e3])

    # Build local target basis around u_out aligned with Asp173 - Glu172 chord
    chord_host = _norm(ca_173 - ca_172)
    t_e1 = u_out
    t_e2 = _norm(chord_host - float(np.dot(chord_host, t_e1)) * t_e1)
    t_e3 = _norm(np.cross(t_e1, t_e2))
    frame_host = np.column_stack([t_e1, t_e2, t_e3])

    # Search azimuthal rotation around u_out + tilt + stem offset so Linker_L/R bridge cleanly with 0 clashes
    r_172 = sfgfp_res[idx_172][2]
    r_173 = sfgfp_res[idx_173][2]

    def _build_full_loop(
        az_deg: float,
        tilt_deg: float,
        base_dist: float,
        psi_172: float,
        phi_l1: float,
        psi_l1: float,
        phi_l2: float,
        psi_l2: float,
        phi_r1: float,
        psi_r1: float,
        phi_r2: float,
        psi_r2: float,
    ) -> Tuple[List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]]]:
        rot_az = _rodrigues(t_e1, math.radians(az_deg))
        rot_tilt = _rodrigues(rot_az @ t_e2, math.radians(tilt_deg))
        rot_mat = rot_tilt @ rot_az @ frame_host @ frame_canon.T
        base_target = mid_172_173 + base_dist * u_out

        tag_bb: List[Dict[str, np.ndarray]] = []
        for bb in canon_bb:
            tag_bb.append({k: (v - base_ca) @ rot_mat.T + base_target for k, v in bb.items()})

        link_l_bb = build_peptide_backbone(
            r_172["N"], r_172["CA"], r_172["C"], psi_172,
            [(phi_l1, psi_l1, 180.0), (phi_l2, psi_l2, 180.0)],
        )
        link_r_bb = build_peptide_backbone(
            tag_bb[-1]["N"], tag_bb[-1]["CA"], tag_bb[-1]["C"], -135.0,
            [(phi_r1, psi_r1, 180.0), (phi_r2, psi_r2, 180.0)],
        )
        return link_l_bb, tag_bb, link_r_bb

    best_score = 1e18
    best_loop: Optional[Tuple[List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]], List[Dict[str, np.ndarray]]]] = None

    for az0 in range(0, 360, 45):
        def _obj(p: np.ndarray) -> float:
            tilt_d, bdist, psi172, phl1, psl1, phl2, psl2, phr1, psr1, phr2, psr2 = p
            ll, tb, lr = _build_full_loop(az0, tilt_d, bdist, psi172, phl1, psl1, phl2, psl2, phr1, psr1, phr2, psr2)
            # Bridge ll[-1].C -> tb[0].N (~1.33 A) and lr[-1].C -> r_173.N (~1.33 A)
            d_l = float(np.linalg.norm(ll[-1]["C"] - tb[0]["N"]))
            d_r = float(np.linalg.norm(lr[-1]["C"] - r_173["N"]))
            d_ca_l = float(np.linalg.norm(ll[-1]["CA"] - tb[0]["CA"]))
            d_ca_r = float(np.linalg.norm(lr[-1]["CA"] - r_173["CA"]))
            loss = 120.0 * ((d_l - 1.33) ** 2 + (d_r - 1.33) ** 2)
            loss += 40.0 * ((d_ca_l - 3.80) ** 2 + (d_ca_r - 3.80) ** 2)

            # Tag heavy distance from sfGFP >= 5.5 A; apical >= 12.0 A
            t_pts = np.asarray([b[a] for b in tb for a in ("N", "CA", "C", "O")], dtype=np.float64)
            d_th = np.linalg.norm(t_pts[:, None, :] - host_heavy[None, :, :], axis=-1).min(axis=1)
            loss += float(np.sum(np.maximum(0.0, 8.8 - d_th) ** 2)) * 45.0
            # Linker clashes against host
            l_pts = np.asarray([b[a] for b in ll + lr for a in ("N", "CA", "C", "O")], dtype=np.float64)
            d_lh = float(np.linalg.norm(l_pts[:, None, :] - host_heavy_excl[None, :, :], axis=-1).min())
            if d_lh < 2.8:
                loss += 150.0 * (2.8 - d_lh) ** 2
            return loss

        x_init = np.array([0.0, 9.6, 120.0, -70.0, 140.0, -90.0, 140.0, -90.0, 140.0, -70.0, 140.0])
        bnds = [
            (-12.0, 12.0), (8.5, 11.5),
            (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0),
            (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0), (-180.0, 180.0),
        ]
        res = minimize(_obj, x_init, method="L-BFGS-B", bounds=bnds, options={"maxiter": 180})
        if res.fun < best_score:
            best_score = float(res.fun)
            p = res.x
            best_loop = _build_full_loop(az0, p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9], p[10])

    assert best_loop is not None
    link_l_bb, tag_bb, link_r_bb = best_loop

    # Assemble complete contiguous chain with non-clashing chi1 sidechain placement
    full_chain: List[Tuple[str, Dict[str, np.ndarray]]] = []
    for _, r3, d in host_l:
        full_chain.append((r3, dict(d)))
    bb_list = [b for _, _, b in []]
    loop_seq_bb = (
        [(aa1, bb) for aa1, bb in zip(linker_l, link_l_bb)]
        + [(aa1, bb) for aa1, bb in zip(tag_seq, tag_bb)]
        + [(aa1, bb) for aa1, bb in zip(linker_r, link_r_bb)]
    )
    existing_bb = np.asarray([b[a] for _, b in loop_seq_bb for a in ("N", "CA", "C", "O")], dtype=np.float64)
    for aa1, bb in loop_seq_bb:
        if aa1 == "G":
            full_chain.append(("GLY", {"N": bb["N"], "CA": bb["CA"], "C": bb["C"], "O": bb["O"]}))
        else:
            best_d, best_sc = -1.0, None
            for c1 in (-65.0, 180.0, 65.0):
                cand = _place_sidechain_with_bb(bb, aa1, chi1=c1)
                sc_pts = [v for k, v in cand.items() if k not in ("N", "CA", "C", "O", "CB")]
                if not sc_pts:
                    best_sc = cand
                    break
                d_m = float(np.linalg.norm(np.asarray(sc_pts)[:, None, :] - existing_bb[None, :, :], axis=-1).min())
                if d_m > best_d:
                    best_d, best_sc = d_m, cand
            full_chain.append((ONE_TO_THREE[aa1], best_sc))
    for _, r3, d in host_r:
        full_chain.append((r3, dict(d)))

    n_hl = len(host_l)
    n_ll = len(linker_l)
    n_tag = len(tag_seq)
    n_lr = len(linker_r)
    tag_start_1 = n_hl + n_ll + 1
    tag_end_1 = tag_start_1 + n_tag - 1
    host_indices_1 = list(range(1, n_hl + 1)) + list(range(n_hl + n_ll + n_tag + n_lr + 1, len(full_chain) + 1))
    linker_indices_1 = list(range(n_hl + 1, n_hl + n_ll + 1)) + list(range(tag_end_1 + 1, tag_end_1 + n_lr + 1))

    info = {
        "host_indices_1": host_indices_1,
        "linker_indices_1": linker_indices_1,
        "tag_indices_1": list(range(tag_start_1, tag_end_1 + 1)),
        "u_out": u_out.tolist(),
        "mid_172_173": mid_172_173.tolist(),
        "com_sfgfp": com_sfgfp.tolist(),
        "graft_opt_loss": round(best_score, 4),
    }
    return full_chain, info


def relax_loop_with_openmm(
    chain_res: List[Tuple[str, Dict[str, np.ndarray]]],
    info: Dict[str, Any],
    work_pdb: Path,
) -> List[Tuple[str, Dict[str, np.ndarray]]]:
    """Quick CPU OpenMM restrained relaxation of ONLY Linker_L + Tag + Linker_R + 172/173 (keeps sfGFP rigid)."""
    try:
        import openmm
        from openmm import app, unit
        from pdbfixer import PDBFixer
    except Exception:
        return chain_res

    tag_set = set(info["tag_indices_1"])
    link_set = set(info["linker_indices_1"])
    hinge_l = min(link_set) - 1
    hinge_r = max(link_set) + 1
    hinge_set = {hinge_l - 1, hinge_l, hinge_r, hinge_r + 1}

    # Separate WT-bonded hinge_l and hinge_r outward (+u_out) and laterally BEFORE OpenMM so LJ r^-12 never overflows at 1.33 A!
    chain_copy = [(r3, {k: np.array(v, dtype=np.float64) for k, v in d.items()}) for r3, d in chain_res]
    u_out = np.asarray(info["u_out"], dtype=np.float64)
    sep_dir = _norm(chain_copy[hinge_r - 1][1]["CA"] - chain_copy[hinge_l - 1][1]["CA"])
    for k in chain_copy[hinge_l - 1][1]:
        chain_copy[hinge_l - 1][1][k] += -1.0 * sep_dir + 1.0 * u_out
    for k in chain_copy[hinge_r - 1][1]:
        chain_copy[hinge_r - 1][1][k] += +1.0 * sep_dir + 1.0 * u_out

    _save_chain_pdb(chain_copy, work_pdb)
    fixer = PDBFixer(filename=str(work_pdb))
    fixer.findMissingResidues()
    fixer.missingResidues = {}
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.2)

    ff = app.ForceField("amber14-all.xml")
    system = ff.createSystem(fixer.topology, nonbondedMethod=app.CutoffNonPeriodic, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)
    chrom_set = set(range(60, 69))
    tag_start = min(tag_set)
    tag_end = max(tag_set)
    # Positional restraint on sfGFP host heavy atoms (strong) + flexible hinge (171-174) + soft backbone restraint on Tag hairpin
    restraint = openmm.CustomExternalForce("0.5*k*((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    restraint.addPerParticleParameter("k")
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")
    for atom in fixer.topology.atoms():
        if atom.element is None or atom.element.symbol == "H":
            continue
        r1 = atom.residue.index + 1
        pos = fixer.positions[atom.index].value_in_unit(unit.nanometer)
        if r1 in chrom_set or r1 in hinge_set:
            restraint.addParticle(atom.index, [50.0, pos.x, pos.y, pos.z])
        elif r1 not in tag_set and r1 not in link_set:
            restraint.addParticle(atom.index, [50000.0, pos.x, pos.y, pos.z])
        elif r1 in tag_set and atom.name in ("N", "CA", "C", "O"):
            restraint.addParticle(atom.index, [600.0, pos.x, pos.y, pos.z])
    system.addForce(restraint)

    # Keep d_NC <= 5.1 A on Tag
    dist_f = openmm.CustomBondForce("0.5*k*(max(0, r - r0)^2)")
    dist_f.addGlobalParameter("k", 60000.0)
    dist_f.addGlobalParameter("r0", 0.46)  # 4.6 A in nm -> ensures d_NC <= 5.2 A
    n_idx = next(a.index for r in fixer.topology.residues() if r.index + 1 == tag_start for a in r.atoms() if a.name == "N")
    c_idx = next(a.index for r in fixer.topology.residues() if r.index + 1 == tag_end for a in r.atoms() if a.name == "C")
    dist_f.addBond(n_idx, c_idx, [])
    system.addForce(dist_f)

    integrator = openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1.0 / unit.picosecond, 0.002 * unit.picoseconds)
    plat = openmm.Platform.getPlatformByName("CPU")
    sim = app.Simulation(fixer.topology, system, integrator, plat, {"Threads": os.environ.get("OPENMM_CPU_THREADS", "4")})
    sim.context.setPositions(fixer.positions)
    sim.minimizeEnergy(tolerance=1.0 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=600)
    state = sim.context.getState(getPositions=True)
    pos_nm = state.getPositions(asNumpy=True).value_in_unit(unit.nanometer)

    out_chain: List[Tuple[str, Dict[str, np.ndarray]]] = []
    for r in fixer.topology.residues():
        adict: Dict[str, np.ndarray] = {}
        for a in r.atoms():
            if a.element is not None and a.element.symbol == "H":
                continue
            if a.name == "OXT":
                continue
            adict[a.name] = np.asarray(pos_nm[a.index], dtype=np.float64) * 10.0
        out_chain.append((r.name, adict))
    return out_chain


def run_input_pdb_preflight_check(
    chain_res: List[Tuple[str, Dict[str, np.ndarray]]],
    info: Dict[str, Any],
    apical_rel_idx0: Sequence[int],
) -> Dict[str, Any]:
    """Run all Round-7B Patch #2 Input-PDB Preflight assertions."""
    host_set = set(info["host_indices_1"])
    tag_idx = info["tag_indices_1"]
    tag_set = set(tag_idx)
    apical_set = {tag_idx[i] for i in apical_rel_idx0}

    # 1. Check 0 heavy-atom clashes < 2.40 A (non-sequential)
    all_atoms: List[Tuple[int, str, np.ndarray]] = []
    for r1, (_, ad) in enumerate(chain_res, 1):
        for aname, xyz in ad.items():
            all_atoms.append((r1, aname, np.asarray(xyz, dtype=np.float64)))
    clashes: List[str] = []
    for i in range(len(all_atoms)):
        r1, a1, p1 = all_atoms[i]
        for j in range(i + 1, len(all_atoms)):
            r2, a2, p2 = all_atoms[j]
            if r1 == r2:
                continue
            if abs(r1 - r2) == 1 and {a1, a2} <= {"N", "CA", "C", "O", "CB"}:
                continue
            d = float(np.linalg.norm(p1 - p2))
            if d < 2.40:
                clashes.append(f"{r1}.{a1}-{r2}.{a2}={d:.2f}")

    # 2. Exact d_NC <= 5.5 A
    r_n = chain_res[tag_idx[0] - 1][1]
    r_c = chain_res[tag_idx[-1] - 1][1]
    d_nc = float(np.linalg.norm(r_n["N"] - r_c["C"]))
    d_ca_nc = float(np.linalg.norm(r_n["CA"] - r_c["CA"]))

    # 3. Hairpin principal axis <= 15 deg of u_out
    u_out = np.asarray(info["u_out"], dtype=np.float64)
    mid_i = len(tag_idx) // 2
    base_pt = 0.5 * (r_n["CA"] + r_c["CA"])
    apex_pt = 0.5 * (
        chain_res[tag_idx[mid_i - 1] - 1][1]["CA"] + chain_res[tag_idx[mid_i] - 1][1]["CA"]
    )
    u_hairpin = _norm(apex_pt - base_pt)
    axis_deg = math.degrees(math.acos(max(-1.0, min(1.0, float(np.dot(u_hairpin, u_out))))))

    # 4. d_min(Tag_heavy, sfGFP_heavy) >= 5.5 A & apical >= 12.0 A
    host_pts = np.asarray(
        [xyz for r1 in host_set for xyz in chain_res[r1 - 1][1].values()],
        dtype=np.float64,
    )
    tag_pts = np.asarray(
        [xyz for r1 in tag_idx for xyz in chain_res[r1 - 1][1].values()],
        dtype=np.float64,
    )
    apical_pts = np.asarray(
        [xyz for r1 in apical_set for xyz in chain_res[r1 - 1][1].values()],
        dtype=np.float64,
    )
    d_min_tag_host = float(np.linalg.norm(tag_pts[:, None, :] - host_pts[None, :, :], axis=-1).min())
    d_min_apical_host = float(np.linalg.norm(apical_pts[:, None, :] - host_pts[None, :, :], axis=-1).min())

    # 5. 14.0 A sphere centered 5.0 A off Tag amphipathic face centroid (check normal away from host)
    tag_cas = np.asarray([chain_res[r1 - 1][1]["CA"] for r1 in tag_idx], dtype=np.float64)
    tag_centroid = tag_cas.mean(axis=0)
    strand_chord = _norm(r_c["CA"] - r_n["CA"])
    face_n = _norm(np.cross(u_hairpin, strand_chord))
    # Choose the face pointing toward the open side (away from host COM if asymmetric, test both)
    com_host = np.asarray(info["com_sfgfp"], dtype=np.float64)
    sphere_hits = []
    for sign in (1.0, -1.0):
        c_sph = tag_centroid + 5.0 * sign * face_n
        hits = int(np.sum(np.linalg.norm(host_pts - c_sph[None, :], axis=-1) < 14.0))
        sphere_hits.append(hits)
    # Also check outward radial cone along u_out from apex
    n_cone = 0
    for dist in (5.0, 8.0, 12.0):
        pt_c = apex_pt + dist * u_out
        if float(np.linalg.norm(host_pts - pt_c[None, :], axis=-1).min()) < 10.0:
            n_cone += 1

    min_sphere_hits = min(sphere_hits)
    assert not clashes, f"Input-PDB clashes < 2.4 A: {clashes[:5]}"
    assert d_nc <= 5.5, f"d_NC={d_nc:.2f} > 5.5 A"
    assert axis_deg <= 15.0, f"Hairpin axis tilt={axis_deg:.2f} deg > 15 deg"
    assert d_min_tag_host >= 5.5, f"d_min(Tag, sfGFP)={d_min_tag_host:.2f} < 5.5 A"
    assert d_min_apical_host >= 12.0, f"d_min(Apical, sfGFP)={d_min_apical_host:.2f} < 12.0 A"
    assert min_sphere_hits == 0, f"sfGFP atoms inside 14 A Tag-face sphere: {sphere_hits}"
    assert n_cone == 0, f"Radial outward normal cone blocked ({n_cone})"

    return {
        "clashes_lt2p4": 0,
        "d_nc_A": round(d_nc, 3),
        "d_ca_nc_A": round(d_ca_nc, 3),
        "axis_tilt_deg": round(axis_deg, 2),
        "d_min_tag_sfgfp_A": round(d_min_tag_host, 2),
        "d_min_apical_sfgfp_A": round(d_min_apical_host, 2),
        "sphere14_hits_sides": sphere_hits,
        "outward_cone_clear": True,
    }


def _save_chain_pdb(chain_res: List[Tuple[str, Dict[str, np.ndarray]]], out_pdb: Path) -> None:
    s = Structure("target")
    m = Model(0)
    c = Chain("A")
    serial = 1
    for r1, (r3, adict) in enumerate(chain_res, 1):
        res = Residue((" ", r1, " "), r3, " ")
        for aname, xyz in adict.items():
            elem = aname[0] if aname[0].isalpha() else "C"
            at = Atom(aname, np.asarray(xyz, dtype=np.float32), 0.0, 1.0, " ", f" {aname:<3s}", serial, element=elem)
            serial += 1
            res.add(at)
        c.add(res)
    m.add(c)
    s.add(m)
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(s)
    io.save(str(out_pdb))
    cif_p = out_pdb.with_suffix(".cif")
    cio = MMCIFIO()
    cio.set_structure(s)
    cio.save(str(cif_p))


def build_all_wave4_sfgfp_targets(
    out_dir: Path,
    pdb_2b3p: Path = DEFAULT_2B3P_PDB,
    use_openmm_relax: bool = True,
) -> List[Dict[str, Any]]:
    """Build T1-T4 intact sfGFP Loop-A targets, relax loops, run preflight, and write manifest."""
    out_dir.mkdir(parents=True, exist_ok=True)
    sfgfp_res, _ = _load_2b3p_intact_sfgfp(pdb_2b3p)
    host_l_seq = "".join(THREE_TO_ONE[r3] for _, r3, _ in sfgfp_res[: next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 172) + 1])
    host_r_seq = "".join(THREE_TO_ONE[r3] for _, r3, _ in sfgfp_res[next(i for i, (rn, _, _) in enumerate(sfgfp_res) if rn == 173) :])

    manifest: List[Dict[str, Any]] = []
    for tmpl in WAVE4_TEMPLATES:
        tid = tmpl["template_id"]
        tseq = tmpl["seq"]
        dev = validate_tag_developability(
            tseq, linker_l="GS", linker_r="SG", host_l=host_l_seq, host_r=host_r_seq, max_hyd=tmpl["max_hyd"]
        )
        chain_res, info = _graft_uhairpin_on_sfgfp(sfgfp_res, tseq, tmpl["turn_type"])
        raw_pdb = out_dir / f"sfgfp_{tid}_raw.pdb"
        if use_openmm_relax:
            chain_res = relax_loop_with_openmm(chain_res, info, raw_pdb)
        preflight = run_input_pdb_preflight_check(chain_res, info, tmpl["apical_idx0"])
        out_pdb = out_dir / f"sfgfp_{tid}.pdb"
        _save_chain_pdb(chain_res, out_pdb)
        if raw_pdb.exists():
            raw_pdb.unlink()
        raw_cif = raw_pdb.with_suffix(".cif")
        if raw_cif.exists():
            raw_cif.unlink()

        tag_idx = info["tag_indices_1"]
        apical_1based = [tag_idx[i] for i in tmpl["apical_idx0"]]
        entry = {
            "template_id": tid,
            "tag_seq": tseq,
            "turn_type": tmpl["turn_type"],
            "turn_idx0": tmpl["turn_idx0"],
            "face_a_idx0": tmpl["face_a_idx0"],
            "face_b_idx0": tmpl["face_b_idx0"],
            "turn_prox_thr_idx0": tmpl["turn_prox_thr_idx0"],
            "staple_idx0": tmpl["staple_idx0"],
            "unlocked_mid_arg_idx0": tmpl["unlocked_mid_arg_idx0"],
            "max_hyd": tmpl["max_hyd"],
            "turn_indices_1": [tag_idx[i] for i in tmpl["turn_idx0"]],
            "staple_indices_1": [tag_idx[0], tag_idx[-1]],
            "pdb_path": str(out_pdb),
            "cif_path": str(out_pdb.with_suffix(".cif")),
            "total_len": len(chain_res),
            "host_indices_1": info["host_indices_1"],
            "linker_indices_1": info["linker_indices_1"],
            "tag_indices_1": tag_idx,
            "apical_hotspots_1": apical_1based,
            "u_out": info["u_out"],
            "developability": dev,
            "preflight": preflight,
        }
        manifest.append(entry)
        print(f"[Target {tid}] seq={tseq} len={len(chain_res)} preflight={preflight}", flush=True)

    (out_dir / "sfgfp_targets_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/targets"))
    ap.add_argument("--pdb-2b3p", type=Path, default=DEFAULT_2B3P_PDB)
    ap.add_argument("--no-openmm", action="store_true")
    args = ap.parse_args()
    build_all_wave4_sfgfp_targets(args.out_dir, args.pdb_2b3p, use_openmm_relax=not args.no_openmm)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
