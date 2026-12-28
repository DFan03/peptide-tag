#!/usr/bin/env python3
"""
Standalone Spec v2.1 Scorer: Universal 3D Cargo-Exit, 1HZH IgG1 Functional Masks &
Sidechain-Headgroup S49C Single-Cys Maleimide Gate (`peptide_tag`).

Implements Spec v2.1 Section 2 + Round 7F Guardrail Note A:
  - Explicit (lys, asx, acid_base) triad manifest supporting GLU/ASP & Catcher/Tag polarity.
  - Unrounded ranking_scores.csv catalytic-pose selection (NO dead slipped-register decoys).
  - Intrinsic loop-stem prerequisite gate separated cleanly from rigid-body docking & AF3 loop status.
  - Chemically valid N-to-C 2B3P sfGFP docking (G232 for Catcher-N, S2 for Catcher-C; CD/ACY stripped,
    1804 heavy atoms) against full Catcher+Tag holo atoms (`n_cargo_holo`) across WLC standoffs
    7.0 / 9.5 / 12.0 / 14.0 A (`f_open_func >= 3/12`), plus 1HZH H+K+L+M+A+B (10576 heavy atoms,
    221 Fc glycan atoms, 1108 CDR mask, 284 FcRn/ProtA mask).
  - Calibrated sidechain-headgroup S49C Single-Cys gate with explicit apo/holo split,
    pure-Python Kabsch-Sander DSSP (beta-ladder-only 'E' + bridge[i, j_catE] isolation),
    electrostatic thiol-pKa guard (n_RK >= n_DE), and >= 3/12 open-azimuth 6.0 A dye clearance.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import freesasa
import gemmi
import numpy as np
from scipy.spatial import cKDTree

freesasa.setVerbosity(freesasa.nowarnings)

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}

TIEN_2013_MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

HEADGROUP_ATOMS = {
    "ARG": {"NE", "CZ", "NH1", "NH2"},
    "LYS": {"NZ"},
    "HIS": {"ND1", "NE2"},
    "ASP": {"CG", "OD1", "OD2"},
    "GLU": {"CD", "OE1", "OE2"},
    "SER": {"OG"},
    "THR": {"OG1"},
    "ASN": {"OD1", "ND2"},
    "GLN": {"OE1", "NE2"},
}

GLYCAN_RESNAMES = {"NAG", "MAN", "FUC", "GAL", "BMA", "NDG", "SIA"}
EXCLUDED_WT_CYS = {"P", "G", "C", "W", "F", "Y", "I", "L", "V", "M"}
LINKER_LENGTHS_A = (7.0, 9.5, 12.0, 14.0)
LINKER_TILTS_W = (0.0, 0.4, 0.8)
ALL_7_SITES = ("sfGFP_N", "sfGFP_C", "sfGFP_LpA", "Halo_D139", "IgG_HC_C", "IgG_CH3", "IgG_CH1")
TERM_3_SITES = ("sfGFP_N", "sfGFP_C", "IgG_HC_C")


def _unit(v: np.ndarray) -> np.ndarray:
    n = float(np.linalg.norm(v))
    return v / max(n, 1e-12)


def _angle_deg(v1: np.ndarray, v2: np.ndarray) -> float:
    u1 = _unit(v1)
    u2 = _unit(v2)
    c = float(np.clip(np.dot(u1, u2), -1.0, 1.0))
    return float(math.degrees(math.acos(c)))


def _rodrigues_align(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Minimal rotation matrix R such that R @ unit(a) == unit(b)."""
    u = _unit(a)
    v = _unit(b)
    c = float(np.clip(np.dot(u, v), -1.0, 1.0))
    if c > 1.0 - 1e-10:
        return np.eye(3, dtype=float)
    if c < -1.0 + 1e-10:
        # Pick any vector orthogonal to u
        ortho = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        k = _unit(np.cross(u, ortho))
        K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
        return np.eye(3) + 2.0 * (K @ K)
    cross = np.cross(u, v)
    s = float(np.linalg.norm(cross))
    K = np.array([[0.0, -cross[2], cross[1]], [cross[2], 0.0, -cross[0]], [-cross[1], cross[0], 0.0]])
    return np.eye(3) + K + (K @ K) * ((1.0 - c) / (s * s))


def _axis_angle_rot(axis: np.ndarray, theta_rad: float) -> np.ndarray:
    k = _unit(axis)
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(theta_rad) * K + (1.0 - math.cos(theta_rad)) * (K @ K)


def _iter_unique_heavy_atoms(res: gemmi.Residue):
    seen: set[str] = set()
    for atom in res:
        if atom.element.name == "H":
            continue
        if atom.name in seen:
            continue
        seen.add(atom.name)
        yield atom


def _load_chain_residues(
    struct_path: Path,
    chains: set[str] | None = None,
    allow_cro_chain_a: bool = False,
    allow_glycan_chains_ab: bool = False,
) -> dict[str, Any]:
    """Load polymer amino acids (plus explicitly whitelisted CRO / Fc N-glycans) keeping first altloc."""
    st = gemmi.read_structure(str(struct_path))
    model = st[0]
    coords: list[np.ndarray] = []
    residues_by_chain: dict[str, list[dict[str, Any]]] = {}
    res_lookup: dict[tuple[str, str], dict[str, Any]] = {}

    for ch in model:
        if chains is not None and ch.name not in chains:
            continue
        ch_res: list[dict[str, Any]] = []
        for res in ch:
            is_aa = gemmi.find_tabulated_residue(res.name).is_amino_acid()
            is_cro = allow_cro_chain_a and ch.name == "A" and res.name == "CRO"
            is_gly = allow_glycan_chains_ab and ch.name in ("A", "B") and res.name in GLYCAN_RESNAMES
            if not (is_aa or is_cro or is_gly):
                continue
            atom_coords: dict[str, np.ndarray] = {}
            atom_biso: list[float] = []
            start_idx = len(coords)
            for atom in _iter_unique_heavy_atoms(res):
                pos = np.array([atom.pos.x, atom.pos.y, atom.pos.z], dtype=float)
                coords.append(pos)
                atom_coords[atom.name] = pos
                atom_biso.append(float(atom.b_iso))
            end_idx = len(coords)
            if end_idx == start_idx:
                continue
            seq_num = int(res.seqid.num)
            seq_str = str(res.seqid).strip()
            rec = {
                "chain": ch.name,
                "resname": res.name,
                "aa1": THREE_TO_ONE.get(res.name, "X"),
                "seq_num": seq_num,
                "seq_str": seq_str,
                "is_aa": is_aa,
                "is_glycan": is_gly,
                "atom_coords": atom_coords,
                "atom_idx_range": (start_idx, end_idx),
                "plddt": float(
                    next(
                        (atom.b_iso for atom in _iter_unique_heavy_atoms(res) if atom.name == "CA"),
                        float(np.mean(atom_biso)),
                    )
                ),
            }
            if is_aa:
                ch_res.append(rec)
                res_lookup[(ch.name, seq_str)] = rec
                if (ch.name, str(seq_num)) not in res_lookup:
                    res_lookup[(ch.name, str(seq_num))] = rec
        if ch_res:
            residues_by_chain[ch.name] = ch_res

    return {
        "coords": np.asarray(coords, dtype=float) if coords else np.zeros((0, 3), dtype=float),
        "residues_by_chain": residues_by_chain,
        "res_lookup": res_lookup,
    }


def _find_res(res_lookup: dict[tuple[str, str], dict[str, Any]], chain: str, res_id: Any) -> dict[str, Any]:
    key = (chain, str(res_id).strip())
    if key not in res_lookup:
        raise KeyError(f"Residue {key} not found in structure")
    return res_lookup[key]


def _triad_distances(
    res_lookup: dict[tuple[str, str], dict[str, Any]],
    triad: dict[str, list[Any]],
) -> dict[str, Any]:
    lys_res = _find_res(res_lookup, triad["lys"][0], triad["lys"][1])
    asx_res = _find_res(res_lookup, triad["asx"][0], triad["asx"][1])
    acid_res = _find_res(res_lookup, triad["acid_base"][0], triad["acid_base"][1])

    nz = lys_res["atom_coords"]["NZ"]
    cg = asx_res["atom_coords"]["CG"]

    if acid_res["resname"] == "GLU":
        acid_os = [acid_res["atom_coords"][k] for k in ("OE1", "OE2") if k in acid_res["atom_coords"]]
    elif acid_res["resname"] == "ASP":
        acid_os = [acid_res["atom_coords"][k] for k in ("OD1", "OD2") if k in acid_res["atom_coords"]]
    else:
        raise ValueError(f"Unsupported acid_base residue {acid_res['resname']} (expected GLU or ASP)")

    if asx_res["resname"] == "ASP":
        asx_ons = [asx_res["atom_coords"][k] for k in ("OD1", "OD2") if k in asx_res["atom_coords"]]
    elif asx_res["resname"] == "ASN":
        asx_ons = [asx_res["atom_coords"][k] for k in ("OD1", "ND2") if k in asx_res["atom_coords"]]
    else:
        raise ValueError(f"Unsupported asx residue {asx_res['resname']} (expected ASP or ASN)")

    d_ka = float(np.linalg.norm(nz - cg))
    d_ak = min(float(np.linalg.norm(ao - nz)) for ao in acid_os)
    d_aa = min(float(np.linalg.norm(ao - xo)) for ao in acid_os for xo in asx_ons)
    ok = (d_ka <= 4.50) and (d_ak <= 4.60) and (d_aa <= 4.20)
    return {
        "catalytic_pose_ok": bool(ok),
        "d_lys_asx_A": round(d_ka, 3),
        "d_acid_lys_A": round(d_ak, 3),
        "d_acid_asx_A": round(d_aa, 3),
        "acid_base_resname": acid_res["resname"],
        "lys_res": lys_res,
        "asx_res": asx_res,
        "acid_res": acid_res,
    }


def _select_holo_structure(holo_path: Path, triad: dict[str, list[Any]]) -> dict[str, Any]:
    if holo_path.is_file():
        loaded = _load_chain_residues(holo_path)
        td = _triad_distances(loaded["res_lookup"], triad)
        return {
            "struct_path": holo_path,
            "loaded": loaded,
            "selected_holo_sample": holo_path.name,
            "selected_ranking_score": 1.0,
            "n_samples_total": 1,
            "n_samples_catalytic": 1 if td["catalytic_pose_ok"] else 0,
            **td,
        }

    # AF3 job directory: read unrounded ranking_scores.csv
    rs_map: dict[str, float] = {}
    csv_files = sorted(holo_path.glob("*ranking_scores.csv"))
    if csv_files:
        with csv_files[0].open(newline="") as fh:
            reader = csv.DictReader(fh)
            for row in reader:
                s_name = f"seed-{row['seed'].strip()}_sample-{row['sample'].strip()}"
                rs_map[s_name] = float(row["ranking_score"])

    sample_dirs = sorted(p for p in holo_path.iterdir() if p.is_dir() and p.name.startswith("seed-"))
    candidates: list[dict[str, Any]] = []
    for sdir in sample_dirs:
        cifs = sorted(sdir.glob("*model.cif"))
        if not cifs:
            continue
        cif_path = cifs[0]
        if sdir.name in rs_map:
            rscore = rs_map[sdir.name]
        else:
            sc_jsons = sorted(sdir.glob("*summary_confidences.json"))
            rscore = float(json.loads(sc_jsons[0].read_text())["ranking_score"]) if sc_jsons else -1.0
        loaded = _load_chain_residues(cif_path)
        td = _triad_distances(loaded["res_lookup"], triad)
        candidates.append({
            "struct_path": cif_path,
            "loaded": loaded,
            "selected_holo_sample": sdir.name,
            "selected_ranking_score": rscore,
            **td,
        })

    passing = [c for c in candidates if c["catalytic_pose_ok"]]
    if passing:
        passing.sort(key=lambda c: (-c["selected_ranking_score"], c["selected_holo_sample"]))
        win = passing[0]
        win["n_samples_total"] = len(candidates)
        win["n_samples_catalytic"] = len(passing)
        return win

    # No catalytic sample passed
    candidates.sort(key=lambda c: (-c["selected_ranking_score"], c["selected_holo_sample"]))
    best_dead = candidates[0] if candidates else None
    return {
        "struct_path": best_dead["struct_path"] if best_dead else holo_path,
        "loaded": best_dead["loaded"] if best_dead else None,
        "selected_holo_sample": best_dead["selected_holo_sample"] if best_dead else "NONE",
        "selected_ranking_score": best_dead["selected_ranking_score"] if best_dead else float("nan"),
        "catalytic_pose_ok": False,
        "d_lys_asx_A": best_dead["d_lys_asx_A"] if best_dead else float("nan"),
        "d_acid_lys_A": best_dead["d_acid_lys_A"] if best_dead else float("nan"),
        "d_acid_asx_A": best_dead["d_acid_asx_A"] if best_dead else float("nan"),
        "acid_base_resname": best_dead["acid_base_resname"] if best_dead else "NA",
        "n_samples_total": len(candidates),
        "n_samples_catalytic": 0,
    }


def _resolve_apo_path(apo_spec: str | None) -> Path | None:
    if not apo_spec:
        return None
    p = Path(apo_spec)
    if p.is_file():
        return p
    if p.is_dir():
        top_cifs = sorted(p.glob("*_model.cif"))
        if len(top_cifs) == 1:
            return top_cifs[0]
        # Match <dir_name>_model.cif if multiple exist
        named = p / f"{p.name}_model.cif"
        if named.exists():
            return named
        if top_cifs:
            return top_cifs[0]
        raise FileNotFoundError(f"No top-level *_model.cif found in apo directory {p}")
    raise FileNotFoundError(f"apo_path not found: {p}")


def _local_outward_normal(anchor_xyz: np.ndarray, host_coords: np.ndarray, radius_A: float = 15.0) -> np.ndarray:
    d = np.linalg.norm(host_coords - anchor_xyz[None, :], axis=1)
    local = host_coords[d <= radius_A]
    if len(local) == 0:
        local = host_coords
    return _unit(anchor_xyz - local.mean(axis=0))


class ReferencePack:
    """Preloaded 2B3P, 5UY1, and 1HZH hosts + N-to-C 2B3P sfGFP cargo & 1HZH exclusion masks."""

    def __init__(self, ref_dir: Path) -> None:
        gfp_data = _load_chain_residues(ref_dir / "2B3P.pdb", chains={"A"}, allow_cro_chain_a=True)
        halo_data = _load_chain_residues(ref_dir / "5UY1.pdb", chains={"A"})
        igg_data = _load_chain_residues(
            ref_dir / "1HZH.pdb",
            chains={"H", "K", "L", "M", "A", "B"},
            allow_glycan_chains_ab=True,
        )

        gfp_coords = gfp_data["coords"]
        halo_coords = halo_data["coords"]
        igg_coords = igg_data["coords"]
        assert len(gfp_coords) == 1804, f"Unexpected 2B3P heavy count: {len(gfp_coords)}"
        assert len(halo_coords) == 2328, f"Unexpected 5UY1 heavy count: {len(halo_coords)}"
        assert len(igg_coords) == 10576, f"Unexpected 1HZH heavy count: {len(igg_coords)}"

        # Pre-orient 2B3P sfGFP cargo for N_term (C-term G232 -> Catcher-N) and C_term (N-term S2 -> Catcher-C)
        gfp_s2_ca = _find_res(gfp_data["res_lookup"], "A", "2")["atom_coords"]["CA"]
        gfp_g232_ca = _find_res(gfp_data["res_lookup"], "A", "232")["atom_coords"]["CA"]
        gfp_com = gfp_coords.mean(axis=0)
        r_g232 = _rodrigues_align(gfp_com - gfp_g232_ca, np.array([0.0, 0.0, 1.0]))
        r_s2 = _rodrigues_align(gfp_com - gfp_s2_ca, np.array([0.0, 0.0, 1.0]))
        self.cargo_pre = {
            "N_term": (r_g232 @ (gfp_coords - gfp_g232_ca[None, :]).T).T,
            "C_term": (r_s2 @ (gfp_coords - gfp_s2_ca[None, :]).T).T,
        }

        # 1HZH Kabat CDR & FcRn/ProtA masks
        cdr_pts: list[np.ndarray] = []
        fcrn_pts: list[np.ndarray] = []
        for ch_name, ch_res_list in igg_data["residues_by_chain"].items():
            for rec in ch_res_list:
                num = rec["seq_num"]
                s_i, e_i = rec["atom_idx_range"]
                if ch_name in ("H", "K"):
                    if (31 <= num <= 35) or (50 <= num <= 65) or (95 <= num <= 102):
                        cdr_pts.append(igg_coords[s_i:e_i])
                    if (265 <= num <= 269) or (329 <= num <= 333) or (462 <= num <= 467):
                        fcrn_pts.append(igg_coords[s_i:e_i])
                elif ch_name in ("L", "M"):
                    if (24 <= num <= 34) or (50 <= num <= 56) or (89 <= num <= 97):
                        cdr_pts.append(igg_coords[s_i:e_i])
        self.igg_cdr_coords = np.vstack(cdr_pts)
        self.igg_fcrn_coords = np.vstack(fcrn_pts)
        assert len(self.igg_cdr_coords) == 1108, f"Unexpected CDR atom count: {len(self.igg_cdr_coords)}"
        assert len(self.igg_fcrn_coords) == 284, f"Unexpected FcRn atom count: {len(self.igg_fcrn_coords)}"
        self.igg_cdr_tree = cKDTree(self.igg_cdr_coords)
        self.igg_fcrn_tree = cKDTree(self.igg_fcrn_coords)

        gfp_v22_ca = _find_res(gfp_data["res_lookup"], "A", "22")["atom_coords"]["CA"]
        gfp_n23_ca = _find_res(gfp_data["res_lookup"], "A", "23")["atom_coords"]["CA"]
        halo_d139_ca = _find_res(halo_data["res_lookup"], "A", "139")["atom_coords"]["CA"]
        halo_e140_ca = _find_res(halo_data["res_lookup"], "A", "140")["atom_coords"]["CA"]
        igg_k478_ca = _find_res(igg_data["res_lookup"], "H", "478")["atom_coords"]["CA"]
        igg_s428_ca = _find_res(igg_data["res_lookup"], "H", "428")["atom_coords"]["CA"]
        igg_s180_ca = _find_res(igg_data["res_lookup"], "H", "180")["atom_coords"]["CA"]

        site_defs = [
            ("sfGFP_N", gfp_coords, gfp_s2_ca, 9.5, "tag_n", False),
            ("sfGFP_C", gfp_coords, gfp_g232_ca, 9.5, "tag_c", False),
            ("sfGFP_LpA", gfp_coords, 0.5 * (gfp_v22_ca + gfp_n23_ca), 4.5, "loop", False),
            ("Halo_D139", halo_coords, 0.5 * (halo_d139_ca + halo_e140_ca), 4.5, "loop", False),
            ("IgG_HC_C", igg_coords, igg_k478_ca, 9.5, "tag_c", True),
            ("IgG_CH3", igg_coords, igg_s428_ca, 4.5, "loop", True),
            ("IgG_CH1", igg_coords, igg_s180_ca, 4.5, "loop", True),
        ]
        self.sites: dict[str, dict[str, Any]] = {}
        for sname, hcoords, anchor, gap, kind, is_igg in site_defs:
            n_host = _local_outward_normal(anchor, hcoords, radius_A=15.0)
            self.sites[sname] = {
                "name": sname,
                "host_coords": hcoords,
                "host_tree": cKDTree(hcoords),
                "anchor": anchor,
                "gap": gap,
                "target": anchor + gap * n_host,
                "n_host": n_host,
                "kind": kind,
                "is_igg": is_igg,
            }


def _compute_stem_and_exit_cones(
    catcher_res: list[dict[str, Any]],
    tag_res: list[dict[str, Any]],
    catcher_coords: np.ndarray,
) -> dict[str, Any]:
    ca_c = np.array([r["atom_coords"]["CA"] for r in catcher_res], dtype=float)
    ca_t = np.array([r["atom_coords"]["CA"] for r in tag_res], dtype=float)
    o_c = ca_c.mean(axis=0)
    r_tag_n = ca_t[0]
    r_tag_c = ca_t[-1]
    p_base = 0.5 * (r_tag_n + r_tag_c)
    n_away = _unit(o_c - p_base)

    l_tag = len(ca_t)
    d_nc = float(np.linalg.norm(r_tag_n - r_tag_c))
    i_max = min(4, max(0, l_tag // 3 - 1))
    j_min = max(l_tag - 5, int(math.ceil(2.0 * l_tag / 3.0)))
    j_min = min(j_min, l_tag - 1)
    d_pinch = min(
        float(np.linalg.norm(ca_t[i] - ca_t[j]))
        for i in range(0, i_max + 1)
        for j in range(j_min, l_tag)
    )

    t_nexit = _unit(ca_t[0] - ca_t[1])
    t_cexit = _unit(ca_t[-1] - ca_t[-2])
    dot_n = float(np.dot(t_nexit, -n_away))
    dot_c = float(np.dot(t_cexit, -n_away))
    h_min = float(np.min((catcher_coords - p_base[None, :]) @ n_away))

    if l_tag <= 16:
        span_ok = (d_nc <= 9.5) and (d_pinch <= 8.5)
    else:
        span_ok = d_pinch <= 9.0
    stem_pass = bool(span_ok and (dot_n >= 0.50) and (dot_c >= 0.50) and (h_min >= -1.50))

    cones: dict[str, dict[str, Any]] = {}
    for term_name, r_exit, t_exit in (
        ("N_term", ca_c[0], _unit(ca_c[0] - ca_c[1])),
        ("C_term", ca_c[-1], _unit(ca_c[-1] - ca_c[-2])),
    ):
        pts = (r_tag_n, r_tag_c, p_base)
        d_min = min(float(np.linalg.norm(r_exit - p)) for p in pts)
        theta_min = min(_angle_deg(r_exit - o_c, p - o_c) for p in pts)
        cones[term_name] = {
            "r_exit": r_exit,
            "t_exit": t_exit,
            "d_min_A": round(d_min, 2),
            "theta_min_deg": round(theta_min, 2),
            "psi_deg": round(180.0 - theta_min, 2),
            "t_dot_n": round(float(np.dot(t_exit, n_away)), 3),
        }

    return {
        "o_c": o_c,
        "r_tag_n": r_tag_n,
        "r_tag_c": r_tag_c,
        "p_base": p_base,
        "n_away": n_away,
        "tag_len": l_tag,
        "tag_d_nc_A": round(d_nc, 2),
        "tag_d_pinch_A": round(d_pinch, 2),
        "dot_n_exit": round(dot_n, 3),
        "dot_c_exit": round(dot_c, 3),
        "host_halfspace_min_A": round(h_min, 2),
        "intrinsic_stem_pass": stem_pass,
        "cones": cones,
    }


def _evaluate_docking_and_azimuths(
    ref: ReferencePack,
    catcher_coords: np.ndarray,
    tag_coords: np.ndarray,
    geom: dict[str, Any],
) -> dict[str, Any]:
    o_c = geom["o_c"]
    r_tag_n = geom["r_tag_n"]
    r_tag_c = geom["r_tag_c"]
    p_base = geom["p_base"]
    n_away = geom["n_away"]

    # Cache rotated Catcher/Tag per site and azimuth k in 0..11
    site_az_cache: dict[str, list[dict[str, Any]]] = {}
    for sname in ALL_7_SITES:
        site = ref.sites[sname]
        kind = site["kind"]
        if kind == "tag_n":
            p_ref = r_tag_c
            axis = _unit(o_c - r_tag_c)
        elif kind == "tag_c":
            p_ref = r_tag_n
            axis = _unit(o_c - r_tag_n)
        else:
            p_ref = p_base
            axis = n_away

        n_host = site["n_host"]
        target = site["target"]
        r0 = _rodrigues_align(axis, n_host)
        az_list: list[dict[str, Any]] = []
        for k in range(12):
            r_az = _axis_angle_rot(n_host, math.radians(k * 30.0))
            r_tot = r_az @ r0
            c_rot = (r_tot @ (catcher_coords - p_ref[None, :]).T).T + target[None, :]
            t_rot = (r_tot @ (tag_coords - p_ref[None, :]).T).T + target[None, :]
            o_c_rot = r_tot @ (o_c - p_ref) + target
            exit_rot = {
                "N_term": r_tot @ (geom["cones"]["N_term"]["r_exit"] - p_ref) + target,
                "C_term": r_tot @ (geom["cones"]["C_term"]["r_exit"] - p_ref) + target,
            }
            c_tree = cKDTree(c_rot)
            holo_rot = np.vstack([c_rot, t_rot])
            holo_tree = cKDTree(holo_rot)
            n_ch = int(c_tree.count_neighbors(site["host_tree"], 2.50))
            if site["is_igg"]:
                d_cdr_c = float(np.min(ref.igg_cdr_tree.query(c_rot)[0]))
                d_fcrn_c = float(np.min(ref.igg_fcrn_tree.query(c_rot)[0]))
            else:
                d_cdr_c = 999.0
                d_fcrn_c = 999.0

            az_list.append({
                "r_tot": r_tot,
                "p_ref": p_ref,
                "target": target,
                "c_rot": c_rot,
                "holo_tree": holo_tree,
                "o_c_rot": o_c_rot,
                "exit_rot": exit_rot,
                "n_ch": n_ch,
                "d_cdr_c": d_cdr_c,
                "d_fcrn_c": d_fcrn_c,
            })
        site_az_cache[sname] = az_list

    # Evaluate genetic cargo docking across (N_term, C_term) x 4 linkers x 7 sites
    dock_results: dict[str, dict[float, dict[str, dict[str, Any]]]] = {"N_term": {}, "C_term": {}}
    z_vec = np.array([0.0, 0.0, 1.0], dtype=float)
    for term_name in ("N_term", "C_term"):
        cargo_pre = ref.cargo_pre[term_name]
        for l_link in LINKER_LENGTHS_A:
            dock_results[term_name][l_link] = {}
            for sname in ALL_7_SITES:
                site = ref.sites[sname]
                az_list = site_az_cache[sname]
                n_open = 0
                n_open_func = 0
                best_n_ch = 999999
                best_n_tot = 999999
                max_d_cdr = 0.0
                max_d_fcrn = 0.0
                any_clash_free_d_cdr: list[float] = []
                any_clash_free_d_fcrn: list[float] = []

                for az in az_list:
                    r_exit_rot = az["exit_rot"][term_name]
                    o_c_rot = az["o_c_rot"]
                    n_ch = az["n_ch"]
                    best_n_ch = min(best_n_ch, n_ch)
                    base_dir = _unit(r_exit_rot - o_c_rot)

                    az_open = False
                    az_open_func = False
                    for w in LINKER_TILTS_W:
                        c_dir = _unit(base_dir + w * site["n_host"])
                        r_cargo = _rodrigues_align(z_vec, c_dir)
                        cargo_rot = (r_cargo @ cargo_pre.T).T + (r_exit_rot + l_link * c_dir)[None, :]
                        cargo_tree = cKDTree(cargo_rot)
                        n_cargo_host = int(cargo_tree.count_neighbors(site["host_tree"], 2.50))
                        n_cargo_holo = int(cargo_tree.count_neighbors(az["holo_tree"], 2.50))
                        n_tot = n_ch + n_cargo_host + n_cargo_holo
                        best_n_tot = min(best_n_tot, n_tot)

                        if site["is_igg"]:
                            d_cdr = min(az["d_cdr_c"], float(np.min(ref.igg_cdr_tree.query(cargo_rot)[0])))
                            d_fcrn = min(az["d_fcrn_c"], float(np.min(ref.igg_fcrn_tree.query(cargo_rot)[0])))
                        else:
                            d_cdr = 999.0
                            d_fcrn = 999.0
                        max_d_cdr = max(max_d_cdr, d_cdr)
                        max_d_fcrn = max(max_d_fcrn, d_fcrn)

                        if n_tot == 0:
                            az_open = True
                            if site["is_igg"]:
                                any_clash_free_d_cdr.append(d_cdr)
                                any_clash_free_d_fcrn.append(d_fcrn)
                            if (not site["is_igg"]) or (d_cdr >= 10.0 and d_fcrn >= 10.0):
                                az_open_func = True

                    if az_open:
                        n_open += 1
                    if az_open_func:
                        n_open_func += 1

                dock_results[term_name][l_link][sname] = {
                    "n_ch": int(best_n_ch),
                    "n_tot": int(best_n_tot),
                    "n_open": int(n_open),
                    "n_open_func": int(n_open_func),
                    "f_open": round(n_open / 12.0, 4),
                    "f_open_func": round(n_open_func / 12.0, 4),
                    "min_d_cdr": round(max(any_clash_free_d_cdr) if any_clash_free_d_cdr else max_d_cdr, 2),
                    "min_d_fcrn": round(max(any_clash_free_d_fcrn) if any_clash_free_d_fcrn else max_d_fcrn, 2),
                }

    # Determine exit tier & best genetic terminus per Spec v2.1 Section 2.2
    def _site_ok(term: str, l_link: float, sites: tuple[str, ...]) -> bool:
        return all(dock_results[term][l_link][s]["n_open_func"] >= 3 for s in sites)

    def _pick_best(cands: list[tuple[str, float]], sites: tuple[str, ...]) -> tuple[str, float]:
        def _key(item: tuple[str, float]) -> tuple[float, float, float, float, int]:
            t, ll = item
            f_vals = [dock_results[t][ll][s]["n_open_func"] for s in sites]
            theta = geom["cones"][t]["theta_min_deg"]
            return (ll, -min(f_vals), -sum(f_vals), -theta, 0 if t == "N_term" else 1)
        return min(cands, key=_key)

    stem_ok = geom["intrinsic_stem_pass"]
    univ_7_cands = [
        (t, ll)
        for ll in (7.0, 9.5)
        for t in ("N_term", "C_term")
        if _site_ok(t, ll, ALL_7_SITES)
    ]
    term_std_cands = [
        (t, ll)
        for ll in (7.0, 9.5, 12.0)
        for t in ("N_term", "C_term")
        if _site_ok(t, ll, TERM_3_SITES)
    ]
    term_ggs4_cands = [
        (t, 14.0)
        for t in ("N_term", "C_term")
        if _site_ok(t, 14.0, TERM_3_SITES)
    ]

    if univ_7_cands:
        best_term, best_l = _pick_best(univ_7_cands, ALL_7_SITES)
        if stem_ok:
            exit_tier = "UNIVERSAL_7OF7_PASS" if best_l == 7.0 else "UNIVERSAL_7OF7_GSGSGS"
        else:
            exit_tier = "RIGID_GEOM_ONLY_STEM_FAIL"
    elif term_std_cands:
        best_term, best_l = _pick_best(term_std_cands, TERM_3_SITES)
        exit_tier = "TERMINAL_3OF3_ONLY"
    elif term_ggs4_cands:
        best_term, best_l = _pick_best(term_ggs4_cands, TERM_3_SITES)
        exit_tier = "TERMINAL_3OF3_GGS4"
    else:
        # Fallback best terminus on terminal sites at L=14.0
        best_term, best_l = _pick_best([("N_term", 14.0), ("C_term", 14.0)], TERM_3_SITES)
        best_l = float("nan")
        exit_tier = "FAIL"

    return {
        "site_az_cache": site_az_cache,
        "dock_results": dock_results,
        "best_genetic_term": best_term,
        "best_passing_L_A": None if math.isnan(best_l) else best_l,
        "exit_tier": exit_tier,
    }


def _compute_freesasa_rasa(apo_catcher_res: list[dict[str, Any]], chain_id: str) -> list[float]:
    fs = freesasa.Structure()
    for idx, r in enumerate(apo_catcher_res):
        resnum_str = str(idx + 1)
        for aname, pos in r["atom_coords"].items():
            fs.addAtom(aname.ljust(4), r["resname"], resnum_str, chain_id, float(pos[0]), float(pos[1]), float(pos[2]))
    res = freesasa.calc(fs)
    areas = res.residueAreas()[chain_id]
    rasas: list[float] = []
    for idx, r in enumerate(apo_catcher_res):
        tot = float(areas[str(idx + 1)].total)
        max_asa = TIEN_2013_MAX_ASA.get(r["resname"], 200.0)
        rasas.append(tot / max_asa)
    return rasas


def _compute_kabsch_sander_dssp(apo_catcher_res: list[dict[str, Any]]) -> tuple[list[str], np.ndarray]:
    """
    Pure-Python Kabsch-Sander (1983) DSSP on apo Catcher chain:
      - 'H': 4-turn alpha-helix (>= 2 consecutive 4-turns)
      - 'E': beta-ladder (>= 2 consecutive parallel/antiparallel bridges; isolated bridges remain 'B')
      - 'B': isolated beta-bridge
      - 'C': coil / turn / bend
    Also returns boolean bridge[i, j] matrix for exact catalytic strand H-bond isolation (Round 7F Note A).
    """
    n = len(apo_catcher_res)
    sse = ["C"] * n
    bridge = np.zeros((n, n), dtype=bool)
    if n < 4:
        return sse, bridge

    has_bb = [all(k in r["atom_coords"] for k in ("N", "CA", "C", "O")) for r in apo_catcher_res]
    h_pos: list[np.ndarray | None] = [None] * n
    for i in range(1, n):
        if apo_catcher_res[i]["resname"] == "PRO":
            continue
        if has_bb[i] and has_bb[i - 1]:
            u_co = _unit(apo_catcher_res[i - 1]["atom_coords"]["C"] - apo_catcher_res[i - 1]["atom_coords"]["O"])
            h_pos[i] = apo_catcher_res[i]["atom_coords"]["N"] + 1.00 * u_co

    hb = np.zeros((n, n), dtype=bool)  # hb[donor_i, acceptor_j]
    k_factor = 0.084 * 332.0
    for i in range(1, n):
        hi = h_pos[i]
        if hi is None:
            continue
        ni = apo_catcher_res[i]["atom_coords"]["N"]
        for j in range(n):
            if abs(i - j) < 2 or not has_bb[j]:
                continue
            cj = apo_catcher_res[j]["atom_coords"]["C"]
            oj = apo_catcher_res[j]["atom_coords"]["O"]
            r_on = float(np.linalg.norm(oj - ni))
            r_ch = float(np.linalg.norm(cj - hi))
            r_oh = float(np.linalg.norm(oj - hi))
            r_cn = float(np.linalg.norm(cj - ni))
            if min(r_on, r_ch, r_oh, r_cn) < 0.5:
                continue
            e_ks = k_factor * (1.0 / r_on + 1.0 / r_ch - 1.0 / r_oh - 1.0 / r_cn)
            if e_ks < -0.5:
                hb[i, j] = True

    # 4-turns -> 'H'
    turn4 = [bool(hb[i + 4, i]) for i in range(n - 4)]
    for i in range(n - 5):
        if turn4[i] and turn4[i + 1]:
            for k in range(i + 1, i + 5):
                sse[k] = "H"

    # Parallel and antiparallel bridges
    p_bridges: list[tuple[int, int]] = []
    a_bridges: list[tuple[int, int]] = []
    for i in range(1, n - 1):
        for j in range(i + 3, n - 1):
            is_par = (hb[i, j - 1] and hb[j + 1, i]) or (hb[j, i - 1] and hb[i + 1, j])
            is_anti = (hb[i, j] and hb[j, i]) or (hb[i + 1, j - 1] and hb[j + 1, i - 1])
            if is_par:
                p_bridges.append((i, j))
                bridge[i, j] = True
                bridge[j, i] = True
            if is_anti:
                a_bridges.append((i, j))
                bridge[i, j] = True
                bridge[j, i] = True

    # Identify ladders (>= 2 consecutive bridges, allowing standard DSSP 1-residue bulge up to 4 on opposite)
    p_set = set(p_bridges)
    a_set = set(a_bridges)
    ladder_res: set[int] = set()
    isolated_res: set[int] = set()

    for i, j in p_bridges:
        linked = any(
            (i2, j2) != (i, j) and (i2, j2) in p_set
            for di, dj in ((1, 1), (-1, -1))
            for i2, j2 in ((i + di, j + dj),)
        ) or any(
            (i + di, j + dj) in p_set
            for di in range(1, 3)
            for dj in range(1, 6)
            if (di == 1 and dj <= 5) or (dj == 1 and di <= 5)
        ) or any(
            (i - di, j - dj) in p_set
            for di in range(1, 3)
            for dj in range(1, 6)
            if (di == 1 and dj <= 5) or (dj == 1 and di <= 5)
        )
        if linked:
            ladder_res.update((i, j))
        else:
            isolated_res.update((i, j))

    for i, j in a_bridges:
        linked = any(
            (i + di, j - dj) in a_set
            for di in range(1, 3)
            for dj in range(1, 6)
            if (di == 1 and dj <= 5) or (dj == 1 and di <= 5)
        ) or any(
            (i - di, j + dj) in a_set
            for di in range(1, 3)
            for dj in range(1, 6)
            if (di == 1 and dj <= 5) or (dj == 1 and di <= 5)
        )
        if linked:
            ladder_res.update((i, j))
        else:
            isolated_res.update((i, j))

    for idx in ladder_res:
        if sse[idx] != "H":
            sse[idx] = "E"
    for idx in isolated_res:
        if idx not in ladder_res and sse[idx] == "C":
            sse[idx] = "B"

    return sse, bridge


def _score_single_cys_gate(
    ref: ReferencePack,
    holo_catcher_res: list[dict[str, Any]],
    holo_tag_res: list[dict[str, Any]],
    apo_catcher_res: list[dict[str, Any]],
    catcher_coords_holo: np.ndarray,
    tag_coords_holo: np.ndarray,
    triad_info: dict[str, Any],
    catcher_chain: str,
    apo_is_crystal: bool,
    exit_info: dict[str, Any],
    geom: dict[str, Any],
    max_rigid_graze_nch: int = 0,
    af3_loop_0clash: bool = True,
) -> dict[str, Any]:
    wt_n_cys_c = sum(1 for r in holo_catcher_res if r["aa1"] == "C")
    wt_n_cys_t = sum(1 for r in holo_tag_res if r["aa1"] == "C")
    if wt_n_cys_c > 0 or wt_n_cys_t > 0:
        return {
            "wt_n_cys_catcher": wt_n_cys_c,
            "wt_n_cys_tag": wt_n_cys_t,
            "wt_cys_status": "NATIVE_CYS_PRESENT",
            "cys_n_pass": 0,
            "cys_n_gold_rk": 0,
            "cys_top1_res": "NONE",
            "cys_top1_tier": "NONE",
            "cys_top1_score": None,
            "cys_top1_metrics": {},
            "cys_top3_list": [],
        }

    l_c = len(holo_catcher_res)
    assert len(apo_catcher_res) == l_c, f"apo/holo Catcher length mismatch: {len(apo_catcher_res)} vs {l_c}"

    rasas_apo = _compute_freesasa_rasa(apo_catcher_res, catcher_chain)
    plddts_apo = [100.0 if apo_is_crystal else r["plddt"] for r in apo_catcher_res]
    sse_apo, bridge_apo = _compute_kabsch_sander_dssp(apo_catcher_res)

    he_idxs = [idx for idx, s in enumerate(sse_apo) if s in ("H", "E")]
    first_he = min(he_idxs) if he_idxs else l_c
    last_he = max(he_idxs) if he_idxs else -1

    # Continuous H/E SSE segment IDs
    seg_id = [-1] * l_c
    cur_seg = -1
    prev_s = None
    for idx, s in enumerate(sse_apo):
        if s in ("H", "E"):
            if s != prev_s:
                cur_seg += 1
            seg_id[idx] = cur_seg
        prev_s = s

    # Map Catcher triad residues to 0-based indices
    cat_res_objs = [triad_info["lys_res"], triad_info["asx_res"], triad_info["acid_res"]]
    cat_c_idxs = [
        idx for idx, r in enumerate(holo_catcher_res)
        if any(cr["chain"] == r["chain"] and cr["seq_str"] == r["seq_str"] for cr in cat_res_objs)
    ]
    cat_sse_segs = {seg_id[j] for j in cat_c_idxs if sse_apo[j] in ("H", "E")}
    cat_strand_res = {j for j in range(l_c) if sse_apo[j] == "E" and seg_id[j] in cat_sse_segs}

    triad_heavy = np.vstack([
        np.array(list(cr["atom_coords"].values()), dtype=float) for cr in cat_res_objs
    ])
    o_c = geom["o_c"]
    t_com = tag_coords_holo.mean(axis=0)
    seq_c = [r["aa1"] for r in holo_catcher_res]

    # Prebuild Catcher residue heavy coords & headgroups
    res_heavy: list[np.ndarray] = [
        np.array(list(r["atom_coords"].values()), dtype=float) for r in holo_catcher_res
    ]
    res_headgroups: list[np.ndarray | None] = []
    for r in holo_catcher_res:
        hnames = HEADGROUP_ATOMS.get(r["resname"])
        if not hnames:
            res_headgroups.append(None)
        else:
            pts = [r["atom_coords"][an] for an in hnames if an in r["atom_coords"]]
            res_headgroups.append(np.array(pts, dtype=float) if pts else None)

    exposed_wfy_idxs = [
        j for j, r in enumerate(holo_catcher_res)
        if r["aa1"] in ("W", "F", "Y") and rasas_apo[j] >= 0.25
    ]

    # Required host sites for open-azimuth chemical-dye clearance (>= 3/12 rule)
    exit_tier = exit_info["exit_tier"]
    req_sites = ALL_7_SITES if exit_tier.startswith("UNIVERSAL_7OF7") else TERM_3_SITES
    site_az_cache = exit_info["site_az_cache"]

    passing_cands: list[dict[str, Any]] = []
    for i, r in enumerate(holo_catcher_res):
        wt1 = r["aa1"]
        if wt1 in EXCLUDED_WT_CYS:
            continue
        if "CA" not in r["atom_coords"] or "CB" not in r["atom_coords"]:
            continue

        # Gate 1: Structured-core interior & apo confidence
        if not (first_he < i < last_he and 4 <= i <= l_c - 5):
            continue
        if plddts_apo[i] < 75.0:
            continue

        # Gate 2: True apo exposure & holo outward vector + outer neck clearance
        rasa_i = rasas_apo[i]
        if rasa_i < 0.45:
            continue
        ca_i = r["atom_coords"]["CA"]
        cb_i = r["atom_coords"]["CB"]
        u_out = _unit(cb_i - ca_i)
        out_dot = float(np.dot(u_out, _unit(ca_i - o_c)))
        if out_dot < 0.45:
            continue
        neck_probe = cb_i + 2.5 * u_out
        non_nbr_heavy = np.vstack([res_heavy[j] for j in range(l_c) if abs(j - i) > 1])
        if float(np.min(np.linalg.norm(non_nbr_heavy - neck_probe[None, :], axis=1))) < 3.0:
            continue

        # Gate 3: Catalytic, Tag & SSE Isolation
        sg_mod = cb_i + 1.81 * u_out
        cys_sc = np.vstack([cb_i, sg_mod])
        d_triad = float(np.min(np.linalg.norm(cys_sc[:, None, :] - triad_heavy[None, :, :], axis=2)))
        if d_triad < 12.0:
            continue
        d_tag = float(np.min(np.linalg.norm(cys_sc[:, None, :] - tag_coords_holo[None, :, :], axis=2)))
        if d_tag < 10.0:
            continue
        theta_com = _angle_deg(ca_i - o_c, t_com - o_c)
        if theta_com < 100.0:
            continue
        if cat_c_idxs and min(abs(i - j) for j in cat_c_idxs) < 8:
            continue
        if sse_apo[i] in ("H", "E") and seg_id[i] in cat_sse_segs:
            continue
        if any(bool(bridge_apo[i, j]) for j in cat_strand_res):
            continue

        # Gate 4: Sidechain-headgroup microenvironment & electrostatic thiol-pKa guard
        rk_list: list[str] = []
        rkh_list: list[str] = []
        de_list: list[str] = []
        stnq_list: list[str] = []
        for j, rj in enumerate(holo_catcher_res):
            if j == i or res_headgroups[j] is None:
                continue
            d_hg = float(np.min(np.linalg.norm(res_headgroups[j] - cb_i[None, :], axis=1)))
            lbl = f"{rj['aa1']}{rj['seq_str']}:{d_hg:.1f}"
            if rj["aa1"] in ("R", "K") and d_hg <= 7.5:
                rk_list.append(lbl)
                rkh_list.append(lbl)
            elif rj["aa1"] == "H" and d_hg <= 7.5:
                rkh_list.append(lbl)
            elif rj["aa1"] in ("D", "E") and d_hg <= 7.0:
                de_list.append(lbl)
            elif rj["aa1"] in ("S", "T", "N", "Q") and d_hg <= 7.0:
                stnq_list.append(lbl)

        n_rk = len(rk_list)
        n_rkh = len(rkh_list)
        n_de = len(de_list)
        n_stnq = len(stnq_list)
        if n_rk < n_de:
            continue
        if n_rkh >= 1 and n_rk >= n_de:
            cys_tier = "GOLD_RK"
        elif n_de == 0 and n_stnq >= 1:
            cys_tier = "SILVER_NEUT"
        else:
            continue

        # Zero hydrophobic dye-sticking patch (exposed W/F/Y <= 8.0 A from CB_i)
        if any(
            float(np.min(np.linalg.norm(res_heavy[j] - cb_i[None, :], axis=1))) <= 8.0
            for j in exposed_wfy_idxs if j != i
        ):
            continue

        # Gate 5: Cryptic N-X-[S/T/C] sequon check & calibrated >= 3/12 open-azimuth 6.0 A chemical-dye sphere
        if i >= 2 and seq_c[i - 2] == "N" and seq_c[i - 1] != "P":
            continue
        r_dye = cb_i + 6.5 * u_out
        if float(np.min(np.linalg.norm(tag_coords_holo - r_dye[None, :], axis=1))) < 6.0:
            continue
        d_self_dye = float(np.min(np.linalg.norm(non_nbr_heavy - r_dye[None, :], axis=1)))
        if d_self_dye < 4.0:
            continue

        site_dye_open: list[int] = []
        site_dye_min_d: list[float] = []
        for sname in req_sites:
            site = ref.sites[sname]
            n_az_ok = 0
            best_d_host = 0.0
            min_site_n_ch = min((az["n_ch"] for az in site_az_cache[sname]), default=999)
            allow_graze = (max_rigid_graze_nch > 0) and af3_loop_0clash and (min_site_n_ch <= max_rigid_graze_nch)
            eff_max_nch = max_rigid_graze_nch if allow_graze else 0
            for az in site_az_cache[sname]:
                if az["n_ch"] > eff_max_nch:
                    continue
                if site["is_igg"] and (az["d_cdr_c"] < 10.0 or az["d_fcrn_c"] < 10.0):
                    continue
                r_dye_rot = az["r_tot"] @ (r_dye - az["p_ref"]) + az["target"]
                d_host = float(site["host_tree"].query(r_dye_rot)[0])
                best_d_host = max(best_d_host, d_host)
                if d_host >= 6.0:
                    n_az_ok += 1
            site_dye_open.append(n_az_ok)
            site_dye_min_d.append(best_d_host)

        min_open_az = min(site_dye_open)
        if min_open_az < 3:
            continue

        s_cys = (
            1.5 * rasa_i
            + 1.5 * out_dot
            + 0.015 * theta_com
            + 0.03 * min(d_triad, 25.0)
            + 0.03 * min(d_tag, 25.0)
            + 0.60 * min(n_rk, 2)
            + 0.30 * min(n_stnq, 2)
            + (0.25 * min(n_de, 2) if n_rk >= 1 else 0.0)
            - (0.35 if wt1 in ("D", "E") else 0.0)
            + (0.35 if sse_apo[i] == "C" else 0.0)
        )
        passing_cands.append({
            "res_label": f"{wt1}{r['seq_str']}C",
            "tier": cys_tier,
            "score": round(s_cys, 4),
            "rASA_apo": round(rasa_i, 3),
            "pLDDT_apo": round(plddts_apo[i], 1),
            "out_dot": round(out_dot, 3),
            "d_triad_cys": round(d_triad, 2),
            "d_tag_cys": round(d_tag, 2),
            "theta_com": round(theta_com, 1),
            "dssp_sse_apo": sse_apo[i],
            "rk_headgroups": rk_list,
            "rkh_headgroups": rkh_list,
            "de_headgroups": de_list,
            "stnq_headgroups": stnq_list,
            "dye65_d_self": round(d_self_dye, 2),
            "dye65_min_d_host": round(min(site_dye_min_d), 2),
            "dye65_min_open_az": int(min_open_az),
        })

    passing_cands.sort(key=lambda x: (0 if x["tier"] == "GOLD_RK" else 1, -x["score"], x["res_label"]))
    top1 = passing_cands[0] if passing_cands else None
    return {
        "wt_n_cys_catcher": 0,
        "wt_n_cys_tag": 0,
        "wt_cys_status": "CLEAN_0CYS",
        "cys_n_pass": len(passing_cands),
        "cys_n_gold_rk": sum(1 for c in passing_cands if c["tier"] == "GOLD_RK"),
        "cys_top1_res": top1["res_label"] if top1 else "NONE",
        "cys_top1_tier": top1["tier"] if top1 else "NONE",
        "cys_top1_score": top1["score"] if top1 else None,
        "cys_top1_metrics": top1 if top1 else {},
        "cys_top3_list": passing_cands[:3],
    }


def score_candidate(
    entry: dict[str, Any],
    ref: ReferencePack,
    max_rigid_graze_nch: int = 0,
) -> dict[str, Any]:
    cid = entry["id"]
    catcher_chain = entry.get("catcher_chain", "A")
    tag_chain = entry.get("tag_chain", "B")
    triad = entry["triad"]
    af3_loop_status = entry.get("af3_chimeric_loop_status", "NOT_RUN")
    af3_loop_0clash = bool(entry.get("af3_loop_0clash", True))

    holo_sel = _select_holo_structure(Path(entry["holo_path"]), triad)
    if not holo_sel["catalytic_pose_ok"]:
        return {
            "id": cid,
            "selected_holo_sample": holo_sel["selected_holo_sample"],
            "selected_ranking_score": holo_sel["selected_ranking_score"],
            "catalytic_pose_ok": False,
            "d_lys_asx_A": holo_sel["d_lys_asx_A"],
            "d_acid_lys_A": holo_sel["d_acid_lys_A"],
            "d_acid_asx_A": holo_sel["d_acid_asx_A"],
            "acid_base_resname": holo_sel["acid_base_resname"],
            "n_samples_total": holo_sel["n_samples_total"],
            "n_samples_catalytic": holo_sel["n_samples_catalytic"],
            "exit_tier": "CATALYTIC_POSE_MISSING",
            "af3_chimeric_loop_status": af3_loop_status,
            "operational_loop_label": "CATALYTIC_POSE_MISSING",
        }

    holo_loaded = holo_sel["loaded"]
    holo_c_res = holo_loaded["residues_by_chain"][catcher_chain]
    holo_t_res = holo_loaded["residues_by_chain"][tag_chain]

    c_start = holo_c_res[0]["atom_idx_range"][0]
    c_end = holo_c_res[-1]["atom_idx_range"][1]
    t_start = holo_t_res[0]["atom_idx_range"][0]
    t_end = holo_t_res[-1]["atom_idx_range"][1]
    catcher_coords_holo = holo_loaded["coords"][c_start:c_end]
    tag_coords_holo = holo_loaded["coords"][t_start:t_end]

    apo_path = _resolve_apo_path(entry.get("apo_path"))
    if apo_path is None:
        apo_c_res = holo_c_res
        apo_is_crystal = True
    else:
        apo_loaded = _load_chain_residues(apo_path, chains={catcher_chain})
        apo_c_res = apo_loaded["residues_by_chain"][catcher_chain]
        apo_is_crystal = False

    geom = _compute_stem_and_exit_cones(holo_c_res, holo_t_res, catcher_coords_holo)
    exit_info = _evaluate_docking_and_azimuths(ref, catcher_coords_holo, tag_coords_holo, geom)
    cys_info = _score_single_cys_gate(
        ref=ref,
        holo_catcher_res=holo_c_res,
        holo_tag_res=holo_t_res,
        apo_catcher_res=apo_c_res,
        catcher_coords_holo=catcher_coords_holo,
        tag_coords_holo=tag_coords_holo,
        triad_info=holo_sel,
        catcher_chain=catcher_chain,
        apo_is_crystal=apo_is_crystal,
        exit_info=exit_info,
        geom=geom,
        max_rigid_graze_nch=max_rigid_graze_nch,
        af3_loop_0clash=af3_loop_0clash,
    )

    best_term = exit_info["best_genetic_term"]
    best_cone = geom["cones"][best_term]
    dock_json = {
        term: {f"{ll:.1f}": exit_info["dock_results"][term][ll] for ll in LINKER_LENGTHS_A}
        for term in ("N_term", "C_term")
    }
    is_loop_validated = exit_info["exit_tier"].startswith("UNIVERSAL_7OF7") and (af3_loop_status == "PASS")
    op_label = "UNIVERSAL_LOOP_VALIDATED" if is_loop_validated else "N/C-TERM_ONLY_UNTIL_LOOP_AF3_PASS"

    return {
        "id": cid,
        "catcher_len": len(holo_c_res),
        "tag_len": len(holo_t_res),
        "selected_holo_sample": holo_sel["selected_holo_sample"],
        "selected_ranking_score": round(holo_sel["selected_ranking_score"], 6),
        "n_samples_total": holo_sel["n_samples_total"],
        "n_samples_catalytic": holo_sel["n_samples_catalytic"],
        "catalytic_pose_ok": True,
        "d_lys_asx_A": holo_sel["d_lys_asx_A"],
        "d_acid_lys_A": holo_sel["d_acid_lys_A"],
        "d_acid_asx_A": holo_sel["d_acid_asx_A"],
        "acid_base_resname": holo_sel["acid_base_resname"],
        "tag_d_nc_A": geom["tag_d_nc_A"],
        "tag_d_pinch_A": geom["tag_d_pinch_A"],
        "dot_n_exit": geom["dot_n_exit"],
        "dot_c_exit": geom["dot_c_exit"],
        "host_halfspace_min_A": geom["host_halfspace_min_A"],
        "intrinsic_stem_pass": geom["intrinsic_stem_pass"],
        "d_min_A": best_cone["d_min_A"],
        "theta_min_deg": best_cone["theta_min_deg"],
        "psi_deg": best_cone["psi_deg"],
        "t_dot_n": best_cone["t_dot_n"],
        "best_genetic_term": best_term,
        "best_passing_L_A": exit_info["best_passing_L_A"],
        "exit_tier": exit_info["exit_tier"],
        "af3_chimeric_loop_status": af3_loop_status,
        "operational_loop_label": op_label,
        "dock_7sites_L7p0": dock_json[best_term]["7.0"],
        "dock_7sites_L9p5": dock_json[best_term]["9.5"],
        "dock_7sites_L12p0": dock_json[best_term]["12.0"],
        "dock_7sites_L14p0": dock_json[best_term]["14.0"],
        "dock_all_terms": dock_json,
        "cones": {
            t: {k: v for k, v in c.items() if k not in ("r_exit", "t_exit")}
            for t, c in geom["cones"].items()
        },
        **cys_info,
    }


def write_outputs(results: list[dict[str, Any]], out_tsv: Path, out_json: Path) -> None:
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(results, indent=2) + "\n")

    cols = [
        "id", "catcher_len", "tag_len", "selected_holo_sample", "selected_ranking_score",
        "n_samples_catalytic", "n_samples_total", "catalytic_pose_ok",
        "d_lys_asx_A", "d_acid_lys_A", "d_acid_asx_A", "acid_base_resname",
        "tag_d_nc_A", "tag_d_pinch_A", "dot_n_exit", "dot_c_exit", "host_halfspace_min_A",
        "intrinsic_stem_pass", "best_genetic_term", "best_passing_L_A", "exit_tier",
        "af3_chimeric_loop_status", "operational_loop_label",
        "d_min_A", "theta_min_deg", "psi_deg", "t_dot_n",
        "dock_L_open_vec", "wt_n_cys_catcher", "wt_n_cys_tag",
        "cys_n_pass", "cys_n_gold_rk", "cys_top1_res", "cys_top1_tier", "cys_top1_score",
        "cys_top3_labels",
    ]
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in results:
            row = dict(r)
            if r.get("catalytic_pose_ok"):
                use_l = r["best_passing_L_A"] if r["best_passing_L_A"] is not None else 14.0
                l_key = f"{use_l:.1f}"
                dock_map = r["dock_all_terms"][r["best_genetic_term"]][l_key]
                row["dock_L_open_vec"] = ",".join(str(dock_map[s]["n_open_func"]) for s in ALL_7_SITES)
                row["cys_top3_labels"] = ",".join(
                    f"{c['res_label']}({c['tier']})" for c in r.get("cys_top3_list", [])
                )
            w.writerow(row)


def main() -> int:
    ap = argparse.ArgumentParser(description="Spec v2.1 Universal 3D Cargo-Exit & S49C Single-Cys Scorer")
    ap.add_argument("--input-manifest", type=Path, required=True)
    ap.add_argument("--ref-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures"))
    ap.add_argument("--out-tsv", type=Path, required=True)
    ap.add_argument("--out-json", type=Path, required=True)
    ap.add_argument(
        "--max-rigid-graze-nch",
        type=int,
        default=0,
        help="Opt-in Gate 5 rigid-body grazing tolerance (e.g. 2 when AF3 chimeric loops have 0 clashes).",
    )
    args = ap.parse_args()

    manifest = json.loads(args.input_manifest.read_text())
    ref = ReferencePack(args.ref_dir)
    results = [score_candidate(entry, ref, max_rigid_graze_nch=args.max_rigid_graze_nch) for entry in manifest]
    write_outputs(results, args.out_tsv, args.out_json)
    print(f"SCORED {len(results)} candidates -> {args.out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
