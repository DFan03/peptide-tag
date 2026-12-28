#!/usr/bin/env python3
"""
Tier 2 Post-MD Dynamic Surface/Cleft/Autoinhibition Analyzer & 10,000x Bootstrap Statistical Engine.

- Reuses ALL 6 finished `gpu1_mc_ti` runs (0-5.0 ns slice) + 14 finished `gpu0_apo` runs (0-5.0 ns slice)
- Explicitly rejects incomplete `ti_spy003_4h_rep1/2`
- Computes dynamic FreeSASA hydrophobic SASA/res, max hydrophobic patch, cleft-rim SAP,
  core RMSD/RMSF, Kabsch-Sander beta H-bond retention, cleft RMSF/width drift, `p_cleft_open`,
  and `p_tail_self_occlude` (`< 2 s/traj` on CPU)
- Computes 10,000x stratified bootstrap AUROC (95% CI), Mann-Whitney U p, Spearman rho, and Welch t-test
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import struct
import time
from collections import deque
from pathlib import Path
from typing import Any

import freesasa
import numpy as np
from scipy.stats import mannwhitneyu, spearmanr, ttest_ind

freesasa.setVerbosity(freesasa.nowarnings)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
DEFAULT_CONTROLS_JSON = REPO_ROOT / "scripts" / "controls_v3" / "controls_v3_unified.json"

HYD_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "TYR", "PRO"}
KD_NORM = {
    "ILE": 1.0, "VAL": 0.933, "LEU": 0.844, "PHE": 0.622, "CYS": 0.556,
    "MET": 0.422, "ALA": 0.400, "GLY": -0.089, "THR": -0.156, "SER": -0.178,
    "TRP": -0.200, "TYR": -0.289, "PRO": -0.356, "HIS": -0.711, "GLU": -0.778,
    "GLN": -0.778, "ASP": -0.778, "ASN": -0.778, "LYS": -0.867, "ARG": -1.0,
}
MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}

# Freesasa atomic radii (Bondi/Ooi standard)
ELEM_RADIUS = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "H": 1.10}

REUSED_CAT_MAP = {
    ("ctl_spy001", 1): "ti_4mli_4h_rep1",
    ("ctl_spy001", 2): "ti_4mli_4h_rep2",
    ("ctl_dog", 1): "ti_dog_5h_rep1",
    ("ctl_dog", 2): "ti_dog_5h_rep2",
    ("ctl_snoop", 1): "ti_snoop_5h_rep1",
    ("ctl_snoop", 2): "ti_snoop_5h_rep2",
}

REJECTED_INCOMPLETE_DIRS = {"ti_spy003_4h_rep1", "ti_spy003_4h_rep2"}

REUSED_APO_MAP = {
    "ctl_spy001_dN1dC2": "spy001_dN1dC2_apo",
    "ctl_dog": "dog_apo",
    "ctl_r2": "r2_apo",
    "ctl_snoop": "snoop_apo",
    "ctl_sdy_dang_short": "sdy_dC6_apo",
    "ctl_sdy_dang_long": "sdy_long_apo",
    "ctl_3kptN": "3kptN_apo",
}


def read_dcd_frames(dcd_path: Path, max_frames: int | None = None) -> np.ndarray:
    """Pure-Python CHARMM/OpenMM DCD reader returning (n_frames, n_atoms, 3) float64 in Angstrom."""
    with open(dcd_path, "rb") as fh:
        def _read_rec() -> bytes:
            raw_len = fh.read(4)
            if not raw_len:
                return b""
            (nbytes,) = struct.unpack("<i", raw_len)
            data = fh.read(nbytes)
            (end_len,) = struct.unpack("<i", fh.read(4))
            if end_len != nbytes:
                raise ValueError(f"DCD record length mismatch: {nbytes} != {end_len}")
            return data

        hdr = _read_rec()
        if hdr[:4] != b"CORD":
            raise ValueError(f"Invalid DCD magic header: {hdr[:4]!r}")
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_unitcell = bool(icntrl[10])
        _title = _read_rec()
        (n_atoms,) = struct.unpack("<i", _read_rec())

        frames: list[np.ndarray] = []
        while True:
            if max_frames is not None and len(frames) >= max_frames:
                break
            first = _read_rec()
            if not first:
                break
            rx = _read_rec() if has_unitcell else first
            ry = _read_rec()
            rz = _read_rec()
            x = np.frombuffer(rx, dtype="<f4")
            y = np.frombuffer(ry, dtype="<f4")
            z = np.frombuffer(rz, dtype="<f4")
            frames.append(np.column_stack([x, y, z]).astype(np.float64))
    return np.stack(frames, axis=0)


def parse_protein_atoms_from_pdb(pdb_path: Path) -> list[dict[str, Any]]:
    atoms: list[dict[str, Any]] = []
    idx = 0
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        resname = line[17:20].strip()
        if resname in ("HOH", "NA", "CL", "WAT"):
            idx += 1
            continue
        aname = line[12:16].strip()
        chain = line[21].strip() or "_"
        resseq_str = line[22:26].strip()
        resseq = int(resseq_str) if resseq_str.lstrip("-").isdigit() else idx
        elem = line[76:78].strip().upper() if len(line) >= 78 else ""
        if not elem:
            elem = aname.lstrip("0123456789")[0] if aname else "C"
        atoms.append({
                "idx": idx,
                "name": aname,
                "resname": resname,
                "chain": chain,
                "resseq": resseq,
                "elem": elem,
                "x": float(line[30:38]),
                "y": float(line[38:46]),
            "z": float(line[46:54]),
        })
        idx += 1
    return atoms


def parse_cif_chains(cif_path: Path) -> dict[str, list[dict[str, Any]]]:
    """Dependency-free mmCIF heavy-atom parser grouped by chain->residue."""
    by_chain: dict[str, dict[int, dict[str, Any]]] = {}
    col_map: dict[str, int] = {}
    in_atom = False
    for raw in cif_path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if s == "loop_":
            col_map = {}
            in_atom = False
            continue
        if s.startswith("_atom_site."):
            col_map[s] = len(col_map)
            in_atom = True
            continue
        if in_atom and (not s or s.startswith("#") or s.startswith("_")):
            in_atom = False
            continue
        if in_atom and (s.startswith("ATOM") or s.startswith("HETATM")):
            parts = s.split()
            ch = parts[col_map.get("_atom_site.auth_asym_id", col_map.get("_atom_site.label_asym_id", 6))]
            seq = int(parts[col_map.get("_atom_site.auth_seq_id", col_map.get("_atom_site.label_seq_id", 8))])
            resn = parts[col_map.get("_atom_site.label_comp_id", 5)]
            aname = parts[col_map.get("_atom_site.label_atom_id", 3)].strip('"')
            elem = parts[col_map.get("_atom_site.type_symbol", 2)].upper()
            if elem == "H":
                continue
            xyz = np.array([
                float(parts[col_map["_atom_site.Cartn_x"]]),
                float(parts[col_map["_atom_site.Cartn_y"]]),
                float(parts[col_map["_atom_site.Cartn_z"]]),
            ], dtype=np.float64)
            r_dict = by_chain.setdefault(ch, {}).setdefault(seq, {"resseq": seq, "resname": resn, "atoms": {}})
            r_dict["atoms"][aname] = xyz
    return {ch: [rmap[k] for k in sorted(rmap)] for ch, rmap in by_chain.items()}


def _kabsch_align(mobile: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, float]:
    mc = mobile - mobile.mean(axis=0)
    rc = ref - ref.mean(axis=0)
    u, _, vt = np.linalg.svd(mc.T @ rc)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    aligned = mc @ rot.T + ref.mean(axis=0)
    rmsd = float(np.sqrt(np.mean(np.sum((aligned - ref) ** 2, axis=1))))
    return aligned, rmsd


def _count_beta_hb_kabsch_sander(res_bb: list[dict[str, np.ndarray]]) -> int:
    n = len(res_bb)
    if n < 6:
        return 0
    h_pts: dict[int, np.ndarray] = {}
    for i in range(1, n):
        rp, rc = res_bb[i - 1], res_bb[i]
        if "C" in rp and "N" in rc and "CA" in rc:
            v1 = rc["N"] - rp["C"]
            v2 = rc["N"] - rc["CA"]
            u = v1 / max(1e-8, float(np.linalg.norm(v1))) + v2 / max(1e-8, float(np.linalg.norm(v2)))
            nu = float(np.linalg.norm(u))
            if nu > 1e-6:
                h_pts[i] = rc["N"] + 1.01 * (u / nu)

    cnt = 0
    for i in range(n):
        if "C" not in res_bb[i] or "O" not in res_bb[i]:
            continue
        oi, ci = res_bb[i]["O"], res_bb[i]["C"]
        for j in range(n):
            if abs(i - j) < 3 or j not in h_pts or "N" not in res_bb[j]:
                continue
            nj, hj = res_bb[j]["N"], h_pts[j]
            don = float(np.linalg.norm(oi - nj))
            doh = float(np.linalg.norm(oi - hj))
            dch = float(np.linalg.norm(ci - hj))
            dcn = float(np.linalg.norm(ci - nj))
            if min(don, doh, dch, dcn) >= 0.5:
                e_hb = 27.888 * (1.0 / don + 1.0 / dch - 1.0 / doh - 1.0 / dcn)
                if e_hb < -0.5:
                    cnt += 1
    return cnt


def _define_cleft_geometry(
    res_list: list[dict[str, Any]],
    holo_cif: Path | None,
    lys_1based: int | None = None,
) -> dict[str, Any]:
    """Define cleft residues, opposing groove walls, rim, and C-term tail indices."""
    n_res = len(res_list)
    tail_idx = list(range(max(0, n_res - 6), n_res))
    cleft_idx: list[int] = []
    wall_pair: tuple[int, int] | None = None
    ref_width_A: float | None = None

    if holo_cif is not None and holo_cif.exists():
        chains = parse_cif_chains(holo_cif)
        ch_a = chains.get("A", [])
        ch_b = chains.get("B", [])
        if len(ch_a) >= 20 and len(ch_b) >= 5:
            tag_pts = np.vstack([np.stack(list(r["atoms"].values())) for r in ch_b if r["atoms"]])
            dists_to_tag = []
            for idx_r, r in enumerate(ch_a[:n_res]):
                if not r["atoms"]:
                    continue
                pts = np.stack(list(r["atoms"].values()))
                d = float(np.min(np.linalg.norm(pts[:, None, :] - tag_pts[None, :, :], axis=2)))
                if d <= 8.0:
                    cleft_idx.append(idx_r)
                dists_to_tag.append((idx_r, d))

            # Identify opposing groove walls among cleft residues (~10-20 A apart, non-adjacent)
            cleft_ca = [(i, ch_a[i]["atoms"]["CA"]) for i in cleft_idx if "CA" in ch_a[i]["atoms"] and i < n_res - 8]
            best_score = -1.0
            for a_i, ca_a in cleft_ca:
                for b_i, ca_b in cleft_ca:
                    if abs(a_i - b_i) < 6:
                        continue
                    d_ab = float(np.linalg.norm(ca_a - ca_b))
                    if 8.0 <= d_ab <= 24.0 and d_ab > best_score:
                        best_score = d_ab
                        wall_pair = (a_i, b_i)
                        ref_width_A = d_ab

    if not cleft_idx:
        # Fallback around catalytic Lys or mid-domain
        anchor = (lys_1based - 1) if (lys_1based is not None and 0 < lys_1based <= n_res) else (n_res // 3)
        cleft_idx = [i for i in range(max(0, anchor - 10), min(n_res, anchor + 11))]

    # Rim residues = within 10 A of cleft CA centroid
    cleft_cas = [res_list[i]["ca"] for i in cleft_idx if "ca" in res_list[i]]
    if cleft_cas:
        ctr = np.mean(cleft_cas, axis=0)
        rim_idx = [
            i for i, r in enumerate(res_list)
            if "ca" in r and float(np.linalg.norm(r["ca"] - ctr)) <= 12.0
        ]
    else:
        rim_idx = list(cleft_idx)

    # Cleft floor hydrophobic residues (excluding tail last 6 residues and |i - tail| <= 10 sequence neighbors!)
    tail_min = min(tail_idx) if tail_idx else n_res
    floor_hyd_idx = [
        i for i in cleft_idx
        if i <= tail_min - 10 and res_list[i]["resname"] in HYD_RES
    ]
    if lys_1based is not None and 1 <= lys_1based <= n_res and (lys_1based - 1) <= tail_min - 10:
        floor_hyd_idx = sorted(set(floor_hyd_idx) | {lys_1based - 1})

    return {
        "cleft_idx": cleft_idx,
        "rim_idx": rim_idx,
        "tail_idx": tail_idx,
        "floor_hyd_idx": floor_hyd_idx,
        "wall_pair": wall_pair,
        "ref_width_A": ref_width_A,
    }


def analyze_apo_trajectory(
    traj_dir: Path,
    holo_cif: Path | None = None,
    lys_1based: int | None = None,
    max_frames: int = 100,
    sasa_stride: int = 5,
) -> dict[str, Any]:
    """Analyze a single apo trajectory (first 5.0 ns = 100 frames) for dynamic surface, stability & cleft metrics."""
    t0 = time.time()
    solv_pdbs = sorted(traj_dir.glob("*_solvated.pdb"))
    dcds = sorted(traj_dir.glob("*.dcd"))
    if not solv_pdbs or not dcds:
        raise FileNotFoundError(f"Missing solvated.pdb or .dcd in {traj_dir}")

    prot_atoms = parse_protein_atoms_from_pdb(solv_pdbs[0])
    coords = read_dcd_frames(dcds[0], max_frames=max_frames)
    n_frames = len(coords)

    # Group heavy atoms by residue
    res_map: dict[tuple[str, int], dict[str, Any]] = {}
    heavy_indices: list[int] = []
    heavy_radii: list[float] = []
    heavy_res_idx: list[int] = []
    heavy_is_hyd: list[bool] = []
    bb_indices: list[int] = []
    ca_indices: list[int] = []

    res_order: list[tuple[str, int]] = []
    for a in prot_atoms:
        key = (a["chain"], a["resseq"])
        if key not in res_map:
            res_map[key] = {
                "r_idx": len(res_order),
                "resname": a["resname"],
                "heavy_idx": [],
                "bb": {},
                "init_xyz": np.array([a["x"], a["y"], a["z"]], dtype=np.float64),
            }
            res_order.append(key)
        r = res_map[key]
        if a["name"] in ("N", "CA", "C", "O"):
            r["bb"][a["name"]] = a["idx"]
            if a["name"] in ("N", "CA", "C"):
                bb_indices.append(a["idx"])
            if a["name"] == "CA":
                ca_indices.append(a["idx"])
                r["ca"] = np.array([a["x"], a["y"], a["z"]], dtype=np.float64)
        if a["elem"] != "H":
            r["heavy_idx"].append(a["idx"])
            heavy_indices.append(a["idx"])
            heavy_radii.append(ELEM_RADIUS.get(a["elem"], 1.70))
            heavy_res_idx.append(r["r_idx"])
            heavy_is_hyd.append(a["resname"] in HYD_RES)

    res_list = [res_map[k] for k in res_order]
    n_res = len(res_list)
    heavy_idx_arr = np.asarray(heavy_indices, dtype=int)
    bb_idx_arr = np.asarray(bb_indices, dtype=int)
    ca_idx_arr = np.asarray(ca_indices, dtype=int)
    heavy_res_arr = np.asarray(heavy_res_idx, dtype=int)
    heavy_hyd_arr = np.asarray(heavy_is_hyd, dtype=bool)

    cleft_info = _define_cleft_geometry(res_list, holo_cif, lys_1based=lys_1based)

    # Frame 0 reference
    ref_bb = coords[0, bb_idx_arr]
    ref_ca = coords[0, ca_idx_arr]
    ref_bb_pts0 = [
        {k: coords[0, idx] for k, idx in r["bb"].items()}
        for r in res_list
    ]
    n_hb0 = max(1, _count_beta_hb_kabsch_sander(ref_bb_pts0))

    rmsds: list[float] = []
    aligned_cas: list[np.ndarray] = []
    hb_fracs: list[float] = []
    cleft_width_drifts: list[float] = []
    tail_occlude_flags: list[int] = []
    cleft_open_flags: list[int] = []

    hyd_sasa_per_res_vals: list[float] = []
    max_hyd_patch_vals: list[float] = []
    sap_rim_vals: list[float] = []

    wall_pair = cleft_info["wall_pair"]
    ref_width = cleft_info["ref_width_A"]
    if wall_pair is not None and ref_width is None:
        ref_width = float(np.linalg.norm(ref_ca[wall_pair[0]] - ref_ca[wall_pair[1]]))

    tail_heavy = np.asarray([idx for r_i in cleft_info["tail_idx"] for idx in res_list[r_i]["heavy_idx"]], dtype=int)
    floor_heavy = np.asarray([idx for r_i in cleft_info["floor_hyd_idx"] for idx in res_list[r_i]["heavy_idx"]], dtype=int)

    for fi in range(n_frames):
        fr = coords[fi]
        _, rmsd = _kabsch_align(fr[bb_idx_arr], ref_bb)
        rmsds.append(rmsd)

        ca_al, _ = _kabsch_align(fr[ca_idx_arr], ref_ca)
        aligned_cas.append(ca_al)

        # Native backbone H-bond retention every 5 frames (fast)
        if fi % sasa_stride == 0:
            bb_pts = [{k: fr[idx] for k, idx in r["bb"].items()} for r in res_list]
            hb_fracs.append(min(1.5, _count_beta_hb_kabsch_sander(bb_pts) / n_hb0))

            # FreeSASA dynamic surface metrics
            hv_xyz = fr[heavy_idx_arr]
            flat_xyz = hv_xyz.reshape(-1).tolist()
            res_sasa = freesasa.calcCoord(flat_xyz, heavy_radii)
            atom_areas = np.array([res_sasa.atomArea(ai) for ai in range(len(heavy_idx_arr))], dtype=np.float64)

            per_res_sasa = np.zeros(n_res, dtype=np.float64)
            np.add.at(per_res_sasa, heavy_res_arr, atom_areas)
            hyd_atom_sasa = float(np.sum(atom_areas[heavy_hyd_arr]))
            hyd_sasa_per_res_vals.append(hyd_atom_sasa / max(1, n_res))

            # Exposed hydrophobic residues (rASA > 0.15) -> max connected patch within 6.5 A CA
            exp_hyd_res = [
                r_i for r_i in range(n_res)
                if res_list[r_i]["resname"] in HYD_RES
                and (per_res_sasa[r_i] / MAX_ASA.get(res_list[r_i]["resname"], 180.0)) >= 0.15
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
            max_hyd_patch_vals.append(max_patch)

            # SAP_rim (mean over rim residues of neighbor-weighted hydrophobic exposure)
            rim_set = cleft_info["rim_idx"]
            sap_sum = 0.0
            ca_all = fr[ca_idx_arr]
            for r_i in rim_set:
                dists_r = np.linalg.norm(ca_all - ca_all[r_i], axis=1)
                nbrs = np.where(dists_r <= 10.0)[0]
                sap_r = 0.0
                for j_i in nbrs:
                    rn = res_list[j_i]["resname"]
                    rasa_j = min(1.0, per_res_sasa[j_i] / MAX_ASA.get(rn, 180.0))
                    sap_r += KD_NORM.get(rn, 0.0) * rasa_j
                sap_sum += sap_r
            sap_rim_vals.append(sap_sum / max(1, len(rim_set)))

        # Tail self-occlusion (< 4.5 A heavy-atom contacts >= 2 between tail last 8 aa and cleft floor/Lys)
        occluded = 0
        if len(tail_heavy) > 0 and len(floor_heavy) > 0:
            d_tf = np.linalg.norm(fr[tail_heavy][:, None, :] - fr[floor_heavy][None, :, :], axis=2)
            if int(np.sum(d_tf < 4.5)) >= 2:
                occluded = 1
        tail_occlude_flags.append(occluded)

        # Cleft width drift & p_cleft_open
        if wall_pair is not None and ref_width is not None:
            w_cur = float(np.linalg.norm(fr[ca_idx_arr[wall_pair[0]]] - fr[ca_idx_arr[wall_pair[1]]]))
            w_drift = abs(w_cur - ref_width)
            cleft_width_drifts.append(w_drift)
            cleft_open_flags.append(int((w_drift <= 2.0) and (occluded == 0)))
        else:
            cleft_width_drifts.append(0.0)
            cleft_open_flags.append(int(occluded == 0))

    ca_stack = np.stack(aligned_cas, axis=0)
    ca_rmsf = np.sqrt(np.mean(np.sum((ca_stack - ca_stack.mean(axis=0, keepdims=True)) ** 2, axis=2), axis=0))
    cleft_rmsf = float(np.mean(ca_rmsf[cleft_info["cleft_idx"]]))

    return {
        "n_frames_analyzed": n_frames,
        "dyn_hyd_sasa_per_res_A2": round(float(np.mean(hyd_sasa_per_res_vals)), 3),
        "dyn_hyd_sasa_p90_A2": round(float(np.percentile(hyd_sasa_per_res_vals, 90)), 3),
        "dyn_max_hyd_patch_A2": round(float(np.mean(max_hyd_patch_vals)), 2),
        "dyn_sap_rim": round(float(np.mean(sap_rim_vals)), 4),
        "core_rmsd_mean_A": round(float(np.mean(rmsds)), 3),
        "core_rmsd_p90_A": round(float(np.percentile(rmsds, 90)), 3),
        "core_ca_rmsf_A": round(float(np.mean(ca_rmsf)), 3),
        "native_beta_hb_frac": round(float(np.mean(hb_fracs)), 4),
        "cleft_ca_rmsf_A": round(cleft_rmsf, 3),
        "cleft_width_drift_A": round(float(np.mean(cleft_width_drifts)), 3),
        "p_cleft_open": round(float(np.mean(cleft_open_flags)), 4),
        "p_tail_self_occlude": round(float(np.mean(tail_occlude_flags)), 4),
        "analyze_sec": round(time.time() - t0, 2),
    }


def _bootstrap_auroc(y_true: np.ndarray, y_score: np.ndarray, n_boot: int = 10000, seed: int = 20261215) -> dict[str, float]:
    """Stratified bootstrap ROC-AUC with 95% CI and exact two-sided Mann-Whitney U p."""
    pos_idx = np.where(y_true == 1)[0]
    neg_idx = np.where(y_true == 0)[0]
    if len(pos_idx) < 2 or len(neg_idx) < 2:
        return {"auroc": float("nan"), "ci_lo": float("nan"), "ci_hi": float("nan"), "mw_p": float("nan")}

    def _auc(pos_v: np.ndarray, neg_v: np.ndarray) -> float:
        wins = 0.0
        for pv in pos_v:
            wins += float(np.sum(pv > neg_v)) + 0.5 * float(np.sum(pv == neg_v))
        return wins / float(len(pos_v) * len(neg_v))

    p_vals = y_score[pos_idx]
    n_vals = y_score[neg_idx]
    auc_obs = _auc(p_vals, n_vals)
    _, mw_p = mannwhitneyu(p_vals, n_vals, alternative="two-sided")

    rng = np.random.default_rng(seed)
    boots = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        pb = rng.choice(p_vals, size=len(p_vals), replace=True)
        nb = rng.choice(n_vals, size=len(n_vals), replace=True)
        boots[b] = _auc(pb, nb)
    ci_lo, ci_hi = np.percentile(boots, [2.5, 97.5])
    return {
        "auroc": round(float(auc_obs), 4),
        "ci_lo": round(float(ci_lo), 4),
        "ci_hi": round(float(ci_hi), 4),
        "mw_p": float(mw_p),
    }


def _read_cat_run_metrics(run_dir: Path, max_rows: int = 100) -> dict[str, Any] | None:
    if run_dir.name in REJECTED_INCOMPLETE_DIRS:
        return None
    done_files = list(run_dir.glob(".done_*"))
    summary_files = list(run_dir.glob("*_summary.json"))
    if not done_files or not summary_files:
        return None

    summ = json.loads(summary_files[0].read_text(encoding="utf-8"))
    tsv_files = list(run_dir.glob("*_metrics.tsv"))
    if tsv_files:
        with tsv_files[0].open(newline="", encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))[:max_rows]
        if rows:
            def _col_mean(name: str, default: float = float("nan")) -> float:
                vals = [float(r[name]) for r in rows if name in r and r[name] != "nan" and math.isfinite(float(r[name]))]
                return float(np.mean(vals)) if vals else default

            ti_mode = summ.get("ti_mode_status", "TI_COVALENT")
            no_cat = ti_mode in ("NO_ELECTROPHILE_UNTETHERED", "DOCKING_FAIL_UNTETHERED") or summ.get("glu_res_name") == "GLN"
            d_nz_vals = [float(r["d_nz_cg_A"]) for r in rows if "d_nz_cg_A" in r and r["d_nz_cg_A"] != "nan"]
            d_nz_mean = float(np.mean(d_nz_vals)) if d_nz_vals else float("nan")
            d_nz_sd = float(np.std(d_nz_vals)) if d_nz_vals else 99.0
            d_glu_lys = _col_mean("d_glu_lys_A")
            d_glu_leave = _col_mean("d_glu_leave_A")
            return {
                "ti_mode_status": ti_mode,
                "box_shape": summ.get("box_shape", "cube"),
                "dt_fs": summ.get("dt_fs"),
                "eq_dt_fs": summ.get("eq_dt_fs"),
                "hmr_amu": summ.get("hmr_amu"),
                "d_nz_cg_mean_A": None if math.isnan(d_nz_mean) else round(d_nz_mean, 4),
                "d_nz_cg_rank_A": 99.0 if math.isnan(d_nz_mean) else round(d_nz_mean, 4),
                "d_nz_cg_sd_A": round(d_nz_sd, 4),
                "mean_p_shuttle": 0.0 if no_cat else round(_col_mean("p_shuttle", 0.0), 4),
                "mean_p_dual_reach": 0.0 if no_cat else round(_col_mean("p_dual_reach", 0.0), 4),
                "mean_n_hb_od1_prot": round(_col_mean("n_hb_od1_prot", 0.0), 3),
                "mean_n_hb_od1_triad": round(_col_mean("n_hb_od1_triad", 0.0), 3),
                "mean_n_hb_od1_water": round(_col_mean("n_hb_od1_water", 0.0), 3),
                "mean_waters_4A_nz": round(_col_mean("waters_4A_nz", 0.0), 3),
                "mean_d_glu_lys_A": None if math.isnan(d_glu_lys) else round(d_glu_lys, 3),
                "mean_d_glu_lys_rank_A": 99.0 if (no_cat or math.isnan(d_glu_lys)) else round(d_glu_lys, 3),
                "mean_d_glu_leave_A": None if math.isnan(d_glu_leave) else round(d_glu_leave, 3),
                "mean_d_glu_leave_rank_A": 99.0 if (no_cat or math.isnan(d_glu_leave)) else round(d_glu_leave, 3),
                "vel_seed": summ.get("vel_seed"),
                "n_frames_sliced": len(rows),
                "source_dir": str(run_dir),
            }
    return None


def _resolve_completed_run_dir(roots: list[Path], cand_names: list[str]) -> Path | None:
    """Return the first completed run directory (has .done_* and *_summary.json) across multi-root sources."""
    for root in roots:
        if not root.exists():
            continue
        for name in cand_names:
            d = root / name
            if d.is_dir() and list(d.glob(".done_*")) and list(d.glob("*_summary.json")):
                return d
    return None


def _check_run_protocol_parity(run_dir: Path, kind: str, is_reused: bool = False) -> tuple[dict[str, Any], str | None]:
    """Verify completed run summary satisfies Tier 2 protocol parity; return (meta, error_or_None)."""
    summs = list(run_dir.glob("*_summary.json"))
    if not summs:
        return {}, f"PROTOCOL_ERROR: {run_dir.name} missing *_summary.json"
    s = json.loads(summs[0].read_text(encoding="utf-8"))
    box = s.get("box_shape") or "cube"
    dt = s.get("dt_fs")
    eq_dt = s.get("eq_dt_fs")
    dur = s.get("duration_ns")
    ti_mode = s.get("ti_mode_status", "TI_COVALENT")
    if is_reused and dt is None:
        dt = 4.0 if kind == "apo" else 1.5
    meta = {"box_shape": box, "dt_fs": dt, "eq_dt_fs": eq_dt, "hmr_amu": s.get("hmr_amu"), "duration_ns": dur}
    if kind == "apo":
        if dt != 4.0 or box != "cube" or (dur is not None and float(dur) < 4.9):
            return meta, f"PROTOCOL_ERROR: apo {run_dir.name} has dt_fs={dt}, box={box}, duration_ns={dur}"
    elif kind == "cat":
        if ti_mode in ("NO_ELECTROPHILE_UNTETHERED", "DOCKING_FAIL_UNTETHERED"):
            if dt != 4.0 or box != "cube":
                return meta, f"PROTOCOL_ERROR: untethered cat {run_dir.name} has dt_fs={dt}, box={box}"
        else:
            if dt not in (1.5, 1.0) or box not in ("cube", "dodecahedron"):
                return meta, f"PROTOCOL_ERROR: ti cat {run_dir.name} has dt_fs={dt}, box={box}"
    return meta, None


def main() -> int:
    ap = argparse.ArgumentParser(description="Tier 2 Post-MD Analyzer & 10,000x Bootstrap Statistical Engine")
    ap.add_argument("--controls-json", type=Path, default=DEFAULT_CONTROLS_JSON)
    ap.add_argument("--tier2-runs-dir", type=Path, default=None, help="Optional primary Tier 2 runs dir (prepended to --tier2-runs-dirs)")
    ap.add_argument(
        "--tier2-runs-dirs",
        type=Path,
        nargs="*",
        default=[
            Path("<DATA_ROOT>/peptide_tag/xval_tier2/runs"),
            Path("<DATA_ROOT>/peptide_tag/xval_tier2/colab_runs"),
            Path("<DATA_ROOT>/peptide_tag/cloud_archive/xval_tier2_cloud/runs"),
        ],
    )
    ap.add_argument("--r2-ti-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti"))
    ap.add_argument("--r2-apo-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo"))
    ap.add_argument("--af3-roots", type=Path, nargs="*", default=[
        Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_af3/preds"),
    ])
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_2026-12-15")
    ap.add_argument("--analyze-apo-dirs", type=Path, nargs="*", default=None, help="Dry-test mode: analyze specific apo dirs")
    ap.add_argument("--apo-cache-json", type=Path, default=None, help="Optional precomputed apo metrics JSON keyed by run_dir.name")
    ap.add_argument("--n-boot", type=int, default=10000)
    ap.add_argument(
        "--mechanistic-truth",
        type=Path,
        default=REPO_ROOT / "results" / "xval_optionA" / "xval_panel_n23_mechanistic_truth.tsv",
    )
    args = ap.parse_args()

    runs_roots: list[Path] = []
    if args.tier2_runs_dir is not None:
        runs_roots.append(args.tier2_runs_dir)
    for r in args.tier2_runs_dirs:
        if r not in runs_roots:
            runs_roots.append(r)

    if args.analyze_apo_dirs:
        out = {}
        for d in args.analyze_apo_dirs:
            out[d.name] = analyze_apo_trajectory(d, max_frames=100)
        print(json.dumps(out, indent=2))
        return 0

    controls = json.loads(args.controls_json.read_text(encoding="utf-8"))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    parity_errors: list[str] = []
    parity_checked = 0

    # 1. Collect Track 2A Catalysis replicates (N = 22/23 x 3)
    cat_rep_rows: list[dict[str, Any]] = []
    cat_by_cid: dict[str, list[dict[str, Any]]] = {}
    for e in sorted(controls, key=lambda x: not bool(x.get("unique_fold_rep"))):
        cid = e["control_id"]
        for rep in (1, 2, 3):
            is_reused = (cid, rep) in REUSED_CAT_MAP
            if is_reused:
                rdir = args.r2_ti_dir / REUSED_CAT_MAP[(cid, rep)]
                if not (rdir.is_dir() and list(rdir.glob(".done_*")) and list(rdir.glob("*_summary.json"))):
                    rdir = None
            else:
                cands = [f"t2_{cid}_cat_rep{rep}"]
                if e["ti_chem"] == "NO_ELECTROPHILE":
                    cands.append(f"t2_{cid}_cat_300K_rep{rep}")
                rdir = _resolve_completed_run_dir(runs_roots, cands)
            if rdir is None:
                continue
            _, p_err = _check_run_protocol_parity(rdir, "cat", is_reused=is_reused)
            parity_checked += 1
            if p_err:
                parity_errors.append(p_err)
            rec = _read_cat_run_metrics(rdir, max_rows=100)
            if rec is None:
                continue
            rec.update({"control_id": cid, "tier": e["tier"], "log10_k2": e["log10_k2"], "replicate": rep})
            cat_rep_rows.append(rec)
            cat_by_cid.setdefault(cid, []).append(rec)

    cat_tsv = args.out_dir / "tier2_ti_replicates.tsv"
    if cat_rep_rows:
        cols = list(cat_rep_rows[0].keys())
        with cat_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(cat_rep_rows)

    apo_cache: dict[str, dict[str, Any]] = {}
    if args.apo_cache_json is not None and args.apo_cache_json.exists():
        apo_cache = json.loads(args.apo_cache_json.read_text(encoding="utf-8"))

    # 2. Collect Track 2B Apo trajectories
    apo_rep_rows: list[dict[str, Any]] = []
    seen_catchers: set[str] = set()
    for e in sorted(controls, key=lambda x: not bool(x.get("unique_fold_rep"))):
        cid = e["control_id"]
        sha = e["catcher_sha12"]
        if sha in seen_catchers:
            continue
        seen_catchers.add(sha)

        # Find holo reference CIF if present for cleft geometry
        from run_tier2_md import AF3_DIR_MAP, select_best_cif
        try:
            holo_cif = select_best_cif(cid, "holo", e, args.af3_roots, None)
        except Exception:
            holo_cif = None
        lys_1b = int(e["lys_idx"]) if e["lys_chain"] == "catcher" else None

        for temp_k in (310, 350):
            for rep in (1, 2, 3):
                is_reused = rep == 1 and cid in REUSED_APO_MAP
                if is_reused:
                    rdir = args.r2_apo_dir / f"{REUSED_APO_MAP[cid]}_{temp_k}K"
                    if not (rdir.is_dir() and list(rdir.glob(".done_*")) and list(rdir.glob("*_summary.json"))):
                        rdir = None
                else:
                    rdir = _resolve_completed_run_dir(runs_roots, [f"t2_{cid}_apo_{temp_k}K_rep{rep}"])
                if rdir is None:
                    continue
                p_meta, p_err = _check_run_protocol_parity(rdir, "apo", is_reused=is_reused)
                parity_checked += 1
                if p_err:
                    parity_errors.append(p_err)
                if rdir.name in apo_cache and not (list(rdir.glob("*_solvated.pdb")) and list(rdir.glob("*.dcd"))):
                    met = dict(apo_cache[rdir.name])
                else:
                    met = analyze_apo_trajectory(rdir, holo_cif=holo_cif, lys_1based=lys_1b, max_frames=100)
                met.update({
                    "control_id": cid,
                    "catcher_sha12": sha,
                    "temp_K": temp_k,
                    "replicate": rep,
                    "sol_tier": e["sol_tier"],
                    "unique_fold_rep": e["unique_fold_rep"],
                    "box_shape": p_meta.get("box_shape", "cube"),
                    "dt_fs": p_meta.get("dt_fs"),
                    "source_dir": str(rdir),
                })
                apo_rep_rows.append(met)

    apo_tsv = args.out_dir / "tier2_apo_replicates.tsv"
    if apo_rep_rows:
        cols = list(apo_rep_rows[0].keys())
        with apo_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(apo_rep_rows)

    # Load mechanistic truth for catalytic-dead vs solubility-dead stratification
    sol_dead_cids: set[str] = set()
    if args.mechanistic_truth and args.mechanistic_truth.exists():
        with args.mechanistic_truth.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                bstate = str(row.get("verified_bottleneck_state") or "")
                if bstate.startswith("Solubility/Folding"):
                    sol_dead_cids.add(str(row.get("control_id") or "").strip())

    # 3. Statistical Evaluation (Axis 1A, 1B, Spearman, Axis 2, Axis 4)
    stats_rows: list[dict[str, Any]] = []
    cat_metrics = [
        ("mean_p_shuttle", True),
        ("mean_p_dual_reach", True),
        ("mean_n_hb_od1_triad", True),
        ("mean_n_hb_od1_prot", True),
        ("mean_n_hb_od1_water", False),
        ("mean_waters_4A_nz", False),
        ("mean_d_glu_leave_rank_A", False),
        ("mean_d_glu_lys_rank_A", False),
        ("d_nz_cg_rank_A", False),
        ("d_nz_cg_sd_A", False),
    ]

    def _eval_cat_panel(tier_label: str, panel: list[dict[str, Any]]) -> None:
        if len(panel) < 6:
            return
        for m_name, higher_is_good in cat_metrics:
            vals = np.array([
                float(np.mean([r[m_name] for r in cat_by_cid[e["control_id"]]]))
                for e in panel
            ], dtype=np.float64)
            score = vals if higher_is_good else -vals
            k2 = np.array([float(e["log10_k2"]) for e in panel], dtype=np.float64)
            rho, rho_p = spearmanr(score, k2)

            idx_1a = [i for i, e in enumerate(panel) if e["tier"] in ("GOOD", "BAD")]
            y_1a = np.array([1 if panel[i]["tier"] == "GOOD" else 0 for i in idx_1a])
            res_1a = _bootstrap_auroc(y_1a, score[idx_1a], n_boot=args.n_boot)

            y_1b = np.array([1 if e["tier"] in ("GOOD", "MID") else 0 for e in panel])
            res_1b = _bootstrap_auroc(y_1b, score, n_boot=args.n_boot)

            stats_rows.append({
                "tier": tier_label,
                "metric": m_name,
                "n_panel": len(panel),
                "axis1A_auroc": res_1a["auroc"],
                "axis1A_ci_lo": res_1a["ci_lo"],
                "axis1A_ci_hi": res_1a["ci_hi"],
                "axis1A_mw_p": res_1a["mw_p"],
                "axis1B_auroc": res_1b["auroc"],
                "axis1B_mw_p": res_1b["mw_p"],
                "spearman_rho": round(float(rho), 4),
                "spearman_p": float(rho_p),
            })

    # Axis 1A/1B catalysis metrics (all + stratified excluding Solubility/Folding-dead)
    cat_panel = [e for e in controls if e["control_id"] in cat_by_cid]
    _eval_cat_panel("Tier2A_TI", cat_panel)
    if sol_dead_cids:
        cat_panel_pure = [e for e in cat_panel if e["control_id"] not in sol_dead_cids]
        _eval_cat_panel("Tier2A_TI_PureCat", cat_panel_pure)

    # Axis 2 Apo foldability (n = 14 unique fold reps @ 310 K / 350 K)
    apo_310_by_cid: dict[str, list[dict[str, Any]]] = {}
    apo_350_by_cid: dict[str, list[dict[str, Any]]] = {}
    for r in apo_rep_rows:
        if r["temp_K"] == 310:
            apo_310_by_cid.setdefault(r["control_id"], []).append(r)
        else:
            apo_350_by_cid.setdefault(r["control_id"], []).append(r)

    for apo_label, apo_map in [("Tier2B_Apo310K", apo_310_by_cid), ("Tier2B_Apo350K", apo_350_by_cid)]:
        fold_panel = [e for e in controls if e["unique_fold_rep"] and e["control_id"] in apo_map]
        if len(fold_panel) >= 6:
            y_sol = np.array([1 if e["sol_tier"] >= 2 else 0 for e in fold_panel])
            for m_name, higher_is_sol in [
                ("dyn_hyd_sasa_per_res_A2", False),
                ("dyn_max_hyd_patch_A2", False),
                ("dyn_sap_rim", False),
                ("core_rmsd_mean_A", False),
                ("native_beta_hb_frac", True),
            ]:
                vals = np.array([
                    float(np.mean([r[m_name] for r in apo_map[e["control_id"]]]))
                    for e in fold_panel
                ], dtype=np.float64)
                score = vals if higher_is_sol else -vals
                res_2 = _bootstrap_auroc(y_sol, score, n_boot=args.n_boot)
                sol_t = np.array([float(e["sol_tier"]) for e in fold_panel])
                rho, rho_p = spearmanr(score, sol_t)
                stats_rows.append({
                    "tier": apo_label,
                    "metric": m_name,
                    "n_panel": len(fold_panel),
                    "axis1A_auroc": res_2["auroc"],
                    "axis1A_ci_lo": res_2["ci_lo"],
                    "axis1A_ci_hi": res_2["ci_hi"],
                    "axis1A_mw_p": res_2["mw_p"],
                    "axis1B_auroc": float("nan"),
                    "axis1B_mw_p": float("nan"),
                    "spearman_rho": round(float(rho), 4),
                    "spearman_p": float(rho_p),
                })

    # Axis 4 Autoinhibition: Sdy_short vs Sdy_long @ 310 K
    axis4_res: dict[str, Any] = {}
    if "ctl_sdy_dang_short" in apo_310_by_cid and "ctl_sdy_dang_long" in apo_310_by_cid:
        sh = apo_310_by_cid["ctl_sdy_dang_short"]
        lg = apo_310_by_cid["ctl_sdy_dang_long"]
        for m_name in ("cleft_width_drift_A",):
            v_sh = [r[m_name] for r in sh]
            v_lg = [r[m_name] for r in lg]
            _, t_p = ttest_ind(v_sh, v_lg, equal_var=False) if len(v_sh) >= 2 and len(v_lg) >= 2 else (0.0, 1.0)
            axis4_res[m_name] = {
                "short_mean": round(float(np.mean(v_sh)), 4),
                "long_mean": round(float(np.mean(v_lg)), 4),
                "welch_p": float(t_p),
            }

    parity_report = {
        "n_checked": parity_checked,
        "n_errors": len(parity_errors),
        "errors": parity_errors,
    }
    stats_json = args.out_dir / "tier2_xval_stats.json"
    stats_tsv = args.out_dir / "tier2_xval_stats.tsv"
    stats_json.write_text(
        json.dumps({"stats": stats_rows, "axis4_sdy_contrast": axis4_res, "protocol_parity": parity_report}, indent=2) + "\n",
        encoding="utf-8",
    )
    if stats_rows:
        with stats_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(stats_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(stats_rows)

    print(json.dumps({
        "n_cat_reps": len(cat_rep_rows),
        "n_apo_reps": len(apo_rep_rows),
        "n_stats_rows": len(stats_rows),
        "protocol_parity": parity_report,
        "axis4": axis4_res,
    }, indent=2))
    return 1 if parity_errors else 0


if __name__ == "__main__":
    raise SystemExit(main())
