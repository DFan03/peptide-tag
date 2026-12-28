#!/usr/bin/env python3
"""
Tier-B 50 ns MD Analysis Script (runs on cloud using /data/miniforge3/envs/openmm/bin/python).
Computes full (0-50 ns) and equilibrated (20-50 ns) metrics for:
  - Holo: 4mli_holo, dog_holo
  - Apo:  4mli_apo, r2_apo
Also extracts 5 representative reactive snapshots (lowest d(NZ-CG) with intact Glu H-bond, spaced >=2 ns apart)
for each holo system.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import mdtraj as md
import numpy as np


HYDROPHOBIC_RES = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}


def select_atom_index(top: md.Topology, chain_id: str, res_seq: int, atom_name: str) -> int:
    for r in top.residues:
        if r.chain.chain_id == chain_id and r.resSeq == res_seq:
            for a in r.atoms:
                if a.name == atom_name:
                    return a.index
    raise KeyError(f"Atom not found: {chain_id}:{res_seq}.{atom_name}")


def get_cleft_res_seqs(holo_traj0: md.Trajectory, catcher_chain: str, tag_chain: str, cutoff_nm: float = 0.5) -> list[int]:
    """Catcher residue resSeqs within cutoff_nm (5.0 A) heavy-atom distance of Tag in holo frame 0."""
    top = holo_traj0.topology
    tag_heavy = [a.index for a in top.atoms if a.residue.chain.chain_id == tag_chain and a.element.symbol != "H"]
    cat_heavy = [a.index for a in top.atoms if a.residue.chain.chain_id == catcher_chain and a.element.symbol != "H"]
    pairs = np.array([(c, t) for c in cat_heavy for t in tag_heavy], dtype=int)
    dists = md.compute_distances(holo_traj0, pairs, periodic=True)[0]
    hit_atoms = set(pairs[dists <= cutoff_nm, 0].tolist())
    cleft_res = sorted({top.atom(i).residue.resSeq for i in hit_atoms})
    return cleft_res


def summarize_array(arr: np.ndarray) -> dict[str, float]:
    valid = arr[np.isfinite(arr)]
    if len(valid) == 0:
        return {"mean": float("nan"), "std": float("nan"), "median": float("nan"), "min": float("nan"), "max": float("nan")}
    return {
        "mean": float(np.mean(valid)),
        "std": float(np.std(valid)),
        "median": float(np.median(valid)),
        "min": float(np.min(valid)),
        "max": float(np.max(valid)),
    }


def analyze_holo(
    sys_name: str,
    dcd_path: Path,
    top_path: Path,
    catcher_chain: str,
    tag_chain: str,
    lys_res: int,
    glu_res: int,
    asx_res: int,
    asx_o_names: tuple[str, ...],
    ts_out: Path,
    snap_full_dir: Path,
    snap_prot_dir: Path,
    equil_start_frame: int = 400,
) -> tuple[list[dict], list[int]]:
    traj = md.load(str(dcd_path), top=str(top_path))
    top = traj.topology
    n_frames = traj.n_frames
    times_ns = (np.arange(n_frames) + 1) * 0.05

    catcher_atoms = [a.index for a in top.atoms if a.residue.chain.chain_id == catcher_chain]
    tag_atoms = [a.index for a in top.atoms if a.residue.chain.chain_id == tag_chain]
    prot_atoms = top.select("protein")

    # Image molecules anchored on Catcher chain so Tag & nearby waters are whole and non-split across PBC
    traj_im = traj.image_molecules(inplace=False, anchor_molecules=[set(top.atom(i) for i in catcher_atoms)], make_whole=True)

    cleft_res_seqs = get_cleft_res_seqs(traj_im[0], catcher_chain, tag_chain, cutoff_nm=0.5)

    lys_nz = select_atom_index(top, catcher_chain, lys_res, "NZ")
    glu_oe1 = select_atom_index(top, catcher_chain, glu_res, "OE1")
    glu_oe2 = select_atom_index(top, catcher_chain, glu_res, "OE2")
    glu_cd = select_atom_index(top, catcher_chain, glu_res, "CD")
    asx_cg = select_atom_index(top, tag_chain, asx_res, "CG")
    asx_od1 = select_atom_index(top, tag_chain, asx_res, "OD1")
    asx_o2_name = "OD2" if "OD2" in asx_o_names else "ND2"
    asx_o2 = select_atom_index(top, tag_chain, asx_res, asx_o2_name)
    asx_o_indices = [select_atom_index(top, tag_chain, asx_res, nm) for nm in asx_o_names]

    # Distances in Angstrom
    d_lys_asx_A = md.compute_distances(traj_im, [[lys_nz, asx_cg]], periodic=True)[:, 0] * 10.0
    d_glu_lys_A = np.min(md.compute_distances(traj_im, [[glu_oe1, lys_nz], [glu_oe2, lys_nz]], periodic=True), axis=1) * 10.0
    ea_pairs = [[eo, ao] for eo in (glu_oe1, glu_oe2) for ao in asx_o_indices]
    d_glu_asx_A = np.min(md.compute_distances(traj_im, ea_pairs, periodic=True), axis=1) * 10.0

    # Burgi-Dunitz angle NZ-CG-OD1 (and NZ-CG-OD2 for Asp)
    bd_od1_deg = np.degrees(md.compute_angles(traj_im, [[lys_nz, asx_cg, asx_od1]], periodic=True)[:, 0])
    if asx_o2_name == "OD2":
        bd_od2_deg = np.degrees(md.compute_angles(traj_im, [[lys_nz, asx_cg, asx_o2]], periodic=True)[:, 0])
    else:
        bd_od2_deg = np.full(n_frames, np.nan)

    # Water O counts within 4.5 A of catalytic center (midpoint of Lys_NZ and Asx_CG) and triad
    water_o_idx = np.array([a.index for a in top.atoms if a.residue.name == "HOH" and a.name == "O"], dtype=int)
    n_wat_4p5_center = np.zeros(n_frames, dtype=int)
    n_wat_4p5_triad = np.zeros(n_frames, dtype=int)
    if len(water_o_idx) > 0:
        pos_wat = traj_im.xyz[:, water_o_idx, :]  # nm
        pos_nz = traj_im.xyz[:, lys_nz, :]
        pos_cg = traj_im.xyz[:, asx_cg, :]
        pos_cd = traj_im.xyz[:, glu_cd, :]
        center = 0.5 * (pos_nz + pos_cg)
        box = traj_im.unitcell_lengths
        for f in range(n_frames):
            L = box[f]
            # min-image distance to center
            dc = pos_wat[f] - center[f]
            dc -= np.round(dc / L) * L
            n_wat_4p5_center[f] = int(np.sum(np.linalg.norm(dc, axis=1) <= 0.45))

            # min-image distance to any of {NZ, CG, Glu_CD}
            d_min = np.full(len(water_o_idx), np.inf)
            for ref in (pos_nz[f], pos_cg[f], pos_cd[f]):
                dv = pos_wat[f] - ref
                dv -= np.round(dv / L) * L
                d_min = np.minimum(d_min, np.linalg.norm(dv, axis=1))
            n_wat_4p5_triad[f] = int(np.sum(d_min <= 0.45))

    # Backbone RMSDs (N, CA, C)
    catcher_bb = np.array([a.index for a in top.atoms if a.residue.chain.chain_id == catcher_chain and a.name in ("N", "CA", "C")], dtype=int)
    tag_bb = np.array([a.index for a in top.atoms if a.residue.chain.chain_id == tag_chain and a.name in ("N", "CA", "C")], dtype=int)

    traj_aligned_catcher = traj_im.superpose(traj_im, frame=0, atom_indices=catcher_bb)
    catcher_bb_rmsd_A = md.rmsd(traj_aligned_catcher, traj_aligned_catcher, frame=0, atom_indices=catcher_bb) * 10.0
    # Tag backbone RMSD in Catcher-aligned frame (pose RMSD) without re-superposing
    diff_tag = traj_aligned_catcher.xyz[:, tag_bb, :] - traj_aligned_catcher.xyz[0, tag_bb, :][None, :, :]
    tag_bb_rmsd_pose_A = np.sqrt(np.mean(np.sum(diff_tag ** 2, axis=2), axis=1)) * 10.0
    tag_bb_rmsd_internal_A = md.rmsd(traj_im, traj_im, frame=0, atom_indices=tag_bb) * 10.0

    # Buried interface SASA (protein-only)
    traj_prot = traj_im.atom_slice(prot_atoms)
    ptop = traj_prot.topology
    p_catcher = [a.index for a in ptop.atoms if a.residue.chain.chain_id == catcher_chain]
    p_tag = [a.index for a in ptop.atoms if a.residue.chain.chain_id == tag_chain]
    sasa_complex = np.sum(md.shrake_rupley(traj_prot, mode="atom"), axis=1) * 100.0
    sasa_catcher = np.sum(md.shrake_rupley(traj_prot.atom_slice(p_catcher), mode="atom"), axis=1) * 100.0
    sasa_tag = np.sum(md.shrake_rupley(traj_prot.atom_slice(p_tag), mode="atom"), axis=1) * 100.0
    buried_sasa_total_A2 = sasa_catcher + sasa_tag - sasa_complex
    bsa_half_A2 = 0.5 * buried_sasa_total_A2

    # Catcher-only cleft SASA and cleft Rg (for apo vs holo comparison)
    traj_catcher_only = traj_prot.atom_slice(p_catcher)
    ctop = traj_catcher_only.topology
    cleft_res_indices = [r.index for r in ctop.residues if r.resSeq in cleft_res_seqs]
    res_sasa_catcher = md.shrake_rupley(traj_catcher_only, mode="residue") * 100.0
    cleft_sasa_A2 = np.sum(res_sasa_catcher[:, cleft_res_indices], axis=1)
    cleft_ca = np.array([a.index for a in ctop.atoms if a.residue.resSeq in cleft_res_seqs and a.name == "CA"], dtype=int)
    cleft_rg_A = md.compute_rg(traj_catcher_only.atom_slice(cleft_ca)) * 10.0

    # Save per-frame timeseries TSV
    ts_lines = [
        "frame\ttime_ns\td_lys_asx_cg_A\tbd_angle_nz_cg_od1_deg\tbd_angle_nz_cg_od2_deg\t"
        "d_glu_lys_min_A\td_glu_asx_min_A\tn_waters_4p5A_center\tn_waters_4p5A_triad\t"
        "catcher_bb_rmsd_A\ttag_bb_rmsd_pose_A\ttag_bb_rmsd_internal_A\t"
        "buried_sasa_total_A2\tbsa_half_A2\tcleft_sasa_A2\tcleft_rg_A"
    ]
    for f in range(n_frames):
        bd2_str = "nan" if math.isnan(bd_od2_deg[f]) else f"{bd_od2_deg[f]:.2f}"
        ts_lines.append(
            f"{f}\t{times_ns[f]:.2f}\t{d_lys_asx_A[f]:.3f}\t{bd_od1_deg[f]:.2f}\t{bd2_str}\t"
            f"{d_glu_lys_A[f]:.3f}\t{d_glu_asx_A[f]:.3f}\t{n_wat_4p5_center[f]}\t{n_wat_4p5_triad[f]}\t"
            f"{catcher_bb_rmsd_A[f]:.3f}\t{tag_bb_rmsd_pose_A[f]:.3f}\t{tag_bb_rmsd_internal_A[f]:.3f}\t"
            f"{buried_sasa_total_A2[f]:.2f}\t{bsa_half_A2[f]:.2f}\t{cleft_sasa_A2[f]:.2f}\t{cleft_rg_A[f]:.3f}"
        )
    ts_out.write_text("\n".join(ts_lines) + "\n")

    # Select 5 representative reactive snapshots: lowest d(NZ-CG) with intact Glu H-bond (<= 3.5 A to Asx or Lys), spaced >= 2 ns (40 frames) apart
    intact_glu = (d_glu_asx_A <= 3.5) | (d_glu_lys_A <= 3.5)
    # Prefer frames after initial equilibration (>= 5 ns, i.e. frame >= 100) with both d_glu_asx <= 3.8 if available, else intact_glu
    cand_frames = [f for f in range(100, n_frames) if intact_glu[f]]
    if len(cand_frames) < 5:
        cand_frames = [f for f in range(n_frames) if intact_glu[f]]
    cand_sorted = sorted(cand_frames, key=lambda f: d_lys_asx_A[f])
    picked: list[int] = []
    for f in cand_sorted:
        if all(abs(f - p) >= 40 for p in picked):
            picked.append(f)
            if len(picked) == 5:
                break
    if len(picked) < 5:
        # Fallback relax spacing slightly if needed
        for f in cand_sorted:
            if f not in picked and all(abs(f - p) >= 20 for p in picked):
                picked.append(f)
                if len(picked) == 5:
                    break

    snap_full_dir.mkdir(parents=True, exist_ok=True)
    snap_prot_dir.mkdir(parents=True, exist_ok=True)
    snap_meta = []
    for rank, f in enumerate(picked, 1):
        tag = f"{sys_name}_snap{rank}_t{times_ns[f]:.2f}ns"
        full_pdb = snap_full_dir / f"{tag}_solvated.pdb"
        prot_pdb = snap_prot_dir / f"{tag}_protein.pdb"
        traj_aligned_catcher[f].save_pdb(str(full_pdb))
        traj_aligned_catcher[f].atom_slice(prot_atoms).save_pdb(str(prot_pdb))
        snap_meta.append({
            "rank": rank,
            "frame": int(f),
            "time_ns": float(times_ns[f]),
            "d_lys_asx_cg_A": float(d_lys_asx_A[f]),
            "bd_angle_nz_cg_od1_deg": float(bd_od1_deg[f]),
            "d_glu_lys_min_A": float(d_glu_lys_A[f]),
            "d_glu_asx_min_A": float(d_glu_asx_A[f]),
            "full_pdb": str(full_pdb),
            "protein_pdb": str(prot_pdb),
        })
    (snap_full_dir / f"{sys_name}_snapshots_manifest.json").write_text(json.dumps(snap_meta, indent=2))

    # Summarize both windows
    summary_rows = []
    for win_name, sl in [("full_0_50ns", slice(0, n_frames)), ("equil_20_50ns", slice(equil_start_frame, n_frames))]:
        d_sub = d_lys_asx_A[sl]
        bd1_sub = bd_od1_deg[sl]
        s_d = summarize_array(d_sub)
        s_bd = summarize_array(bd1_sub)
        s_gl = summarize_array(d_glu_lys_A[sl])
        s_ga = summarize_array(d_glu_asx_A[sl])
        s_wc = summarize_array(n_wat_4p5_center[sl].astype(float))
        s_wt = summarize_array(n_wat_4p5_triad[sl].astype(float))
        s_cr = summarize_array(catcher_bb_rmsd_A[sl])
        s_trp = summarize_array(tag_bb_rmsd_pose_A[sl])
        s_tri = summarize_array(tag_bb_rmsd_internal_A[sl])
        s_bsa = summarize_array(bsa_half_A2[sl])
        s_cs = summarize_array(cleft_sasa_A2[sl])
        s_crg = summarize_array(cleft_rg_A[sl])

        summary_rows.append({
            "system": sys_name,
            "mode": "holo",
            "window": win_name,
            "n_frames": int(len(d_sub)),
            "d_lys_asx_mean_A": s_d["mean"],
            "d_lys_asx_std_A": s_d["std"],
            "d_lys_asx_median_A": s_d["median"],
            "d_lys_asx_min_A": s_d["min"],
            "frac_d_lt_3p5A": float(np.mean(d_sub < 3.5)),
            "frac_d_lt_4p0A": float(np.mean(d_sub < 4.0)),
            "frac_d_lt_4p5A": float(np.mean(d_sub < 4.5)),
            "bd_od1_mean_deg": s_bd["mean"],
            "bd_od1_std_deg": s_bd["std"],
            "frac_bd_95_120": float(np.mean((bd1_sub >= 95.0) & (bd1_sub <= 120.0))),
            "d_glu_lys_mean_A": s_gl["mean"],
            "d_glu_lys_std_A": s_gl["std"],
            "frac_glu_lys_lt_3p5A": float(np.mean(d_glu_lys_A[sl] < 3.5)),
            "d_glu_asx_mean_A": s_ga["mean"],
            "d_glu_asx_std_A": s_ga["std"],
            "frac_glu_asx_lt_3p5A": float(np.mean(d_glu_asx_A[sl] < 3.5)),
            "n_wat_4p5_center_mean": s_wc["mean"],
            "n_wat_4p5_triad_mean": s_wt["mean"],
            "catcher_bb_rmsd_mean_A": s_cr["mean"],
            "catcher_bb_rmsd_std_A": s_cr["std"],
            "tag_bb_rmsd_pose_mean_A": s_trp["mean"],
            "tag_bb_rmsd_internal_mean_A": s_tri["mean"],
            "bsa_half_mean_A2": s_bsa["mean"],
            "bsa_half_std_A2": s_bsa["std"],
            "rg_mean_A": float("nan"),
            "ca_rmsf_mean_A": float("nan"),
            "ca_rmsf_max_A": float("nan"),
            "cleft_ca_rmsf_mean_A": float("nan"),
            "cleft_ca_rmsf_max_A": float("nan"),
            "total_sasa_mean_A2": float("nan"),
            "hydrophobic_sasa_mean_A2": float("nan"),
            "cleft_sasa_mean_A2": s_cs["mean"],
            "cleft_rg_mean_A": s_crg["mean"],
        })

    return summary_rows, cleft_res_seqs


def analyze_apo(
    sys_name: str,
    dcd_path: Path,
    top_path: Path,
    chain_id: str,
    lys_res: int,
    glu_res: int,
    cleft_res_seqs: list[int],
    ts_out: Path,
    equil_start_frame: int = 400,
) -> list[dict]:
    traj = md.load(str(dcd_path), top=str(top_path))
    top = traj.topology
    n_frames = traj.n_frames
    times_ns = (np.arange(n_frames) + 1) * 0.05

    prot_atoms = top.select("protein")
    traj_im = traj.image_molecules(inplace=False, anchor_molecules=[set(top.atom(i) for i in prot_atoms)], make_whole=True)
    traj_prot = traj_im.atom_slice(prot_atoms)
    ptop = traj_prot.topology

    bb_idx = np.array([a.index for a in ptop.atoms if a.name in ("N", "CA", "C")], dtype=int)
    ca_idx = np.array([a.index for a in ptop.atoms if a.name == "CA"], dtype=int)
    cleft_ca_mask = np.array([ptop.atom(i).residue.resSeq in cleft_res_seqs for i in ca_idx], dtype=bool)

    traj_aligned = traj_prot.superpose(traj_prot, frame=0, atom_indices=bb_idx)
    bb_rmsd_A = md.rmsd(traj_aligned, traj_aligned, frame=0, atom_indices=bb_idx) * 10.0
    rg_A = md.compute_rg(traj_prot) * 10.0

    # Lys-Glu distance
    lys_nz = select_atom_index(ptop, chain_id, lys_res, "NZ")
    glu_oe1 = select_atom_index(ptop, chain_id, glu_res, "OE1")
    glu_oe2 = select_atom_index(ptop, chain_id, glu_res, "OE2")
    d_lys_glu_A = np.min(md.compute_distances(traj_prot, [[lys_nz, glu_oe1], [lys_nz, glu_oe2]], periodic=False), axis=1) * 10.0

    # SASA per residue
    res_sasa_A2 = md.shrake_rupley(traj_prot, mode="residue") * 100.0
    total_sasa_A2 = np.sum(res_sasa_A2, axis=1)
    hydro_idx = [r.index for r in ptop.residues if r.name in HYDROPHOBIC_RES]
    hydro_sasa_A2 = np.sum(res_sasa_A2[:, hydro_idx], axis=1)
    cleft_idx = [r.index for r in ptop.residues if r.resSeq in cleft_res_seqs]
    cleft_sasa_A2 = np.sum(res_sasa_A2[:, cleft_idx], axis=1)

    cleft_ca_idx = ca_idx[cleft_ca_mask]
    cleft_rg_A = md.compute_rg(traj_prot.atom_slice(cleft_ca_idx)) * 10.0

    ts_lines = ["frame\ttime_ns\tbb_rmsd_A\trg_A\td_lys_glu_min_A\ttotal_sasa_A2\thydrophobic_sasa_A2\tcleft_sasa_A2\tcleft_rg_A"]
    for f in range(n_frames):
        ts_lines.append(
            f"{f}\t{times_ns[f]:.2f}\t{bb_rmsd_A[f]:.3f}\t{rg_A[f]:.3f}\t{d_lys_glu_A[f]:.3f}\t"
            f"{total_sasa_A2[f]:.2f}\t{hydro_sasa_A2[f]:.2f}\t{cleft_sasa_A2[f]:.2f}\t{cleft_rg_A[f]:.3f}"
        )
    ts_out.write_text("\n".join(ts_lines) + "\n")

    summary_rows = []
    for win_name, sl in [("full_0_50ns", slice(0, n_frames)), ("equil_20_50ns", slice(equil_start_frame, n_frames))]:
        sub = traj_prot[sl]
        # Align to window average / first frame of window for RMSF
        sub_al = sub.superpose(sub, frame=0, atom_indices=bb_idx)
        ca_rmsf_A = md.rmsf(sub_al, sub_al, atom_indices=ca_idx) * 10.0
        cleft_rmsf_A = ca_rmsf_A[cleft_ca_mask]

        s_rmsd = summarize_array(bb_rmsd_A[sl])
        s_rg = summarize_array(rg_A[sl])
        s_gl = summarize_array(d_lys_glu_A[sl])
        s_ts = summarize_array(total_sasa_A2[sl])
        s_hs = summarize_array(hydro_sasa_A2[sl])
        s_cs = summarize_array(cleft_sasa_A2[sl])
        s_crg = summarize_array(cleft_rg_A[sl])

        summary_rows.append({
            "system": sys_name,
            "mode": "apo",
            "window": win_name,
            "n_frames": int(sub.n_frames),
            "d_lys_asx_mean_A": float("nan"),
            "d_lys_asx_std_A": float("nan"),
            "d_lys_asx_median_A": float("nan"),
            "d_lys_asx_min_A": float("nan"),
            "frac_d_lt_3p5A": float("nan"),
            "frac_d_lt_4p0A": float("nan"),
            "frac_d_lt_4p5A": float("nan"),
            "bd_od1_mean_deg": float("nan"),
            "bd_od1_std_deg": float("nan"),
            "frac_bd_95_120": float("nan"),
            "d_glu_lys_mean_A": s_gl["mean"],
            "d_glu_lys_std_A": s_gl["std"],
            "frac_glu_lys_lt_3p5A": float(np.mean(d_lys_glu_A[sl] < 3.5)),
            "d_glu_asx_mean_A": float("nan"),
            "d_glu_asx_std_A": float("nan"),
            "frac_glu_asx_lt_3p5A": float("nan"),
            "n_wat_4p5_center_mean": float("nan"),
            "n_wat_4p5_triad_mean": float("nan"),
            "catcher_bb_rmsd_mean_A": s_rmsd["mean"],
            "catcher_bb_rmsd_std_A": s_rmsd["std"],
            "tag_bb_rmsd_pose_mean_A": float("nan"),
            "tag_bb_rmsd_internal_mean_A": float("nan"),
            "bsa_half_mean_A2": float("nan"),
            "bsa_half_std_A2": float("nan"),
            "rg_mean_A": s_rg["mean"],
            "ca_rmsf_mean_A": float(np.mean(ca_rmsf_A)),
            "ca_rmsf_max_A": float(np.max(ca_rmsf_A)),
            "cleft_ca_rmsf_mean_A": float(np.mean(cleft_rmsf_A)),
            "cleft_ca_rmsf_max_A": float(np.max(cleft_rmsf_A)),
            "total_sasa_mean_A2": s_ts["mean"],
            "hydrophobic_sasa_mean_A2": s_hs["mean"],
            "cleft_sasa_mean_A2": s_cs["mean"],
            "cleft_rg_mean_A": s_crg["mean"],
        })

    return summary_rows


def write_summary_tsv(path: Path, rows: list[dict]) -> None:
    cols = list(rows[0].keys())
    lines = ["\t".join(cols)]
    for r in rows:
        vals = []
        for c in cols:
            v = r[c]
            if isinstance(v, float):
                vals.append("nan" if math.isnan(v) else f"{v:.4f}")
            else:
                vals.append(str(v))
        lines.append("\t".join(vals))
    path.write_text("\n".join(lines) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--base-dir", default="<DATA_ROOT>/peptide_tag/controls_v1")
    ap.add_argument("--outdir", default="<DATA_ROOT>/peptide_tag/controls_v1/md_analysis_r1")
    args = ap.parse_args()

    base = Path(args.base_dir)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    snap_full = outdir / "snapshots_solvated"
    snap_prot = outdir / "snapshots_protein"

    all_rows = []

    rows_4mli_holo, cleft_4mli = analyze_holo(
        "4mli_holo",
        base / "md_gpu0/4mli_holo.dcd",
        base / "md_gpu0/4mli_holo_solvated.pdb",
        "C", "D", 31, 77, 117, ("OD1", "OD2"),
        outdir / "4mli_holo_timeseries.tsv",
        snap_full, snap_prot,
    )
    all_rows.extend(rows_4mli_holo)

    rows_dog_holo, cleft_dog = analyze_holo(
        "dog_holo",
        base / "md_gpu1/dog_holo.dcd",
        base / "md_gpu1/dog_holo_solvated.pdb",
        "A", "B", 742, 803, 854, ("OD1", "ND2"),
        outdir / "dog_holo_timeseries.tsv",
        snap_full, snap_prot,
    )
    all_rows.extend(rows_dog_holo)

    rows_4mli_apo = analyze_apo(
        "4mli_apo",
        base / "md_gpu0/4mli_apo.dcd",
        base / "md_gpu0/4mli_apo_solvated.pdb",
        "C", 31, 77, cleft_4mli,
        outdir / "4mli_apo_timeseries.tsv",
    )
    all_rows.extend(rows_4mli_apo)

    rows_r2_apo = analyze_apo(
        "r2_apo",
        base / "md_gpu1/r2_apo.dcd",
        base / "md_gpu1/r2_apo_solvated.pdb",
        "A", 742, 803, cleft_dog,
        outdir / "r2_apo_timeseries.tsv",
    )
    all_rows.extend(rows_r2_apo)

    write_summary_tsv(outdir / "controls_md_r1_summary.tsv", all_rows)
    print(f"DONE MD analysis -> {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
