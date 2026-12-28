#!/usr/bin/env python3
"""
BCO-14B-2: PBC-Centered 6-Snapshot Extractor for QM/MM (`run_xtb_ti_scan_r2.py`).

Reads OpenMM `_solvated.pdb` + `.dcd` + `_metrics.tsv`, picks N evenly spaced
catalytic frames (`p_dual_reach == 1`, `waters_4A_nz == 0`, matching chiral sign)
within `[t_min_ns, t_max_ns]`, shifts active-site `Lys:NZ` to `(Lx/2, Ly/2, Ly/2)`,
and minimum-image wraps whole protein chains + whole `HOH (O+H1+H2+M)` + ions
into `[0, L)` with 0 split bonds and 0 split waters.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import struct
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np


def read_dcd_frames(dcd_path: Path) -> tuple[np.ndarray, np.ndarray | None]:
    """
    Pure-Python CHARMM/OpenMM DCD reader returning:
      coords_A: (n_frames, n_atoms, 3) float64 in Angstrom
      box_lengths_A: (n_frames, 3) float64 or None if no unitcell in DCD
    """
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
        natom_rec = _read_rec()
        (n_atoms,) = struct.unpack("<i", natom_rec)

        frames: list[np.ndarray] = []
        boxes: list[list[float]] = []
        while True:
            first = _read_rec()
            if not first:
                break
            if has_unitcell:
                # OpenMM writes 6 float64: [a, cos(gamma), b, cos(beta), cos(alpha), c]
                uc = struct.unpack("<6d", first)
                boxes.append([float(uc[0]), float(uc[2]), float(uc[5])])
                rx = _read_rec()
            else:
                rx = first
            ry = _read_rec()
            rz = _read_rec()
            x = np.frombuffer(rx, dtype="<f4")
            y = np.frombuffer(ry, dtype="<f4")
            z = np.frombuffer(rz, dtype="<f4")
            if len(x) != n_atoms or len(y) != n_atoms or len(z) != n_atoms:
                raise ValueError(f"DCD atom count mismatch: expected {n_atoms}, got {len(x)}")
            frames.append(np.column_stack([x, y, z]).astype(np.float64))

    coords = np.stack(frames, axis=0)
    box_arr = np.asarray(boxes, dtype=np.float64) if boxes else None
    return coords, box_arr


def parse_pdb_template(pdb_path: Path) -> tuple[list[dict[str, Any]], np.ndarray | None]:
    """Parse ATOM/HETATM lines preserving exact fixed-width formatting metadata + CRYST1 box."""
    atoms: list[dict[str, Any]] = []
    cryst_box: np.ndarray | None = None
    for line in pdb_path.read_text().splitlines():
        if line.startswith("CRYST1"):
            try:
                cryst_box = np.array(
                    [float(line[6:15]), float(line[15:24]), float(line[24:33])],
                    dtype=np.float64,
                )
            except Exception:
                pass
            continue
        if not line.startswith(("ATOM  ", "HETATM")):
            continue
        aname = line[12:16].strip()
        resname = line[17:20].strip()
        chain = line[21].strip() or "_"
        resseq = line[22:26].strip()
        x = float(line[30:38])
        y = float(line[38:46])
        z = float(line[46:54])
        atoms.append({
            "idx": len(atoms),
            "prefix": line[:30],
            "suffix": line[54:] if len(line) > 54 else "",
            "name": aname,
            "resname": resname,
            "chain": chain,
            "resseq": resseq,
            "coord": np.array([x, y, z], dtype=np.float64),
        })
    return atoms, cryst_box


def select_frames_from_metrics(
    metrics_tsv: Path,
    n_snaps: int,
    t_min_ns: float,
    t_max_ns: float,
    n_dcd_frames: int | None = None,
) -> tuple[list[dict[str, Any]], int, str]:
    with open(metrics_tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty metrics file: {metrics_tsv}")

    # Determine canonical chiral sign of the trajectory from frames with |omega| > 15 deg
    omegas = [
        float(r["chiral_omega_deg"])
        for r in rows
        if abs(float(r["chiral_omega_deg"])) > 15.0
    ]
    if not omegas:
        raise ValueError(f"No chiral_omega_deg > 15 deg in {metrics_tsv}")
    chiral_sign = 1 if float(np.median(omegas)) >= 0.0 else -1

    t_min_ps = t_min_ns * 1000.0 - 1e-6
    t_max_ps = t_max_ns * 1000.0 + 1e-6

    # Map metrics.tsv row index -> 0-based DCD frame index.
    # If row 0 is t=0 (step==0) with N+1 rows for N DCD frames, shift by -1;
    # otherwise (e.g., partial final chunk in run_cloud_md_r2.py where prod_steps
    # is not a multiple of report_interval), drop trailing rows >= n_dcd_frames.
    has_t0_row = (
        n_dcd_frames is not None
        and len(rows) == n_dcd_frames + 1
        and float(rows[0].get("time_ps", -1.0)) == 0.0
    )

    indexed_win: list[tuple[int, dict[str, str]]] = []
    for row_idx, r in enumerate(rows):
        fidx = row_idx - 1 if has_t0_row else row_idx
        if fidx < 0:
            continue
        if n_dcd_frames is not None and fidx >= n_dcd_frames:
            continue
        t_ps = float(r["time_ps"])
        if t_min_ps <= t_ps <= t_max_ps:
            indexed_win.append((fidx, r))
    if not indexed_win:
        raise ValueError(f"No frames in [{t_min_ns}, {t_max_ns}] ns in {metrics_tsv}")

    def _chiral_ok(r: dict[str, str]) -> bool:
        return (float(r["chiral_omega_deg"]) * chiral_sign) > 15.0

    strict_cands = [
        (idx, r)
        for idx, r in indexed_win
        if float(r["p_dual_reach"]) >= 0.5 and float(r["waters_4A_nz"]) == 0.0 and _chiral_ok(r)
    ]
    tier = "strict_p_dual_reach_dry"
    cands = strict_cands
    if len(cands) < n_snaps:
        # Relax p_dual_reach==1 only if fewer than n_snaps strict frames exist
        dry_cands = [
            (idx, r)
            for idx, r in indexed_win
            if float(r["waters_4A_nz"]) == 0.0 and _chiral_ok(r)
        ]
        if len(dry_cands) >= n_snaps:
            # Prefer strict candidates first, then closest Glu reach
            tier = "fallback_dry_chiral_closest_glu"
            strict_set = {i for i, _ in strict_cands}
            ranked = sorted(
                dry_cands,
                key=lambda ir: (
                    0 if ir[0] in strict_set else 1,
                    max(float(ir[1]["d_glu_lys_A"]), float(ir[1]["d_glu_leave_A"])),
                ),
            )
            cands = sorted(ranked[: max(n_snaps, len(strict_cands))], key=lambda ir: ir[0])
        else:
            raise RuntimeError(
                f"Only {len(dry_cands)} dry chiral frames in [{t_min_ns},{t_max_ns}] ns (< {n_snaps}) in {metrics_tsv}"
            )

    pick_pos = np.linspace(0, len(cands) - 1, n_snaps, dtype=int)
    selected: list[dict[str, Any]] = []
    for k, pos in enumerate(pick_pos, 1):
        idx, r = cands[int(pos)]
        selected.append({
            "snap_id": k,
            "frame_0idx": idx,
            "time_ns": round(float(r["time_ps"]) / 1000.0, 3),
            "d_nz_cg_A": float(r["d_nz_cg_A"]),
            "d_glu_lys_A": float(r["d_glu_lys_A"]),
            "d_glu_leave_A": float(r["d_glu_leave_A"]),
            "chiral_omega_deg": float(r["chiral_omega_deg"]),
            "p_dual_reach": float(r["p_dual_reach"]),
            "waters_4A_nz": float(r["waters_4A_nz"]),
        })
    return selected, chiral_sign, tier


def pbc_center_and_wrap_frame(
    atoms: list[dict[str, Any]],
    coords_frame: np.ndarray,
    box_xyz: np.ndarray,
    lys_loc: tuple[str, str],
) -> tuple[np.ndarray, dict[str, Any]]:
    """
    Shift Lys:NZ to (Lx/2, Ly/2, Lz/2) and minimum-image wrap whole protein chains
    and whole HOH (O+H1+H2+M) / ion residues into [0, L) with 0 split bonds/waters.
    """
    box = np.asarray(box_xyz, dtype=np.float64)
    half_box = 0.5 * box

    nz_idxs = [
        a["idx"] for a in atoms
        if a["chain"] == lys_loc[0] and a["resseq"] == lys_loc[1] and a["name"] == "NZ"
    ]
    if len(nz_idxs) != 1:
        raise KeyError(f"Expected 1 Lys:NZ at {lys_loc}, found {len(nz_idxs)}")
    nz_idx = nz_idxs[0]

    # Shift all coords so Lys:NZ sits at box center (L/2, L/2, L/2)
    centered = coords_frame.copy()
    centered += (half_box - centered[nz_idx])

    # Partition into molecular wrapping groups:
    #   - Protein: one group per chain (whole protein chain wrapped together)
    #   - Water / Ions: one group per residue (O+H1+H2+M together)
    protein_chains: dict[str, list[int]] = defaultdict(list)
    solvent_res: dict[tuple[str, str, str], list[int]] = defaultdict(list)
    hoh_groups: list[list[int]] = []
    for a in atoms:
        rn = a["resname"].upper()
        if rn == "HOH" or rn in ("NA", "CL", "K", "MG", "ZN", "NA+", "CL-"):
            key = (a["chain"], a["resseq"], a["resname"])
            solvent_res[key].append(a["idx"])
        else:
            protein_chains[a["chain"]].append(a["idx"])

    for key, idxs in solvent_res.items():
        if key[2].upper() == "HOH":
            hoh_groups.append(idxs)

    # First ensure Lys's own chain is NOT shifted (Lys:NZ is already at L/2)
    lys_chain = lys_loc[0]
    for ch, idxs in protein_chains.items():
        if ch == lys_chain:
            continue
        arr = centered[idxs]
        com = np.mean(arr, axis=0)
        shift_vec = np.round((com - half_box) / box) * box
        centered[idxs] -= shift_vec

    # Wrap every water / ion residue by its oxygen / first atom relative to L/2
    for key, idxs in solvent_res.items():
        o_idx = next((i for i in idxs if atoms[i]["name"] == "O"), idxs[0])
        anchor = centered[o_idx]
        shift_vec = np.round((anchor - half_box) / box) * box
        centered[idxs] -= shift_vec

    # Verify invariants:
    # 1. Lys:NZ distance to box edge >= 25.0 A
    nz_xyz = centered[nz_idx]
    min_edge_dist = float(np.min(np.minimum(nz_xyz, box - nz_xyz)))
    assert min_edge_dist >= 25.0, f"Lys:NZ too close to box edge: {min_edge_dist:.2f} A < 25.0 A"

    # 2. Zero split waters (O-H1, O-H2 <= 1.05 A)
    max_oh = 0.0
    for idxs in hoh_groups:
        by_nm = {atoms[i]["name"]: centered[i] for i in idxs}
        if "O" in by_nm and "H1" in by_nm:
            d1 = float(np.linalg.norm(by_nm["O"] - by_nm["H1"]))
            max_oh = max(max_oh, d1)
        if "O" in by_nm and "H2" in by_nm:
            d2 = float(np.linalg.norm(by_nm["O"] - by_nm["H2"]))
            max_oh = max(max_oh, d2)
    assert max_oh <= 1.05, f"Split water detected! max d(O-H) = {max_oh:.3f} A"

    # 3. Zero split peptide bonds within any chain (d(C_i, N_{i+1}) <= 2.2 A)
    max_cn = 0.0
    for ch, idxs in protein_chains.items():
        by_res_cn: dict[int, dict[str, np.ndarray]] = defaultdict(dict)
        for i in idxs:
            nm = atoms[i]["name"]
            if nm in ("C", "N"):
                by_res_cn[int(atoms[i]["resseq"])][nm] = centered[i]
        rnums = sorted(by_res_cn.keys())
        for k in range(len(rnums) - 1):
            if rnums[k + 1] == rnums[k] + 1 and "C" in by_res_cn[rnums[k]] and "N" in by_res_cn[rnums[k + 1]]:
                d_cn = float(np.linalg.norm(by_res_cn[rnums[k]]["C"] - by_res_cn[rnums[k + 1]]["N"]))
                max_cn = max(max_cn, d_cn)
    assert max_cn <= 2.2, f"Split peptide bond detected! max d(C-N) = {max_cn:.3f} A"

    diag = {
        "box_A": [round(float(x), 3) for x in box],
        "nz_xyz_A": [round(float(x), 3) for x in nz_xyz],
        "min_dist_nz_to_box_edge_A": round(min_edge_dist, 3),
        "max_water_oh_A": round(max_oh, 4),
        "max_peptide_cn_A": round(max_cn, 4),
    }
    return centered, diag


def write_wrapped_pdb(
    atoms: list[dict[str, Any]],
    coords: np.ndarray,
    box: np.ndarray,
    out_pdb: Path,
) -> None:
    lines = [
        f"CRYST1{box[0]:9.3f}{box[1]:9.3f}{box[2]:9.3f}  90.00  90.00  90.00 P 1           1 "
    ]
    for a, (x, y, z) in zip(atoms, coords):
        lines.append(f"{a['prefix']}{x:8.3f}{y:8.3f}{z:8.3f}{a['suffix']}")
    lines.append("END")
    out_pdb.write_text("\n".join(lines) + "\n")


def extract_snapshots(
    solvated_pdb: Path,
    dcd_path: Path,
    metrics_tsv: Path,
    lys_loc: tuple[str, str],
    out_dir: Path,
    prefix: str,
    n_snaps: int = 6,
    t_min_ns: float = 8.0,
    t_max_ns: float = 20.0,
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    for stale_pdb in out_dir.glob(f"{prefix}_snap*_pbc_solvated.pdb"):
        stale_pdb.unlink()
    atoms, cryst_box = parse_pdb_template(solvated_pdb)
    coords_traj, dcd_boxes = read_dcd_frames(dcd_path)
    if coords_traj.shape[1] != len(atoms):
        raise ValueError(f"Atom mismatch: DCD has {coords_traj.shape[1]}, PDB has {len(atoms)}")

    selected, chiral_sign, tier = select_frames_from_metrics(
        metrics_tsv,
        n_snaps=n_snaps,
        t_min_ns=t_min_ns,
        t_max_ns=t_max_ns,
        n_dcd_frames=coords_traj.shape[0],
    )
    manifest: list[dict[str, Any]] = []
    for item in selected:
        fidx = int(item["frame_0idx"])
        if fidx >= coords_traj.shape[0]:
            raise IndexError(f"Frame {fidx} >= DCD n_frames {coords_traj.shape[0]}")
        box = dcd_boxes[fidx] if dcd_boxes is not None else cryst_box
        if box is None:
            raise ValueError("No box dimensions found in DCD or solvated PDB CRYST1")
        wrapped, diag = pbc_center_and_wrap_frame(atoms, coords_traj[fidx], box, lys_loc=lys_loc)
        t_str = f"{item['time_ns']:.2f}ns"
        out_pdb = out_dir / f"{prefix}_snap{item['snap_id']}_t{t_str}_pbc_solvated.pdb"
        write_wrapped_pdb(atoms, wrapped, box, out_pdb)
        entry = {
            **item,
            "pdb": str(out_pdb),
            "pbc_diag": diag,
        }
        manifest.append(entry)

    meta = {
        "prefix": prefix,
        "solvated_pdb": str(solvated_pdb),
        "dcd": str(dcd_path),
        "metrics_tsv": str(metrics_tsv),
        "lys_loc": f"{lys_loc[0]}:{lys_loc[1]}",
        "t_window_ns": [t_min_ns, t_max_ns],
        "chiral_sign": chiral_sign,
        "selection_tier": tier,
        "snapshots": manifest,
    }
    (out_dir / "manifest.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--solvated-pdb", type=Path, required=True)
    ap.add_argument("--dcd", type=Path, required=True)
    ap.add_argument("--metrics-tsv", type=Path, required=True)
    ap.add_argument("--lys", required=True, help="e.g. A:95 or B:5")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--n-snaps", type=int, default=6)
    ap.add_argument("--t-min-ns", type=float, default=8.0)
    ap.add_argument("--t-max-ns", type=float, default=20.0)
    args = ap.parse_args()

    parts = args.lys.split(":")
    lys_loc = (parts[0], parts[1])
    meta = extract_snapshots(
        solvated_pdb=args.solvated_pdb,
        dcd_path=args.dcd,
        metrics_tsv=args.metrics_tsv,
        lys_loc=lys_loc,
        out_dir=args.out_dir,
        prefix=args.prefix,
        n_snaps=args.n_snaps,
        t_min_ns=args.t_min_ns,
        t_max_ns=args.t_max_ns,
    )
    print(json.dumps({
        "prefix": meta["prefix"],
        "selection_tier": meta["selection_tier"],
        "n_snapshots": len(meta["snapshots"]),
        "times_ns": [s["time_ns"] for s in meta["snapshots"]],
        "min_edge_dists_A": [s["pbc_diag"]["min_dist_nz_to_box_edge_A"] for s in meta["snapshots"]],
        "max_water_oh_A": max(s["pbc_diag"]["max_water_oh_A"] for s in meta["snapshots"]),
        "max_peptide_cn_A": max(s["pbc_diag"]["max_peptide_cn_A"] for s in meta["snapshots"]),
    }, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
