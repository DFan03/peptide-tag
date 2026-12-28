#!/usr/bin/env python3
"""
Pillar 1 SOTA Cross-Validation Runner on `work` CPU (<= 48 workers, zero GPU touch):
  - Stage 1A: pyKVFinder (triad-box cavity vol & surface opening)
              + Rosetta 2021.16 (BuriedUnsatHbonds 6A + iface + CavityVolume + PackStat)
              + Python Bio.PDB (triad polar intrusion <= 5.5 A + ShrakeRupley triad rASA)
  - Stage 1C (optional --run-rism): AmberTools 3D-RISM (`rism3d.snglpnt`)
              -> rism_Nwat_4A_nz (bulk-normalized rho0 * integral g_O within 4.0 A of Lys NZ)
              -> rism_gO_max_4p5A (max g_O within 4.5 A of triad heavy atoms)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shutil
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
ROSETTA_BIN = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/rosetta_scripts.mpi.linuxgccrelease"
ROSETTA_DB = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/database"
RISM_BIN_DIR = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/bin")
RISM_XVV_KH = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/dat/rism1d/cSPCE/cSPCE_kh.xvv")
RISM_XVV_PSE3 = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/dat/rism1d/cSPCE/cSPCE_pse3.xvv")

MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
POLAR_SC_RES = {"SER", "THR", "TYR", "ASN", "GLN", "HIS", "ASP", "GLU", "LYS", "ARG"}
BB_ATOMS = {"N", "CA", "C", "O", "OXT"}
RHO0_WATER = 0.033329  # molecules / A^3 at 298 K (1 g/cm^3)


def _prep_pdb_and_pywick(task: dict[str, Any], work_dir: Path) -> dict[str, Any]:
    t0 = time.time()
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("x", task["cif_path"])
    model = struct[0]
    pdb_path = work_dir / f"{task['model_uid']}.pdb"
    io = Bio.PDB.PDBIO()
    io.set_structure(model)
    io.save(str(pdb_path))

    # ShrakeRupley SASA
    sr = ShrakeRupley()
    sr.compute(model, level="R")

    triad_keys = {
        (task["lys_chain"], int(task["lys_idx"])),
        (task["asx_chain"], int(task["asx_idx"])),
        (task["glu_chain"], int(task["glu_idx"])),
    }

    triad_pts: list[np.ndarray] = []
    triad_rasas: list[float] = []
    nz_pt = None
    cg_pt = None

    for ch in model:
        cid = ch.id
        for res in ch:
            rnum = int(res.id[1])
            rn = res.get_resname().strip().upper()
            if (cid, rnum) in triad_keys:
                rasa = float(getattr(res, "sasa", 0.0)) / MAX_ASA.get(rn, 200.0)
                triad_rasas.append(rasa)
                for an in ("NZ", "CG", "OE1", "OE2", "OD1", "OD2", "ND2", "NE2"):
                    if an in res:
                        triad_pts.append(np.asarray(res[an].get_coord(), dtype=float))
                if (cid, rnum) == (task["lys_chain"], int(task["lys_idx"])) and "NZ" in res:
                    nz_pt = np.asarray(res["NZ"].get_coord(), dtype=float)
                if (cid, rnum) == (task["asx_chain"], int(task["asx_idx"])) and "CG" in res:
                    cg_pt = np.asarray(res["CG"].get_coord(), dtype=float)

    n_polar_all = 0
    n_polar_buried = 0
    if nz_pt is not None and cg_pt is not None:
        for ch in model:
            cid = ch.id
            for res in ch:
                rnum = int(res.id[1])
                if (cid, rnum) in triad_keys:
                    continue
                rn = res.get_resname().strip().upper()
                if rn not in POLAR_SC_RES:
                    continue
                rasa = float(getattr(res, "sasa", 0.0)) / MAX_ASA.get(rn, 200.0)
                for atom in res:
                    an = atom.get_name().strip()
                    if an in BB_ATOMS:
                        continue
                    el = (atom.element or an[0]).strip().upper()
                    if el not in ("N", "O"):
                        continue
                    xyz = np.asarray(atom.get_coord(), dtype=float)
                    if min(float(np.linalg.norm(xyz - nz_pt)), float(np.linalg.norm(xyz - cg_pt))) <= 5.5:
                        n_polar_all += 1
                        if rasa <= 0.30:
                            n_polar_buried += 1

    center = np.mean(triad_pts, axis=0) if triad_pts else np.zeros(3)
    py_rt = time.time() - t0
    return {
        "pdb_path": str(pdb_path),
        "center": center,
        "nz_pt": nz_pt,
        "triad_pts": np.asarray(triad_pts, dtype=float) if triad_pts else np.zeros((0, 3)),
        "holo_mean_triad_rASA": float(np.mean(triad_rasas)) if triad_rasas else float("nan"),
        "py_polar_intrusion_5p5A": float(n_polar_all),
        "py_buried_polar_5p5A": float(n_polar_buried),
        "py_rt_s": py_rt,
    }


def _run_pykvfinder(pdb_path: Path, center: np.ndarray, nz_pt: np.ndarray | None, work_dir: Path, uid: str) -> dict[str, float]:
    import pyKVFinder
    t0 = time.time()
    box_toml = work_dir / f"{uid}_box.toml"
    box_toml.write_text(
        f"[box]\n"
        f"p1 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
        f"p2 = [{center[0]+10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
        f"p3 = [{center[0]-10:.3f}, {center[1]+10:.3f}, {center[2]-10:.3f}]\n"
        f"p4 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]+10:.3f}]\n"
    )
    step = 0.6
    res = pyKVFinder.run_workflow(
        str(pdb_path), box=str(box_toml), step=step,
        probe_in=1.4, probe_out=4.0, volume_cutoff=5.0,
        include_depth=True, nthreads=1, verbose=False,
    )
    dt = time.time() - t0
    if res is None or res.ncav == 0 or nz_pt is None:
        return {"kv_vol_tot": 0.0, "kv_vol_6A_nz": 0.0, "kv_surf_open_6A": 0.0, "kv_rt_s": dt}

    atomic = pyKVFinder.read_pdb(str(pdb_path))
    verts_raw = pyKVFinder.get_vertices_from_file(str(box_toml), atomic, step=step, probe_out=4.0)
    v = np.asarray(verts_raw[0], dtype=float) if isinstance(verts_raw, tuple) else np.asarray(verts_raw, dtype=float)
    idx = np.argwhere(res.cavities >= 2)
    if len(idx) == 0:
        return {"kv_vol_tot": 0.0, "kv_vol_6A_nz": 0.0, "kv_surf_open_6A": 0.0, "kv_rt_s": dt}

    vx = (v[1] - v[0]) / np.linalg.norm(v[1] - v[0])
    vy = (v[2] - v[0]) / np.linalg.norm(v[2] - v[0])
    vz = (v[3] - v[0]) / np.linalg.norm(v[3] - v[0])
    pts_w = v[0] + idx[:, 0:1] * step * vx + idx[:, 1:2] * step * vy + idx[:, 2:3] * step * vz
    d_nz = np.linalg.norm(pts_w - nz_pt, axis=1)
    mask6 = d_nz <= 6.0
    vol_6A = float(np.sum(mask6)) * (step ** 3)
    vol_tot = float(sum(res.volume.values()))
    depths_cav = res.depths[res.cavities >= 2]
    surf_open_6A = float(np.mean(depths_cav[mask6] <= 1.2)) if np.any(mask6) else 0.0
    return {"kv_vol_tot": vol_tot, "kv_vol_6A_nz": vol_6A, "kv_surf_open_6A": surf_open_6A, "kv_rt_s": dt}


def _run_rosetta_buns(task: dict[str, Any], pdb_path: Path, work_dir: Path) -> dict[str, float]:
    t0 = time.time()
    uid = task["model_uid"]
    rdir = work_dir / f"ros_{uid}"
    rdir.mkdir(parents=True, exist_ok=True)
    xml_p = rdir / "buns.xml"
    resnums = f"{task['lys_idx']}{task['lys_chain']},{task['asx_idx']}{task['asx_chain']},{task['glu_idx']}{task['glu_chain']}"
    xml_p.write_text(f"""<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref15" weights="ref2015"/>
  </SCOREFXNS>
  <RESIDUE_SELECTORS>
    <Index name="triad" resnums="{resnums}"/>
    <Neighborhood name="triad_shell" selector="triad" distance="6.0"/>
    <Not name="not_triad" selector="triad"/>
    <And name="shell_non_triad" selectors="triad_shell,not_triad"/>
  </RESIDUE_SELECTORS>
  <FILTERS>
    <BuriedUnsatHbonds name="buns_triad" use_reporter_behavior="true" report_all_heavy_atom_unsats="true" residue_selector="shell_non_triad" scorefxn="ref15" ignore_surface_res="false" print_out_info_to_pdb="false" cutoff="999999" burial_cutoff="0.01" use_ddG_style="false"/>
    <BuriedUnsatHbonds name="buns_iface" use_reporter_behavior="true" report_all_heavy_atom_unsats="true" scorefxn="ref15" ignore_surface_res="false" print_out_info_to_pdb="false" cutoff="999999" burial_cutoff="0.01" use_ddG_style="true" jump_number="1"/>
    <CavityVolume name="cav_vol" confidence="0.0"/>
    <PackStat name="packstat" confidence="0.0"/>
  </FILTERS>
  <PROTOCOLS>
    <Add filter="buns_triad"/>
    <Add filter="buns_iface"/>
    <Add filter="cav_vol"/>
    <Add filter="packstat"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
""")
    sc_p = rdir / "score.sc"
    cmd = [
        ROSETTA_BIN,
        "-database", ROSETTA_DB,
        "-s", str(pdb_path),
        "-parser:protocol", str(xml_p),
        "-nstruct", "1",
        "-out:file:score_only", str(sc_p),
        "-ignore_unrecognized_res",
        "-overwrite",
    ]
    proc = subprocess.run(cmd, cwd=str(rdir), capture_output=True, text=True)
    dt = time.time() - t0
    txt = proc.stdout + "\n" + proc.stderr

    buns_triad = float("nan")
    buns_iface = float("nan")
    cav_vol = float("nan")
    packstat = float("nan")

    m1 = re.search(r"Begin report for buns_triad.*?# unsatisfied hbonds:\s*(\d+)", txt, re.S)
    m2 = re.search(r"Begin report for buns_iface.*?# unsatisfied hbonds:\s*(\d+)", txt, re.S)
    m3 = re.search(r"Total Cavity Volume is:\s*([0-9eE.+\-]+)", txt)
    if m1:
        buns_triad = float(m1.group(1))
    if m2:
        buns_iface = float(m2.group(1))
    if m3:
        cav_vol = float(m3.group(1))

    if sc_p.exists():
        lines = [l for l in sc_p.read_text().splitlines() if l.startswith("SCORE:")]
        if len(lines) >= 2:
            hdr = lines[0].split()
            vals = lines[-1].split()
            row = dict(zip(hdr, vals))
            if "packstat" in row:
                packstat = float(row["packstat"])
            if not math.isfinite(cav_vol) and "cav_vol" in row:
                cav_vol = float(row["cav_vol"])

    shutil.rmtree(rdir, ignore_errors=True)
    return {
        "ros_buns_triad_6A": buns_triad,
        "ros_buns_iface": buns_iface,
        "ros_cav_vol": cav_vol,
        "ros_packstat": packstat,
        "ros_rt_s": dt,
    }


def _parse_dx_and_integrate(dx_path: Path, nz_pt: np.ndarray, triad_pts: np.ndarray) -> tuple[float, float]:
    """Parse OpenDX scalar grid g_O(r) and compute Nwat_4A_nz and max g_O within 4.5 A of triad."""
    lines = dx_path.read_text().splitlines()
    nx = ny = nz = 0
    origin = np.zeros(3)
    deltas = np.zeros((3, 3))
    d_idx = 0
    data_start = 0
    n_tot = 0
    for i, ln in enumerate(lines):
        if ln.startswith("object 1 class gridpositions counts"):
            parts = ln.split()
            nx, ny, nz = int(parts[-3]), int(parts[-2]), int(parts[-1])
        elif ln.startswith("origin "):
            origin = np.array([float(x) for x in ln.split()[1:4]], dtype=float)
        elif ln.startswith("delta "):
            deltas[d_idx] = np.array([float(x) for x in ln.split()[1:4]], dtype=float)
            d_idx += 1
        elif ln.startswith("object 3 class array"):
            m = re.search(r"items\s+(\d+)", ln)
            n_tot = int(m.group(1)) if m else nx * ny * nz
            data_start = i + 1
            break

    data_lines = []
    for ln in lines[data_start:]:
        s = ln.strip()
        if not s or s.startswith(("object", "attribute", "component", "#")):
            break
        data_lines.append(s)
    vals = np.fromstring(" ".join(data_lines), sep=" ", dtype=float)
    if len(vals) < nx * ny * nz:
        raise ValueError(f"Short DX data in {dx_path}: {len(vals)} < {nx*ny*nz}")
    grid = vals[: nx * ny * nz].reshape((nx, ny, nz))
    dx, dy, dz = float(deltas[0, 0]), float(deltas[1, 1]), float(deltas[2, 2])
    dv = abs(dx * dy * dz)

    # Bounding sub-box around triad + 5.0 A to keep fast
    all_pts = np.vstack([nz_pt[None, :], triad_pts]) if len(triad_pts) else nz_pt[None, :]
    lo = np.floor((all_pts.min(axis=0) - 5.0 - origin) / np.array([dx, dy, dz])).astype(int)
    hi = np.ceil((all_pts.max(axis=0) + 5.0 - origin) / np.array([dx, dy, dz])).astype(int)
    ix0, iy0, iz0 = np.maximum(lo, 0)
    ix1, iy1, iz1 = np.minimum(hi + 1, np.array([nx, ny, nz]))

    gx = origin[0] + np.arange(ix0, ix1) * dx
    gy = origin[1] + np.arange(iy0, iy1) * dy
    gz = origin[2] + np.arange(iz0, iz1) * dz
    X, Y, Z = np.meshgrid(gx, gy, gz, indexing="ij")
    pts = np.stack([X, Y, Z], axis=-1).reshape(-1, 3)
    sub_g = grid[ix0:ix1, iy0:iy1, iz0:iz1].reshape(-1)

    d_nz = np.linalg.norm(pts - nz_pt, axis=1)
    nwat_4A = float(np.sum(sub_g[d_nz <= 4.0])) * RHO0_WATER * dv

    if len(triad_pts) > 0:
        d_tri = np.min(np.linalg.norm(pts[:, None, :] - triad_pts[None, :, :], axis=2), axis=1)
        gmax_4p5 = float(np.max(sub_g[d_tri <= 4.5])) if np.any(d_tri <= 4.5) else 0.0
    else:
        gmax_4p5 = float("nan")
    return nwat_4A, gmax_4p5


def _run_3drism(
    pdb_path: Path, nz_pt: np.ndarray | None, triad_pts: np.ndarray,
    work_dir: Path, uid: str, closure: str, grdspc: float, tol: float, buf: float,
) -> dict[str, float]:
    if nz_pt is None:
        return {"rism_Nwat_4A_nz": float("nan"), "rism_gO_max_4p5A": float("nan"), "rism_rt_s": float("nan")}
    rdir = work_dir / f"rism_{uid}"
    rdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    (rdir / "leap.in").write_text(f"""source leaprc.protein.ff14SB
mol = loadpdb {pdb_path}
saveamberparm mol mol.prmtop mol.rst7
savepdb mol leap.pdb
quit
""")
    subprocess.run([str(RISM_BIN_DIR / "tleap"), "-f", "leap.in"], cwd=str(rdir), capture_output=True, text=True, check=True)
    xvv = RISM_XVV_KH if closure == "kh" else RISM_XVV_PSE3
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "2"
    cmd = [
        str(RISM_BIN_DIR / "rism3d.snglpnt"),
        "--pdb", "leap.pdb", "--prmtop", "mol.prmtop", "--rst", "mol.rst7",
        "--xvv", str(xvv),
        "--closure", closure,
        "--tolerance", str(tol),
        "--grdspc", f"{grdspc},{grdspc},{grdspc}",
        "--buffer", str(buf),
        "--solvcut", str(buf),
        "--maxstep", "400",
        "--guv", "guv", "--volfmt", "dx",
    ]
    rism_proc = subprocess.run(cmd, cwd=str(rdir), env=env, capture_output=True, text=True)
    dt = time.time() - t0
    if rism_proc.returncode != 0:
        shutil.rmtree(rdir, ignore_errors=True)
        return {"rism_Nwat_4A_nz": float("nan"), "rism_gO_max_4p5A": float("nan"), "rism_rt_s": dt}
    dx_o = rdir / "guv.O.1.dx"
    if not dx_o.exists():
        # Try alternate filename
        cands = list(rdir.glob("guv*O*.dx"))
        dx_o = cands[0] if cands else dx_o
    if dx_o.exists():
        nwat, gmax = _parse_dx_and_integrate(dx_o, nz_pt, triad_pts)
    else:
        nwat, gmax = float("nan"), float("nan")
    shutil.rmtree(rdir, ignore_errors=True)
    return {"rism_Nwat_4A_nz": nwat, "rism_gO_max_4p5A": gmax, "rism_rt_s": dt}


def _worker_stage1a(task: dict[str, Any], work_dir_str: str) -> dict[str, Any]:
    work_dir = Path(work_dir_str)
    prep = _prep_pdb_and_pywick(task, work_dir)
    pdb_p = Path(prep["pdb_path"])
    kv = _run_pykvfinder(pdb_p, prep["center"], prep["nz_pt"], work_dir, task["model_uid"])
    ros = _run_rosetta_buns(task, pdb_p, work_dir)
    out = {
        "model_uid": task["model_uid"],
        "dataset": task["dataset"],
        "control_id": task["control_id"],
        "short_id": task["short_id"],
        "seed_idx": task["seed_idx"],
        "holo_mean_triad_rASA": prep["holo_mean_triad_rASA"],
        "py_polar_intrusion_5p5A": prep["py_polar_intrusion_5p5A"],
        "py_buried_polar_5p5A": prep["py_buried_polar_5p5A"],
        "py_rt_s": prep["py_rt_s"],
        **kv,
        **ros,
    }
    return out


def _worker_rism(task: dict[str, Any], work_dir_str: str, closure: str, grdspc: float, tol: float, buf: float) -> dict[str, Any]:
    work_dir = Path(work_dir_str)
    prep = _prep_pdb_and_pywick(task, work_dir)
    rism = _run_3drism(Path(prep["pdb_path"]), prep["nz_pt"], prep["triad_pts"], work_dir, task["model_uid"], closure, grdspc, tol, buf)
    return {"model_uid": task["model_uid"], **rism}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=REPO_ROOT / "results" / "xval_sota" / "master_benchmark_manifest.json")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_sota")
    ap.add_argument("--workers", type=int, default=40)
    ap.add_argument("--run-rism", action="store_true")
    ap.add_argument("--rism-max-seeds", type=int, default=1)
    ap.add_argument("--rism-closure", default="kh")
    ap.add_argument("--rism-grdspc", type=float, default=0.6)
    ap.add_argument("--rism-tol", type=float, default=1e-3)
    ap.add_argument("--rism-buf", type=float, default=10.0)
    args = ap.parse_args()

    manifest = json.loads(args.manifest.read_text())
    work_dir = Path("<DATA_ROOT>/tmp/p1_xval_work")
    work_dir.mkdir(parents=True, exist_ok=True)

    tasks: list[dict[str, Any]] = []
    rism_tasks: list[dict[str, Any]] = []
    for entry in manifest:
        for si, cif in enumerate(entry["cif_paths"]):
            t = {
                "model_uid": f"{entry['control_id']}__seed{si}",
                "dataset": entry["dataset"],
                "control_id": entry["control_id"],
                "short_id": entry["short_id"],
                "seed_idx": si,
                "cif_path": cif,
                "lys_chain": entry["lys_chain"],
                "lys_idx": entry["lys_idx"],
                "asx_chain": entry["asx_chain"],
                "asx_idx": entry["asx_idx"],
                "glu_chain": entry["glu_chain"],
                "glu_idx": entry["glu_idx"],
            }
            tasks.append(t)
            if si < args.rism_max_seeds:
                rism_tasks.append(t)

    print(f"[P1-1A] Running pyKVFinder + Rosetta BUNS + PyWick on {len(tasks)} models ({args.workers} workers)...", flush=True)
    t0 = time.time()
    per_model: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = [ex.submit(_worker_stage1a, t, str(work_dir)) for t in tasks]
        for f in as_completed(futs):
            r = f.result()
            per_model[r["model_uid"]] = r
    print(f"[P1-1A] Finished in {time.time() - t0:.1f} s", flush=True)

    if args.run_rism:
        print(f"[P1-1C] Running 3D-RISM ({args.rism_closure}, grdspc={args.rism_grdspc}) on {len(rism_tasks)} models...", flush=True)
        t1 = time.time()
        r_workers = min(32, args.workers)
        with ProcessPoolExecutor(max_workers=r_workers) as ex:
            futs = [ex.submit(_worker_rism, t, str(work_dir), args.rism_closure, args.rism_grdspc, args.rism_tol, args.rism_buf) for t in rism_tasks]
            for f in as_completed(futs):
                rr = f.result()
                per_model[rr["model_uid"]].update(rr)
        print(f"[P1-1C] Finished in {time.time() - t1:.1f} s", flush=True)

    rows = sorted(per_model.values(), key=lambda r: (r["dataset"], r["control_id"], r["seed_idx"]))
    for r in rows:
        r.setdefault("rism_Nwat_4A_nz", float("nan"))
        r.setdefault("rism_gO_max_4p5A", float("nan"))
        r.setdefault("rism_rt_s", float("nan"))
        # Simple transparent physical risk score (z-like normalized sum of cavity + BUNS + polar intrusion + RISM)
        kv = float(r.get("kv_vol_6A_nz") or 0.0) / 50.0
        buns = float(r.get("ros_buns_triad_6A") or 0.0) / 3.0
        pol = float(r.get("py_polar_intrusion_5p5A") or 0.0) / 4.0
        rism_v = float(r["rism_Nwat_4A_nz"]) if math.isfinite(float(r["rism_Nwat_4A_nz"])) else 0.0
        r["p1_ens_risk"] = kv + 0.5 * buns + 0.5 * pol + rism_v

    args.out_dir.mkdir(parents=True, exist_ok=True)
    pm_tsv = args.out_dir / "p1_water_per_model.tsv"
    pm_cols = [k for k in rows[0].keys() if k != "model_uid"]
    with pm_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=pm_cols, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if (r[k] is None or (isinstance(r[k], float) and not math.isfinite(r[k]))) else round(r[k], 4) if isinstance(r[k], float) else r[k]) for k in pm_cols})

    # Aggregate per complex
    by_cid: dict[str, list[dict[str, Any]]] = {}
    for r in rows:
        by_cid.setdefault(r["control_id"], []).append(r)

    num_cols = [k for k in pm_cols if k not in ("dataset", "control_id", "short_id", "seed_idx")]
    panel_rows: list[dict[str, Any]] = []
    for entry in manifest:
        cid = entry["control_id"]
        sub = by_cid.get(cid, [])
        if not sub:
            continue
        agg: dict[str, Any] = {
            "dataset": entry["dataset"],
            "control_id": cid,
            "short_id": entry["short_id"],
            "tier": entry["tier"],
            "n_seeds": len(sub),
        }
        for c in num_cols:
            vals = [float(x[c]) for x in sub if x.get(c) is not None and not (isinstance(x[c], float) and not math.isfinite(x[c]))]
            agg[c] = round(float(np.mean(vals)), 4) if vals else ""
        panel_rows.append(agg)

    panel_tsv = args.out_dir / "p1_water_panel.tsv"
    with panel_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)

    print(f"[P1] Wrote {len(rows)} model rows -> {pm_tsv} and {len(panel_rows)} panel rows -> {panel_tsv}")


if __name__ == "__main__":
    main()
