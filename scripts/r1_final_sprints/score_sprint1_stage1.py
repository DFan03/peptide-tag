#!/usr/bin/env python3
"""
Sprint 1 Stage 1 (AF3 / Chai-1 + pKAI / PROPKA3 / pyKVFinder / PyWick / PackStat / 3D-RISM + 5-Point Host-Integrity)
& Stage 2/3 Covalent TI_ASP_4H + apo_open MD Driver.

Strictly enforces:
  - ZERO Rosetta BUNS anywhere (PackStat ONLY)
  - ZERO non-covalent MC micro-MD trajectories (covalent TI_ASP_4H + apo_open ONLY)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
XVAL_OPTA_DIR = REPO_ROOT / "scripts" / "xval_optionA"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
OPTION1_DIR = REPO_ROOT / "scripts" / "option1"
for _p in (str(SCRIPT_DIR), str(XVAL_SOTA_DIR), str(XVAL_OPTA_DIR), str(R2_CAL_DIR), str(OPTION1_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_af3_controls_r2 import parse_mmcif_chains  # noqa: E402
from run_p4_pka_mlip_xval import (  # noqa: E402
    _batch_run_pkai,
    _cif_to_clean_pdb_and_geom,
    _enrich_pka_metrics,
    _run_propka_on_pdb,
)
from score_xval_tier1 import _strict_triad_geom, score_host_cif  # noqa: E402

ROSETTA_BIN = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/rosetta_scripts.mpi.linuxgccrelease"
ROSETTA_DB = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/database"
RISM_BIN_DIR = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/bin")
RISM_XVV_KH = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/dat/rism1d/cSPCE/cSPCE_kh.xvv")
RISM_XVV_PSE3 = Path("<DATA_ROOT>/miniforge3/envs/mtgase_md/dat/rism1d/cSPCE/cSPCE_pse3.xvv")
RHO0_WATER = 0.033329


def _parse_dx_and_integrate(dx_path: Path, nz_pt: np.ndarray, triad_pts: np.ndarray) -> tuple[float, float]:
    import re
    lines = dx_path.read_text().splitlines()
    nx = ny = nz = 0
    origin = np.zeros(3)
    deltas = np.zeros((3, 3))
    d_idx = 0
    data_start = 0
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
            data_start = i + 1
            break
    data_lines = []
    for ln in lines[data_start:]:
        s = ln.strip()
        if not s or s.startswith(("object", "attribute", "component", "#")):
            break
        data_lines.append(s)
    vals = np.fromstring(" ".join(data_lines), sep=" ", dtype=float)
    grid = vals[: nx * ny * nz].reshape((nx, ny, nz))
    dx, dy, dz = float(deltas[0, 0]), float(deltas[1, 1]), float(deltas[2, 2])
    dv = abs(dx * dy * dz)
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
    import shutil
    if nz_pt is None:
        return {"rism_Nwat_4A_nz": float("nan"), "rism_gO_max_4p5A": float("nan"), "rism_rt_s": float("nan")}
    rdir = work_dir / f"rism_{uid}"
    rdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    (rdir / "leap.in").write_text(f"source leaprc.protein.ff14SB\nmol = loadpdb {pdb_path}\nsaveamberparm mol mol.prmtop mol.rst7\nsavepdb mol leap.pdb\nquit\n")
    subprocess.run([str(RISM_BIN_DIR / "tleap"), "-f", "leap.in"], cwd=str(rdir), capture_output=True, text=True, check=True)
    xvv = RISM_XVV_KH if closure == "kh" else RISM_XVV_PSE3
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "2"
    cmd = [
        str(RISM_BIN_DIR / "rism3d.snglpnt"),
        "--pdb", "leap.pdb", "--prmtop", "mol.prmtop", "--rst", "mol.rst7",
        "--xvv", str(xvv), "--closure", closure, "--tolerance", str(tol),
        "--grdspc", f"{grdspc},{grdspc},{grdspc}", "--buffer", str(buf),
        "--solvcut", str(buf), "--maxstep", "400", "--guv", "guv", "--volfmt", "dx",
    ]
    rism_proc = subprocess.run(cmd, cwd=str(rdir), env=env, capture_output=True, text=True)
    dt = time.time() - t0
    if rism_proc.returncode != 0:
        shutil.rmtree(rdir, ignore_errors=True)
        return {"rism_Nwat_4A_nz": float("nan"), "rism_gO_max_4p5A": float("nan"), "rism_rt_s": dt}
    dx_o = rdir / "guv.O.1.dx"
    if not dx_o.exists():
        cands = list(rdir.glob("guv*O*.dx"))
        dx_o = cands[0] if cands else dx_o
    nwat, gmax = _parse_dx_and_integrate(dx_o, nz_pt, triad_pts) if dx_o.exists() else (float("nan"), float("nan"))
    shutil.rmtree(rdir, ignore_errors=True)
    return {"rism_Nwat_4A_nz": nwat, "rism_gO_max_4p5A": gmax, "rism_rt_s": dt}

MPNN_PY = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
PY311_DEPS = "<DATA_ROOT>/peptide_tag/_sota_pydeps_py311"


ROSETTA_IA_XML = """<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="ref15" weights="ref2015"/>
    <ScoreFunction name="ref15_cst" weights="ref2015">
      <Reweight scoretype="coordinate_constraint" weight="1.0"/>
    </ScoreFunction>
  </SCOREFXNS>
  <MOVERS>
    <FastRelax name="relax" scorefxn="ref15_cst" repeats="1" ramp_down_constraints="false"/>
    <InterfaceAnalyzerMover name="ia" scorefxn="ref15" packstat="true" interface_sc="true" pack_input="false" pack_separated="true" interface="A_B" tracer="false"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover="relax"/>
    <Add mover="ia"/>
  </PROTOCOLS>
</ROSETTASCRIPTS>
"""


def run_rosetta_interface_analyzer(pdb_path: Path, work_dir: Path, uid: str) -> dict[str, float]:
    """Run Rosetta FastRelax + InterfaceAnalyzerMover on work CPU (explicitly stripping BUNS/unsat)."""
    t0 = time.time()
    rdir = work_dir / f"ia_{uid}"
    rdir.mkdir(parents=True, exist_ok=True)
    xml_p = rdir / "ia.xml"
    assert "buns" not in ROSETTA_IA_XML.lower() and "unsat" not in ROSETTA_IA_XML.lower()
    xml_p.write_text(ROSETTA_IA_XML)
    sc_p = rdir / "score.sc"
    cmd = [
        ROSETTA_BIN,
        "-database", ROSETTA_DB,
        "-s", str(pdb_path),
        "-parser:protocol", str(xml_p),
        "-relax:constrain_relax_to_start_coords",
        "-relax:coord_constrain_sidechains", "false",
        "-nstruct", "1",
        "-out:file:scorefile", str(sc_p),
        "-ignore_unrecognized_res",
        "-packstat::oversample", "100",
        "-constant_seed",
        "-jran", "12345",
        "-mute", "all",
        "-overwrite",
    ]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    subprocess.run(cmd, cwd=str(rdir), env=env, capture_output=True, text=True)
    out: dict[str, float] = {
        "ros_packstat": float("nan"),
        "ros_sc_value": float("nan"),
        "ros_dG_separated": float("nan"),
        "ros_dG_sep_dSASAx100": float("nan"),
        "ros_dSASA_int": float("nan"),
        "ros_dSASA_hphobic": float("nan"),
        "ros_dSASA_hphobic_frac": float("nan"),
        "ros_hbonds_int": float("nan"),
        "ia_rt_s": time.time() - t0,
    }
    if sc_p.exists():
        lines = [ln for ln in sc_p.read_text().splitlines() if ln.startswith("SCORE:")]
        if len(lines) >= 2:
            row = {
                k: v for k, v in zip(lines[0].split(), lines[-1].split())
                if "buns" not in k.lower() and "unsat" not in k.lower()
            }
            for src_k, dst_k in (
                ("packstat", "ros_packstat"),
                ("sc_value", "ros_sc_value"),
                ("dG_separated", "ros_dG_separated"),
                ("dG_separated/dSASAx100", "ros_dG_sep_dSASAx100"),
                ("dSASA_int", "ros_dSASA_int"),
                ("dSASA_hphobic", "ros_dSASA_hphobic"),
                ("hbonds_int", "ros_hbonds_int"),
            ):
                if src_k in row:
                    out[dst_k] = float(row[src_k])
            if math.isfinite(out["ros_dSASA_int"]) and out["ros_dSASA_int"] > 0 and math.isfinite(out["ros_dSASA_hphobic"]):
                out["ros_dSASA_hphobic_frac"] = out["ros_dSASA_hphobic"] / out["ros_dSASA_int"]
    return out


def compute_dh150_interface_elec(
    pdb_path: Path,
    triad_exclude: set[tuple[str, int]] | None = None,
) -> float:
    """Compute 150 mM aqueous (eps=78.5) Debye-Huckel interface energy (kcal/mol) excluding catalytic triad."""
    import Bio.PDB
    kappa = 1.0 / 7.85  # 150 mM NaCl Debye length ~ 7.85 A
    eps_eff = 78.5
    coulomb_k = 332.0637 / eps_eff
    excl = triad_exclude or set()
    charges_map = {
        ("LYS", "NZ"): 1.0,
        ("ARG", "NH1"): 0.5, ("ARG", "NH2"): 0.5,
        ("ASP", "OD1"): -0.5, ("ASP", "OD2"): -0.5,
        ("GLU", "OE1"): -0.5, ("GLU", "OE2"): -0.5,
    }
    model = Bio.PDB.PDBParser(QUIET=True).get_structure("dh", str(pdb_path))[0]
    pts_a, q_a, pts_b, q_b = [], [], [], []
    for ch in model:
        for res in ch:
            if (ch.id, int(res.id[1])) in excl:
                continue
            rn = res.get_resname().strip().upper()
            for at in res:
                q = charges_map.get((rn, at.get_name().strip().upper()))
                if q is None:
                    continue
                xyz = np.asarray(at.get_coord(), dtype=float)
                if ch.id == "A":
                    pts_a.append(xyz); q_a.append(q)
                elif ch.id == "B":
                    pts_b.append(xyz); q_b.append(q)
    if not pts_a or not pts_b:
        return 0.0
    pa = np.asarray(pts_a, dtype=float)
    pb = np.asarray(pts_b, dtype=float)
    qa = np.asarray(q_a, dtype=float)
    qb = np.asarray(q_b, dtype=float)
    dist = np.maximum(np.linalg.norm(pa[:, None, :] - pb[None, :, :], axis=2), 2.5)
    e_ij = coulomb_k * (qa[:, None] * qb[None, :]) * np.exp(-kappa * dist) / dist
    return float(np.sum(e_ij))


def compute_static_y66_d13_min_o(cs: dict[str, Any], asx_pos: tuple[str, int], oxy_pos: tuple[str, int] = ("A", 66)) -> float:
    """Compute min(||Y66.OH - D13.OD1||, ||Y66.OH - D13.OD2||) on static AF3 CIF."""
    try:
        y_rs = cs.get(oxy_pos[0], [])
        d_rs = cs.get(asx_pos[0], [])
        y_res = y_rs[int(oxy_pos[1]) - 1]
        d_res = d_rs[int(asx_pos[1]) - 1]
        y_oh = np.asarray(y_res["atoms"]["OH"][0], dtype=float)
        dists = [
            float(np.linalg.norm(y_oh - np.asarray(d_res["atoms"][on][0], dtype=float)))
            for on in ("OD1", "OD2") if on in d_res["atoms"]
        ]
        return min(dists) if dists else float("nan")
    except Exception:
        return float("nan")


def run_pykvfinder_and_pywick_subproc(
    cif_path: Path,
    lys_chain: str, lys_idx: int,
    asx_chain: str, asx_idx: int,
    glu_chain: str, glu_idx: int,
    work_dir: Path,
    uid: str,
) -> dict[str, Any]:
    """Run pyKVFinder + PyWick (polar intrusion & triad rASA) via mpnn+py311 env on CPU."""
    helper = r"""
import json, sys, time
import Bio.PDB
from Bio.PDB.SASA import ShrakeRupley
import numpy as np
import pyKVFinder

MAX_ASA = {
    "ALA": 129.0, "ARG": 274.0, "ASN": 195.0, "ASP": 193.0, "CYS": 167.0,
    "GLN": 225.0, "GLU": 223.0, "GLY": 104.0, "HIS": 224.0, "ILE": 197.0,
    "LEU": 201.0, "LYS": 236.0, "MET": 224.0, "PHE": 240.0, "PRO": 159.0,
    "SER": 155.0, "THR": 172.0, "TRP": 285.0, "TYR": 263.0, "VAL": 174.0,
}
POLAR_SC_RES = {"SER", "THR", "TYR", "ASN", "GLN", "HIS", "ASP", "GLU", "LYS", "ARG"}
BB_ATOMS = {"N", "CA", "C", "O", "OXT"}

cfg = json.loads(sys.stdin.read())
t0 = time.time()
parser = Bio.PDB.MMCIFParser(QUIET=True)
model = parser.get_structure("x", cfg["cif_path"])[0]
pdb_path = cfg["pdb_path"]
io = Bio.PDB.PDBIO()
io.set_structure(model)
io.save(pdb_path)

sr = ShrakeRupley()
sr.compute(model, level="R")
triad_keys = {(cfg["lys_chain"], int(cfg["lys_idx"])), (cfg["asx_chain"], int(cfg["asx_idx"])), (cfg["glu_chain"], int(cfg["glu_idx"]))}
triad_pts, triad_rasas = [], []
nz_pt = cg_pt = None
for ch in model:
    cid = ch.id
    for res in ch:
        rnum = int(res.id[1])
        rn = res.get_resname().strip().upper()
        if (cid, rnum) in triad_keys:
            triad_rasas.append(float(getattr(res, "sasa", 0.0)) / MAX_ASA.get(rn, 200.0))
            for an in ("NZ", "CG", "OE1", "OE2", "OD1", "OD2", "ND2", "NE2"):
                if an in res:
                    triad_pts.append(np.asarray(res[an].get_coord(), dtype=float))
            if (cid, rnum) == (cfg["lys_chain"], int(cfg["lys_idx"])) and "NZ" in res:
                nz_pt = np.asarray(res["NZ"].get_coord(), dtype=float)
            if (cid, rnum) == (cfg["asx_chain"], int(cfg["asx_idx"])) and "CG" in res:
                cg_pt = np.asarray(res["CG"].get_coord(), dtype=float)

n_polar_all = 0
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

center = np.mean(triad_pts, axis=0) if triad_pts else np.zeros(3)
box_toml = cfg["box_toml"]
open(box_toml, "w").write(
    f"[box]\n"
    f"p1 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
    f"p2 = [{center[0]+10:.3f}, {center[1]-10:.3f}, {center[2]-10:.3f}]\n"
    f"p3 = [{center[0]-10:.3f}, {center[1]+10:.3f}, {center[2]-10:.3f}]\n"
    f"p4 = [{center[0]-10:.3f}, {center[1]-10:.3f}, {center[2]+10:.3f}]\n"
)
step = 0.6
res = pyKVFinder.run_workflow(pdb_path, box=box_toml, step=step, probe_in=1.4, probe_out=4.0, volume_cutoff=5.0, include_depth=True, nthreads=1, verbose=False)
kv_vol_6A, kv_surf_open = 0.0, 0.0
if res is not None and res.ncav > 0 and nz_pt is not None:
    atomic = pyKVFinder.read_pdb(pdb_path)
    verts_raw = pyKVFinder.get_vertices_from_file(box_toml, atomic, step=step, probe_out=4.0)
    v = np.asarray(verts_raw[0], dtype=float) if isinstance(verts_raw, tuple) else np.asarray(verts_raw, dtype=float)
    idx = np.argwhere(res.cavities >= 2)
    if len(idx) > 0:
        vx = (v[1] - v[0]) / np.linalg.norm(v[1] - v[0])
        vy = (v[2] - v[0]) / np.linalg.norm(v[2] - v[0])
        vz = (v[3] - v[0]) / np.linalg.norm(v[3] - v[0])
        pts_w = v[0] + idx[:, 0:1] * step * vx + idx[:, 1:2] * step * vy + idx[:, 2:3] * step * vz
        mask6 = np.linalg.norm(pts_w - nz_pt, axis=1) <= 6.0
        kv_vol_6A = float(np.sum(mask6)) * (step ** 3)
        depths_cav = res.depths[res.cavities >= 2]
        kv_surf_open = float(np.mean(depths_cav[mask6] <= 1.2)) if np.any(mask6) else 0.0

print(json.dumps({
    "pdb_path": pdb_path,
    "holo_mean_triad_rASA": float(np.mean(triad_rasas)) if triad_rasas else float("nan"),
    "py_polar_intrusion_5p5A": float(n_polar_all),
    "kv_vol_6A_nz": kv_vol_6A,
    "kv_surf_open_6A": kv_surf_open,
    "nz_pt": nz_pt.tolist() if nz_pt is not None else None,
    "triad_pts": [p.tolist() for p in triad_pts],
    "rt_s": time.time() - t0,
}))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    env["PYTHONPATH"] = PY311_DEPS
    payload = {
        "cif_path": str(cif_path),
        "pdb_path": str(work_dir / f"{uid}.pdb"),
        "box_toml": str(work_dir / f"{uid}_box.toml"),
        "lys_chain": lys_chain, "lys_idx": lys_idx,
        "asx_chain": asx_chain, "asx_idx": asx_idx,
        "glu_chain": glu_chain, "glu_idx": glu_idx,
    }
    proc = subprocess.run([MPNN_PY, "-c", helper], input=json.dumps(payload), text=True, capture_output=True, env=env, check=True)
    return json.loads(proc.stdout)


def score_single_holo_cif(
    cif_path: Path,
    uid: str,
    lys_pos: tuple[str, int] = ("A", 95),
    asx_pos: tuple[str, int] = ("B", 13),
    glu_pos: tuple[str, int] = ("A", 87),
    run_rism: bool = True,
    run_packstat: bool = True,
    is_hairpin: bool = True,
    acid_type: str = "GLU",
) -> dict[str, Any]:
    """Score a single holo CIF with catalytic triad, pKAI, PROPKA3, pyKVFinder, PyWick, PackStat, and 3D-RISM."""
    cs = parse_mmcif_chains(cif_path)
    tri_geom = _strict_triad_geom(cs, list(lys_pos), list(asx_pos), list(glu_pos))

    Path("<DATA_ROOT>/tmp").mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f"s1_sc_{uid}_{os.getpid()}_", dir="<DATA_ROOT>/tmp") as td_str:
        td = Path(td_str)
        pdb_path = td / f"{uid}.pdb"
        p4_geom = _cif_to_clean_pdb_and_geom(
            str(cif_path), pdb_path,
            lys_pos[0], lys_pos[1],
            asx_pos[0], asx_pos[1],
            glu_pos[0], glu_pos[1],
        )
        pk_map = _run_propka_on_pdb(pdb_path)
        pk_res = _batch_run_pkai([{
            "model_uid": uid,
            "pdb_path": str(pdb_path),
            "lys_chain": lys_pos[0], "lys_idx": lys_pos[1],
            "asx_chain": asx_pos[0], "asx_idx": asx_pos[1],
            "glu_chain": glu_pos[0], "glu_idx": glu_pos[1],
        }], workers=1)[uid]

        p4_row = {
            **p4_geom,
            "propka_pka_lys": pk_map.get((lys_pos[0], lys_pos[1]), float("nan")),
            "propka_pka_acid": pk_map.get((glu_pos[0], glu_pos[1]), float("nan")),
            "propka_pka_asx": pk_map.get((asx_pos[0], asx_pos[1]), float("nan")),
            **pk_res,
        }
        _enrich_pka_metrics(p4_row, "propka")
        _enrich_pka_metrics(p4_row, "pkai")

        kv_py = run_pykvfinder_and_pywick_subproc(
            cif_path,
            lys_pos[0], lys_pos[1],
            asx_pos[0], asx_pos[1],
            glu_pos[0], glu_pos[1],
            td, uid,
        )
        pack_res = run_rosetta_interface_analyzer(pdb_path, td, uid) if run_packstat else {
            "ros_packstat": float("nan"), "ros_sc_value": float("nan"),
            "ros_dG_separated": float("nan"), "ros_dG_sep_dSASAx100": float("nan"),
            "ros_dSASA_int": float("nan"), "ros_dSASA_hphobic": float("nan"),
            "ros_dSASA_hphobic_frac": float("nan"), "ros_hbonds_int": float("nan"),
        }
        triad_excl = {(lys_pos[0], int(lys_pos[1])), (asx_pos[0], int(asx_pos[1])), (glu_pos[0], int(glu_pos[1]))}
        dh_elec = compute_dh150_interface_elec(pdb_path, triad_exclude=triad_excl)
        static_y66_min_o = compute_static_y66_d13_min_o(cs, asx_pos, ("A", 66)) if is_hairpin else float("nan")
        if run_rism and kv_py["nz_pt"] is not None:
            rism_res = _run_3drism(
                pdb_path,
                np.asarray(kv_py["nz_pt"], dtype=float),
                np.asarray(kv_py["triad_pts"], dtype=float),
                td, uid, "kh", 0.6, 1e-3, 10.0,
            )
        else:
            rism_res = {"rism_Nwat_4A_nz": float("nan"), "rism_gO_max_4p5A": float("nan")}

    from sprint2_utils import check_stage1_pka_chemistry_gate

    d_nz_cg = float(tri_geom["d_nz_cg_A"])
    d_nc = float(tri_geom["tag_d_nc_A"])
    triad_ok = math.isfinite(d_nz_cg) and d_nz_cg <= 4.0 and (not is_hairpin or (math.isfinite(d_nc) and d_nc <= 7.0))
    pka_ok, _ = check_stage1_pka_chemistry_gate(
        acid_type=acid_type,
        cat_competent=int(p4_row["cat_competent"]),
        d_nz_cg_A=d_nz_cg,
        propka_pka_acid=float(p4_row["propka_pka_acid"]),
        propka_dG_pH74_gated=float(p4_row["propka_dG_pH74_gated"]),
        pkai_pka_acid=float(p4_row["pkai_pka_acid"]),
        pkai_plus_dG_pH74_gated=float(p4_row.get("pkai_plus_dG_pH74_gated", float("nan"))),
    )
    water_ok = (
        float(kv_py["kv_vol_6A_nz"]) <= 2.42
        and float(kv_py["kv_surf_open_6A"]) <= 0.333
        and float(kv_py["py_polar_intrusion_5p5A"]) <= 2.0
        and float(kv_py["holo_mean_triad_rASA"]) <= 0.0498
        and (not run_rism or (math.isfinite(float(rism_res["rism_Nwat_4A_nz"])) and float(rism_res["rism_Nwat_4A_nz"]) <= 0.580))
    )
    dg_sasa_max = -3.10 if is_hairpin else -3.00
    dg_sep_ok = is_hairpin or (math.isfinite(float(pack_res["ros_dG_separated"])) and float(pack_res["ros_dG_separated"]) <= -50.0)
    packing_ok = (not run_packstat) or (
        math.isfinite(float(pack_res["ros_packstat"])) and float(pack_res["ros_packstat"]) >= 0.62
        and math.isfinite(float(pack_res["ros_sc_value"])) and float(pack_res["ros_sc_value"]) >= 0.74
        and math.isfinite(float(pack_res["ros_dG_sep_dSASAx100"])) and float(pack_res["ros_dG_sep_dSASAx100"]) <= dg_sasa_max
        and dg_sep_ok
        and math.isfinite(float(pack_res["ros_dSASA_hphobic_frac"])) and float(pack_res["ros_dSASA_hphobic_frac"]) >= 0.48
        and math.isfinite(dh_elec) and dh_elec < 0.0
    )
    out = {
        "uid": uid,
        "cif_path": str(cif_path),
        **tri_geom,
        "cat_competent": p4_row["cat_competent"],
        "pkai_pka_acid": round(float(p4_row["pkai_pka_acid"]), 4),
        "propka_pka_acid": round(float(p4_row["propka_pka_acid"]), 4),
        "propka_dG_pH74_gated": round(float(p4_row["propka_dG_pH74_gated"]), 4),
        "kv_vol_6A_nz": round(float(kv_py["kv_vol_6A_nz"]), 4),
        "kv_surf_open_6A": round(float(kv_py["kv_surf_open_6A"]), 4),
        "py_polar_intrusion_5p5A": float(kv_py["py_polar_intrusion_5p5A"]),
        "holo_mean_triad_rASA": round(float(kv_py["holo_mean_triad_rASA"]), 4),
        "static_d_y66_d13_minO_A": round(static_y66_min_o, 4) if math.isfinite(static_y66_min_o) else float("nan"),
        "ros_packstat": round(float(pack_res["ros_packstat"]), 4) if math.isfinite(float(pack_res["ros_packstat"])) else float("nan"),
        "ros_sc_value": round(float(pack_res["ros_sc_value"]), 4) if math.isfinite(float(pack_res["ros_sc_value"])) else float("nan"),
        "ros_dG_separated": round(float(pack_res["ros_dG_separated"]), 3) if math.isfinite(float(pack_res["ros_dG_separated"])) else float("nan"),
        "ros_dG_sep_dSASAx100": round(float(pack_res["ros_dG_sep_dSASAx100"]), 4) if math.isfinite(float(pack_res["ros_dG_sep_dSASAx100"])) else float("nan"),
        "ros_dSASA_int": round(float(pack_res["ros_dSASA_int"]), 2) if math.isfinite(float(pack_res["ros_dSASA_int"])) else float("nan"),
        "ros_dSASA_hphobic_frac": round(float(pack_res["ros_dSASA_hphobic_frac"]), 4) if math.isfinite(float(pack_res["ros_dSASA_hphobic_frac"])) else float("nan"),
        "dh150_interface_elec_kcal": round(dh_elec, 4),
        "rism_Nwat_4A_nz": round(float(rism_res["rism_Nwat_4A_nz"]), 4) if math.isfinite(float(rism_res["rism_Nwat_4A_nz"])) else float("nan"),
        "cat_pass": int(triad_ok and pka_ok and water_ok and packing_ok),
    }
    assert not any("buns" in k.lower() or "unsat" in k.lower() for k in out)
    return out


def evaluate_af3_dir_metrics(pred_job_dir: Path) -> dict[str, Any] | None:
    """Summarize all AF3 models in `pred_job_dir` (best by ranking_score + mean/SD of ipSAE, ranking, pTM, ipTM)."""
    cifs = sorted(pred_job_dir.glob("seed-*_sample-*/*_model.cif"))
    if not cifs:
        return None
    r2_dir = str(REPO_ROOT / "scripts" / "r2_calibration")
    if r2_dir not in sys.path:
        sys.path.insert(0, r2_dir)
    from run_af3_controls_r2 import compute_dunbrack_ipsae_directional, compute_pinc

    per_model: list[dict[str, Any]] = []
    for cif in cifs:
        stem = cif.name[: -len("_model.cif")]
        sum_j = cif.with_name(f"{stem}_summary_confidences.json")
        conf_j = cif.with_name(f"{stem}_confidences.json")
        r_score = float("nan")
        ptm = float("nan")
        iptm = float("nan")
        if sum_j.exists():
            sd = json.loads(sum_j.read_text())
            r_score = float(sd.get("ranking_score", float("nan")))
            ptm = float(sd.get("ptm", float("nan")))
            iptm = float(sd.get("iptm", float("nan"))) if sd.get("iptm") is not None else float("nan")
        ipsae = float("nan")
        ip_c2t = float("nan")
        ip_c2t_d2 = float("nan")
        ip_t2c = float("nan")
        ip_min = float("nan")
        pinc = float("nan")
        if conf_j.exists():
            cd = json.loads(conf_j.read_text())
            pae = cd.get("pae")
            tids = cd.get("token_chain_ids")
            if pae is not None and tids is not None and len(set(tids)) >= 2:
                d_ip = compute_dunbrack_ipsae_directional(np.asarray(pae, dtype=np.float64), list(tids))
                ip_c2t = float(d_ip["ipsae_C2T"])
                ip_c2t_d2 = float(d_ip.get("ipsae2_C2T", float("nan")))
                ip_t2c = float(d_ip["ipsae_T2C"])
                ip_min = float(d_ip["ipsae_min"])
                ipsae = float(d_ip["ipsae_max"])
                pinc = float(compute_pinc(conf_j, cif))
        seed_tag = cif.parent.name.split("_sample-", 1)[0]
        per_model.append({
            "cif": cif,
            "seed": seed_tag,
            "ranking_score": r_score,
            "ptm": ptm,
            "iptm": iptm,
            "ipsae": ipsae,
            "ipsae_C2T": ip_c2t,
            "ipsae2_C2T": ip_c2t_d2,
            "ipsae_T2C": ip_t2c,
            "ipsae_min": ip_min,
            "pinc": pinc,
        })

    def _stats(key: str) -> tuple[float, float]:
        vals = [m[key] for m in per_model if math.isfinite(m[key])]
        if not vals:
            return float("nan"), float("nan")
        arr = np.asarray(vals, dtype=np.float64)
        return round(float(np.mean(arr)), 4), round(float(np.std(arr)), 4)

    best_m = max(
        per_model,
        key=lambda m: m["ranking_score"] if math.isfinite(m["ranking_score"]) else -999.0,
    )
    r_mean, r_sd = _stats("ranking_score")
    p_mean, p_sd = _stats("ptm")
    i_mean, i_sd = _stats("iptm")
    ip_mean, ip_sd = _stats("ipsae")
    c2t_mean, _ = _stats("ipsae_C2T")
    c2t2_mean, _ = _stats("ipsae2_C2T")
    t2c_mean, _ = _stats("ipsae_T2C")
    min_mean, _ = _stats("ipsae_min")
    pinc_mean, _ = _stats("pinc")
    by_seed: dict[str, list[float]] = {}
    for m in per_model:
        if math.isfinite(m["ipsae"]):
            by_seed.setdefault(m["seed"], []).append(m["ipsae"])
    seed_means = [float(np.mean(v)) for v in by_seed.values() if v]
    seed_sd = round(float(np.std(seed_means, ddof=1)), 4) if len(seed_means) >= 2 else 0.0
    all_ipsae = [m["ipsae"] for m in per_model if math.isfinite(m["ipsae"])]
    all_iptm = [m["iptm"] for m in per_model if math.isfinite(m["iptm"])]
    return {
        "best_cif": best_m["cif"],
        "n_models": len(cifs),
        "best_ranking_score": round(best_m["ranking_score"], 4) if math.isfinite(best_m["ranking_score"]) else float("nan"),
        "ranking_score_mean": r_mean,
        "ranking_score_sd": r_sd,
        "best_ptm": round(best_m["ptm"], 4) if math.isfinite(best_m["ptm"]) else float("nan"),
        "ptm_mean": p_mean,
        "ptm_sd": p_sd,
        "best_iptm": round(best_m["iptm"], 4) if math.isfinite(best_m["iptm"]) else float("nan"),
        "iptm_mean": i_mean,
        "iptm_sd": i_sd,
        "best_ipsae": round(best_m["ipsae"], 4) if math.isfinite(best_m["ipsae"]) else float("nan"),
        "ipsae_mean": ip_mean,
        "ipsae_sd": ip_sd,
        "model_sd": ip_sd,
        "seed_sd": seed_sd,
        "ipsae_C2T_mean": c2t_mean,
        "ipsae2_C2T_mean": c2t2_mean,
        "ipsae_T2C_mean": t2c_mean,
        "ipsae_min_mean": min_mean,
        "ipsae_min_best": round(best_m["ipsae_min"], 4) if math.isfinite(best_m["ipsae_min"]) else float("nan"),
        "ipsae_max_mean": ip_mean,
        "ipsae_max_best": round(best_m["ipsae"], 4) if math.isfinite(best_m["ipsae"]) else float("nan"),
        "ipsae_max_all": round(float(max(all_ipsae)), 4) if all_ipsae else float("nan"),
        "iptm_max_all": round(float(max(all_iptm)), 4) if all_iptm else float("nan"),
        "pinc_mean": pinc_mean,
    }


def passes_stage1a_shortlist_gate(
    holo_row: dict[str, Any],
    guard_row: dict[str, Any] | None = None,
    require_guard: bool = False,
) -> bool:
    """Shared Stage 1A -> Stage 2 shortlist gate (catalytic, ipSAE >= 0.60, apo2x < 0.30/0.25, exit_cone, Track B guard)."""
    if int(holo_row.get("cat_pass", 0)) != 1:
        return False
    holo_ipsae = float(holo_row.get("holo_ipsae_best", float("nan")))
    if not (math.isfinite(holo_ipsae) and holo_ipsae >= 0.60):
        return False
    apo2x_ipsae = float(holo_row.get("apo2x_ipsae_max_all", holo_row.get("apo2x_ipsae_best", holo_row.get("apo2x_ipsae_max", float("nan")))))
    apo2x_iptm = float(holo_row.get("apo2x_iptm_max_all", holo_row.get("apo2x_iptm_best", holo_row.get("apo2x_iptm_max", float("nan")))))
    if not math.isfinite(apo2x_ipsae) or apo2x_ipsae >= 0.30:
        return False
    if not math.isfinite(apo2x_iptm) or apo2x_iptm >= 0.58:
        return False
    if not bool(int(holo_row.get("exit_cone_pass", 1))):
        return False
    scr_ipsae_mean = float(holo_row.get("scr_v2_ipsae_mean", holo_row.get("scr_v2_ipsae_max", float("nan"))))
    scr_ipsae_best = float(holo_row.get("scr_v2_ipsae_max_all", holo_row.get("scr_v2_ipsae_best", holo_row.get("scr_v2_ipsae_max", float("nan")))))
    if not math.isfinite(scr_ipsae_mean) or scr_ipsae_mean >= 0.30:
        return False
    if not math.isfinite(scr_ipsae_best) or scr_ipsae_best >= 0.50:
        return False
    if require_guard:
        if guard_row is None:
            return False
        g_ipsae = float(guard_row.get("holo_ipsae_best", float("nan")))
        if not (
            float(guard_row.get("d_nz_cg_A", 99.0)) <= 4.0
            and int(guard_row.get("cat_competent", 0)) == 1
            and math.isfinite(g_ipsae)
            and g_ipsae >= 0.60
        ):
            return False
    return True


def _score_stage1a_job_worker(job: dict[str, Any], pred_dir_str: str) -> dict[str, Any] | None:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    pred_dir = Path(pred_dir_str)
    jid = job["job_id"]
    cid = job["catcher_id"]
    af3_holo = evaluate_af3_dir_metrics(pred_dir / jid)
    if af3_holo is None:
        return None
    sc = score_single_holo_cif(af3_holo["best_cif"], jid, run_rism=True, run_packstat=True, is_hairpin=True)
    sc["catcher_id"] = cid
    sc["tag_id"] = job.get("tag_id", "")
    sc["n_models"] = af3_holo["n_models"]
    sc["holo_ipsae_best"] = af3_holo["best_ipsae"]
    sc["holo_ipsae_mean"] = af3_holo["ipsae_mean"]
    sc["holo_ipsae_sd"] = af3_holo["ipsae_sd"]
    sc["holo_ranking_best"] = af3_holo["best_ranking_score"]
    sc["holo_ranking_mean"] = af3_holo["ranking_score_mean"]
    sc["holo_ranking_sd"] = af3_holo["ranking_score_sd"]

    # <0.01 s CPU geometric exit-cone filter
    s1_dir = str(REPO_ROOT / "scripts" / "r1_final_sprints")
    if s1_dir not in sys.path:
        sys.path.insert(0, s1_dir)
    from build_sprint3_diversity import score_exit_cone
    cone = score_exit_cone(af3_holo["best_cif"], catcher_chain="A", tag_chain="B")
    sc["exit_cone_pass"] = int(bool(cone["exit_cone_pass"]))
    sc["catcher_exit_angle_deg"] = cone["catcher_exit_angle_deg"]

    # apo1x pTM & apo2x domain-swap gate
    af3_apo1x = evaluate_af3_dir_metrics(pred_dir / f"{cid}__apo1x")
    sc["apo1x_ptm_best"] = af3_apo1x["best_ptm"] if af3_apo1x else float("nan")
    sc["apo1x_ptm_mean"] = af3_apo1x["ptm_mean"] if af3_apo1x else float("nan")

    af3_apo2x = evaluate_af3_dir_metrics(pred_dir / f"{cid}__apo2x")
    sc["apo2x_ipsae_best"] = af3_apo2x["best_ipsae"] if af3_apo2x else float("nan")
    sc["apo2x_iptm_best"] = af3_apo2x["best_iptm"] if af3_apo2x else float("nan")
    sc["apo2x_iptm_mean"] = af3_apo2x["iptm_mean"] if af3_apo2x else float("nan")
    sc["apo2x_ipsae_max"] = sc["apo2x_ipsae_best"]
    sc["apo2x_iptm_max"] = sc["apo2x_iptm_best"]

    # tag_scr_v2 (+ MycTag / SpyTag003 if folded) selectivity decoys
    af3_scr = evaluate_af3_dir_metrics(pred_dir / f"{cid}__sel_tag_scr_v2")
    sc["scr_v2_ipsae_mean"] = af3_scr["ipsae_mean"] if af3_scr else float("nan")
    sc["scr_v2_ipsae_best"] = af3_scr["best_ipsae"] if af3_scr else float("nan")
    sc["scr_v2_ipsae_max"] = sc["scr_v2_ipsae_best"]
    af3_myc = evaluate_af3_dir_metrics(pred_dir / f"{cid}__sel_MycTag")
    sc["myc_ipsae_mean"] = af3_myc["ipsae_mean"] if af3_myc else float("nan")
    af3_spy = evaluate_af3_dir_metrics(pred_dir / f"{cid}__sel_SpyTag003")
    sc["spy003_ipsae_mean"] = af3_spy["ipsae_mean"] if af3_spy else float("nan")
    sc["stage1a_shortlist_pass"] = int(passes_stage1a_shortlist_gate(sc))
    return sc


def score_stage1a_outputs(out_root: Path, workers: int = 24) -> Path:
    """Score Stage 1A AF3 holo + apo1x + apo2x + selectivity + exit-cone predictions (parallelized across CPU workers)."""
    s1a_root = out_root / "stage1a_af3"
    jobs = json.loads((s1a_root / "stage1a_af3_jobs.json").read_text())
    pred_dir = s1a_root / "preds"
    holo_jobs = [j for j in jobs if j["eval_mode"] == "holo"]
    rows: list[dict[str, Any]] = []
    if workers <= 1 or len(holo_jobs) <= 1:
        for j in holo_jobs:
            sc = _score_stage1a_job_worker(j, str(pred_dir))
            if sc is not None:
                rows.append(sc)
    else:
        indexed_rows: dict[int, dict[str, Any]] = {}
        with ProcessPoolExecutor(max_workers=min(int(workers), len(holo_jobs))) as ex:
            futs = {ex.submit(_score_stage1a_job_worker, j, str(pred_dir)): idx for idx, j in enumerate(holo_jobs)}
            for fut in as_completed(futs):
                idx = futs[fut]
                sc = fut.result()
                if sc is not None:
                    indexed_rows[idx] = sc
        rows = [indexed_rows[i] for i in sorted(indexed_rows)]
    out_tsv = out_root / "sprint1_stage1a_summary.tsv"
    assert rows, f"No Stage 1A AF3 predictions found under {pred_dir}; refusing to write empty summary or .done sentinel"
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    # Emit stage2_shortlist.json from full Stage 1A gate (cat_pass + ipSAE>=0.60 + apo2x + scr_v2 + exit_cone)
    shortlist = []
    for r in rows:
        if not passes_stage1a_shortlist_gate(r):
            continue
        cid = r["catcher_id"]
        tid = r["tag_id"]
        apo_cands = sorted((pred_dir / f"{cid}__apo1x").glob("seed-*_sample-*/*_model.cif"))
        apo_cif = str(apo_cands[0]) if apo_cands else str(out_root / "inputs" / cid / f"{cid}_apo.cif")
        shortlist.append({"catcher_id": cid, "tag_id": tid, "holo_cif": r["cif_path"], "apo_cif": apo_cif})
    (out_root / "stage2_shortlist.json").write_text(json.dumps(shortlist, indent=2) + "\n")
    (out_root / ".done_sprint1_stage1a_cpu_score").write_text(f"DONE rows={len(rows)} shortlist={len(shortlist)}\n")
    return out_tsv


def _score_stage1b_job_worker(job: dict[str, Any], pred_dir_str: str) -> list[dict[str, Any]]:
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    jid = job["job_id"]
    cifs = sorted((Path(pred_dir_str) / jid).glob("seed-*_sample-*/*_model.cif"))
    if not cifs:
        return []
    ref_cache: dict[str, Any] = {}
    out_rows: list[dict[str, Any]] = []
    for cif in cifs:
        conf = cif.with_name(cif.name.replace("_model.cif", "_confidences.json"))
        cs = parse_mmcif_chains(cif)
        tri = _strict_triad_geom(cs, job["lys"], job["asx"], job["glu"])
        hm = score_host_cif(
            cif,
            ref_pdb=job["ref_pdb"],
            host_chain="B",
            catcher_chain="A",
            tag_range_b=tuple(job["tag_range_b"]),
            linker_pad=tuple(job["linker_pad"]),
            is_terminal=bool(job["is_terminal"]),
            is_fc_dimer=bool(job["is_fc_dimer"]),
            conf_json=conf if conf.exists() else None,
            ref_cache=ref_cache,
        )
        out_rows.append({
            "job_id": jid,
            "catcher_id": job["catcher_id"],
            "tag_id": job["tag_id"],
            "eval_mode": job["eval_mode"],
            "model": cif.parent.name,
            **tri,
            **hm,
        })
    return out_rows


def score_stage1b_outputs(out_root: Path, workers: int = 24) -> Path:
    """Score Stage 1B multi-host AF3 predictions with 5-point host-integrity validator."""
    s1b_root = out_root / "stage1b_af3"
    jobs = json.loads((s1b_root / "stage1b_af3_jobs.json").read_text())
    pred_dir = s1b_root / "preds"
    rows: list[dict[str, Any]] = []
    if workers <= 1 or len(jobs) <= 1:
        for j in jobs:
            rows.extend(_score_stage1b_job_worker(j, str(pred_dir)))
    else:
        indexed_rows: dict[int, list[dict[str, Any]]] = {}
        with ProcessPoolExecutor(max_workers=min(int(workers), len(jobs))) as ex:
            futs = {ex.submit(_score_stage1b_job_worker, j, str(pred_dir)): idx for idx, j in enumerate(jobs)}
            for fut in as_completed(futs):
                idx = futs[fut]
                indexed_rows[idx] = fut.result()
        for idx in sorted(indexed_rows):
            rows.extend(indexed_rows[idx])
    out_tsv = out_root / "sprint1_stage1b_host_summary.tsv"
    assert rows, f"No Stage 1B AF3 predictions found under {pred_dir}; refusing to write empty summary or .done sentinel"
    with out_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    (out_root / ".done_sprint1_stage1b_score").write_text(f"DONE rows={len(rows)}\n")
    return out_tsv


def evaluate_stage2_ti_triage(summary: dict[str, Any], is_family_a: bool = True) -> tuple[bool, list[str]]:
    """2 ns TI triage gate (NO hard binary p_shuttle kill; p_shuttle is diagnostic only)."""
    fails: list[str] = []
    if float(summary.get("mean_waters_4A_nz", 99.0)) > 0.10:
        fails.append("WATERS_4A_NZ")
    if float(summary.get("chiral_sign_match_frac", 0.0)) < 0.95:
        fails.append("CHIRAL_SIGN")
    if float(summary.get("mean_d_glu_leave_A", 99.0)) > 3.5:
        fails.append("D_GLU_LEAVE")
    if float(summary.get("mean_p_glu_near_leave_3p5", 0.0)) < 0.70:
        fails.append("P_GLU_NEAR_LEAVE_3P5")
    if float(summary.get("mean_d_glu_lys_A", 99.0)) > 4.5:
        fails.append("D_GLU_LYS")
    if is_family_a:
        p_oxy = float(summary.get("mean_p_oxyanion_hb_3p2", float("nan")))
        d_oxy = float(summary.get("mean_d_oxyanion_od1_A", float("nan")))
        if not ((math.isfinite(p_oxy) and p_oxy >= 0.70) or (math.isfinite(d_oxy) and d_oxy <= 3.4)):
            fails.append("Y66_OXYANION_HB")
    return len(fails) == 0, fails


def compute_ph55_protonation_map(apo_struct_path: Path) -> dict[str, str]:
    """[S1-BUG1 fix] Run PROPKA3 on apo structure and protonate ONLY actual GLU/ASP with pKa >= 5.5."""
    import Bio.PDB
    with tempfile.TemporaryDirectory(prefix="s1_ph55_", dir="<DATA_ROOT>/tmp") as td:
        pdb_p = Path(td) / "apo.pdb"
        if apo_struct_path.suffix.lower() == ".cif":
            model = Bio.PDB.MMCIFParser(QUIET=True).get_structure("a", str(apo_struct_path))[0]
            io = Bio.PDB.PDBIO()
            io.set_structure(model)
            io.save(str(pdb_p))
        else:
            pdb_p.write_text(apo_struct_path.read_text())
        pk_map = _run_propka_on_pdb(pdb_p)
        model = Bio.PDB.PDBParser(QUIET=True).get_structure("a", str(pdb_p))[0]
        prot: dict[str, str] = {}
        for ch in model:
            if ch.id != "A":
                continue
            for res in ch:
                rn = res.get_resname().strip().upper()
                rnum = int(res.id[1])
                pka = pk_map.get(("A", rnum))
                if pka is None or not math.isfinite(float(pka)):
                    continue
                if rn == "GLU" and float(pka) >= 5.5:
                    prot[str(rnum)] = "GLH"
                elif rn == "ASP" and float(pka) >= 5.5:
                    prot[str(rnum)] = "ASH"
        return prot


def run_sprint1_md_stage(
    out_root: Path,
    stage: str,
    gpu_device: int = 0,
    dry_test: bool = False,
    dry_steps: int = 100,
    platform_name: str = "CUDA",
    box_shape: str = "dodecahedron",
    hmr_amu: float | None = 3.0,
    dt_ti_fs: float = 3.0,
    dt_apo_fs: float = 4.0,
    eq_preset: str = "fast233k",
    direct_step: bool = True,
) -> None:
    """Run Stage 2 (2ns HMR=3.0 TI_ASP_4H + 2ns apo_open) or Stage 3 (20nsx3 unapprox 1.5fs TI_ASP_4H + 50ns pH5.5/7.4 apo)."""
    from run_apo_bidir_md import run_apo_md
    from run_cloud_md_r2 import run_system

    md_root = out_root / ("stage2_micro_md" if stage == "stage2" else "stage3_final_md")
    md_root.mkdir(parents=True, exist_ok=True)
    params_dir = R2_CAL_DIR
    if not (params_dir / "ti_dft_esp_params.json").exists():
        raise FileNotFoundError(f"Missing verified TI params ti_dft_esp_params.json in {params_dir}")
    pdb_cache = Path("<DATA_ROOT>/peptide_tag/reference/structures")
    model_roots = [out_root / "stage1a_af3" / "preds", out_root / "inputs"]

    sl_path = out_root / "stage2_shortlist.json"
    assert sl_path.exists(), f"Missing {sl_path}; run Stage 1A CPU scoring before Stage 2/3 MD"
    pairs = json.loads(sl_path.read_text())
    assert pairs, f"Empty {sl_path}; refusing to mark Stage {stage} MD done with 0 pairs"
    n_reps = 1 if stage == "stage2" else 3
    ti_ns = 2.0 if stage == "stage2" else 20.0
    apo_ns = 2.0 if stage == "stage2" else 50.0
    # [S1-BUG2 fix] Stage 3 TI is strictly unapproximated (dt=1.5fs, eq_dt=1.0fs, hmr_amu=None, eq_preset=standard)
    eff_ti_hmr = hmr_amu if stage == "stage2" else None
    eff_ti_dt = dt_ti_fs if stage == "stage2" else 1.5
    eff_ti_eq_preset = eq_preset if stage == "stage2" else "standard"

    for item in pairs:
        cid = item["catcher_id"]
        tid = item["tag_id"]
        holo_cif = Path(item["holo_cif"])
        apo_cif = Path(item["apo_cif"])
        spec_ti = {
            "mode": "b2_ti",
            "chemistry": "Lys-Asp",
            "variant": "TI_ASP_4H",
            "source": f"CIF_{holo_cif}",
            "default_ns": ti_ns,
            "default_temp_K": 300.0,
            "lys": ("A", "95"),
            "asx": ("B", "13"),
            "glu": ("A", "87"),
            "oxyanion_donor": ("A", "66", "OH"),
            "glu_var": "GLH",
            "max_t0_d_nz_cg_A": 4.5,
        }
        assert spec_ti["mode"] == "b2_ti" and spec_ti["variant"] == "TI_ASP_4H", "ONLY covalent TI_ASP_4H allowed!"
        for rep in range(1, n_reps + 1):
            run_system(
                f"{cid}__{tid}__ti_4h",
                md_root,
                pdb_cache=pdb_cache,
                model_roots=model_roots,
                params_dir=params_dir,
                gpu_index=gpu_device,
                replicate=rep,
                duration_ns=ti_ns,
                temp_k=300.0,
                dt_fs=eff_ti_dt,
                eq_dt_fs=1.0,
                dry_test=dry_test,
                dry_steps=dry_steps,
                platform_name=platform_name,
                spec_override=spec_ti,
                box_shape=box_shape,
                hmr_amu=eff_ti_hmr,
                eq_preset=eff_ti_eq_preset,
                direct_step=direct_step,
            )

        if cid.startswith("res3") or cid.startswith("az32"):
            sys_key = "bb08_s1_res3"
        elif cid.startswith("mpnn3"):
            sys_key = "bb08_s1_mpnn3"
        else:
            sys_key = "bb08_s1_az21"
        phs = (7.4,) if stage == "stage2" else (7.4, 5.5)
        for ph_val in phs:
            prot = compute_ph55_protonation_map(apo_cif) if ph_val < 6.0 else None
            run_apo_md(
                run_tag=f"{cid}_apo_pH{int(round(ph_val * 10))}",
                sys_key=sys_key,
                input_struct=apo_cif,
                holo_ref_cif=holo_cif,
                outdir=md_root,
                temp_k=310.0,
                duration_ns=apo_ns,
                dt_fs=dt_apo_fs,
                platform_name=platform_name,
                gpu_index=gpu_device,
                dry_test=dry_test,
                dry_steps=dry_steps,
                ph=ph_val,
                protonate_res=prot,
                box_shape=box_shape,
                hmr_mass_amu=hmr_amu,
                eq_preset=eq_preset,
                direct_step=direct_step,
            )

    marker = ".done_sprint1_stage2_micro_md" if stage == "stage2" else ".done_sprint1_stage3_final_md"
    (out_root / marker).write_text(f"DONE n_pairs={len(pairs)}\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1"))
    ap.add_argument("--stage", choices=["stage1a_score", "stage1b_score", "stage2", "stage3"], required=True)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--workers", type=int, default=24)
    ap.add_argument("--box-shape", type=str, default="dodecahedron", choices=["cube", "dodecahedron"])
    ap.add_argument("--hmr", type=float, default=3.0)
    ap.add_argument("--dt-ti", type=float, default=3.0)
    ap.add_argument("--dt-apo", type=float, default=4.0)
    ap.add_argument("--eq-preset", type=str, default="fast233k", choices=["standard", "fast233k"])
    ap.add_argument("--direct-step", action="store_true")
    args = ap.parse_args()

    if args.stage == "stage1a_score":
        score_stage1a_outputs(args.out_root, workers=args.workers)
    elif args.stage == "stage1b_score":
        score_stage1b_outputs(args.out_root, workers=args.workers)
    elif args.stage in ("stage2", "stage3"):
        run_sprint1_md_stage(
            args.out_root,
            args.stage,
            gpu_device=args.gpu_device,
            box_shape=args.box_shape,
            hmr_amu=args.hmr,
            dt_ti_fs=args.dt_ti,
            dt_apo_fs=args.dt_apo,
            eq_preset=args.eq_preset,
            direct_step=args.direct_step,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
