#!/usr/bin/env python3
"""Explicit-solvent PME-CpHMD runner using gromacs-constantph + phbuilder 1.5 (amber14sb_mod.ff)."""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
import logging
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys
from typing import Any, Callable, Mapping, Sequence

import numpy as np

DEFAULT_GMX_BIN = Path("<DATA_ROOT>/opt/gromacs-constantph/bin/gmx")
DEFAULT_PHBUILDER_BIN = Path("<DATA_ROOT>/miniforge3/envs/cphmd/bin/phbuilder")
DEFAULT_LAMBDA_TYPES = Path(
    "<DATA_ROOT>/miniforge3/envs/cphmd/lib/python3.10/site-packages/"
    "phbuilder/ffield/amber14sb-lambdagrouptypes.dat"
)
DEFAULT_ANCHOR_PHS = (5.5, 6.5, 7.4, 8.5, 9.5)
DEFAULT_LEAD_PHS = (5.5, 7.4, 8.5, 9.5, 10.5)

RES_TO_LAMBDATYPE = {
    "ASP": "ASHT",
    "ASH": "ASHT",
    "ASPT": "ASHT",
    "GLU": "GLHT",
    "GLH": "GLHT",
    "GLUT": "GLHT",
    "LYS": "LYST",
    "LYN": "LYST",
    "LYST": "LYST",
    "HIS": "HIPT",
    "HID": "HIPT",
    "HIE": "HIPT",
    "HIP": "HIPT",
    "HIPT": "HIPT",
}

LOGGER = logging.getLogger("pme_cphmd")


@dataclass(frozen=True)
class TitratableSite:
    chain: str
    resid: str
    resname: str
    lambda_type: str
    role: str  # "triad_lys", "triad_asx", "triad_glu", "nearby", "surface_glu"


def parse_site_spec(spec: str) -> tuple[str, str]:
    ch, rid = spec.split(":", 1)
    return ch.strip(), rid.strip()


def select_focused_titratable_sites(
    struct_path: Path,
    *,
    lys: tuple[str, str],
    glu: tuple[str, str],
    asx: tuple[str, str] | None = None,
    chemistry: str = "Lys-Asp",
    radius_A: float = 8.0,
    surface_glu: tuple[str, str] | None = None,
) -> list[TitratableSite]:
    """Select catalytic triad + ionizable residues within radius_A heavy-atom distance."""
    import gemmi

    st = gemmi.read_structure(str(struct_path))
    model = st[0]
    triad_locs: dict[tuple[str, str], str] = {
        (lys[0], str(lys[1])): "triad_lys",
        (glu[0], str(glu[1])): "triad_glu",
    }
    if asx is not None and chemistry == "Lys-Asp":
        triad_locs[(asx[0], str(asx[1]))] = "triad_asx"

    triad_pts: list[np.ndarray] = []
    res_records: list[tuple[str, str, str, np.ndarray]] = []
    for ch in model:
        for res in ch:
            if res.name in ("HOH", "NA", "CL"):
                continue
            pts = np.array(
                [[at.pos.x, at.pos.y, at.pos.z] for at in res if at.element.name != "H"],
                dtype=float,
            )
            if len(pts) == 0:
                continue
            key = (ch.name, str(res.seqid.num))
            if key in triad_locs:
                triad_pts.append(pts)
            res_records.append((ch.name, str(res.seqid.num), res.name, pts))

    if not triad_pts:
        raise ValueError(f"No triad residues found in {struct_path} for {triad_locs}")
    triad_all = np.vstack(triad_pts)

    sites: list[TitratableSite] = []
    for ch_id, rid, rname, pts in res_records:
        key = (ch_id, rid)
        ltype = RES_TO_LAMBDATYPE.get(rname)
        if ltype is None:
            continue
        if key in triad_locs:
            sites.append(TitratableSite(ch_id, rid, rname, ltype, triad_locs[key]))
            continue
        if surface_glu is not None and key == (surface_glu[0], str(surface_glu[1])):
            sites.append(TitratableSite(ch_id, rid, rname, ltype, "surface_glu"))
            continue
        dists = np.linalg.norm(pts[:, None, :] - triad_all[None, :, :], axis=-1)
        if float(np.min(dists)) <= float(radius_A):
            sites.append(TitratableSite(ch_id, rid, rname, ltype, "nearby"))
    return sites


def write_focused_lambda_types(base_dat: Path, out_dat: Path) -> Path:
    """Restrict incl= to exact ASHT/GLHT/LYST/HIPT names so distant ASP/GLU/LYS/HIS stay static."""
    txt = base_dat.read_text(encoding="utf-8")
    out_lines: list[str] = []
    cur_sec: str | None = None
    for line in txt.splitlines():
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            cur_sec = s[1:-1].strip()
            out_lines.append(line)
            continue
        if s.startswith("incl") and cur_sec in ("ASHT", "GLHT", "HIPT", "LYST", "CYST", "TYRT"):
            out_lines.append(f"incl   = {cur_sec}")
            continue
        out_lines.append(line)
    out_dat.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return out_dat


def prepare_focused_pdb(src_path: Path, sites: Sequence[TitratableSite], out_pdb: Path) -> Path:
    """Write clean heavy-atom PDB with focused sites renamed to ASHT/GLHT/LYST/HIPT."""
    import gemmi

    st = gemmi.read_structure(str(src_path))
    st.remove_waters()
    st.remove_ligands_and_waters()
    st.remove_hydrogens()
    site_map = {(s.chain, s.resid): s.lambda_type for s in sites}
    for ch in st[0]:
        for res in ch:
            key = (ch.name, str(res.seqid.num))
            if key in site_map:
                res.name = site_map[key]
            elif res.name in ("HIS", "HIP", "HID", "HIPT"):
                res.name = "HIE"
            elif res.name in ("ASH", "ASPT"):
                res.name = "ASP"
            elif res.name in ("GLH", "GLUT"):
                res.name = "GLU"
            elif res.name in ("LYN", "LYST"):
                res.name = "LYS"
    st.write_pdb(str(out_pdb))
    # gemmi.write_pdb truncates 4-char residue names to 3 chars; restore ASHT/GLHT/LYST/HIPT in cols 18-21
    patched_lines: list[str] = []
    for line in out_pdb.read_text(encoding="utf-8").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and len(line) >= 26:
            ch_id = line[21].strip()
            rid = line[22:26].strip()
            lname = site_map.get((ch_id, rid))
            if lname:
                line = f"{line[:17]}{lname:<4s}{line[21:]}"
        patched_lines.append(line)
    out_pdb.write_text("\n".join(patched_lines) + "\n", encoding="utf-8")
    return out_pdb


def sequential_resnr_map(struct_path: Path) -> dict[tuple[str, str], int]:
    """Map (chain, resid) -> 1-based sequential GROMACS resnr."""
    import gemmi

    st = gemmi.read_structure(str(struct_path))
    out: dict[tuple[str, str], int] = {}
    idx = 0
    for ch in st[0]:
        for res in ch:
            idx += 1
            out[(ch.name, str(res.seqid.num))] = idx
    return out


def parse_lambdareference_dat(path: Path) -> list[dict[str, str]]:
    """Parse phbuilder's lambdareference.dat (1-to-1 with gmx cphmd columns before BUF)."""
    rows: list[dict[str, str]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("resname"):
            continue
        parts = s.split()
        if len(parts) >= 4:
            rows.append({
                "resname": parts[0],
                "state": parts[1],
                "resid": parts[2],
                "chain": parts[3],
            })
    return rows


def _xvg_sort_key(p: Path) -> tuple[int, str]:
    m = re.search(r"(\d+)\.xvg$", p.name)
    return (int(m.group(1)) if m else 0, p.name)


def parse_cphmd_xvg(xvg_paths: Sequence[Path]) -> tuple[np.ndarray, np.ndarray]:
    """Parse one or more gmx cphmd .xvg files -> (time_ps, lambda_matrix [n_frames, n_sites])."""
    times: np.ndarray | None = None
    cols_all: list[np.ndarray] = []
    for p in sorted(xvg_paths, key=_xvg_sort_key):
        t_list: list[float] = []
        v_rows: list[list[float]] = []
        for line in p.read_text(encoding="utf-8").splitlines():
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("@"):
                continue
            parts = s.split()
            t_list.append(float(parts[0]))
            v_rows.append([float(x) for x in parts[1:]])
        if not t_list:
            continue
        if times is None:
            times = np.asarray(t_list, dtype=float)
        cols_all.append(np.asarray(v_rows, dtype=float))
    if times is None or not cols_all:
        raise ValueError("No valid data rows found in cphmd .xvg output")
    return times, np.hstack(cols_all)


def deprot_fraction(lam: np.ndarray, *, low_cut: float = 0.2, high_cut: float = 0.8) -> float:
    """Fraction of discrete states in deprotonated state (lambda > high_cut, amber14sb convention)."""
    n_prot = int(np.sum(lam < low_cut))
    n_deprot = int(np.sum(lam > high_cut))
    tot = n_prot + n_deprot
    if tot == 0:
        return float(np.mean(lam > 0.5))
    return float(n_deprot / tot)


def fit_henderson_hasselbalch(
    phs: Sequence[float],
    deprot_fracs: Sequence[float],
) -> dict[str, float]:
    """Fit both fixed-Hill (n=1) and free-Hill Henderson-Hasselbalch curves."""
    from scipy.optimize import curve_fit

    x = np.asarray(phs, dtype=float)
    y = np.clip(np.asarray(deprot_fracs, dtype=float), 1e-4, 1.0 - 1e-4)

    def hh_n1(ph_val: np.ndarray, pka: float) -> np.ndarray:
        return 1.0 / (1.0 + np.power(10.0, pka - ph_val))

    def hh_hill(ph_val: np.ndarray, pka: float, hill_n: float) -> np.ndarray:
        return 1.0 / (1.0 + np.power(10.0, hill_n * (pka - ph_val)))

    popt1, _ = curve_fit(hh_n1, x, y, p0=[float(np.mean(x))], bounds=([0.0], [14.0]), maxfev=5000)
    try:
        popth, _ = curve_fit(
            hh_hill, x, y, p0=[float(popt1[0]), 1.0], bounds=([0.0, 0.2], [14.0, 3.0]), maxfev=5000
        )
        pka_hill, hill_n = float(popth[0]), float(popth[1])
    except Exception:
        pka_hill, hill_n = float(popt1[0]), 1.0
    return {
        "pka_hh_n1": round(float(popt1[0]), 3),
        "pka_hill": round(pka_hill, 3),
        "hill_n": round(hill_n, 3),
    }


def block_bootstrap_pka_se(
    phs: Sequence[float],
    lam_by_ph: Sequence[np.ndarray],
    *,
    n_blocks: int = 4,
    n_boot: int = 400,
    seed: int = 42,
) -> float:
    """Estimate pKa standard error via block-bootstrap across 4 trajectory blocks per pH."""
    rng = np.random.default_rng(seed)
    blocks_by_ph: list[list[np.ndarray]] = []
    for arr in lam_by_ph:
        chunks = [c for c in np.array_split(arr, n_blocks) if len(c) > 0]
        blocks_by_ph.append(chunks)

    pkas: list[float] = []
    for _ in range(n_boot):
        fracs: list[float] = []
        for chunks in blocks_by_ph:
            idx = rng.integers(0, len(chunks), size=len(chunks))
            sample = np.concatenate([chunks[i] for i in idx])
            fracs.append(deprot_fraction(sample))
        try:
            fit = fit_henderson_hasselbalch(phs, fracs)
            pkas.append(fit["pka_hh_n1"])
        except Exception:
            continue
    return round(float(np.std(pkas, ddof=1)), 3) if len(pkas) >= 2 else float("nan")


def compute_active_triad_fraction(
    lam_mat: np.ndarray,
    *,
    lys_col: int,
    glu_col: int,
    asx_col: int | None = None,
    low_cut: float = 0.2,
    high_cut: float = 0.8,
) -> float:
    """Exact joint active-triad microstate fraction: LYN (lam>0.8) & GLH (lam<0.2) [& ASH (lam<0.2)]."""
    active = (lam_mat[:, lys_col] > high_cut) & (lam_mat[:, glu_col] < low_cut)
    if asx_col is not None:
        active = active & (lam_mat[:, asx_col] < low_cut)
    return round(float(np.mean(active)), 4)


def patch_mdp_file(mdp_path: Path, updates: Mapping[str, Any]) -> None:
    lines = mdp_path.read_text(encoding="utf-8").splitlines()
    seen: set[str] = set()
    out: list[str] = []
    for line in lines:
        key = line.split(";", 1)[0].split("=", 1)[0].strip().lower().replace("_", "-") if "=" in line else ""
        if key in updates:
            out.append(f"{key:20s} = {updates[key]}")
            seen.add(key)
        else:
            out.append(line)
    for k, v in updates.items():
        if k not in seen:
            out.append(f"{k:20s} = {v}")
    mdp_path.write_text("\n".join(out) + "\n", encoding="utf-8")


def _parse_two_col_xvg(path: Path) -> tuple[np.ndarray, np.ndarray]:
    ts: list[float] = []
    vals: list[float] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s or s.startswith("#") or s.startswith("@"):
            continue
        parts = s.split()
        if len(parts) >= 2:
            ts.append(float(parts[0]))
            vals.append(float(parts[1]))
    return np.asarray(ts, dtype=float), np.asarray(vals, dtype=float)


def _default_run(
    cmd: Sequence[str],
    cwd: Path,
    env: Mapping[str, str] | None = None,
    input_text: str | None = None,
) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        list(cmd),
        cwd=str(cwd),
        env=dict(env) if env is not None else None,
        input=input_text,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )


def run_single_ph(
    *,
    ph: float,
    focused_pdb: Path,
    lambda_types_dat: Path,
    sites: Sequence[TitratableSite],
    lys: tuple[str, str],
    glu: tuple[str, str],
    asx: tuple[str, str] | None = None,
    resnr_map: Mapping[tuple[str, str], int] | None = None,
    work_dir: Path,
    gmx_bin: Path = DEFAULT_GMX_BIN,
    phbuilder_bin: Path = DEFAULT_PHBUILDER_BIN,
    dry_test: bool = False,
    gpu_id: int = 0,
    ntomp: int = 8,
    runner: Callable[..., Any] = _default_run,
) -> dict[str, Any]:
    """Run phbuilder + EM/NVT/NPT/MD + gmx cphmd at one pH point."""
    if not (1 <= int(ntomp) <= 64):
        raise ValueError(f"ntomp must be in 1..64 (GMX_OPENMP_MAX_THREADS=64), got {ntomp}")
    work_dir.mkdir(parents=True, exist_ok=True)
    env = {
        **os.environ,
        "GMXBIN": str(gmx_bin.parent),
        "PATH": f"{gmx_bin.parent}:{phbuilder_bin.parent}:{os.environ.get('PATH', '')}",
        "CUDA_VISIBLE_DEVICES": "" if int(gpu_id) < 0 else str(int(gpu_id)),
        "OMP_NUM_THREADS": str(int(ntomp)),
    }
    nb_mode = "cpu" if int(gpu_id) < 0 else "gpu"

    def must(cmd: Sequence[str], tag: str, input_text: str | None = None) -> str:
        proc = runner(cmd, work_dir, env) if input_text is None else runner(cmd, work_dir, env, input_text=input_text)
        if int(getattr(proc, "returncode", 1)) != 0:
            raise RuntimeError(f"{tag} failed (rc={proc.returncode}):\n{proc.stdout}")
        return str(getattr(proc, "stdout", ""))

    loc_pdb = work_dir / "focused.pdb"
    if not loc_pdb.exists():
        loc_pdb.write_text(focused_pdb.read_text(encoding="utf-8"), encoding="utf-8")
    loc_lt = work_dir / "focused_lambdagrouptypes.dat"
    if not loc_lt.exists():
        loc_lt.write_text(lambda_types_dat.read_text(encoding="utf-8"), encoding="utf-8")

    must([
        str(phbuilder_bin), "gentopol", "-f", "focused.pdb", "-o", "phprocessed.pdb",
        "-ph", str(ph), "-groups", "ASHT GLHT LYST HIPT",
        "--lambda-types", "focused_lambdagrouptypes.dat",
        "--pdb2gmx", "run", "--disulfides", "auto",
    ], "gentopol")
    # Snapshot lambdareference.dat BEFORE editconf/solvate strips chain IDs into .gro
    lamref_gentopol = parse_lambdareference_dat(work_dir / "lambdareference.dat")

    must([str(gmx_bin), "editconf", "-f", "phprocessed.pdb", "-o", "box.gro", "-c", "-d", "1.2", "-bt", "dodecahedron"], "editconf")
    must([str(gmx_bin), "solvate", "-cp", "box.gro", "-cs", "spc216.gro", "-p", "topol.top", "-o", "solv.gro"], "solvate")
    must([
        str(phbuilder_bin), "neutralize", "-f", "solv.gro", "-p", "topol.top", "-o", "phneutral.pdb",
        "-ph", str(ph), "-conc", "0.15", "--lambda-types", "focused_lambdagrouptypes.dat",
    ], "neutralize")
    must([
        str(phbuilder_bin), "genparams", "-f", "phneutral.pdb", "-ph", str(ph),
        "-nstout", "500", "-dwpE", "7.5", "--lambda-types", "focused_lambdagrouptypes.dat",
    ], "genparams")

    nvt_steps = 10000 if dry_test else 50000    # 20 ps vs 100 ps
    npt_steps = 10000 if dry_test else 100000   # 20 ps vs 200 ps
    md_steps = 50000 if dry_test else 5000000   # 100 ps vs 10 ns
    nstxtc = 500 if dry_test else 2500
    patch_mdp_file(work_dir / "NVT.mdp", {"nsteps": nvt_steps, "ref-t": 310, "define": "-DPOSRES", "gen-vel": "yes", "gen-temp": 310})
    patch_mdp_file(work_dir / "NPT.mdp", {"nsteps": npt_steps, "ref-t": 310, "define": "-DPOSRES"})
    patch_mdp_file(work_dir / "MD.mdp", {"nsteps": md_steps, "ref-t": 310, "nstxout-compressed": nstxtc})

    must([str(gmx_bin), "grompp", "-f", "EM.mdp", "-c", "phneutral.pdb", "-p", "topol.top", "-n", "index.ndx", "-o", "EM.tpr", "-maxwarn", "1"], "grompp_em")
    must([str(gmx_bin), "mdrun", "-deffnm", "EM", "-ntmpi", "1", "-ntomp", str(int(ntomp))], "mdrun_em")

    must([str(gmx_bin), "grompp", "-f", "NVT.mdp", "-c", "EM.gro", "-r", "EM.gro", "-p", "topol.top", "-n", "index.ndx", "-o", "NVT.tpr"], "grompp_nvt")
    must([str(gmx_bin), "mdrun", "-deffnm", "NVT", "-ntmpi", "1", "-ntomp", str(int(ntomp)), "-nb", nb_mode], "mdrun_nvt")

    must([str(gmx_bin), "grompp", "-f", "NPT.mdp", "-c", "NVT.gro", "-r", "NVT.gro", "-t", "NVT.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", "NPT.tpr"], "grompp_npt")
    must([str(gmx_bin), "mdrun", "-deffnm", "NPT", "-ntmpi", "1", "-ntomp", str(int(ntomp)), "-nb", nb_mode], "mdrun_npt")

    md_grompp_out = must([str(gmx_bin), "grompp", "-f", "MD.mdp", "-c", "NPT.gro", "-t", "NPT.cpt", "-p", "topol.top", "-n", "index.ndx", "-o", "MD.tpr"], "grompp_md")
    q_match = re.search(r"System has non-zero total charge:\s*([-+]?\d*\.?\d+)", md_grompp_out)
    net_charge_q = float(q_match.group(1)) if q_match else 0.0
    must([str(gmx_bin), "mdrun", "-deffnm", "MD", "-ntmpi", "1", "-ntomp", str(int(ntomp)), "-nb", nb_mode], "mdrun_md")

    for old_xvg in work_dir.glob("cphmd*.xvg"):
        old_xvg.unlink(missing_ok=True)
    must([str(gmx_bin), "cphmd", "-s", "MD.tpr", "-e", "MD.edr", "-o", "cphmd.xvg", "-numplot", "100"], "gmx_cphmd")
    must([str(gmx_bin), "energy", "-f", "MD.edr", "-o", "energy_temp.xvg"], "gmx_energy", input_text="Temperature\n0\n")
    _, temp_vals = _parse_two_col_xvg(work_dir / "energy_temp.xvg")
    mean_temp_k = round(float(np.mean(temp_vals)), 2) if len(temp_vals) else float("nan")

    # PBC-safe trajectory integrity (backbone RMSD & d(NZ, CG)) using sequential resnr
    rmap = dict(resnr_map) if resnr_map is not None else sequential_resnr_map(loc_pdb)
    must([str(gmx_bin), "trjconv", "-s", "MD.tpr", "-f", "MD.xtc", "-o", "MD_pbc.xtc", "-pbc", "nojump"], "trjconv_nojump", input_text="System\n")
    must([str(gmx_bin), "rms", "-s", "MD.tpr", "-f", "MD_pbc.xtc", "-o", "rmsd_prot.xvg", "-tu", "ps"], "gmx_rms", input_text="Backbone\nBackbone\n")
    _, rmsd_vals = _parse_two_col_xvg(work_dir / "rmsd_prot.xvg")
    mean_tag_rmsd_a = round(float(np.mean(rmsd_vals) * 10.0), 3) if len(rmsd_vals) else float("nan")

    lys_resnr = rmap[(lys[0], str(lys[1]))]
    target_loc = asx if asx is not None else glu
    target_resnr = rmap[(target_loc[0], str(target_loc[1]))]
    c_atom = "CG" if asx is not None else "CD"
    nz_idx, cg_idx = [], []
    cur_res = 0
    prev_key = None
    for line in (work_dir / "phprocessed.pdb").read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM  "):
            key = (line[21], line[22:26].strip())
            if key != prev_key:
                cur_res += 1
                prev_key = key
            aname = line[12:16].strip()
            anum = int(line[6:11])
            if cur_res == lys_resnr and aname == "NZ":
                nz_idx.append(anum)
            elif cur_res == target_resnr and aname == c_atom:
                cg_idx.append(anum)
    if not nz_idx or not cg_idx:
        raise RuntimeError(f"Could not locate NZ ({lys_resnr}) or {c_atom} ({target_resnr}) in phprocessed.pdb")
    (work_dir / "dist.ndx").write_text(f"[ lys_nz ]\n{nz_idx[0]}\n[ target_cg ]\n{cg_idx[0]}\n", encoding="utf-8")
    must(
        [str(gmx_bin), "mindist", "-s", "MD.tpr", "-f", "MD.xtc", "-n", "dist.ndx", "-od", "dist_nz_cg.xvg", "-on", "numcont.xvg"],
        "gmx_mindist",
        input_text="0\n1\n",
    )
    d_times, d_vals_nm = _parse_two_col_xvg(work_dir / "dist_nz_cg.xvg")
    d_vals_a = d_vals_nm * 10.0

    xvgs = sorted(work_dir.glob("cphmd*.xvg"), key=_xvg_sort_key)
    times, lam_mat = parse_cphmd_xvg(xvgs)
    if len(lamref_gentopol) + 1 != lam_mat.shape[1]:
        raise RuntimeError(
            f"lambdareference.dat count ({len(lamref_gentopol)}) + 1 BUF != cphmd.xvg cols ({lam_mat.shape[1]})"
        )
    eq_cut_ps = 0.0 if dry_test else 2000.0
    keep = times >= eq_cut_ps
    if len(d_times) and len(d_vals_a):
        d_interp = np.interp(times, d_times, d_vals_a)
        bound_mask = d_interp <= 6.0
        frac_dissoc = round(float(np.mean(~bound_mask[keep] if np.any(keep) else ~bound_mask)), 4)
        keep = keep & bound_mask
        mean_d_nz_cg_a = round(float(np.mean(d_vals_a)), 3)
    else:
        frac_dissoc = 0.0
        mean_d_nz_cg_a = float("nan")
    lam_prod = lam_mat[keep] if np.any(keep) else lam_mat

    return {
        "ph": float(ph),
        "n_frames": int(lam_prod.shape[0]),
        "n_sites": int(lam_prod.shape[1]),
        "lamref": lamref_gentopol,
        "lam_prod": lam_prod,
        "mean_tag_rmsd_A": mean_tag_rmsd_a,
        "mean_d_nz_cg_A": mean_d_nz_cg_a,
        "frac_dissociated": frac_dissoc,
        "mean_temp_K": mean_temp_k,
        "net_charge_q": round(net_charge_q, 6),
    }


def run_cphmd_campaign(
    *,
    name: str,
    struct_path: Path,
    outdir: Path,
    lys: tuple[str, str],
    glu: tuple[str, str],
    asx: tuple[str, str] | None = None,
    chemistry: str = "Lys-Asp",
    phs: Sequence[float] = DEFAULT_ANCHOR_PHS,
    surface_glu: tuple[str, str] | None = None,
    dry_test: bool = False,
    gpu_id: int = 0,
    ntomp: int = 8,
    anchor_p_active: float | None = None,
    gmx_bin: Path = DEFAULT_GMX_BIN,
    phbuilder_bin: Path = DEFAULT_PHBUILDER_BIN,
    base_lambda_types: Path = DEFAULT_LAMBDA_TYPES,
) -> dict[str, Any]:
    """Run full 5-pH (or 1-pH dry-test) PME-CpHMD titration and evaluate catalytic pKa & P_active."""
    outdir.mkdir(parents=True, exist_ok=True)
    sites = select_focused_titratable_sites(
        struct_path, lys=lys, glu=glu, asx=asx, chemistry=chemistry, surface_glu=surface_glu
    )
    focused_pdb = prepare_focused_pdb(struct_path, sites, outdir / "focused.pdb")
    lt_dat = write_focused_lambda_types(base_lambda_types, outdir / "focused_lambdagrouptypes.dat")

    resnr_map = sequential_resnr_map(struct_path)

    ph_results = [
        run_single_ph(
            ph=float(ph),
            focused_pdb=focused_pdb,
            lambda_types_dat=lt_dat,
            sites=sites,
            lys=lys,
            glu=glu,
            asx=asx,
            resnr_map=resnr_map,
            work_dir=outdir / f"ph_{ph:.1f}",
            gmx_bin=gmx_bin,
            phbuilder_bin=phbuilder_bin,
            dry_test=dry_test,
            gpu_id=gpu_id,
            ntomp=ntomp,
        )
        for ph in phs
    ]

    lamref = ph_results[0]["lamref"]
    site_cols: dict[tuple[str, str], int] = {}
    for idx, r in enumerate(lamref):
        key = (r["chain"], r["resid"])
        if key not in site_cols:
            site_cols[key] = idx
    lys_col = site_cols[(lys[0], str(lys[1]))]
    glu_col = site_cols[(glu[0], str(glu[1]))]
    asx_col = site_cols[(asx[0], str(asx[1]))] if (asx and chemistry == "Lys-Asp") else None

    glu_fracs = [deprot_fraction(r["lam_prod"][:, glu_col]) for r in ph_results]
    lys_fracs = [deprot_fraction(r["lam_prod"][:, lys_col]) for r in ph_results]
    asx_fracs = [deprot_fraction(r["lam_prod"][:, asx_col]) for r in ph_results] if asx_col is not None else None

    summary: dict[str, Any] = {
        "name": name,
        "chemistry": chemistry,
        "force_field": "amber14sb_mod.ff",
        "dry_test": bool(dry_test),
        "phs": [float(r["ph"]) for r in ph_results],
        "n_coords": len(lamref),
        "glu_deprot_by_ph": {f"{r['ph']:.1f}": round(f, 4) for r, f in zip(ph_results, glu_fracs)},
        "lys_deprot_by_ph": {f"{r['ph']:.1f}": round(f, 4) for r, f in zip(ph_results, lys_fracs)},
        "integrity_by_ph": {
            f"{r['ph']:.1f}": {
                "n_frames": r["n_frames"],
                "mean_tag_rmsd_A": r["mean_tag_rmsd_A"],
                "mean_d_nz_cg_A": r["mean_d_nz_cg_A"],
                "frac_dissociated": r["frac_dissociated"],
                "mean_temp_K": r["mean_temp_K"],
                "net_charge_q": r["net_charge_q"],
            }
            for r in ph_results
        },
    }
    if asx_fracs is not None:
        summary["asx_deprot_by_ph"] = {f"{r['ph']:.1f}": round(f, 4) for r, f in zip(ph_results, asx_fracs)}

    if len(phs) >= 3:
        glu_fit = fit_henderson_hasselbalch(phs, glu_fracs)
        glu_se = block_bootstrap_pka_se(phs, [r["lam_prod"][:, glu_col] for r in ph_results])
        lys_fit = fit_henderson_hasselbalch(phs, lys_fracs)
        summary["glu_pka"] = glu_fit["pka_hh_n1"]
        summary["glu_pka_hill"] = glu_fit["pka_hill"]
        summary["glu_hill_n"] = glu_fit["hill_n"]
        summary["glu_pka_se"] = glu_se
        summary["lys_pka"] = lys_fit["pka_hh_n1"]
        dyad_high = float(glu_fit["pka_hh_n1"])
        if asx_fracs is not None and asx_col is not None:
            asx_fit = fit_henderson_hasselbalch(phs, asx_fracs)
            asx_se = block_bootstrap_pka_se(phs, [r["lam_prod"][:, asx_col] for r in ph_results])
            summary["asx_pka"] = asx_fit["pka_hh_n1"]
            summary["asx_pka_hill"] = asx_fit["pka_hill"]
            summary["asx_pka_se"] = asx_se
            dyad_high = max(dyad_high, float(asx_fit["pka_hh_n1"]))
        summary["dyad_high_pka"] = round(dyad_high, 3)

    idx_74 = next((i for i, r in enumerate(ph_results) if abs(r["ph"] - 7.4) < 0.05), None)
    if idx_74 is not None:
        p_act = compute_active_triad_fraction(
            ph_results[idx_74]["lam_prod"], lys_col=lys_col, glu_col=glu_col, asx_col=asx_col
        )
        summary["p_active_7p4"] = p_act
        if surface_glu is not None:
            s_col = site_cols[(surface_glu[0], str(surface_glu[1]))]
            summary["surface_glu_deprot_7p4"] = round(
                deprot_fraction(ph_results[idx_74]["lam_prod"][:, s_col]), 4
            )
        if not dry_test and "dyad_high_pka" in summary:
            pka_ok = 6.5 <= float(summary["dyad_high_pka"]) <= 9.2
            act_ok = True if anchor_p_active is None else (p_act >= 0.10 * float(anchor_p_active))
            summary["cphmd_gate_pass"] = bool(pka_ok and act_ok)

    (outdir / f"{name}_cphmd_summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return summary


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--name", required=True)
    ap.add_argument("--struct", type=Path, required=True)
    ap.add_argument("--outdir", type=Path, required=True)
    ap.add_argument("--lys", required=True, help="CHAIN:RESID")
    ap.add_argument("--glu", required=True, help="CHAIN:RESID")
    ap.add_argument("--asx", default=None, help="CHAIN:RESID")
    ap.add_argument("--chemistry", default="Lys-Asp", choices=("Lys-Asp", "Lys-Asn"))
    ap.add_argument("--phs", type=float, nargs="+", default=list(DEFAULT_ANCHOR_PHS))
    ap.add_argument("--surface-glu", default=None, help="Optional exposed GLU CHAIN:RESID for polarity check")
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--gpu-id", type=int, default=0)
    ap.add_argument("--ntomp", type=int, default=8)
    ap.add_argument("--anchor-p-active", type=float, default=None)
    args = ap.parse_args()

    res = run_cphmd_campaign(
        name=args.name,
        struct_path=args.struct,
        outdir=args.outdir,
        lys=parse_site_spec(args.lys),
        glu=parse_site_spec(args.glu),
        asx=parse_site_spec(args.asx) if args.asx else None,
        chemistry=args.chemistry,
        phs=args.phs,
        surface_glu=parse_site_spec(args.surface_glu) if args.surface_glu else None,
        dry_test=args.dry_test,
        gpu_id=args.gpu_id,
        ntomp=args.ntomp,
        anchor_p_active=args.anchor_p_active,
    )
    print(json.dumps(res, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
