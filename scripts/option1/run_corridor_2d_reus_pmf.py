#!/usr/bin/env python3
"""Stage (ii) Corridor 2D REUS PMF Runner (Option 1 Part D).

Implements native OpenMM 8.6.1 CustomCVForce (d_wall, singularity-free n_HB_cross,
flat-bottom core_RMSD <= 3.0 A, flat-bottom d_max_corr) with 4 fs HMR (3.0 amu H),
40-window physical opening corridor, bidirectional Fwd+Rev SMD seeding, and
persistent multi-worker Metropolis REUS every 2 ps.
"""

from __future__ import annotations

import argparse
import json
import math
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from cv_common import (
    KJ_PER_KCAL,
    RT_KCAL_310K,
    SYSTEM_SPECS,
    add_backbone_restraint,
    build_combined_cv_force,
    compute_frame_cvs,
    extract_holo_reference,
    make_platform_and_props,
    minimize_and_equilibrate,
    prepare_solvated_apo_system,
    resolve_cv_indices,
)

KB_KJ_MOL_K = 0.00831446261815324


def build_corridor_grid(sys_key: str) -> list[dict[str, Any]]:
    """Return exact 40-window 2D corridor grid (d0_A, n0, band) per Section D.3.2."""
    windows: list[dict[str, Any]] = []
    # Band 1: Closed Basin & Unzipping Saddle (24 windows)
    band1 = [
        (5.2, [5.5, 4.0, 2.5]),
        (6.0, [5.5, 4.0, 2.5]),
        (6.8, [5.5, 4.0, 2.5]),
        (7.6, [4.0, 2.5, 1.0]),
        (8.4, [4.0, 2.5, 1.0]),
        (9.2, [4.0, 2.5, 1.0]),
        (10.0, [2.5, 1.2, 0.2]),
        (10.8, [2.5, 1.2, 0.2]),
    ]
    for s_idx, (d_a, n_list) in enumerate(band1):
        for n_idx, n_val in enumerate(n_list):
            windows.append({
                "win": len(windows),
                "band": 1,
                "slice_idx": s_idx,
                "n_idx": n_idx,
                "d0_A": d_a,
                "d0_nm": d_a / 10.0,
                "n0": n_val,
            })

    # Band 2: Transition / Register-Slip Region (8 windows)
    band2 = [11.5, 12.2, 12.9, 13.6]
    for k, d_a in enumerate(band2):
        for n_idx, n_val in enumerate([1.5, 0.2]):
            windows.append({
                "win": len(windows),
                "band": 2,
                "slice_idx": 8 + k,
                "n_idx": n_idx,
                "d0_A": d_a,
                "d0_nm": d_a / 10.0,
                "n0": n_val,
            })

    # Band 3: Open Binding-Competent Basin (8 windows)
    if sys_key == "spy003":
        band3 = [14.5, 15.5, 16.5, 17.5, 18.5, 19.5, 20.7, 22.0]
    else:
        band3 = [14.3, 14.9, 15.5, 16.1, 16.7, 17.3, 17.9, 18.5]
    for k, d_a in enumerate(band3):
        windows.append({
            "win": len(windows),
            "band": 3,
            "slice_idx": 12 + k,
            "n_idx": 0,
            "d0_A": d_a,
            "d0_nm": d_a / 10.0,
            "n0": 0.0,
        })

    assert len(windows) == 40, f"Expected 40 windows, got {len(windows)}"
    return windows


def build_swap_pair_sets(windows: list[dict[str, Any]]) -> list[list[tuple[int, int]]]:
    """Build 4 disjoint swap-pair matchings covering vertical (n0) and horizontal (d0) neighbors."""
    by_slice: dict[int, list[dict[str, Any]]] = {}
    for w in windows:
        by_slice.setdefault(w["slice_idx"], []).append(w)
    slices = sorted(by_slice.keys())
    for s in slices:
        by_slice[s].sort(key=lambda x: x["n0"], reverse=True)

    # Set 0 & 1: vertical within-slice n0 pairs (even/odd)
    vert_even, vert_odd = [], []
    for s in slices:
        ws = by_slice[s]
        for k in range(0, len(ws) - 1, 2):
            vert_even.append((ws[k]["win"], ws[k + 1]["win"]))
        for k in range(1, len(ws) - 1, 2):
            vert_odd.append((ws[k]["win"], ws[k + 1]["win"]))

    # Set 2 & 3: horizontal slice-to-slice pairs (even/odd slice transitions)
    horiz_even, horiz_odd = [], []
    for idx in range(len(slices) - 1):
        s_a, s_b = slices[idx], slices[idx + 1]
        ws_a, ws_b = by_slice[s_a], by_slice[s_b]
        target = horiz_even if (idx % 2 == 0) else horiz_odd
        # Disjoint matching between ws_a and ws_b by sorted n0 rank
        if len(ws_a) == len(ws_b):
            for wa, wb in zip(ws_a, ws_b):
                target.append((wa["win"], wb["win"]))
        else:
            # Pair closest n0 without reusing any window in this matching
            used_b = set()
            for wa in ws_a:
                avail = [wb for wb in ws_b if wb["win"] not in used_b]
                if not avail:
                    break
                best_b = min(avail, key=lambda wb: abs(wb["n0"] - wa["n0"]))
                used_b.add(best_b["win"])
                target.append((wa["win"], best_b["win"]))

    return [p for p in (vert_even, vert_odd, horiz_even, horiz_odd) if p]


def _save_state_npz(path: Path, sim: app.Simulation) -> None:
    st = sim.context.getState(getPositions=True, getVelocities=True)
    pos_nm = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
    vel = np.array(st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond), dtype=np.float64)
    bv = st.getPeriodicBoxVectors()
    box_nm = np.array([[bv[i][j].value_in_unit(unit.nanometer) for j in range(3)] for i in range(3)], dtype=np.float64)
    np.savez(path, pos_nm=pos_nm, vel=vel, box_nm=box_nm)


def _set_context_from_npz(ctx: openmm.Context, pos_nm: np.ndarray, vel: np.ndarray, box_nm: np.ndarray) -> None:
    ctx.setPeriodicBoxVectors(
        openmm.Vec3(*box_nm[0]) * unit.nanometer,
        openmm.Vec3(*box_nm[1]) * unit.nanometer,
        openmm.Vec3(*box_nm[2]) * unit.nanometer,
    )
    ctx.setPositions(pos_nm * unit.nanometer)
    ctx.setVelocities(vel * (unit.nanometer / unit.picosecond))


def _create_hmr_simulation(
    solv_pdb: Path,
    sys_key: str,
    holo_ref: dict[str, Any],
    d0_nm: float,
    n0_val: float,
    k_d: float,
    k_n: float,
    temp_k: float,
    dt_fs: float,
    platform_name: str,
    gpu_index: int,
    cpu_threads: int,
    with_barostat: bool = True,
) -> tuple[app.Simulation, dict[str, openmm.CustomCVForce], dict[str, Any], openmm.System]:
    """Build OpenMM 8.6.1 simulation with CustomCVForce (3.0 amu HMR only when dt_fs >= 3.0)."""
    pdb = app.PDBFile(str(solv_pdb))
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    hmr_mass = (3.0 * unit.amu) if dt_fs >= 3.0 else None
    system = ff.createSystem(
        pdb.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=hmr_mass,
    )
    nb_f = next(f for f in system.getForces() if isinstance(f, openmm.NonbondedForce))
    for at in pdb.topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.element is not None and at.element.symbol == "H":
            q_p, s_p, e_p = nb_f.getParticleParameters(at.index)
            if e_p.value_in_unit(unit.kilojoules_per_mole) == 0.0:
                nb_f.setParticleParameters(at.index, q_p, 0.1400, 0.0800)

    cv_force = build_combined_cv_force(
        system, pdb.topology, sys_key, holo_ref,
        d0_nm=d0_nm, n0_val=n0_val, k_d=k_d, k_n=k_n,
    )
    if with_barostat:
        barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, temp_k * unit.kelvin, 25)
        system.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(
        temp_k * unit.kelvin, 1.0 / unit.picosecond, dt_fs * unit.femtoseconds
    )
    platform, props = make_platform_and_props(platform_name, gpu_index=gpu_index, cpu_threads=cpu_threads)
    sim = app.Simulation(pdb.topology, system, integrator, platform, props)
    idx = resolve_cv_indices(pdb.topology, sys_key)
    return sim, cv_force, idx, system


def generate_bidirectional_seeds(
    workdir: Path,
    sys_key: str,
    closed_struct: Path | None,
    open_struct: Path,
    holo_cif: Path,
    windows: list[dict[str, Any]],
    k_d: float,
    k_n: float,
    temp_k: float,
    dt_fs: float,
    smd_ns: float,
    platform_name: str,
    gpu_index: int,
    cpu_threads: int,
    dry_test: bool = False,
    directions: tuple[str, ...] = ("fwd", "rev"),
) -> tuple[Path | None, Path | None]:
    """Generate Forward (Closed->Open) and Reverse (Open->Closed) SMD seed snapshots."""
    seed_dir = workdir / "seeds"
    seed_dir.mkdir(parents=True, exist_ok=True)
    holo_ref = extract_holo_reference(holo_cif, sys_key)

    def _prepare_and_equilibrate(tag: str, struct_path: Path) -> tuple[Path, np.ndarray, np.ndarray, np.ndarray]:
        clean_pdb = workdir / f"init_{tag}_clean.pdb"
        solv_pdb = workdir / f"init_{tag}_solvated.pdb"
        top, pos, sys_eq, _ = prepare_solvated_apo_system(
            struct_path, clean_pdb, solv_pdb, dt_fs=dt_fs
        )
        pos0_nm = np.array(pos.value_in_unit(unit.nanometer))
        bb_res = add_backbone_restraint(top, pos0_nm, 0.0)
        sys_eq.addForce(bb_res)
        baro = openmm.MonteCarloBarostat(1.0 * unit.bar, temp_k * unit.kelvin)
        baro.setFrequency(0)
        sys_eq.addForce(baro)
        integ = openmm.LangevinMiddleIntegrator(100.0 * unit.kelvin, 1.0 / unit.picosecond, dt_fs * unit.femtoseconds)
        plat, prp = make_platform_and_props(platform_name, gpu_index=gpu_index, cpu_threads=cpu_threads)
        sim = app.Simulation(top, sys_eq, integ, plat, prp)
        minimize_and_equilibrate(
            sim, top, pos, bb_res, baro, integ,
            target_temp_K=temp_k, eq_step_fs=dt_fs,
            nvt_ps=20.0, npt_eq_ps=50.0,
            nvt_steps_override=(50 if dry_test else None),
            npt_steps_override=(150 if dry_test else None),
            dry_test=dry_test,
        )
        st = sim.context.getState(getPositions=True, getVelocities=True)
        p_nm = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer), dtype=np.float64)
        v_nm = np.array(st.getVelocities(asNumpy=True).value_in_unit(unit.nanometer / unit.picosecond), dtype=np.float64)
        bv = st.getPeriodicBoxVectors()
        b_nm = np.array([[bv[i][j].value_in_unit(unit.nanometer) for j in range(3)] for i in range(3)], dtype=np.float64)
        return solv_pdb, p_nm, v_nm, b_nm

    def _run_smd_direction(
        direction: str,
        solv_pdb: Path,
        init_pos_nm: np.ndarray,
        init_vel: np.ndarray,
        init_box_nm: np.ndarray,
    ) -> Path:
        done_flag = seed_dir / f".done_seed_{direction}"
        if done_flag.exists():
            return solv_pdb

        # Group windows by slice_idx; steer sequentially along slices and branch into each n0
        by_slice: dict[int, list[dict[str, Any]]] = {}
        for w in windows:
            by_slice.setdefault(w["slice_idx"], []).append(w)
        slice_order = sorted(by_slice.keys())
        if direction == "rev":
            slice_order = list(reversed(slice_order))

        sim, _, _, _ = _create_hmr_simulation(
            solv_pdb, sys_key, holo_ref,
            d0_nm=by_slice[slice_order[0]][0]["d0_nm"],
            n0_val=by_slice[slice_order[0]][0]["n0"],
            k_d=k_d, k_n=k_n, temp_k=temp_k, dt_fs=dt_fs,
            platform_name=platform_name, gpu_index=gpu_index, cpu_threads=cpu_threads,
        )
        _set_context_from_npz(sim.context, init_pos_nm, init_vel, init_box_nm)

        steps_per_win = 150 if dry_test else max(100, int(round((smd_ns * 1e6) / (dt_fs * len(windows)))))
        for s_idx in slice_order:
            ws = sorted(by_slice[s_idx], key=lambda x: x["n0"], reverse=(direction == "fwd"))
            for w in ws:
                sim.context.setParameter("d0", w["d0_nm"])
                sim.context.setParameter("n0", w["n0"])
                sim.step(steps_per_win)
                _save_state_npz(seed_dir / f"seed_{direction}_w{w['win']:02d}.npz", sim)

        done_flag.write_text(f"DONE {direction}\n")
        return solv_pdb

    rev_solv_pdb: Path | None = None
    fwd_solv_pdb: Path | None = None

    if "rev" in directions or closed_struct is None or not closed_struct.exists():
        open_solv_pdb, open_p, open_v, open_b = _prepare_and_equilibrate("open", open_struct)
        rev_solv_pdb = _run_smd_direction("rev", open_solv_pdb, open_p, open_v, open_b)

    if "fwd" in directions:
        if closed_struct is not None and closed_struct.exists():
            closed_solv_pdb, cl_p, cl_v, cl_b = _prepare_and_equilibrate("closed", closed_struct)
        else:
            assert rev_solv_pdb is not None
            closed_solv_pdb = rev_solv_pdb
            d_cl = np.load(seed_dir / "seed_rev_w00.npz")
            cl_p, cl_v, cl_b = d_cl["pos_nm"], d_cl["vel"], d_cl["box_nm"]
        fwd_solv_pdb = _run_smd_direction("fwd", closed_solv_pdb, cl_p, cl_v, cl_b)

    return fwd_solv_pdb, rev_solv_pdb


def _reus_worker(
    conn: Any,
    solv_pdb_str: str,
    sys_key: str,
    holo_cif_str: str,
    k_d: float,
    k_n: float,
    temp_k: float,
    dt_fs: float,
    platform_name: str,
    gpu_index: int,
    cpu_threads: int,
    init_replicas: list[tuple[int, float, float, np.ndarray, np.ndarray, np.ndarray]],
) -> None:
    """Persistent OpenMM worker holding dedicated Contexts per assigned replica.

    Replica swaps update ONLY (d0, n0) parameters via setParameter() with zero
    setPositions/Velocities or neighbor-list rebuild overhead.
    """
    holo_ref = extract_holo_reference(holo_cif_str, sys_key)
    d_max_corr = float(SYSTEM_SPECS[sys_key]["d_max_corr_nm"])
    rep_sims: dict[int, tuple[app.Simulation, dict[str, Any]]] = {}
    idx_ref: dict[str, Any] = {}
    for rep_id, d0_nm, n0_val, pos_nm, vel, box_nm in init_replicas:
        sim, cv_f, idx_ref, _ = _create_hmr_simulation(
            Path(solv_pdb_str), sys_key, holo_ref,
            d0_nm=d0_nm, n0_val=n0_val, k_d=k_d, k_n=k_n,
            temp_k=temp_k, dt_fs=dt_fs,
            platform_name=platform_name, gpu_index=gpu_index, cpu_threads=cpu_threads,
        )
        _set_context_from_npz(sim.context, pos_nm, vel, box_nm)
        rep_sims[rep_id] = (sim, {"cv": cv_f, "last_aux": {"n_water_cleft": float("nan"), "rigid_tag_bb_clashes": float("nan"), "n_HB_b3b4": float("nan")}})

    while True:
        msg = conn.recv()
        if msg is None:
            break
        if isinstance(msg, tuple) and len(msg) == 2 and msg[0] == "SAVE":
            save_dir = Path(msg[1])
            for rid, (sim, _) in rep_sims.items():
                _save_state_npz(save_dir / f"last_rep_{rid:02d}.npz", sim)
            conn.send(True)
            continue
        # msg is list of (rep_id, win_idx, d0_nm, n0_val, n_steps, sample_every, do_aux)
        results = []
        for rep_id, win_idx, d0_nm, n0_val, n_steps, sample_every, do_aux in msg:
            sim, meta = rep_sims[rep_id]
            cv_f = meta["cv"]
            sim.context.setParameter("d0", float(d0_nm))
            sim.context.setParameter("n0", float(n0_val))

            samples: list[dict[str, float]] = []
            done = 0
            while done < n_steps:
                chunk = min(sample_every, n_steps - done)
                sim.step(chunk)
                done += chunk
                d_cv, n_cv, core_rmsd_cv = cv_f.getCollectiveVariableValues(sim.context)
                assert math.isfinite(d_cv) and math.isfinite(n_cv), f"NaN CV in rep {rep_id} win {win_idx}"

                u_umb = 0.5 * k_d * (d_cv - d0_nm) ** 2 + 0.5 * k_n * (n_cv - n0_val) ** 2
                u_core = 0.5 * 5000.0 * max(0.0, core_rmsd_cv - 0.30) ** 2
                u_corr = 0.5 * 2000.0 * max(0.0, d_cv - d_max_corr) ** 2

                if do_aux and done >= n_steps:
                    st = sim.context.getState(getPositions=True)
                    bv = st.getPeriodicBoxVectors()
                    box_A = np.array([bv[0][0].value_in_unit(unit.angstrom), bv[1][1].value_in_unit(unit.angstrom), bv[2][2].value_in_unit(unit.angstrom)])
                    pos_A = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
                    cvs = compute_frame_cvs(pos_A, idx_ref, holo_ref, box_lengths_A=box_A)
                    meta["last_aux"] = {
                        "n_water_cleft": float(cvs["n_water_cleft"]),
                        "rigid_tag_bb_clashes": float(cvs["rigid_tag_bb_clashes"]),
                        "n_HB_b3b4": float(cvs["n_HB_b3b4"]),
                    }

                samples.append({
                    "d_wall_A": float(d_cv * 10.0),
                    "n_HB_cross": float(n_cv),
                    "core_rmsd_A": float(core_rmsd_cv * 10.0),
                    "u_umb_kj": float(u_umb),
                    "u_core_kj": float(u_core),
                    "u_corr_kj": float(u_corr),
                    **meta["last_aux"],
                })
            results.append((rep_id, win_idx, samples))
        conn.send(results)


def run_reus_half(
    direction: str,
    workdir: Path,
    solv_pdb: Path,
    sys_key: str,
    holo_cif: Path,
    windows: list[dict[str, Any]],
    swap_pair_sets: list[list[tuple[int, int]]],
    k_d: float,
    k_n: float,
    temp_k: float,
    dt_fs: float,
    ns_per_win: float,
    swap_ps: float,
    sample_ps: float,
    platform_name: str,
    gpus: list[int],
    workers_per_gpu: int,
    cpu_threads: int,
    seed_rng: int = 2026,
) -> dict[str, Any]:
    """Run one directional REUS half (fwd or rev) across all active windows."""
    half_dir = workdir / f"reus_{direction}"
    half_dir.mkdir(parents=True, exist_ok=True)
    done_flag = half_dir / f".done_reus_{direction}"
    meta_json = half_dir / f"reus_{direction}_summary.json"
    resume_json = half_dir / "reus_resume_state.json"
    extending = False
    prev_meta: dict[str, Any] = {}
    if done_flag.exists() and meta_json.exists():
        prev_meta = json.loads(meta_json.read_text())
        prev_ns = float(prev_meta.get("ns_per_win", 0.0))
        if prev_ns >= ns_per_win - 1e-6:
            print(f"SKIP reus_{direction}: {done_flag} exists (ns_per_win={prev_ns})", flush=True)
            return prev_meta
        if resume_json.exists() and all((half_dir / f"last_rep_{w['win']:02d}.npz").exists() for w in windows):
            extending = True
            done_flag.unlink(missing_ok=True)
            print(f"EXTEND reus_{direction}: {prev_ns:.2f} -> {ns_per_win:.2f} ns/win", flush=True)

    # Load seeds (or resume states) & assign each replica permanently to one worker's Context
    seed_dir = workdir / "seeds"
    win_ids = [w["win"] for w in windows]
    win_lookup = {w["win"]: w for w in windows}
    if platform_name.upper() == "CPU":
        worker_gpus = [0]
        n_workers = min(len(windows), max(1, workers_per_gpu))
    else:
        worker_gpus = [g for g in gpus for _ in range(workers_per_gpu)]
        n_workers = min(len(windows), len(worker_gpus))

    worker_init: list[list[tuple[int, float, float, np.ndarray, np.ndarray, np.ndarray]]] = [[] for _ in range(n_workers)]
    rep_to_worker: dict[int, int] = {}
    win_to_rep: dict[int, int] = {}
    rep_cvs: dict[int, tuple[float, float]] = {}

    rstate: dict[str, Any] = {}
    if extending:
        rstate = json.loads(resume_json.read_text())
        start_cyc = int(rstate["completed_cycles"])
        win_to_rep = {int(k): int(v) for k, v in rstate["win_to_rep"].items()}
        rep_to_win = {r: w for w, r in win_to_rep.items()}
        swap_attempts = int(rstate["swap_attempts"])
        swap_accepts = int(rstate["swap_accepts"])
        edge_stats = rstate["edge_stats"]
        prev_wall_s = float(prev_meta.get("wall_s", 0.0))
        for idx_w, w in enumerate(windows):
            rep_id = w["win"]
            cur_wid = rep_to_win[rep_id]
            cur_w = win_lookup[cur_wid]
            w_slot = idx_w % n_workers
            d = np.load(half_dir / f"last_rep_{rep_id:02d}.npz")
            worker_init[w_slot].append((rep_id, cur_w["d0_nm"], cur_w["n0"], d["pos_nm"], d["vel"], d["box_nm"]))
            rep_to_worker[rep_id] = w_slot
            rep_cvs[rep_id] = (cur_w["d0_A"], cur_w["n0"])
    else:
        start_cyc = 0
        swap_attempts = 0
        swap_accepts = 0
        edge_stats = {}
        prev_wall_s = 0.0
        for idx_w, w in enumerate(windows):
            wid = w["win"]
            rep_id = wid
            w_slot = idx_w % n_workers
            d = np.load(seed_dir / f"seed_{direction}_w{wid:02d}.npz")
            worker_init[w_slot].append((rep_id, w["d0_nm"], w["n0"], d["pos_nm"], d["vel"], d["box_nm"]))
            rep_to_worker[rep_id] = w_slot
            win_to_rep[wid] = rep_id
            rep_cvs[rep_id] = (w["d0_A"], w["n0"])

    steps_per_swap = max(1, int(round((swap_ps * 1000.0) / dt_fs)))
    sample_every = max(1, int(round((sample_ps * 1000.0) / dt_fs)))
    n_cycles = max(1, int(round((ns_per_win * 1000.0) / swap_ps)))

    # Spawn persistent worker pool
    ctx_mp = mp.get_context("spawn")
    workers: list[tuple[mp.Process, Any]] = []
    for wi in range(n_workers):
        parent_conn, child_conn = ctx_mp.Pipe()
        g_idx = worker_gpus[wi % len(worker_gpus)]
        proc = ctx_mp.Process(
            target=_reus_worker,
            args=(
                child_conn, str(solv_pdb), sys_key, str(holo_cif),
                k_d, k_n, temp_k, dt_fs, platform_name, g_idx, cpu_threads, worker_init[wi],
            ),
        )
        proc.start()
        workers.append((proc, parent_conn))

    # Open per-window output TSVs
    cols = [
        "cycle", "time_ps", "replica_id", "d_wall_A", "n_HB_cross",
        "core_rmsd_A", "u_umb_kj", "u_core_kj", "u_corr_kj",
        "n_water_cleft", "rigid_tag_bb_clashes", "n_HB_b3b4",
    ]
    tsv_files = {}
    for wid in win_ids:
        p = half_dir / f"reus_cv_win{wid:02d}.tsv"
        if not (extending and p.exists()):
            p.write_text("\t".join(cols) + "\n")
        tsv_files[wid] = open(p, "a")

    beta = 1.0 / (KB_KJ_MOL_K * temp_k)
    rng = np.random.default_rng(seed_rng + (0 if direction == "fwd" else 1000))
    if extending and "rng_state" in rstate:
        rng.bit_generator.state = rstate["rng_state"]
    active_set = set(win_ids)
    filtered_pair_sets = [
        [(a, b) for (a, b) in ps if a in active_set and b in active_set]
        for ps in swap_pair_sets
    ]
    filtered_pair_sets = [ps for ps in filtered_pair_sets if ps]

    t0 = time.time()

    try:
        for cyc in range(start_cyc, n_cycles):
            do_aux = (cyc % 5 == 0)
            batches: list[list[tuple[int, int, float, float, int, int, bool]]] = [[] for _ in range(n_workers)]
            for wid in win_ids:
                rep_id = win_to_rep[wid]
                w = win_lookup[wid]
                batches[rep_to_worker[rep_id]].append(
                    (rep_id, wid, w["d0_nm"], w["n0"], steps_per_swap, sample_every, do_aux)
                )
            for wi, b in enumerate(batches):
                if b:
                    workers[wi][1].send(b)
            for wi, b in enumerate(batches):
                if not b:
                    continue
                for rep_id, wid, samples in workers[wi][1].recv():
                    rep_cvs[rep_id] = (samples[-1]["d_wall_A"], samples[-1]["n_HB_cross"])
                    fh = tsv_files[wid]
                    for s_i, s in enumerate(samples):
                        t_ps = cyc * swap_ps + (s_i + 1) * sample_ps
                        nw_s = "nan" if not math.isfinite(s["n_water_cleft"]) else str(int(round(s["n_water_cleft"])))
                        cl_s = "nan" if not math.isfinite(s["rigid_tag_bb_clashes"]) else str(int(round(s["rigid_tag_bb_clashes"])))
                        fh.write(
                            f"{cyc}\t{t_ps:.2f}\t{rep_id}\t"
                            f"{s['d_wall_A']:.5f}\t{s['n_HB_cross']:.5f}\t"
                            f"{s['core_rmsd_A']:.4f}\t{s['u_umb_kj']:.4f}\t"
                            f"{s['u_core_kj']:.4f}\t{s['u_corr_kj']:.4f}\t"
                            f"{nw_s}\t{cl_s}\t"
                            f"{s['n_HB_b3b4']:.4f}\n"
                        )
                    fh.flush()

            # Attempt disjoint Metropolis swaps by swapping window assignments (no state copying!)
            if filtered_pair_sets:
                pset = filtered_pair_sets[cyc % len(filtered_pair_sets)]
                for wi, wj in pset:
                    w_i_meta, w_j_meta = win_lookup[wi], win_lookup[wj]
                    ri, rj = win_to_rep[wi], win_to_rep[wj]
                    di_a, ni = rep_cvs[ri]
                    dj_a, nj = rep_cvs[rj]
                    di_nm, dj_nm = di_a / 10.0, dj_a / 10.0

                    u_ii = 0.5 * k_d * (di_nm - w_i_meta["d0_nm"]) ** 2 + 0.5 * k_n * (ni - w_i_meta["n0"]) ** 2
                    u_jj = 0.5 * k_d * (dj_nm - w_j_meta["d0_nm"]) ** 2 + 0.5 * k_n * (nj - w_j_meta["n0"]) ** 2
                    u_ij = 0.5 * k_d * (dj_nm - w_i_meta["d0_nm"]) ** 2 + 0.5 * k_n * (nj - w_i_meta["n0"]) ** 2
                    u_ji = 0.5 * k_d * (di_nm - w_j_meta["d0_nm"]) ** 2 + 0.5 * k_n * (ni - w_j_meta["n0"]) ** 2
                    delta = beta * ((u_ij + u_ji) - (u_ii + u_jj))

                    key = f"{wi}-{wj}"
                    st_arr = edge_stats.setdefault(key, [0, 0])
                    st_arr[0] += 1
                    swap_attempts += 1
                    if delta <= 0.0 or rng.random() < math.exp(-delta):
                        win_to_rep[wi], win_to_rep[wj] = rj, ri
                        st_arr[1] += 1
                        swap_accepts += 1
        for _, conn in workers:
            conn.send(("SAVE", str(half_dir)))
        for _, conn in workers:
            conn.recv()
        resume_json.write_text(json.dumps({
            "completed_cycles": n_cycles,
            "win_to_rep": {str(k): v for k, v in win_to_rep.items()},
            "swap_attempts": swap_attempts,
            "swap_accepts": swap_accepts,
            "edge_stats": edge_stats,
            "rng_state": rng.bit_generator.state,
        }) + "\n")
    finally:
        for fh in tsv_files.values():
            fh.close()
        for proc, conn in workers:
            conn.send(None)
            proc.join(timeout=15)

    wall_s = prev_wall_s + (time.time() - t0)
    agg_ns = (len(win_ids) * n_cycles * swap_ps) / 1000.0
    ns_per_day_total = (agg_ns / wall_s) * 86400.0 if wall_s > 0 else 0.0
    n_gpus_used = 1 if platform_name.upper() == "CPU" else len(set(gpus))
    ns_per_day_gpu = ns_per_day_total / max(1, n_gpus_used)
    acc_rate = (swap_accepts / swap_attempts) if swap_attempts > 0 else 0.0

    summary = {
        "direction": direction,
        "sys_key": sys_key,
        "n_windows": len(win_ids),
        "ns_per_win": (n_cycles * swap_ps) / 1000.0,
        "agg_ns": agg_ns,
        "wall_s": wall_s,
        "ns_per_day_total": ns_per_day_total,
        "ns_per_day_per_gpu": ns_per_day_gpu,
        "swap_attempts": swap_attempts,
        "swap_accepts": swap_accepts,
        "acceptance_rate": acc_rate,
        "edge_stats": edge_stats,
    }
    meta_json.write_text(json.dumps(summary, indent=2) + "\n")
    done_flag.write_text(f"DONE {direction} acc={acc_rate:.4f}\n")
    return summary


def main() -> None:
    p = argparse.ArgumentParser(description="Option 1 Part D: Corridor 2D REUS PMF Runner")
    p.add_argument("--sys-key", required=True, choices=sorted(SYSTEM_SPECS.keys()))
    p.add_argument("--workdir", required=True, type=Path)
    p.add_argument("--closed-struct", type=Path, default=None)
    p.add_argument("--open-struct", required=True, type=Path)
    p.add_argument("--holo-cif", required=True, type=Path)
    p.add_argument("--k-d", type=float, default=1200.0)
    p.add_argument("--k-n", type=float, default=7.0)
    p.add_argument("--temp-k", type=float, default=310.0)
    p.add_argument("--dt-fs", type=float, default=2.0)
    p.add_argument("--smd-ns", type=float, default=5.0)
    p.add_argument("--ns-per-win", type=float, default=5.0)
    p.add_argument("--swap-ps", type=float, default=2.0)
    p.add_argument("--sample-ps", type=float, default=1.0)
    p.add_argument("--platform", type=str, default="CUDA")
    p.add_argument("--gpus", type=str, default="0,1")
    p.add_argument("--workers-per-gpu", type=int, default=2)
    p.add_argument("--cpu-threads", type=int, default=2)
    p.add_argument("--win-subset", type=str, default=None, help="Comma-separated window indices (e.g. 0,3,6,9 for dry test)")
    p.add_argument("--dry-test", action="store_true")
    args = p.parse_args()

    args.workdir.mkdir(parents=True, exist_ok=True)
    full_grid = build_corridor_grid(args.sys_key)
    if args.win_subset:
        keep = {int(x) for x in args.win_subset.split(",")}
        active_windows = [w for w in full_grid if w["win"] in keep]
        # Build sequential chain pairs for subset dry test
        swap_sets = [
            [(active_windows[i]["win"], active_windows[i + 1]["win"]) for i in range(0, len(active_windows) - 1, 2)],
            [(active_windows[i]["win"], active_windows[i + 1]["win"]) for i in range(1, len(active_windows) - 1, 2)],
        ]
    else:
        active_windows = full_grid
        swap_sets = build_swap_pair_sets(full_grid)

    # Save grid metadata for MBAR analyzer
    (args.workdir / "corridor_grid.json").write_text(json.dumps({
        "sys_key": args.sys_key,
        "k_d": args.k_d,
        "k_n": args.k_n,
        "temp_k": args.temp_k,
        "windows": active_windows,
    }, indent=2) + "\n")

    gpus = [int(g) for g in args.gpus.split(",") if g.strip() != ""]
    fwd_solv, rev_solv = generate_bidirectional_seeds(
        args.workdir, args.sys_key, args.closed_struct, args.open_struct, args.holo_cif,
        active_windows, args.k_d, args.k_n, args.temp_k, args.dt_fs, args.smd_ns,
        args.platform, gpus[0] if gpus else 0, args.cpu_threads, dry_test=args.dry_test,
    )

    fwd_sum = run_reus_half(
        "fwd", args.workdir, fwd_solv, args.sys_key, args.holo_cif,
        active_windows, swap_sets, args.k_d, args.k_n, args.temp_k, args.dt_fs,
        args.ns_per_win, args.swap_ps, args.sample_ps,
        args.platform, gpus, args.workers_per_gpu, args.cpu_threads,
    )
    rev_sum = run_reus_half(
        "rev", args.workdir, rev_solv, args.sys_key, args.holo_cif,
        active_windows, swap_sets, args.k_d, args.k_n, args.temp_k, args.dt_fs,
        args.ns_per_win, args.swap_ps, args.sample_ps,
        args.platform, gpus, args.workers_per_gpu, args.cpu_threads,
    )
    print(json.dumps({"fwd": fwd_sum, "rev": rev_sum}, indent=2))


if __name__ == "__main__":
    main()
