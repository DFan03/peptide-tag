#!/usr/bin/env python3
"""Neon-Specified Real-Artifact Dry Tests for Option 1 Part C (3 tests) & Part D (5 tests).

Designed to run strictly on cloud CPU (OpenMM CPU platform, 1-2 threads) without
interfering with running GPU 0/1 processes or touching GPUs 2,3.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
import tempfile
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

from analyze_2d_pmf_mbar import run_synthetic_known_pmf_test
from cv_common import (
    SYSTEM_SPECS,
    build_cv_forces,
    compute_frame_cvs,
    extract_holo_reference,
    load_structure,
    prepare_solvated_apo_system,
    resolve_cv_indices,
)
from run_apo_bidir_md import run_apo_md, score_existing_dcd
from run_corridor_2d_reus_pmf import (
    _create_hmr_simulation,
    build_corridor_grid,
    build_swap_pair_sets,
    generate_bidirectional_seeds,
    run_reus_half,
)

INP_DIR = Path("<DATA_ROOT>/peptide_tag/option1_apo/inputs")


def test_c1_input_verification() -> dict[str, Any]:
    """C1: Verify t=0 d_wall, n_HB_cross/n_NO_lt35, and 0-Tag stripped lengths on all staged inputs."""
    checks = [
        ("mpnn3_apo_open", "bb08_s1_mpnn3", "mpnn3_apo_open.cif", "mpnn3_holo.cif", 16.69, 0, 106),
        ("mpnn3_apo_closed", "bb08_s1_mpnn3", "mpnn3_apo_closed.cif", "mpnn3_holo.cif", 5.36, 5, 106),
        ("res3_apo_open", "bb08_s1_res3", "res3_apo_open.cif", "res3_holo.cif", 13.64, 0, 106),
        ("res3_apo_closed", "bb08_s1_res3", "res3_apo_closed.cif", "res3_holo.cif", 5.59, 3, 106),
        ("bb04_v04_apo_open", "bb04_v04", "bb04_v04_apo_open.cif", "bb04_v04_holo.cif", 17.07, 0, 102),
        ("v43_bb03_apo_open", "v43_bb03", "v43_bb03_apo_open.pdb", "v43_bb03_holo.cif", 14.64, 0, 102),
        ("spy003_apo_open", "spy003", "spy003_apo_open.pdb", "spy003_holo.cif", 26.68, 0, 116),
        ("spy003_apo_closed", "spy003", "spy003_apo_closed.cif", "spy003_holo.cif", 6.17, 7, 116),
    ]
    rows = []
    for label, sys_key, fname, holo_f, exp_d, exp_no, exp_nres in checks:
        top, pos = load_structure(INP_DIR / fname)
        chains = [c.id for c in top.chains()]
        n_res = top.getNumResidues()
        assert chains == ["A"], f"{label}: unexpected chains {chains}"
        assert n_res == exp_nres, f"{label}: N_res={n_res} != {exp_nres}"
        idx = resolve_cv_indices(top, sys_key)
        holo_ref = extract_holo_reference(INP_DIR / holo_f, sys_key)
        pos_A = np.array(pos.value_in_unit(unit.angstrom))
        cvs = compute_frame_cvs(pos_A, idx, holo_ref)
        assert abs(cvs["d_wall_A"] - exp_d) <= 0.15, f"{label}: d_wall={cvs['d_wall_A']:.3f} vs {exp_d}"
        assert abs(cvs["n_NO_lt35"] - exp_no) <= 0.5, f"{label}: n_NO_lt35={cvs['n_NO_lt35']} vs {exp_no}"
        rows.append({
            "label": label,
            "n_res": n_res,
            "chains": chains,
            "d_wall_A": round(cvs["d_wall_A"], 3),
            "exp_d_wall_A": exp_d,
            "n_HB_smooth": round(cvs["n_HB_cross"], 3),
            "n_NO_lt35": int(cvs["n_NO_lt35"]),
            "exp_n_NO_lt35": exp_no,
            "core_rmsd_A": round(cvs["core_rmsd_A"], 3),
        })
    return {"PASS": True, "rows": rows}


def test_c2_retrospective_dcd(tmp_root: Path) -> dict[str, Any]:
    """C2: Retrospective CV scoring on finished cloud DCDs (v43_bb03_apo & bb04_pretriad_apo)."""
    s_v43 = score_existing_dcd(
        dcd_path=Path("<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_md/v43_bb03_apo_310K/v43_bb03_apo_310K.dcd"),
        solvated_pdb=Path("<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_md/v43_bb03_apo_310K/v43_bb03_apo_310K_solvated.pdb"),
        sys_key="v43_bb03",
        holo_cif=INP_DIR / "v43_bb03_holo.cif",
        out_tsv=tmp_root / "c2_v43_bb03_cv.tsv",
    )
    assert 5.8 <= s_v43["mean_d_wall_A"] <= 6.2, f"v43 mean d_wall={s_v43['mean_d_wall_A']}"
    assert s_v43["mean_n_HB_cross"] >= 5.5, f"v43 n_HB={s_v43['mean_n_HB_cross']}"
    assert s_v43["p_open"] == 0.0, f"v43 p_open={s_v43['p_open']}"

    s_bb04 = score_existing_dcd(
        dcd_path=Path("<DATA_ROOT>/peptide_tag/r2_md/bb04_md/bb04_pretriad_apo_310K/bb04_pretriad_apo_310K.dcd"),
        solvated_pdb=Path("<DATA_ROOT>/peptide_tag/r2_md/bb04_md/bb04_pretriad_apo_310K/bb04_pretriad_apo_310K_solvated.pdb"),
        sys_key="bb04_pretriad",
        holo_cif=Path("<DATA_ROOT>/peptide_tag/r2_md/bb04_inputs/arm1a_bb04_pretriad_clip__s01__holo_seed-101_sample-4_model.cif"),
        out_tsv=tmp_root / "c2_bb04_pretriad_cv.tsv",
    )
    assert 14.5 <= s_bb04["mean_d_wall_A"] <= 16.5, f"bb04 mean d_wall={s_bb04['mean_d_wall_A']}"
    assert s_bb04["mean_n_HB_cross"] <= 0.2, f"bb04 n_HB={s_bb04['mean_n_HB_cross']}"
    assert s_bb04["p_open"] >= 0.95, f"bb04 p_open={s_bb04['p_open']}"

    return {
        "PASS": True,
        "v43_bb03_apo_310K": {k: s_v43[k] for k in ("n_frames", "mean_d_wall_A", "mean_n_HB_cross", "p_open", "mean_core_rmsd_A")},
        "bb04_pretriad_apo_310K": {k: s_bb04[k] for k in ("n_frames", "mean_d_wall_A", "mean_n_HB_cross", "p_open", "mean_core_rmsd_A")},
    }


def test_c3_smoke_md(
    tmp_root: Path,
    platform_name: str = "CPU",
    cpu_threads: int = 2,
    dry_steps: int = 500,
) -> dict[str, Any]:
    """C3: OpenMM dt=2.0 fs NO HMR smoke test on mpnn3_apo_closed."""
    is_cuda = platform_name.upper() == "CUDA"
    res = run_apo_md(
        run_tag="mpnn3_apo_closed_smoke",
        sys_key="bb08_s1_mpnn3",
        input_struct=INP_DIR / "mpnn3_apo_closed.cif",
        holo_ref_cif=INP_DIR / "mpnn3_holo.cif",
        outdir=tmp_root / "c3_smoke",
        temp_k=310.0,
        duration_ns=0.1,
        dt_fs=2.0,
        platform_name=platform_name,
        gpu_index=0,
        cpu_threads=cpu_threads,
        dry_test=True,
        dry_steps=dry_steps,
    )
    tsv_path = tmp_root / "c3_smoke" / "mpnn3_apo_closed_smoke" / "cv_timeseries.tsv"
    assert tsv_path.exists() and len(tsv_path.read_text().splitlines()) > 5
    if is_cuda and dry_steps >= 50000:
        assert 300.0 <= res["mean_temp_K"] <= 320.0, f"T={res['mean_temp_K']}"
        assert 0.99 <= res["mean_density_g_cm3"] <= 1.06, f"rho={res['mean_density_g_cm3']}"
        assert res["ns_per_day"] >= 400.0, f"throughput={res['ns_per_day']}"
    else:
        assert 280.0 <= res["mean_temp_K"] <= 340.0
        assert 0.97 <= res["mean_density_g_cm3"] <= 1.05
    return {
        "PASS": True,
        "platform": ("CUDA (RTX 4090)" if is_cuda else f"CPU ({cpu_threads} threads)"),
        "dry_steps": dry_steps,
        "sim_ps": round(dry_steps * 2.0 / 1000.0, 2),
        "dt_fs": 2.0,
        "hmr": False,
        "mean_temp_K": round(res["mean_temp_K"], 2),
        "mean_density_g_cm3": round(res["mean_density_g_cm3"], 4),
        "mean_d_wall_A": round(res["mean_d_wall_A"], 3),
        "mean_n_HB_cross": round(res["mean_n_HB_cross"], 3),
        "n_frames": res["n_frames"],
        "ns_per_day": round(res["ns_per_day"], 2),
        "wall_s": round(res["wall_s"], 2),
    }


def _make_vacuum_cv_context(
    cif_path: Path, holo_cif: Path, sys_key: str, d0_nm: float = 1.0, n0: float = 1.0
) -> tuple[openmm.Context, dict[str, openmm.CustomCVForce], dict[str, Any], np.ndarray, dict[str, Any]]:
    top, pos = load_structure(cif_path)
    pos_nm = np.array(pos.value_in_unit(unit.nanometer), dtype=float)
    sys_obj = openmm.System()
    for a in top.atoms():
        m = a.element.mass.value_in_unit(unit.dalton) if a.element is not None else 12.0
        sys_obj.addParticle(m)
    holo_ref = extract_holo_reference(holo_cif, sys_key)
    cv_forces = build_cv_forces(sys_obj, top, sys_key, holo_ref, d0_nm=d0_nm, n0_val=n0)
    idx = resolve_cv_indices(top, sys_key)
    ctx = openmm.Context(
        sys_obj,
        openmm.VerletIntegrator(0.001),
        openmm.Platform.getPlatformByName("CPU"),
        {"Threads": "1"},
    )
    ctx.setPositions(pos_nm * unit.nanometer)
    return ctx, cv_forces, idx, pos_nm, holo_ref


def test_d1_cv_math_and_gradients() -> dict[str, Any]:
    """D1: Verify OpenMM CustomCVForce values & analytical gradients vs finite differences on real CIFs."""
    results = {}
    for label, fn in [("mpnn3_closed", "mpnn3_apo_closed.cif"), ("mpnn3_open", "mpnn3_apo_open.cif")]:
        ctx, cv_forces, idx, pos_nm, holo_ref = _make_vacuum_cv_context(
            INP_DIR / fn, INP_DIR / "mpnn3_holo.cif", "bb08_s1_mpnn3"
        )
        d_wall_om, n_hb_om = cv_forces["umbrella"].getCollectiveVariableValues(ctx)
        (core_rmsd_om,) = cv_forces["core"].getCollectiveVariableValues(ctx)
        u_core_om = ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

        cvs_np = compute_frame_cvs(pos_nm * 10.0, idx, holo_ref)
        err_d_nm = abs(d_wall_om - cvs_np["d_wall_A"] / 10.0)
        err_n = abs(n_hb_om - cvs_np["n_HB_cross"])
        err_rmsd_nm = abs(core_rmsd_om - cvs_np["core_rmsd_A"] / 10.0)

        assert err_d_nm < 1e-5, f"{label}: err_d_nm={err_d_nm}"
        assert err_n < 1e-5, f"{label}: err_n={err_n}"
        assert err_rmsd_nm < 1e-4, f"{label}: err_rmsd_nm={err_rmsd_nm}"
        assert u_core_om == 0.0, f"{label}: u_core_om={u_core_om}"

        grad_check = {}
        if label == "mpnn3_closed":
            # Finite difference check on 10 atoms from W1/W2 (C_beta2/C_beta4)
            rng = np.random.default_rng(7)
            cand_atoms = np.concatenate([idx["w1_ca"], idx["w2_ca"]])
            sel_atoms = rng.choice(cand_atoms, size=10, replace=False)
            delta = 1e-5  # nm
            forces_om = np.array(
                ctx.getState(getForces=True, groups={1}).getForces(asNumpy=True).value_in_unit(unit.kilojoules_per_mole / unit.nanometer)
            )
            max_rel_err = 0.0
            for at_idx in sel_atoms:
                f_fd = np.zeros(3)
                for ax in range(3):
                    p_plus = pos_nm.copy(); p_plus[at_idx, ax] += delta
                    ctx.setPositions(p_plus * unit.nanometer)
                    ep = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                    p_minus = pos_nm.copy(); p_minus[at_idx, ax] -= delta
                    ctx.setPositions(p_minus * unit.nanometer)
                    em = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
                    f_fd[ax] = -(ep - em) / (2.0 * delta)
                ctx.setPositions(pos_nm * unit.nanometer)
                f_an = forces_om[at_idx]
                rel = float(np.linalg.norm(f_an - f_fd) / max(1e-8, float(np.linalg.norm(f_fd))))
                max_rel_err = max(max_rel_err, rel)
            assert max_rel_err < 1e-4, f"max_rel_err={max_rel_err}"
            grad_check = {"n_atoms_tested": 10, "delta_nm": delta, "max_rel_err": max_rel_err}

        results[label] = {
            "d_wall_openmm_A": round(d_wall_om * 10.0, 5),
            "err_d_wall_nm": err_d_nm,
            "n_HB_openmm": round(n_hb_om, 5),
            "err_n_HB": err_n,
            "core_rmsd_openmm_A": round(core_rmsd_om * 10.0, 5),
            "err_core_rmsd_nm": err_rmsd_nm,
            "U_core_kJ_mol": u_core_om,
            **({"grad_fd_check": grad_check} if grad_check else {}),
        }
    return {"PASS": True, **results}


def test_d2_flat_bottom_walls() -> dict[str, Any]:
    """D2: Flat-bottom core_RMSD (>3.0 A) & corridor (d_wall > 20.0 A) activation test."""
    ctx, cv_forces, idx, pos_nm, _ = _make_vacuum_cv_context(
        INP_DIR / "mpnn3_apo_open.cif", INP_DIR / "mpnn3_holo.cif", "bb08_s1_mpnn3"
    )
    u_core_nat = ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    u_corr_nat = ctx.getState(getEnergy=True, groups={3}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    (d_nat_nm, _) = cv_forces["umbrella"].getCollectiveVariableValues(ctx)
    (rmsd_nat_nm,) = cv_forces["core"].getCollectiveVariableValues(ctx)
    assert u_core_nat == 0.0 and u_corr_nat == 0.0

    # Test 1.15x core scaling + 1.45x core scaling (> 3.5 A) and displace W2 to d_wall = 22.0 A
    p_115 = pos_nm.copy()
    core_idx = idx["core_ca"]
    core_com = p_115[core_idx].mean(axis=0)
    p_115[core_idx] = core_com + 1.15 * (p_115[core_idx] - core_com)
    ctx.setPositions(p_115 * unit.nanometer)
    (rmsd_115_nm,) = cv_forces["core"].getCollectiveVariableValues(ctx)

    p_pert = pos_nm.copy()
    p_pert[core_idx] = core_com + 1.45 * (p_pert[core_idx] - core_com)
    # Displace all W2 CA (and W2 res) along W1->W2 vector so d_wall == 22.0 A (2.20 nm)
    w1_c = p_pert[idx["w1_ca"]].mean(axis=0)
    w2_c = p_pert[idx["w2_ca"]].mean(axis=0)
    u_vec = (w2_c - w1_c) / np.linalg.norm(w2_c - w1_c)
    cur_d_nm = float(np.linalg.norm(w2_c - w1_c))
    shift_nm = (2.20 - cur_d_nm) * u_vec
    p_pert[idx["w2_ca"]] += shift_nm
    ctx.setPositions(p_pert * unit.nanometer)
    (d_pert_nm, _) = cv_forces["umbrella"].getCollectiveVariableValues(ctx)
    (rmsd_pert_nm,) = cv_forces["core"].getCollectiveVariableValues(ctx)
    u_core_pert = ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    u_corr_pert = ctx.getState(getEnergy=True, groups={3}).getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)

    assert rmsd_pert_nm > 0.35, f"Expected core_RMSD > 3.5 A, got {rmsd_pert_nm*10:.2f} A"
    assert abs(d_pert_nm - 2.20) < 1e-4
    assert u_core_pert > 0.0 and u_corr_pert > 0.0
    return {
        "PASS": True,
        "native_open": {
            "d_wall_A": round(d_nat_nm * 10.0, 3),
            "core_rmsd_A": round(rmsd_nat_nm * 10.0, 3),
            "U_core_kJ_mol": u_core_nat,
            "U_corr_kJ_mol": u_corr_nat,
        },
        "core_1p15x_rmsd_A": round(rmsd_115_nm * 10.0, 3),
        "perturbed_1p45x_d22A": {
            "d_wall_A": round(d_pert_nm * 10.0, 3),
            "core_rmsd_A": round(rmsd_pert_nm * 10.0, 3),
            "U_core_kJ_mol": round(u_core_pert, 3),
            "U_corr_kJ_mol": round(u_corr_pert, 3),
        },
    }


def test_d3_mini_reus(
    tmp_root: Path,
    platform_name: str = "CPU",
    cpu_threads: int = 2,
    ns_per_win: float = 0.050,
    workers_per_gpu: int = 1,
) -> dict[str, Any]:
    """D3: 4-window mini-REUS exchange & overlap dry run (4 fs HMR)."""
    is_cuda = platform_name.upper() == "CUDA"
    workdir = tmp_root / "d3_mini_reus"
    workdir.mkdir(parents=True, exist_ok=True)
    windows = [
        {"win": 0, "band": 1, "slice_idx": 0, "n_idx": 0, "d0_A": 5.2, "d0_nm": 0.52, "n0": 5.0},
        {"win": 1, "band": 1, "slice_idx": 1, "n_idx": 0, "d0_A": 6.0, "d0_nm": 0.60, "n0": 4.2},
        {"win": 2, "band": 1, "slice_idx": 2, "n_idx": 0, "d0_A": 6.8, "d0_nm": 0.68, "n0": 3.4},
        {"win": 3, "band": 1, "slice_idx": 3, "n_idx": 0, "d0_A": 7.6, "d0_nm": 0.76, "n0": 2.6},
    ]
    swap_sets = [[(0, 1), (2, 3)], [(1, 2)]]
    k_d_cal = 1200.0
    k_n_cal = 7.0
    fwd_solv, _ = generate_bidirectional_seeds(
        workdir, "bb08_s1_mpnn3",
        INP_DIR / "mpnn3_apo_closed.cif", INP_DIR / "mpnn3_apo_open.cif", INP_DIR / "mpnn3_holo.cif",
        windows, k_d=k_d_cal, k_n=k_n_cal, temp_k=310.0, dt_fs=4.0, smd_ns=0.04,
        platform_name=platform_name, gpu_index=0, cpu_threads=cpu_threads, dry_test=(not is_cuda),
        directions=("fwd",),
    )
    reus_sum = run_reus_half(
        "fwd", workdir, fwd_solv, "bb08_s1_mpnn3", INP_DIR / "mpnn3_holo.cif",
        windows, swap_sets, k_d=k_d_cal, k_n=k_n_cal, temp_k=310.0, dt_fs=4.0,
        ns_per_win=ns_per_win, swap_ps=2.0, sample_ps=1.0,
        platform_name=platform_name, gpus=[0], workers_per_gpu=(workers_per_gpu if is_cuda else 2),
        cpu_threads=max(1, cpu_threads // 2),
    )
    # Check histogram overlap in d_wall between adjacent windows
    win_d = {}
    for wid in range(4):
        arr = np.loadtxt(workdir / "reus_fwd" / f"reus_cv_win{wid:02d}.tsv", delimiter="\t", skiprows=1)
        win_d[wid] = arr[:, 3]
    overlaps = {}
    for i in range(3):
        lo = max(float(np.min(win_d[i])), float(np.min(win_d[i + 1])))
        hi = min(float(np.max(win_d[i])), float(np.max(win_d[i + 1])))
        overlaps[f"w{i}-w{i+1}"] = round(max(0.0, hi - lo), 3)

    assert reus_sum["swap_accepts"] > 0, f"Zero REUS swaps accepted: {reus_sum}"
    assert 0.15 <= reus_sum["acceptance_rate"] <= 0.65, f"Acc rate out of 15-65%: {reus_sum['acceptance_rate']}"
    return {
        "PASS": True,
        "platform": (f"CUDA (RTX 4090, {workers_per_gpu} worker(s))" if is_cuda else f"CPU ({cpu_threads} threads)"),
        "dt_fs": 4.0,
        "hmr_amu": 3.0,
        "k_d_kj_mol_nm2": k_d_cal,
        "k_n_kj_mol": k_n_cal,
        "ns_per_win": reus_sum["ns_per_win"],
        "swap_attempts": reus_sum["swap_attempts"],
        "swap_accepts": reus_sum["swap_accepts"],
        "acceptance_rate": round(reus_sum["acceptance_rate"], 4),
        "win_d_wall_range_A": {f"w{i}": [round(float(np.min(win_d[i])), 2), round(float(np.max(win_d[i])), 2)] for i in range(4)},
        "d_wall_overlap_A": overlaps,
        "ns_per_day_per_gpu": round(reus_sum["ns_per_day_per_gpu"], 2),
        "wall_s": round(reus_sum["wall_s"], 2),
    }


def test_d4_synthetic_mbar() -> dict[str, Any]:
    """D4: Synthetic known-PMF MBAR recovery on exact 40-window corridor grid."""
    res = run_synthetic_known_pmf_test(target_dg_open=2.20, target_dg_dagger=7.50, n_per_win=2500)
    assert res["err_dg_open_kcal"] <= 0.15, f"DeltaG_open error {res['err_dg_open_kcal']} > 0.15"
    assert res["err_dg_dagger_kcal"] <= 0.25, f"DeltaG_dagger error {res['err_dg_dagger_kcal']} > 0.25"
    return {"PASS": True, **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}}


def test_d5_all6_topology_build(tmp_root: Path) -> dict[str, Any]:
    """D5: Build solvated ff19SB+OPC+150mM NaCl topologies & verify exact Table D.2 atom counts for all 6 systems."""
    expected = {
        "bb08_s1_mpnn3": ("mpnn3_apo_closed.cif", 7, 6, 220, 79),
        "bb08_s1_res3": ("res3_apo_closed.cif", 7, 6, 220, 79),
        "bb04_v04": ("bb04_v04_apo_open.cif", 4, 4, 128, 81),
        "v43_bb03": ("v43_bb03_apo_closed.cif", 5, 7, 180, 80),
        "spy003": ("spy003_apo_closed.cif", 6, 7, 160, 87),
        "dog": ("dog_apo.cif", 7, 7, 220, 85),
    }
    report = {}
    for sys_key, (fname, exp_w1, exp_w2, exp_pairs, exp_core) in expected.items():
        sdir = tmp_root / "d5_top" / sys_key
        top, pos, sys_obj, ff_lbl = prepare_solvated_apo_system(
            INP_DIR / fname, sdir / "clean.pdb", sdir / "solv.pdb", hmr_mass_amu=3.0
        )
        idx = resolve_cv_indices(top, sys_key)
        n_hb_pairs = len(idx["h1_n"]) * len(idx["h2_o"]) * 2
        assert len(idx["w1_ca"]) == exp_w1
        assert len(idx["w2_ca"]) == exp_w2
        assert n_hb_pairs == exp_pairs
        assert len(idx["core_ca"]) == exp_core
        report[sys_key] = {
            "ff": ff_lbl,
            "n_atoms_solvated": top.getNumAtoms(),
            "len_W1_CA": len(idx["w1_ca"]),
            "len_W2_CA": len(idx["w2_ca"]),
            "n_HB_pairs": n_hb_pairs,
            "len_core_CA": len(idx["core_ca"]),
        }
    return {"PASS": True, "systems": report}


def test_b3_specB_verification(tmp_root: Path) -> dict[str, Any]:
    """Spec B.3: Verify dt=2.0 fs No-HMR (1.008 amu), 5-system Spec B topology/CV parity, & staged input integrity."""
    # 1. Staged input integrity on all 5 Spec B systems
    spy_open_top, spy_open_pos = load_structure(INP_DIR / "spy003_apo_open.pdb")
    assert [c.id for c in spy_open_top.chains()] == ["A"]
    assert spy_open_top.getNumResidues() == 116
    spy_idx = resolve_cv_indices(spy_open_top, "spy003")
    spy_holo = extract_holo_reference(INP_DIR / "spy003_holo.cif", "spy003")
    spy_open_cvs = compute_frame_cvs(np.array(spy_open_pos.value_in_unit(unit.angstrom)), spy_idx, spy_holo)
    assert spy_open_cvs["d_wall_A"] >= 24.0, f"spy003_open d_wall={spy_open_cvs['d_wall_A']}"
    assert spy_open_cvs["n_HB_cross"] <= 0.2, f"spy003_open n_HB={spy_open_cvs['n_HB_cross']}"

    spy_cl_top, spy_cl_pos = load_structure(INP_DIR / "spy003_apo_closed.cif")
    assert [c.id for c in spy_cl_top.chains()] == ["A"]
    spy_cl_cvs = compute_frame_cvs(np.array(spy_cl_pos.value_in_unit(unit.angstrom)), spy_idx, spy_holo)
    assert 5.8 <= spy_cl_cvs["d_wall_A"] <= 6.5, f"spy003_closed d_wall={spy_cl_cvs['d_wall_A']}"
    assert spy_cl_cvs["n_HB_cross"] >= 5.5, f"spy003_closed n_HB={spy_cl_cvs['n_HB_cross']}"

    # 2. All 5 Spec B systems: topology + No-HMR (1.008 amu) + CV parity + 40-window grid
    spec_b_systems = [
        ("spy003", "spy003", "spy003_apo_closed.cif", "spy003_apo_open.pdb", "spy003_holo.cif", 6, 7, 160, 87, 116),
        ("az01", "bb08_s1_az01", "az01_apo_closed.cif", "az01_apo_open.cif", "az01_holo.cif", 7, 6, 220, 79, 106),
        ("v43_bb03", "v43_bb03", "v43_bb03_apo_closed.cif", "v43_bb03_apo_open.pdb", "v43_bb03_holo.cif", 5, 7, 180, 80, 102),
        ("az18", "bb08_s1_az18", None, "az18_apo_open.cif", "az18_holo.cif", 7, 6, 220, 79, 106),
        ("res3", "bb08_s1_res3", "res3_apo_closed.cif", "res3_apo_open.cif", "res3_holo.cif", 7, 6, 220, 79, 106),
    ]
    sys_report: dict[str, Any] = {}
    for label, sys_key, cl_f, op_f, ho_f, exp_w1, exp_w2, exp_pairs, exp_core, exp_lc in spec_b_systems:
        grid = build_corridor_grid(sys_key)
        assert len(grid) == 40, f"{label}: grid len={len(grid)}"
        sdir = tmp_root / "b3_top" / label
        struct_for_top = INP_DIR / (cl_f if cl_f else op_f)
        top, pos, sys_2fs, ff_lbl = prepare_solvated_apo_system(
            struct_for_top, sdir / "clean.pdb", sdir / "solv.pdb", dt_fs=2.0
        )
        prot_h_masses = [
            sys_2fs.getParticleMass(a.index).value_in_unit(unit.dalton)
            for a in top.atoms()
            if a.residue.name not in ("HOH", "NA", "CL") and a.element is not None and a.element.symbol == "H"
        ]
        assert prot_h_masses, f"{label}: no protein H atoms"
        min_hm = min(prot_h_masses)
        max_hm = max(prot_h_masses)
        assert abs(min_hm - 1.008) < 0.005 and abs(max_hm - 1.008) < 0.005, (
            f"{label}: expected 1.008 amu, got [{min_hm}, {max_hm}]"
        )
        idx = resolve_cv_indices(top, sys_key)
        holo_ref = extract_holo_reference(INP_DIR / ho_f, sys_key)
        n_hb_pairs = len(idx["h1_n"]) * len(idx["h2_o"]) * 2
        assert len(idx["w1_ca"]) == exp_w1
        assert len(idx["w2_ca"]) == exp_w2
        assert n_hb_pairs == exp_pairs
        assert len(idx["core_ca"]) == exp_core
        assert len(holo_ref["core_ca_A"]) == exp_core

        op_top, op_pos = load_structure(INP_DIR / op_f)
        assert [c.id for c in op_top.chains()] == ["A"]
        assert op_top.getNumResidues() == exp_lc
        op_cvs = compute_frame_cvs(np.array(op_pos.value_in_unit(unit.angstrom)), resolve_cv_indices(op_top, sys_key), holo_ref)

        sys_entry: dict[str, Any] = {
            "sys_key": sys_key,
            "ff": ff_lbl,
            "n_atoms_solvated": top.getNumAtoms(),
            "prot_H_mass_amu": [round(min_hm, 4), round(max_hm, 4)],
            "len_W1_CA": len(idx["w1_ca"]),
            "len_W2_CA": len(idx["w2_ca"]),
            "n_HB_pairs": n_hb_pairs,
            "len_core_CA": len(idx["core_ca"]),
            "n_windows": len(grid),
            "open_d_wall_A": round(op_cvs["d_wall_A"], 3),
            "open_n_HB_cross": round(op_cvs["n_HB_cross"], 3),
        }
        if cl_f:
            cl_top, cl_pos = load_structure(INP_DIR / cl_f)
            assert [c.id for c in cl_top.chains()] == ["A"]
            assert cl_top.getNumResidues() == exp_lc
            cl_cvs = compute_frame_cvs(np.array(cl_pos.value_in_unit(unit.angstrom)), resolve_cv_indices(cl_top, sys_key), holo_ref)
            sys_entry["closed_d_wall_A"] = round(cl_cvs["d_wall_A"], 3)
            sys_entry["closed_n_HB_cross"] = round(cl_cvs["n_HB_cross"], 3)
        else:
            sys_entry["closed_mode"] = "NONE (Rev-SMD)"

        # Verify _create_hmr_simulation dt_fs=2.0 vs 4.0 on spy003
        if label == "spy003":
            sim_2, _, _, sys_sim2 = _create_hmr_simulation(
                sdir / "solv.pdb", sys_key, holo_ref,
                d0_nm=0.60, n0_val=4.0, k_d=1200.0, k_n=7.0,
                temp_k=310.0, dt_fs=2.0, platform_name="CPU", gpu_index=0, cpu_threads=1,
            )
            sim2_hm = [
                sys_sim2.getParticleMass(a.index).value_in_unit(unit.dalton)
                for a in sim_2.topology.atoms()
                if a.residue.name not in ("HOH", "NA", "CL") and a.element is not None and a.element.symbol == "H"
            ]
            assert abs(max(sim2_hm) - 1.008) < 0.005, f"_create_hmr_simulation dt=2.0 gave H={max(sim2_hm)}"

            sim_4, _, _, sys_sim4 = _create_hmr_simulation(
                sdir / "solv.pdb", sys_key, holo_ref,
                d0_nm=0.60, n0_val=4.0, k_d=1200.0, k_n=7.0,
                temp_k=310.0, dt_fs=4.0, platform_name="CPU", gpu_index=0, cpu_threads=1,
            )
            sim4_hm = [
                sys_sim4.getParticleMass(a.index).value_in_unit(unit.dalton)
                for a in sim_4.topology.atoms()
                if a.residue.name not in ("HOH", "NA", "CL") and a.element is not None and a.element.symbol == "H"
            ]
            assert abs(max(sim4_hm) - 3.0) < 0.01, f"_create_hmr_simulation dt=4.0 gave H={max(sim4_hm)}"
            sys_entry["create_sim_H_mass_dt2_vs_dt4_amu"] = [round(max(sim2_hm), 4), round(max(sim4_hm), 4)]

        sys_report[label] = sys_entry

    return {
        "PASS": True,
        "spy003_open_check": {"d_wall_A": round(spy_open_cvs["d_wall_A"], 3), "n_HB_cross": round(spy_open_cvs["n_HB_cross"], 3)},
        "spy003_closed_check": {"d_wall_A": round(spy_cl_cvs["d_wall_A"], 3), "n_HB_cross": round(spy_cl_cvs["n_HB_cross"], 3)},
        "systems": sys_report,
    }


def test_b3_reus_smoke(
    tmp_root: Path,
    platform_name: str = "CPU",
    cpu_threads: int = 2,
    ns_per_win: float = 0.004,
    workers_per_gpu: int = 1,
) -> dict[str, Any]:
    """Spec B.3 mini-REUS + resume-extend smoke on spy003 win-subset 0,3,6,9 (k_d=1200, k_n=7, dt=2.0 fs)."""
    is_cuda = platform_name.upper() == "CUDA"
    workdir = tmp_root / "b3_reus_spy003"
    workdir.mkdir(parents=True, exist_ok=True)
    full_grid = build_corridor_grid("spy003")
    keep = {0, 3, 6, 9}
    windows = [w for w in full_grid if w["win"] in keep]
    swap_sets = [
        [(windows[i]["win"], windows[i + 1]["win"]) for i in range(0, len(windows) - 1, 2)],
        [(windows[i]["win"], windows[i + 1]["win"]) for i in range(1, len(windows) - 1, 2)],
    ]
    fwd_solv, _ = generate_bidirectional_seeds(
        workdir, "spy003",
        INP_DIR / "spy003_apo_closed.cif", INP_DIR / "spy003_apo_open.pdb", INP_DIR / "spy003_holo.cif",
        windows, k_d=1200.0, k_n=7.0, temp_k=310.0, dt_fs=2.0, smd_ns=0.04,
        platform_name=platform_name, gpu_index=0, cpu_threads=cpu_threads, dry_test=(not is_cuda),
        directions=("fwd",),
    )
    sum1 = run_reus_half(
        "fwd", workdir, fwd_solv, "spy003", INP_DIR / "spy003_holo.cif",
        windows, swap_sets, k_d=1200.0, k_n=7.0, temp_k=310.0, dt_fs=2.0,
        ns_per_win=ns_per_win, swap_ps=2.0, sample_ps=1.0,
        platform_name=platform_name, gpus=[0], workers_per_gpu=(workers_per_gpu if is_cuda else 2),
        cpu_threads=max(1, cpu_threads // 2),
    )
    # Test seamless checkpoint-resume extension (+ns_per_win)
    sum2 = run_reus_half(
        "fwd", workdir, fwd_solv, "spy003", INP_DIR / "spy003_holo.cif",
        windows, swap_sets, k_d=1200.0, k_n=7.0, temp_k=310.0, dt_fs=2.0,
        ns_per_win=(2.0 * ns_per_win), swap_ps=2.0, sample_ps=1.0,
        platform_name=platform_name, gpus=[0], workers_per_gpu=(workers_per_gpu if is_cuda else 2),
        cpu_threads=max(1, cpu_threads // 2),
    )
    row_counts = {}
    for w in windows:
        lines = (workdir / "reus_fwd" / f"reus_cv_win{w['win']:02d}.tsv").read_text().splitlines()
        row_counts[f"win{w['win']:02d}"] = len(lines) - 1
        times = [float(ln.split("\t")[1]) for ln in lines[1:]]
        assert all(times[i] < times[i + 1] for i in range(len(times) - 1)), f"Non-monotonic time in win {w['win']}"
    return {
        "PASS": True,
        "platform": platform_name,
        "dt_fs": 2.0,
        "hmr_amu": 1.008,
        "k_d": 1200.0,
        "k_n": 7.0,
        "win_subset": [w["win"] for w in windows],
        "ns_per_win_initial": sum1["ns_per_win"],
        "ns_per_win_extended": sum2["ns_per_win"],
        "acceptance_rate_extended": round(sum2["acceptance_rate"], 4),
        "ns_per_day_per_gpu": round(sum2["ns_per_day_per_gpu"], 2),
        "row_counts_after_extend": row_counts,
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Run Option 1 Part C & Part D Neon Dry Tests on cloud")
    p.add_argument("--platform", type=str, default="CPU")
    p.add_argument("--cpu-threads", type=int, default=2)
    p.add_argument("--c3-steps", type=int, default=50000)
    p.add_argument("--d3-ns", type=float, default=0.050)
    p.add_argument("--b3-ns", type=float, default=0.004)
    p.add_argument("--workers-per-gpu", type=int, default=1)
    p.add_argument("--only", type=str, default=None, help="Comma-separated test IDs e.g. C1,C2,D1")
    args = p.parse_args()

    only = {x.strip().upper() for x in args.only.split(",")} if args.only else None
    tmp_root = Path(tempfile.mkdtemp(prefix="opt1_dry_", dir="/tmp"))
    out: dict[str, Any] = {"tmp_root": str(tmp_root)}

    tests = [
        ("C1", lambda: test_c1_input_verification()),
        ("C2", lambda: test_c2_retrospective_dcd(tmp_root)),
        ("C3", lambda: test_c3_smoke_md(tmp_root, platform_name=args.platform, cpu_threads=args.cpu_threads, dry_steps=args.c3_steps)),
        ("D1", lambda: test_d1_cv_math_and_gradients()),
        ("D2", lambda: test_d2_flat_bottom_walls()),
        ("D3", lambda: test_d3_mini_reus(tmp_root, platform_name=args.platform, cpu_threads=args.cpu_threads, ns_per_win=args.d3_ns, workers_per_gpu=args.workers_per_gpu)),
        ("D4", lambda: test_d4_synthetic_mbar()),
        ("D5", lambda: test_d5_all6_topology_build(tmp_root)),
        ("B3", lambda: test_b3_specB_verification(tmp_root)),
        ("B3_REUS", lambda: test_b3_reus_smoke(tmp_root, platform_name=args.platform, cpu_threads=args.cpu_threads, ns_per_win=args.b3_ns, workers_per_gpu=args.workers_per_gpu)),
    ]
    for tid, fn in tests:
        if only is not None and tid not in only:
            continue
        t0 = time.time()
        print(f"=== Running Dry Test {tid} ===", flush=True)
        out[tid] = fn()
        out[tid]["elapsed_s"] = round(time.time() - t0, 2)
        print(f"=== {tid}: PASS ({out[tid]['elapsed_s']} s) ===", flush=True)

    print("\n=== FULL DRY TEST REPORT JSON ===")
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
