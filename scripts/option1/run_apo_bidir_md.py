#!/usr/bin/env python3
"""Stage (i) Bidirectional Unbiased Apo MD Runner & Exact CV Logger (Option 1 Part C).

Force field: AMBER ff19SB + 4-site OPC water + 150 mM NaCl, dt = 2.0 fs (NO HMR).
Supports both live MD simulation and retrospective DCD scoring (--score-dcd).
"""

from __future__ import annotations

import argparse
import json
import math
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
    SYSTEM_SPECS,
    add_backbone_restraint,
    compute_frame_cvs,
    compute_min_periodic_image_dist_nm,
    extract_holo_reference,
    fast_step as _fast_step,
    get_min_img_gates_nm,
    iter_dcd_frames,
    make_platform_and_props,
    minimize_and_equilibrate,
    prepare_solvated_apo_system,
    resolve_cv_indices,
)

KB_KJ_MOL_K = 0.00831446261815324
AMU_TO_G = 1.66053906660e-24

CV_COLS = [
    "step",
    "time_ps",
    "pe_kj_mol",
    "temp_K",
    "density_g_cm3",
    "d_wall_A",
    "n_HB_cross",
    "n_NO_lt35",
    "core_rmsd_A",
    "n_HB_b3b4",
    "n_contacts_b3_a3",
    "tilt_b4_deg",
    "n_water_cleft",
    "rigid_tag_bb_clashes",
    "is_open",
    "is_closed",
]


def _count_transitions(open_flags: list[int], closed_flags: list[int]) -> int:
    """Count transitions between unambiguous Open and Closed states."""
    state = None
    transitions = 0
    for op, cl in zip(open_flags, closed_flags):
        cur = 1 if op else (0 if cl else None)
        if cur is None:
            continue
        if state is not None and cur != state:
            transitions += 1
        state = cur
    return transitions


def _summarize_cv_history(
    hist: list[dict[str, float]],
    sys_key: str,
    run_tag: str,
    extra: dict[str, Any] | None = None,
) -> dict[str, Any]:
    d_walls = [h["d_wall_A"] for h in hist]
    n_hbs = [h["n_HB_cross"] for h in hist]
    core_rmsds = [h["core_rmsd_A"] for h in hist]
    open_flags = [int(h["is_open"]) for h in hist]
    closed_flags = [int(h["is_closed"]) for h in hist]
    temps = [h["temp_K"] for h in hist if math.isfinite(h["temp_K"])]
    dens = [h["density_g_cm3"] for h in hist if math.isfinite(h["density_g_cm3"])]

    p_open = float(np.mean(open_flags)) if open_flags else 0.0
    p_closed = float(np.mean(closed_flags)) if closed_flags else 0.0
    n_trans = _count_transitions(open_flags, closed_flags)

    summary: dict[str, Any] = {
        "run_tag": run_tag,
        "sys_key": sys_key,
        "n_frames": len(hist),
        "d_open_thresh_A": SYSTEM_SPECS[sys_key]["d_open_thresh_A"],
        "mean_d_wall_A": float(np.mean(d_walls)),
        "min_d_wall_A": float(np.min(d_walls)),
        "max_d_wall_A": float(np.max(d_walls)),
        "mean_n_HB_cross": float(np.mean(n_hbs)),
        "mean_core_rmsd_A": float(np.mean(core_rmsds)),
        "mean_n_water_cleft": float(np.mean([h["n_water_cleft"] for h in hist])),
        "mean_rigid_tag_bb_clashes": float(np.mean([h["rigid_tag_bb_clashes"] for h in hist])),
        "p_open": p_open,
        "p_closed": p_closed,
        "n_transitions": n_trans,
        "mean_temp_K": float(np.mean(temps)) if temps else float("nan"),
        "mean_density_g_cm3": float(np.mean(dens)) if dens else float("nan"),
    }
    if SYSTEM_SPECS[sys_key]["has_b3b4"]:
        summary["mean_n_HB_b3b4"] = float(np.nanmean([h["n_HB_b3b4"] for h in hist]))
        summary["mean_n_contacts_b3_a3"] = float(np.nanmean([h["n_contacts_b3_a3"] for h in hist]))
        summary["mean_tilt_b4_deg"] = float(np.nanmean([h["tilt_b4_deg"] for h in hist]))
    if extra:
        summary.update(extra)
    return summary


def _format_row(row: dict[str, float]) -> str:
    vals = []
    for c in CV_COLS:
        v = row[c]
        if c in ("step", "n_NO_lt35", "n_water_cleft", "rigid_tag_bb_clashes", "is_open", "is_closed", "n_contacts_b3_a3"):
            vals.append(str(int(round(v))) if math.isfinite(v) else "nan")
        elif c == "time_ps":
            vals.append(f"{v:.2f}")
        else:
            vals.append(f"{v:.4f}" if math.isfinite(v) else "nan")
    return "\t".join(vals)


def score_existing_dcd(
    dcd_path: Path,
    solvated_pdb: Path,
    sys_key: str,
    holo_cif: Path,
    out_tsv: Path,
    out_summary_json: Path | None = None,
    dt_frame_ps: float = 50.0,
) -> dict[str, Any]:
    """Retrospectively score an existing DCD trajectory with exact Stage (i) CV logger."""
    pdb = app.PDBFile(str(solvated_pdb))
    idx = resolve_cv_indices(pdb.topology, sys_key)
    holo_ref = extract_holo_reference(holo_cif, sys_key)
    d_open_thresh = SYSTEM_SPECS[sys_key]["d_open_thresh_A"]

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    hist: list[dict[str, float]] = []
    lines = ["\t".join(CV_COLS)]
    for frame_i, (pos_A, box_A) in enumerate(iter_dcd_frames(dcd_path)):
        cvs = compute_frame_cvs(pos_A, idx, holo_ref, box_lengths_A=box_A)
        is_open = 1.0 if (cvs["d_wall_A"] >= d_open_thresh and cvs["n_HB_cross"] <= 0.5) else 0.0
        is_closed = 1.0 if (cvs["d_wall_A"] <= 8.5 and cvs["n_HB_cross"] >= 2.0) else 0.0
        row = {
            "step": float(frame_i),
            "time_ps": float((frame_i + 1) * dt_frame_ps),
            "pe_kj_mol": float("nan"),
            "temp_K": float("nan"),
            "density_g_cm3": float("nan"),
            **cvs,
            "is_open": is_open,
            "is_closed": is_closed,
        }
        hist.append(row)
        lines.append(_format_row(row))

    out_tsv.write_text("\n".join(lines) + "\n")
    summary = _summarize_cv_history(
        hist,
        sys_key=sys_key,
        run_tag=dcd_path.stem,
        extra={"source_dcd": str(dcd_path), "solvated_pdb": str(solvated_pdb)},
    )
    if out_summary_json is not None:
        out_summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def _parse_protonate_cli(spec: str) -> dict[str, str]:
    """Parse CLI --protonate-res string like 'E53:GLH,E82:GLH' into {key: variant}."""
    out: dict[str, str] = {}
    for tok in (spec or "").split(","):
        tok = tok.strip()
        if not tok:
            continue
        if ":" not in tok:
            raise ValueError(f"Invalid --protonate-res token '{tok}'; expected e.g. E53:GLH")
        k, v = tok.rsplit(":", 1)
        out[k.strip()] = v.strip().upper()
    return out


def run_apo_md(
    run_tag: str,
    sys_key: str,
    input_struct: Path,
    holo_ref_cif: Path,
    outdir: Path,
    temp_k: float = 310.0,
    duration_ns: float = 100.0,
    dt_fs: float = 2.0,
    save_ps: float = 50.0,
    platform_name: str = "CUDA",
    gpu_index: int = 0,
    cpu_threads: int = 2,
    dry_test: bool = False,
    dry_steps: int | None = None,
    eq_nvt_ps: float = 100.0,
    eq_npt_ps: float = 400.0,
    ph: float = 7.4,
    protonate_res: dict[str, str] | dict[int, str] | None = None,
    prep_only: bool = False,
    box_shape: str = "cube",
    hmr_mass_amu: float | None = None,
    eq_preset: str = "standard",
    direct_step: bool = False,
) -> dict[str, Any]:
    """Run Stage (i) unbiased explicit-solvent apo MD with optional pH, HMR, dodecahedron, fast233k, and direct_step."""
    run_dir = outdir / run_tag
    run_dir.mkdir(parents=True, exist_ok=True)
    done_marker = run_dir / f".done_{run_tag}"
    summary_json = run_dir / f"{run_tag}_summary.json"
    if done_marker.exists() and summary_json.exists() and not dry_test and not prep_only:
        print(f"SKIP {run_tag}: {done_marker} exists", flush=True)
        return json.loads(summary_json.read_text())

    clean_pdb = run_dir / f"{run_tag}_clean.pdb"
    solv_pdb = run_dir / f"{run_tag}_solvated.pdb"
    prep_meta: dict[str, Any] = {}
    topology, positions, system, ff_label = prepare_solvated_apo_system(
        input_struct,
        clean_pdb,
        solv_pdb,
        hmr_mass_amu=hmr_mass_amu,
        dt_fs=dt_fs,
        ph=ph,
        protonate_res=protonate_res,
        meta_out=prep_meta,
        box_shape=box_shape,
    )
    if prep_only:
        prep_out = {
            "run_tag": run_tag,
            "sys_key": sys_key,
            "input_struct": str(input_struct),
            "forcefield": ff_label,
            **prep_meta,
        }
        (run_dir / f"{run_tag}_prep_meta.json").write_text(json.dumps(prep_out, indent=2) + "\n")
        return prep_out

    idx = resolve_cv_indices(topology, sys_key)
    holo_ref = extract_holo_reference(holo_ref_cif, sys_key)
    d_open_thresh = SYSTEM_SPECS[sys_key]["d_open_thresh_A"]

    pos0_nm = np.array(positions.value_in_unit(unit.nanometer))
    bb_restraint = add_backbone_restraint(topology, pos0_nm, 0.0)
    bb_force_idx = system.addForce(bb_restraint)

    barostat = openmm.MonteCarloBarostat(1.0 * unit.bar, temp_k * unit.kelvin)
    barostat.setFrequency(0)
    system.addForce(barostat)

    integrator = openmm.LangevinMiddleIntegrator(
        100.0 * unit.kelvin, 1.0 / unit.picosecond, dt_fs * unit.femtoseconds
    )
    platform, props = make_platform_and_props(platform_name, gpu_index=gpu_index, cpu_threads=cpu_threads)
    sim = app.Simulation(topology, system, integrator, platform, props)

    is_cpu = platform_name.upper() == "CPU"
    if eq_preset == "fast233k" and not dry_test:
        eq_nvt_ps = 100.0
        eq_npt_ps = 200.0
        eq_step = 1.0
    else:
        eq_step = dt_fs
    nvt_override = (100 if (dry_test and is_cpu) else (int(round(10000.0 / dt_fs)) if dry_test else None))
    npt_override = (300 if (dry_test and is_cpu) else (int(round(20000.0 / dt_fs)) if dry_test else None))

    e_min = minimize_and_equilibrate(
        sim,
        topology,
        positions,
        bb_restraint,
        barostat,
        integrator,
        target_temp_K=temp_k,
        eq_step_fs=eq_step,
        nvt_ps=eq_nvt_ps,
        npt_eq_ps=eq_npt_ps,
        nvt_steps_override=nvt_override,
        npt_steps_override=npt_override,
        dry_test=(dry_test and is_cpu),
    )
    if direct_step:
        system.removeForce(bb_force_idx)
        sim.context.reinitialize(preserveState=True)
    if integrator.getStepSize().value_in_unit(unit.femtoseconds) != dt_fs:
        integrator.setStepSize(dt_fs * unit.femtoseconds)

    n_atoms = topology.getNumAtoms()
    n_massive = sum(1 for i in range(n_atoms) if system.getParticleMass(i).value_in_unit(unit.dalton) > 0.0)
    dof = 3 * n_massive - system.getNumConstraints() - 3
    total_mass_amu = sum(system.getParticleMass(i).value_in_unit(unit.dalton) for i in range(n_atoms))

    prod_steps = int(dry_steps) if (dry_test and dry_steps is not None) else int(round((duration_ns * 1e6) / dt_fs))
    if dry_test and dry_steps is not None:
        if dry_steps >= 50000:
            report_interval = max(1, int(round((10.0 * 1000.0) / dt_fs)))  # 10 ps (10 frames per 100 ps)
        else:
            report_interval = max(1, min(prod_steps // 10 if prod_steps >= 20 else 1, int(round((2.0 * 1000.0) / dt_fs))))
    else:
        report_interval = max(1, int(round((save_ps * 1000.0) / dt_fs)))
    chk_interval = max(report_interval, int(round(1e6 / dt_fs)))

    dcd_path = run_dir / f"{run_tag}.dcd"
    state_csv = run_dir / f"{run_tag}_state.csv"
    chk_path = run_dir / f"{run_tag}.chk"
    cv_tsv = run_dir / "cv_timeseries.tsv"
    final_pdb = run_dir / f"{run_tag}_final.pdb"

    sim.reporters.append(app.DCDReporter(str(dcd_path), report_interval))
    sim.reporters.append(
        app.StateDataReporter(
            str(state_csv),
            report_interval,
            step=True,
            time=True,
            potentialEnergy=True,
            temperature=True,
            density=True,
            volume=True,
            speed=True,
        )
    )
    if not dry_test:
        sim.reporters.append(app.CheckpointReporter(str(chk_path), chk_interval))

    solute_heavy_idx = np.array(
        [
            at.index
            for at in topology.atoms()
            if at.element is not None
            and at.element.symbol != "H"
            and at.residue.name not in ("HOH", "NA", "CL", "WAT", "SOL")
        ],
        dtype=int,
    )
    st_t0 = sim.context.getState(getPositions=True)
    bv_t0 = st_t0.getPeriodicBoxVectors()
    bv_t0_nm = np.array([[bv_t0[j][k].value_in_unit(unit.nanometer) for k in range(3)] for j in range(3)], dtype=float)
    pos_t0_nm = np.array(st_t0.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    min_img_dist_t0_nm = compute_min_periodic_image_dist_nm(pos_t0_nm[solute_heavy_idx], bv_t0_nm)
    t0_gate_nm, end_gate_nm = get_min_img_gates_nm(box_shape)

    cv_tsv.write_text("\t".join(CV_COLS) + "\n")
    hist: list[dict[str, float]] = []
    t0 = time.time()
    steps_done = 0

    chk25_written = False
    with open(cv_tsv, "a") as tf:
        while steps_done < prod_steps:
            chunk = min(report_interval, prod_steps - steps_done)
            if direct_step:
                _fast_step(sim, chunk)
            else:
                sim.step(chunk)
            steps_done += chunk
            st = sim.context.getState(getPositions=True, getEnergy=True)
            pe_kj = st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
            ke_kj = st.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
            assert math.isfinite(pe_kj) and math.isfinite(ke_kj), f"NaN/Inf energy at step {steps_done}"
            temp_cur = (2.0 * ke_kj) / (dof * KB_KJ_MOL_K)
            vol_nm3 = st.getPeriodicBoxVolume().value_in_unit(unit.nanometer ** 3)
            dens_cur = (total_mass_amu * AMU_TO_G) / (vol_nm3 * 1e-21)
            bv = st.getPeriodicBoxVectors()
            box_mat_A = np.array([
                [bv[j][k].value_in_unit(unit.angstrom) for k in range(3)]
                for j in range(3)
            ], dtype=float)
            box_arg = np.array([box_mat_A[0, 0], box_mat_A[1, 1], box_mat_A[2, 2]], dtype=float) if box_shape == "cube" else box_mat_A
            pos_A = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
            cvs = compute_frame_cvs(pos_A, idx, holo_ref, box_lengths_A=box_arg)
            is_open = 1.0 if (cvs["d_wall_A"] >= d_open_thresh and cvs["n_HB_cross"] <= 0.5) else 0.0
            is_closed = 1.0 if (cvs["d_wall_A"] <= 8.5 and cvs["n_HB_cross"] >= 2.0) else 0.0
            time_ps = float(steps_done * dt_fs / 1000.0)
            row = {
                "step": float(steps_done),
                "time_ps": time_ps,
                "pe_kj_mol": float(pe_kj),
                "temp_K": float(temp_cur),
                "density_g_cm3": float(dens_cur),
                **cvs,
                "is_open": is_open,
                "is_closed": is_closed,
            }
            hist.append(row)
            tf.write(_format_row(row) + "\n")
            tf.flush()

            if (not dry_test) and (not chk25_written) and duration_ns >= 25.0 and time_ps >= 25000.0:
                chk25_written = True
                elapsed_25 = time.time() - t0
                sum25 = _summarize_cv_history(
                    hist,
                    sys_key=sys_key,
                    run_tag=run_tag,
                    extra={
                        "checkpoint_ns": 25.0,
                        "time_ps_reached": time_ps,
                        "elapsed_wall_s": round(elapsed_25, 2),
                        "input_struct": str(input_struct),
                        "holo_ref_cif": str(holo_ref_cif),
                        "forcefield": ff_label,
                        "dt_fs": dt_fs,
                        "hmr": hmr_mass_amu if hmr_mass_amu is not None else False,
                        "temp_target_K": temp_k,
                        **prep_meta,
                    },
                )
                (run_dir / f"{run_tag}_summary_25ns.json").write_text(json.dumps(sum25, indent=2) + "\n")

    wall_s = time.time() - t0
    sim_ns = (prod_steps * dt_fs) / 1e6
    ns_per_day = (sim_ns / wall_s) * 86400.0 if wall_s > 0 else 0.0

    st_fin = sim.context.getState(getPositions=True)
    bv_fin = st_fin.getPeriodicBoxVectors()
    bv_fin_nm = np.array([[bv_fin[j][k].value_in_unit(unit.nanometer) for k in range(3)] for j in range(3)], dtype=float)
    pos_fin_nm = np.array(st_fin.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    min_img_dist_end_nm = compute_min_periodic_image_dist_nm(pos_fin_nm[solute_heavy_idx], bv_fin_nm)
    min_img_gate_pass = bool(
        math.isfinite(min_img_dist_t0_nm)
        and math.isfinite(min_img_dist_end_nm)
        and min_img_dist_t0_nm >= t0_gate_nm
        and min_img_dist_end_nm >= end_gate_nm
    )
    with open(final_pdb, "w") as pf:
        app.PDBFile.writeFile(topology, st_fin.getPositions(), pf, keepIds=True)

    summary = _summarize_cv_history(
        hist,
        sys_key=sys_key,
        run_tag=run_tag,
        extra={
            "input_struct": str(input_struct),
            "holo_ref_cif": str(holo_ref_cif),
            "forcefield": ff_label,
            "dt_fs": dt_fs,
            "hmr": hmr_mass_amu if hmr_mass_amu is not None else False,
            "box_shape": box_shape,
            "eq_preset": eq_preset,
            "direct_step": bool(direct_step),
            "min_img_dist_t0_nm": round(min_img_dist_t0_nm, 3),
            "min_img_dist_end_nm": round(min_img_dist_end_nm, 3),
            "min_img_gate_pass": min_img_gate_pass,
            "temp_target_K": temp_k,
            "sim_ns": sim_ns,
            "wall_s": wall_s,
            "ns_per_day": ns_per_day,
            "e_min_kj_mol": e_min,
            "n_atoms_solvated": n_atoms,
            **prep_meta,
        },
    )
    summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    if not dry_test:
        done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    return summary


def main() -> None:
    p = argparse.ArgumentParser(description="Option 1 Part C: Bidirectional Apo MD & CV Logger")
    p.add_argument("--sys-key", required=True, choices=sorted(SYSTEM_SPECS.keys()))
    p.add_argument("--holo-cif", required=True, type=Path)
    p.add_argument("--score-dcd", type=Path, default=None, help="Score existing DCD instead of running MD")
    p.add_argument("--solvated-pdb", type=Path, default=None)
    p.add_argument("--out-tsv", type=Path, default=None)
    p.add_argument("--out-json", type=Path, default=None)
    p.add_argument("--dt-frame-ps", type=float, default=50.0)
    # Live MD args
    p.add_argument("--run-tag", type=str, default=None)
    p.add_argument("--input-struct", type=Path, default=None)
    p.add_argument("--outdir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/option1_apo"))
    p.add_argument("--temp-k", type=float, default=310.0)
    p.add_argument("--duration-ns", type=float, default=100.0)
    p.add_argument("--dt-fs", type=float, default=2.0)
    p.add_argument("--save-ps", type=float, default=50.0)
    p.add_argument("--platform", type=str, default="CUDA")
    p.add_argument("--gpu-index", type=int, default=0)
    p.add_argument("--cpu-threads", type=int, default=2)
    p.add_argument("--dry-test", action="store_true")
    p.add_argument("--dry-steps", type=int, default=None)
    p.add_argument("--ph", type=float, default=7.4)
    p.add_argument("--protonate-res", type=str, default="", help="e.g. E53:GLH,E82:GLH")
    p.add_argument("--prep-only", action="store_true", help="Build solvated topology/charges and exit")
    p.add_argument("--box-shape", type=str, default="cube", choices=["cube", "dodecahedron"])
    p.add_argument("--hmr", type=float, default=None)
    p.add_argument("--eq-preset", type=str, default="standard", choices=["standard", "fast233k"])
    p.add_argument("--direct-step", action="store_true")
    args = p.parse_args()

    if args.score_dcd is not None:
        assert args.solvated_pdb is not None and args.out_tsv is not None
        res = score_existing_dcd(
            args.score_dcd,
            args.solvated_pdb,
            args.sys_key,
            args.holo_cif,
            args.out_tsv,
            out_summary_json=args.out_json,
            dt_frame_ps=args.dt_frame_ps,
        )
        print(json.dumps(res, indent=2))
        return

    assert args.run_tag is not None and args.input_struct is not None
    prot_map = _parse_protonate_cli(args.protonate_res)
    res = run_apo_md(
        run_tag=args.run_tag,
        sys_key=args.sys_key,
        input_struct=args.input_struct,
        holo_ref_cif=args.holo_cif,
        outdir=args.outdir,
        temp_k=args.temp_k,
        duration_ns=args.duration_ns,
        dt_fs=args.dt_fs,
        save_ps=args.save_ps,
        platform_name=args.platform,
        gpu_index=args.gpu_index,
        cpu_threads=args.cpu_threads,
        dry_test=args.dry_test,
        dry_steps=args.dry_steps,
        ph=args.ph,
        protonate_res=prot_map,
        prep_only=args.prep_only,
        box_shape=args.box_shape,
        hmr_mass_amu=args.hmr,
        eq_preset=args.eq_preset,
        direct_step=args.direct_step,
    )
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
