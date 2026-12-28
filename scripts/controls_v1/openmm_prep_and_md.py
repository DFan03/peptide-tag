#!/usr/bin/env python3
"""
Pre-Covalent Michaelis-State & Apo Catcher OpenMM Prep + Explicit-Solvent MD Runner.
Supports:
  - 4mli_holo : 4MLI Chain C (22-104) + Chain D (111-122), isopeptide bond stripped
  - 4mli_apo  : 4MLI Chain C (22-104) alone
  - dog_holo  : 2WW8 (734-837 Chain A + 838-860 Chain B) mutated to DogCatcher + DogTag, isopeptide stripped
  - r2_apo    : 2WW8 (734-837 Chain A) WT R2Catcher alone (solubility fail control)
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer


RCSB_URL = "https://files.rcsb.org/download/{pdb}.pdb"

DOG_CATCHER_MUTS = [
    "ASP-737-GLU",
    "ASN-744-ASP",
    "ASN-746-THR",
    "ASN-780-ASP",
    "LYS-792-THR",
    "PHE-802-ILE",
    "ALA-808-PRO",
    "ALA-820-SER",
    "GLN-822-ARG",
    "ASN-825-ASP",
]
DOG_TAG_MUTS = [
    "GLY-842-THR",
    "ASN-847-ASP",
    "ASP-848-GLY",
]


def download_pdb(pdb_id: str, cache_dir: Path) -> Path:
    cache_dir.mkdir(parents=True, exist_ok=True)
    dest = cache_dir / f"{pdb_id.upper()}.pdb"
    if not dest.exists() or dest.stat().st_size < 1000:
        url = RCSB_URL.format(pdb=pdb_id.upper())
        data = urllib.request.urlopen(url, timeout=30).read().decode("utf-8")
        dest.write_text(data)
    return dest


def extract_clean_pdb(system_name: str, cache_dir: Path, out_pdb: Path) -> None:
    """Extract clean standard-ATOM PDB without LINK/CONECT/SEQRES/HETATM."""
    lines_out: list[str] = []
    if system_name in ("4mli_holo", "4mli_apo"):
        src = download_pdb("4MLI", cache_dir)
        keep_chains = {"C", "D"} if system_name == "4mli_holo" else {"C"}
        for line in src.read_text().splitlines():
            if not line.startswith("ATOM"):
                continue
            ch = line[21]
            if ch not in keep_chains:
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            # Clear altloc indicator so PDBFixer sees clean standard atoms
            line = line[:16] + " " + line[17:]
            lines_out.append(line)
            if line[12:16].strip() == "OXT":
                continue
    elif system_name in ("dog_holo", "r2_apo"):
        src = download_pdb("2WW8", cache_dir)
        chain_a_lines: list[str] = []
        chain_b_lines: list[str] = []
        for line in src.read_text().splitlines():
            if not line.startswith("ATOM"):
                continue
            if line[21] != "A":
                continue
            alt = line[16]
            if alt not in (" ", "A"):
                continue
            resi = int(line[22:26])
            line = line[:16] + " " + line[17:]
            if 734 <= resi <= 837:
                chain_a_lines.append(line)
            elif system_name == "dog_holo" and 838 <= resi <= 860:
                line = line[:21] + "B" + line[22:]
                chain_b_lines.append(line)
        lines_out.extend(chain_a_lines)
        if chain_b_lines:
            lines_out.append("TER")
            lines_out.extend(chain_b_lines)
    else:
        raise ValueError(f"Unknown system: {system_name}")

    lines_out.append("END")
    out_pdb.write_text("\n".join(lines_out) + "\n")


def locate_triad_atoms(
    topology: app.Topology, system_name: str
) -> dict[str, int]:
    """Return 0-based atom indices for catalytic triad atoms in the prepared topology."""
    if system_name.startswith("4mli"):
        k_id, e_id, a_id = "31", "77", "117"
        k_ch, e_ch, a_ch = "C", "C", "D"
        # Note: PDBFixer may preserve chain IDs 'C'/'D' or renumber? Check chain.id
        a_atom_name = "CG"
    else:
        k_id, e_id, a_id = "742", "803", "854"
        k_ch, e_ch, a_ch = "A", "A", "B"
        a_atom_name = "CG"

    found: dict[str, tuple[int, str, str]] = {}
    for chain in topology.chains():
        for res in chain.residues():
            if chain.id == k_ch and res.id == k_id:
                assert res.name == "LYS", f"Expected LYS at {k_ch}:{k_id}, got {res.name}"
                for atom in res.atoms():
                    if atom.name == "NZ":
                        found["lys_nz"] = (atom.index, res.name, res.id)
            if chain.id == e_ch and res.id == e_id:
                assert res.name == "GLU", f"Expected GLU at {e_ch}:{e_id}, got {res.name}"
                for atom in res.atoms():
                    if atom.name == "OE1":
                        found["glu_oe1"] = (atom.index, res.name, res.id)
                    elif atom.name == "OE2":
                        found["glu_oe2"] = (atom.index, res.name, res.id)
            if system_name.endswith("holo") and chain.id == a_ch and res.id == a_id:
                expected = "ASP" if system_name == "4mli_holo" else "ASN"
                assert res.name == expected, f"Expected {expected} at {a_ch}:{a_id}, got {res.name}"
                for atom in res.atoms():
                    if atom.name == a_atom_name:
                        found["asx_cg"] = (atom.index, res.name, res.id)
                    elif atom.name in ("OD1", "OD2", "ND2"):
                        found[f"asx_{atom.name.lower()}"] = (atom.index, res.name, res.id)

    assert "lys_nz" in found and "glu_oe1" in found, f"Missing Lys/Glu in {found}"
    if system_name.endswith("holo"):
        assert "asx_cg" in found, f"Missing Asx CG in {found}"
    return {k: v[0] for k, v in found.items()}


def assert_no_isopeptide_crosslink(topology: app.Topology) -> None:
    """Verify ZERO inter-chain bonds and zero Lys-NZ/Asx-CG covalent bonds."""
    inter_chain_bonds = []
    for a1, a2 in topology.bonds():
        if a1.residue.chain.index != a2.residue.chain.index:
            inter_chain_bonds.append(
                f"{a1.residue.chain.id}:{a1.residue.name}{a1.residue.id}.{a1.name}-"
                f"{a2.residue.chain.id}:{a2.residue.name}{a2.residue.id}.{a2.name}"
            )
    assert not inter_chain_bonds, f"Inter-chain covalent crosslink found: {inter_chain_bonds}"

    # Also check Lys NZ valence (in protonated LYS, NZ has 1 CE + 3 HZ = 4 bonds; zero CG bonds)
    for res in topology.residues():
        if res.name == "LYS":
            for atom in res.atoms():
                if atom.name == "NZ":
                    partners = [
                        (b[1] if b[0].index == atom.index else b[0])
                        for b in topology.bonds()
                        if b[0].index == atom.index or b[1].index == atom.index
                    ]
                    bad = [p for p in partners if p.residue.index != res.index]
                    assert not bad, f"Cross-residue bond on {res.name}{res.id}.NZ: {bad}"


def dist_angstrom(pos_nm: np.ndarray, idx1: int, idx2: int) -> float:
    return float(np.linalg.norm(pos_nm[idx1] - pos_nm[idx2]) * 10.0)


def count_waters_near(
    pos_nm: np.ndarray, center_idx: int, water_o_indices: np.ndarray, cutoff_a: float = 4.0
) -> int:
    if len(water_o_indices) == 0:
        return 0
    diff = pos_nm[water_o_indices] - pos_nm[center_idx]
    d_a = np.linalg.norm(diff, axis=1) * 10.0
    return int(np.sum(d_a <= cutoff_a))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--system", required=True, choices=["4mli_holo", "4mli_apo", "dog_holo", "r2_apo"])
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--pdb-cache", default=None)
    ap.add_argument("--duration-ns", type=float, default=50.0)
    ap.add_argument("--save-ps", type=float, default=50.0)
    ap.add_argument("--dt-fs", type=float, default=4.0)
    ap.add_argument("--hmr-mass", type=float, default=4.0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    done_marker = outdir / f".done_{args.system}"
    if done_marker.exists() and not args.dry_test:
        print(f"SKIP {args.system}: {done_marker} exists", flush=True)
        return 0

    pdb_cache = Path(args.pdb_cache) if args.pdb_cache else (outdir.parent / "pdb_cache")
    clean_pdb = outdir / f"{args.system}_clean.pdb"
    extract_clean_pdb(args.system, pdb_cache, clean_pdb)

    fixer = PDBFixer(filename=str(clean_pdb))
    if args.system == "dog_holo":
        fixer.applyMutations(DOG_CATCHER_MUTS, "A")
        fixer.applyMutations(DOG_TAG_MUTS, "B")
    fixer.findMissingResidues()
    # Keep crystal core without hallucinating missing disordered tails
    fixer.missingResidues = {}
    fixer.findNonstandardResidues()
    fixer.replaceNonstandardResidues()
    fixer.removeHeterogens(keepWater=False)
    fixer.findMissingAtoms()
    fixer.addMissingAtoms()
    fixer.addMissingHydrogens(7.4)

    assert_no_isopeptide_crosslink(fixer.topology)
    triad_pre = locate_triad_atoms(fixer.topology, args.system)

    solv_pdb = outdir / f"{args.system}_solvated.pdb"
    fixer.addSolvent(
        padding=1.0 * unit.nanometer,
        ionicStrength=0.15 * unit.molar,
        positiveIon="Na+",
        negativeIon="Cl-",
    )
    app.PDBFile.writeFile(fixer.topology, fixer.positions, open(solv_pdb, "w"), keepIds=True)

    # Re-locate triad & water O indices in solvated topology
    assert_no_isopeptide_crosslink(fixer.topology)
    triad = locate_triad_atoms(fixer.topology, args.system)
    water_o_idx = np.array(
        [a.index for a in fixer.topology.atoms() if a.residue.name == "HOH" and a.name == "O"],
        dtype=int,
    )
    n_atoms = fixer.topology.getNumAtoms()
    n_waters = len(water_o_idx)

    pos0 = np.array(fixer.positions.value_in_unit(unit.nanometer))
    d0 = dist_angstrom(pos0, triad["lys_nz"], triad["asx_cg"]) if "asx_cg" in triad else None

    ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
    hmr = args.hmr_mass * unit.amu if args.dt_fs > 2.0 else None
    system = ff.createSystem(
        fixer.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=1.0 * unit.nanometer,
        constraints=app.HBonds,
        hydrogenMass=hmr,
    )
    system.addForce(openmm.MonteCarloBarostat(1.0 * unit.bar, 300.0 * unit.kelvin))

    integrator = openmm.LangevinMiddleIntegrator(
        300.0 * unit.kelvin, 1.0 / unit.picosecond, args.dt_fs * unit.femtoseconds
    )
    platform = openmm.Platform.getPlatformByName("CUDA")
    props = {"Precision": "mixed", "DeviceIndex": "0"}
    sim = app.Simulation(fixer.topology, system, integrator, platform, props)
    sim.context.setPositions(fixer.positions)

    # Minimization
    sim.minimizeEnergy(maxIterations=2000)
    state_min = sim.context.getState(getEnergy=True, getPositions=True)
    e_min = state_min.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    assert math.isfinite(e_min) and e_min < 0, f"Invalid minimized energy: {e_min}"
    pos_min = np.array(state_min.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
    d_min = dist_angstrom(pos_min, triad["lys_nz"], triad["asx_cg"]) if "asx_cg" in triad else None

    sim.context.setVelocitiesToTemperature(300.0 * unit.kelvin)

    total_steps = int(round((args.duration_ns * 1e6) / args.dt_fs))
    if args.dry_test:
        report_interval = max(50, total_steps // 10)
    else:
        report_interval = max(1, int(round((args.save_ps * 1e3) / args.dt_fs)))
    chk_interval = max(report_interval, int(round(1e6 / args.dt_fs)))  # 1 ns checkpoints

    dcd_path = outdir / f"{args.system}.dcd"
    log_path = outdir / f"{args.system}_state.csv"
    chk_path = outdir / f"{args.system}.chk"
    metrics_path = outdir / f"{args.system}_metrics.tsv"

    # Resume if checkpoint exists in production mode
    start_step = 0
    if not args.dry_test and chk_path.exists() and chk_path.stat().st_size > 0:
        sim.loadCheckpoint(str(chk_path))
        start_step = sim.currentStep
        print(f"Resumed {args.system} from checkpoint at step {start_step}/{total_steps}", flush=True)

    sim.reporters.append(app.DCDReporter(str(dcd_path), report_interval, append=(start_step > 0)))
    sim.reporters.append(
        app.StateDataReporter(
            str(log_path),
            report_interval,
            step=True,
            time=True,
            potentialEnergy=True,
            temperature=True,
            volume=True,
            speed=True,
            append=(start_step > 0),
        )
    )
    sim.reporters.append(app.CheckpointReporter(str(chk_path), chk_interval))

    if start_step == 0 or not metrics_path.exists():
        metrics_path.write_text(
            "step\ttime_ps\tpe_kj_mol\ttemp_K\td_lys_asx_A\td_glu_asx_A\twaters_4A_lys\n"
        )

    t0 = time.time()
    temps = []
    pes = []
    d_lys_hist = []
    wat_hist = []

    step = start_step
    while step < total_steps:
        chunk = min(report_interval, total_steps - step)
        sim.step(chunk)
        step += chunk
        st = sim.context.getState(getEnergy=True, getPositions=True)
        pe = st.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        # Estimate instantaneous T from kinetic energy
        st_k = sim.context.getState(getEnergy=True)
        ke = st_k.getKineticEnergy().value_in_unit(unit.kilojoules_per_mole)
        # Use exact DOF from system
        dof = 3 * n_atoms - system.getNumConstraints() - 3
        temp_k = (2.0 * ke) / (dof * 8.314462618e-3)
        assert math.isfinite(pe) and math.isfinite(temp_k), f"NaN/Inf at step {step}: PE={pe}, T={temp_k}"

        pos = np.array(st.getPositions(asNumpy=True).value_in_unit(unit.nanometer))
        d_ka = dist_angstrom(pos, triad["lys_nz"], triad["asx_cg"]) if "asx_cg" in triad else float("nan")
        if "asx_od1" in triad:
            d_ea = min(
                dist_angstrom(pos, triad["glu_oe1"], triad["asx_od1"]),
                dist_angstrom(pos, triad["glu_oe2"], triad["asx_od1"]),
            )
        else:
            d_ea = float("nan")
        w4 = count_waters_near(pos, triad["lys_nz"], water_o_idx, 4.0)

        time_ps = step * args.dt_fs / 1000.0
        with open(metrics_path, "a") as mf:
            mf.write(f"{step}\t{time_ps:.2f}\t{pe:.2f}\t{temp_k:.2f}\t{d_ka:.3f}\t{d_ea:.3f}\t{w4}\n")

        temps.append(temp_k)
        pes.append(pe)
        if not math.isnan(d_ka):
            d_lys_hist.append(d_ka)
        wat_hist.append(w4)

    elapsed = time.time() - t0
    final_temp = float(np.mean(temps[-max(1, len(temps) // 3):]))
    final_pe = float(pes[-1])
    final_d_ka = float(d_lys_hist[-1]) if d_lys_hist else None

    if args.dry_test:
        assert abs(final_temp - 300.0) <= 15.0, f"Temp {final_temp:.1f} K outside 300 +/- 15 K"
        if final_d_ka is not None:
            assert d0 is not None and d0 <= 5.0, f"Frame-0 d(Lys-Asx)={d0:.2f} A > 5.0 A"
            assert final_d_ka <= 5.0, f"Post-10ps d(Lys-Asx)={final_d_ka:.2f} A > 5.0 A"

    summary = {
        "system": args.system,
        "cuda_visible_devices": os.environ.get("CUDA_VISIBLE_DEVICES", "unset"),
        "n_atoms": n_atoms,
        "n_waters": n_waters,
        "inter_chain_bonds": 0,
        "e_min_kj_mol": round(e_min, 2),
        "final_pe_kj_mol": round(final_pe, 2),
        "mean_tail_temp_K": round(final_temp, 2),
        "d_lys_asx_frame0_A": round(d0, 3) if d0 is not None else None,
        "d_lys_asx_min_A": round(d_min, 3) if d_min is not None else None,
        "d_lys_asx_final_A": round(final_d_ka, 3) if final_d_ka is not None else None,
        "mean_waters_4A_lys": round(float(np.mean(wat_hist)), 3),
        "duration_ns": args.duration_ns,
        "wall_sec": round(elapsed, 2),
        "ns_per_day_est": round((args.duration_ns / max(elapsed, 1e-3)) * 86400.0, 1),
    }
    (outdir / f"{args.system}_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2), flush=True)
    if not args.dry_test:
        done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
