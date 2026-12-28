#!/usr/bin/env python3
"""
CPU-only OpenMM ff14SB + GBn2 (0.15 M salt) MM-GBSA rescoring and domain-swap Rg
check across Boltz-2 apo2x / apo3x control predictions, plus PROPKA 3.5.1 catalytic
triad pKa evaluation on 4mli_holo vs dog_holo MD snapshots.

Intended to run on `work` CPU ONLY (CUDA_VISIBLE_DEVICES='' platform='CPU').
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from Bio.PDB import MMCIFParser


# Amber Debye-Huckel kappa (nm^-1) for 0.15 M monovalent salt, eps=78.5, T=300 K
GBN2_KAPPA_015M_NM = 50.33355 * math.sqrt(0.15 / 78.5 / 300.0) * 7.3
# Heavy-atom harmonic restraint: 5.0 kcal/mol/A^2 -> kJ/mol/nm^2
K_RESTRAINT_KJ_NM2 = 5.0 * 4.184 * 100.0

ACIDIC_RES = {"ASP", "GLU"}
CARBOXYL_O_ATOMS = {"OD1", "OD2", "OE1", "OE2"}
ACIDIC_SIDECHAIN_ATOMS = {"CB", "CG", "CD", "OD1", "OD2", "OE1", "OE2"}


def heavy_atom_rg_by_chain(cif_path: Path) -> dict[str, float]:
    """Compute heavy-atom radius of gyration (in Angstrom) per chain from an mmCIF."""
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(cif_path.stem, str(cif_path))
    model = struct[0]
    rg_map: dict[str, float] = {}
    for chain in model:
        coords = [
            atom.get_coord()
            for res in chain.get_residues()
            for atom in res.get_atoms()
            if (atom.element or "").strip().upper() != "H" and not atom.get_name().startswith("H")
        ]
        if not coords:
            rg_map[chain.id] = float("nan")
            continue
        pts = np.asarray(coords, dtype=np.float64)
        com = pts.mean(axis=0)
        rg_map[chain.id] = float(math.sqrt(np.mean(np.sum((pts - com) ** 2, axis=1))))
    return rg_map


def count_interfacial_acidic_clashes(
    cif_path: Path, cutoff_A: float = 6.0
) -> tuple[int, int, float]:
    """
    Count inter-chain Asp/Glu - Asp/Glu contacts < cutoff_A.
    Returns (n_oo_pairs, n_sidechain_heavy_pairs, min_oo_dist_A).
    """
    parser = MMCIFParser(QUIET=True)
    struct = parser.get_structure(cif_path.stem, str(cif_path))
    model = struct[0]

    acidic_residues: list[tuple[str, int, np.ndarray, np.ndarray]] = []
    for chain in model:
        for res in chain.get_residues():
            rname = res.get_resname().strip().upper()
            if rname not in ACIDIC_RES:
                continue
            oo_coords = [
                atom.get_coord()
                for atom in res.get_atoms()
                if atom.get_name().strip() in CARBOXYL_O_ATOMS
            ]
            sc_coords = [
                atom.get_coord()
                for atom in res.get_atoms()
                if atom.get_name().strip() in ACIDIC_SIDECHAIN_ATOMS
            ]
            if oo_coords and sc_coords:
                acidic_residues.append(
                    (
                        chain.id,
                        int(res.id[1]),
                        np.asarray(oo_coords, dtype=np.float64),
                        np.asarray(sc_coords, dtype=np.float64),
                    )
                )

    n_oo = 0
    n_sc = 0
    min_oo = float("inf")
    n_res = len(acidic_residues)
    for i in range(n_res):
        ch_i, _, oo_i, sc_i = acidic_residues[i]
        for j in range(i + 1, n_res):
            ch_j, _, oo_j, sc_j = acidic_residues[j]
            if ch_i == ch_j:
                continue
            d_oo = float(np.min(np.linalg.norm(oo_i[:, None, :] - oo_j[None, :, :], axis=-1)))
            d_sc = float(np.min(np.linalg.norm(sc_i[:, None, :] - sc_j[None, :, :], axis=-1)))
            if d_oo < min_oo:
                min_oo = d_oo
            if d_oo < cutoff_A:
                n_oo += 1
            if d_sc < cutoff_A:
                n_sc += 1

    if math.isinf(min_oo):
        min_oo = float("nan")
    return n_oo, n_sc, min_oo


def add_missing_terminal_oxt(
    topology: app.Topology, positions: unit.Quantity
) -> tuple[app.Topology, unit.Quantity]:
    """Add missing C-terminal OXT atoms geometrically so ff14SB terminal templates match."""
    pos_nm = np.asarray(positions.value_in_unit(unit.nanometer), dtype=np.float64)
    new_top = app.Topology()
    new_pos: list[np.ndarray] = []
    atom_map: dict[app.Atom, app.Atom] = {}

    for chain in topology.chains():
        nc = new_top.addChain(chain.id)
        residues = list(chain.residues())
        for r_idx, res in enumerate(residues):
            nr = new_top.addResidue(res.name, nc, res.id, res.insertionCode)
            res_atoms: dict[str, app.Atom] = {}
            for atom in res.atoms():
                na = new_top.addAtom(atom.name, atom.element, nr)
                atom_map[atom] = na
                new_pos.append(pos_nm[atom.index])
                res_atoms[atom.name] = atom
            if (
                r_idx == len(residues) - 1
                and "OXT" not in res_atoms
                and all(k in res_atoms for k in ("CA", "C", "O"))
            ):
                c_pos = pos_nm[res_atoms["C"].index]
                o_pos = pos_nm[res_atoms["O"].index]
                ca_pos = pos_nm[res_atoms["CA"].index]
                v_cc = c_pos - ca_pos
                v_cc = v_cc / np.linalg.norm(v_cc)
                v_co = o_pos - c_pos
                oxt_dir = 2.0 * np.dot(v_co, v_cc) * v_cc - v_co
                oxt_dir = oxt_dir / np.linalg.norm(oxt_dir) * 0.125
                na_oxt = new_top.addAtom("OXT", app.Element.getBySymbol("O"), nr)
                new_pos.append(c_pos + oxt_dir)
                new_top.addBond(atom_map[res_atoms["C"]], na_oxt)

    for bond in topology.bonds():
        if bond[0] in atom_map and bond[1] in atom_map:
            new_top.addBond(atom_map[bond[0]], atom_map[bond[1]])

    return new_top, unit.Quantity(np.asarray(new_pos, dtype=np.float64), unit.nanometer)


def run_gbn2_mmgbsa_single(
    cif_path: Path, max_min_iters: int = 200, cpu_threads: int = 4
) -> dict[str, Any]:
    """Run restrained ff14SB + GBn2 (0.15 M salt) minimization and compute MM-GBSA dG_bind."""
    ff = app.ForceField("amber14/protein.ff14SB.xml", "implicit/gbn2.xml")
    cif = app.PDBxFile(str(cif_path))
    top_oxt, pos_oxt = add_missing_terminal_oxt(cif.topology, cif.positions)

    mod = app.Modeller(top_oxt, pos_oxt)
    mod.addHydrogens(ff, pH=7.4)

    sys_complex = ff.createSystem(
        mod.topology,
        nonbondedMethod=app.NoCutoff,
        implicitSolventKappa=GBN2_KAPPA_015M_NM,
    )

    restraint = openmm.CustomExternalForce("0.5 * k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    restraint.addGlobalParameter("k", K_RESTRAINT_KJ_NM2)
    restraint.addPerParticleParameter("x0")
    restraint.addPerParticleParameter("y0")
    restraint.addPerParticleParameter("z0")

    pos_nm = mod.positions.value_in_unit(unit.nanometer)
    for atom in mod.topology.atoms():
        if atom.element is not None and atom.element.symbol != "H":
            p = pos_nm[atom.index]
            restraint.addParticle(atom.index, [p[0], p[1], p[2]])
    sys_complex.addForce(restraint)

    cpu_platform = openmm.Platform.getPlatformByName("CPU")
    props = {"Threads": str(cpu_threads)}
    ctx = openmm.Context(
        sys_complex,
        openmm.VerletIntegrator(0.001 * unit.picoseconds),
        cpu_platform,
        props,
    )
    ctx.setPositions(mod.positions)
    openmm.LocalEnergyMinimizer.minimize(ctx, maxIterations=max_min_iters)
    min_pos = ctx.getState(getPositions=True).getPositions()

    # Single-point energy of complex without restraint contribution
    ctx.setParameter("k", 0.0)
    e_complex = ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilocalories_per_mole
    )

    chain_ids = [c.id for c in mod.topology.chains()]
    monomer_energies: dict[str, float] = {}
    for cid in chain_ids:
        m = app.Modeller(mod.topology, min_pos)
        m.delete([c for c in m.topology.chains() if c.id != cid])
        s_mono = ff.createSystem(
            m.topology,
            nonbondedMethod=app.NoCutoff,
            implicitSolventKappa=GBN2_KAPPA_015M_NM,
        )
        c_mono = openmm.Context(
            s_mono,
            openmm.VerletIntegrator(0.001 * unit.picoseconds),
            cpu_platform,
            props,
        )
        c_mono.setPositions(m.positions)
        monomer_energies[cid] = (
            c_mono.getState(getEnergy=True)
            .getPotentialEnergy()
            .value_in_unit(unit.kilocalories_per_mole)
        )

    dg_bind = float(e_complex - sum(monomer_energies.values()))
    return {
        "chain_ids": chain_ids,
        "e_complex_kcal": float(e_complex),
        "e_monomers_kcal": monomer_energies,
        "dg_bind_gbn2_kcal": dg_bind,
    }


def _worker_evaluate_model(task: dict[str, Any]) -> dict[str, Any]:
    cif_path = Path(task["cif_path"])
    rg_map = heavy_atom_rg_by_chain(cif_path)
    n_oo, n_sc, min_oo = count_interfacial_acidic_clashes(cif_path, cutoff_A=6.0)
    mmgbsa = run_gbn2_mmgbsa_single(cif_path, cpu_threads=int(task["cpu_threads"]))

    rg_a = rg_map.get("A", float("nan"))
    rg_b = rg_map.get("B", float("nan"))
    rg_c = rg_map.get("C", float("nan"))
    valid_rgs = [v for v in (rg_a, rg_b, rg_c) if math.isfinite(v)]
    rg_apo1x = float(task["rg_apo1x"])
    rg_ratio = (
        max(valid_rgs) / rg_apo1x
        if valid_rgs and math.isfinite(rg_apo1x) and rg_apo1x > 0
        else float("nan")
    )

    e_mono = mmgbsa["e_monomers_kcal"]
    return {
        "run_id": task["run_id"],
        "batch": task["batch"],
        "control_name": task["control_name"],
        "mode": task["mode"],
        "model_idx": int(task["model_idx"]),
        "is_best_iptm": bool(task["is_best_iptm"]),
        "iptm": float(task["iptm"]),
        "ptm": float(task["ptm"]),
        "complex_plddt": float(task["complex_plddt"]),
        "confidence_score": float(task["confidence_score"]),
        "rg_monomer_A": rg_a,
        "rg_monomer_B": rg_b,
        "rg_monomer_C": rg_c,
        "rg_apo1x": rg_apo1x,
        "rg_ratio": rg_ratio,
        "n_acidic_oo_lt6A": n_oo,
        "n_acidic_sc_lt6A": n_sc,
        "min_acidic_oo_A": min_oo,
        "e_complex_kcal": mmgbsa["e_complex_kcal"],
        "e_A_kcal": e_mono.get("A", float("nan")),
        "e_B_kcal": e_mono.get("B", float("nan")),
        "e_C_kcal": e_mono.get("C", float("nan")),
        "dg_bind_gbn2_kcal": mmgbsa["dg_bind_gbn2_kcal"],
        "cif_path": str(cif_path),
    }


def _find_best_apo1x_cif(control_name: str, pred_roots: list[tuple[str, Path]]) -> Path | None:
    target_rid = f"{control_name}_apo"
    for _, root in pred_roots:
        pred_dir = root / f"boltz_results_{target_rid}" / "predictions" / target_rid
        if not pred_dir.exists():
            continue
        confs = sorted(pred_dir.glob(f"confidence_{target_rid}_model_*.json"))
        best_ptm = -1.0
        best_cif = None
        for cf in confs:
            idx = cf.stem.split("_model_")[-1]
            cif = pred_dir / f"{target_rid}_model_{idx}.cif"
            if not cif.exists():
                continue
            data = json.loads(cf.read_text())
            score = float(data.get("confidence_score", data.get("ptm", 0.0)))
            if score > best_ptm:
                best_ptm = score
                best_cif = cif
        if best_cif is not None:
            return best_cif
    return None


def collect_apo_multimer_tasks(
    pred_roots: list[tuple[str, Path]], cpu_threads: int
) -> list[dict[str, Any]]:
    tasks: list[dict[str, Any]] = []
    apo1x_rg_cache: dict[str, float] = {}

    for batch_name, root in pred_roots:
        if not root.exists():
            continue
        for res_dir in sorted(root.glob("boltz_results_*")):
            rid = res_dir.name.replace("boltz_results_", "", 1)
            if rid.endswith("_apo2x"):
                mode = "apo2x"
                control_name = rid[: -len("_apo2x")]
            elif rid.endswith("_apo3x"):
                mode = "apo3x"
                control_name = rid[: -len("_apo3x")]
            else:
                continue

            pred_dir = res_dir / "predictions" / rid
            if not pred_dir.exists():
                continue
            conf_files = sorted(pred_dir.glob(f"confidence_{rid}_model_*.json"))
            if not conf_files:
                continue

            if control_name not in apo1x_rg_cache:
                apo1x_cif = _find_best_apo1x_cif(control_name, pred_roots)
                if apo1x_cif is not None:
                    apo1x_rg_cache[control_name] = heavy_atom_rg_by_chain(apo1x_cif).get(
                        "A", float("nan")
                    )
                else:
                    apo1x_rg_cache[control_name] = float("nan")

            models_meta = []
            for cf in conf_files:
                idx_str = cf.stem.split("_model_")[-1]
                cif = pred_dir / f"{rid}_model_{idx_str}.cif"
                if not cif.exists():
                    continue
                conf = json.loads(cf.read_text())
                models_meta.append(
                    {
                        "model_idx": int(idx_str),
                        "cif": cif,
                        "iptm": float(conf.get("iptm", float("nan"))),
                        "ptm": float(conf.get("ptm", float("nan"))),
                        "complex_plddt": float(conf.get("complex_plddt", float("nan"))),
                        "confidence_score": float(conf.get("confidence_score", float("nan"))),
                    }
                )
            if not models_meta:
                continue
            best_idx = max(
                models_meta,
                key=lambda m: m["iptm"] if math.isfinite(m["iptm"]) else -1.0,
            )["model_idx"]

            for m in models_meta:
                tasks.append(
                    {
                        "run_id": rid,
                        "batch": batch_name,
                        "control_name": control_name,
                        "mode": mode,
                        "model_idx": m["model_idx"],
                        "is_best_iptm": m["model_idx"] == best_idx,
                        "iptm": m["iptm"],
                        "ptm": m["ptm"],
                        "complex_plddt": m["complex_plddt"],
                        "confidence_score": m["confidence_score"],
                        "rg_apo1x": apo1x_rg_cache[control_name],
                        "cif_path": str(m["cif"]),
                        "cpu_threads": cpu_threads,
                    }
                )
    return tasks


def run_propka_snapshots(
    snapshot_dir: Path, propka_python: Path, out_tsv: Path
) -> list[dict[str, Any]]:
    """Run PROPKA 3.5.1 in qm_dft env on 4mli_holo and dog_holo protein snapshots."""
    pdbs = sorted(snapshot_dir.glob("*_protein.pdb"))
    if not pdbs:
        raise FileNotFoundError(f"No *_protein.pdb snapshots found in {snapshot_dir}")

    inline_py = r"""
import json, sys
import propka.run as pk

specs = {
    "4mli_holo": {"lys": ("C", 31), "glu": ("C", 77), "asx": ("D", 117), "asx_name": "ASP"},
    "dog_holo":  {"lys": ("A", 742), "glu": ("A", 803), "asx": ("B", 854), "asx_name": "ASN"},
}
out = []
for p in sys.argv[1:]:
    import os
    bn = os.path.basename(p)
    sys_key = "4mli_holo" if bn.startswith("4mli_holo") else "dog_holo"
    sp = specs[sys_key]
    mol = pk.single(p, optargs=["-q"], write_pka=False)
    groups = mol.conformations["AVR"].groups
    by_cr = {(g.atom.chain_id, int(g.atom.res_num)): g for g in groups}
    k_g = by_cr.get(sp["lys"])
    e_g = by_cr.get(sp["glu"])
    a_g = by_cr.get(sp["asx"])
    out.append({
        "snapshot": bn,
        "system": sys_key,
        "lys_id": f"{sp['lys'][0]}:{sp['lys'][1]}",
        "lys_pKa": round(float(k_g.pka_value), 3) if k_g else float("nan"),
        "lys_model_pKa": round(float(k_g.model_pka), 2) if k_g else float("nan"),
        "lys_shift": round(float(k_g.pka_value - k_g.model_pka), 3) if k_g else float("nan"),
        "lys_buried": round(float(k_g.buried), 3) if k_g else float("nan"),
        "glu_id": f"{sp['glu'][0]}:{sp['glu'][1]}",
        "glu_pKa": round(float(e_g.pka_value), 3) if e_g else float("nan"),
        "glu_model_pKa": round(float(e_g.model_pka), 2) if e_g else float("nan"),
        "glu_shift": round(float(e_g.pka_value - e_g.model_pka), 3) if e_g else float("nan"),
        "glu_buried": round(float(e_g.buried), 3) if e_g else float("nan"),
        "asx_id": f"{sp['asx'][0]}:{sp['asx'][1]}({sp['asx_name']})",
        "asx_pKa": round(float(a_g.pka_value), 3) if a_g else float("nan"),
        "asx_model_pKa": round(float(a_g.model_pka), 2) if a_g else float("nan"),
        "asx_shift": round(float(a_g.pka_value - a_g.model_pka), 3) if a_g else float("nan"),
        "asx_buried": round(float(a_g.buried), 3) if a_g else float("nan"),
    })
print(json.dumps(out))
"""
    cmd = [str(propka_python), "-c", inline_py] + [str(p) for p in pdbs]
    res = subprocess.run(cmd, check=True, capture_output=True, text=True)
    rows = json.loads(res.stdout.strip())
    write_tsv(out_tsv, rows)
    return rows


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        path.write_text("")
        return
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
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--controls-v1-preds",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/controls_v1/boltz2/preds"),
    )
    ap.add_argument(
        "--controls-v2-preds",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/controls_v2/boltz2/preds"),
    )
    ap.add_argument(
        "--snapshot-dir",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/controls_r1_snapshots/protein"),
    )
    ap.add_argument(
        "--propka-python",
        type=Path,
        default=Path("<DATA_ROOT>/miniforge3/envs/qm_dft/bin/python"),
    )
    ap.add_argument(
        "--out-mmgbsa-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/results_controls_r1/apo2x_gbn2_mmgbsa_summary.tsv"),
    )
    ap.add_argument(
        "--out-propka-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/results_controls_r1/propka_triad_r1_summary.tsv"),
    )
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--cpu-threads", type=int, default=4)
    ap.add_argument("--skip-propka", action="store_true")
    args = ap.parse_args()

    pred_roots = [
        ("controls_v1", args.controls_v1_preds),
        ("controls_v2", args.controls_v2_preds),
    ]
    tasks = collect_apo_multimer_tasks(pred_roots, cpu_threads=args.cpu_threads)
    print(f"Found {len(tasks)} apo2x/apo3x Boltz-2 models to score on CPU ({args.workers} workers x {args.cpu_threads} threads)")

    rows: list[dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for row in pool.map(_worker_evaluate_model, tasks):
            rows.append(row)

    rows.sort(key=lambda r: (r["batch"], r["run_id"], r["model_idx"]))
    write_tsv(args.out_mmgbsa_tsv, rows)
    print(f"Wrote MM-GBSA summary ({len(rows)} rows) -> {args.out_mmgbsa_tsv}")

    if not args.skip_propka:
        pka_rows = run_propka_snapshots(args.snapshot_dir, args.propka_python, args.out_propka_tsv)
        print(f"Wrote PROPKA triad summary ({len(pka_rows)} rows) -> {args.out_propka_tsv}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
