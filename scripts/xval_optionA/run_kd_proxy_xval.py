#!/usr/bin/env python3
"""
Fast Kd Proxy Cross-Validation Suite across N = 22 AF3 Holo Structures (5 seeds/system).

Runs strictly on `work` CPUs (CUDA_VISIBLE_DEVICES="") using ProcessPoolExecutor with
isolated temp directories:
  - Rosetta 2021.16 `FastRelax` (backbone-restrained ref2015, 1 repeat) +
    `InterfaceAnalyzerMover` (`dG_separated`, `dG_sep/dSASA`, `sc_value`, `packstat`,
    `delta_unsatHbonds`, `dSASA_int`, `dSASA_hphobic`, `dSASA_polar`, `hbonds_int`).
  - Note: PyRosetta is not installed on `work`; C++ `rosetta_scripts` invokes the exact
    underlying `InterfaceAnalyzerMover` (`~18.5 s/model`). OpenMM `ff19SB+GBn2` `150 mM`
    MM/GBSA was benchmarked at `56.0 s/model` (> 30 s/model threshold), so Rosetta
    `InterfaceAnalyzer` is run as primary (optional `--with-openmm-gbn2` supported).

Outputs:
  - results/xval_sota/kd_proxy_n22_per_model.tsv
  - results/xval_sota/kd_proxy_n22_panel.tsv
  - results/xval_sota/kd_proxy_n22_summary.tsv
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
for _p in (str(SCRIPT_DIR), str(XVAL_SOTA_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from xval_metrics_utils import compute_classification_metrics, write_summary_tsv  # noqa: E402

ROSETTA_SCRIPTS_BIN = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/rosetta_scripts.mpi.linuxgccrelease"
ROSETTA_DB = "/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/database"

DEFAULT_PANEL_JSON = SCRIPT_DIR / "xval_panel_n22.json"
DEFAULT_TIER1_MODELS_TSV = REPO_ROOT / "results" / "xval_optionA" / "tier1_af3" / "tier1_af3_models.tsv"
DEFAULT_OUT_DIR = REPO_ROOT / "results" / "xval_sota"

ROSETTA_XML = """<ROSETTASCRIPTS>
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

ROSETTA_METRICS = [
    "dG_separated",
    "dG_sep_dSASA",
    "dG_sep_dSASAx100",
    "sc_value",
    "packstat",
    "delta_unsatHbonds",
    "dSASA_int",
    "dSASA_hphobic",
    "dSASA_polar",
    "hbonds_int",
    "total_score",
    "fa_rep",
]

GBN2_METRICS = [
    "dG_MMGBSA_total",
    "dG_MMGBSA_nb",
    "dG_MMGBSA_gb",
    "gbn2_wall_s",
]

# Sharp Kd benchmark definitions on N = 22
# 1) kd_sharp_controls: verified high/mid-affinity cognate binders vs verified weak/clash/cavity/dead/non-cognate
KD_SHARP_POS = {
    "ctl_lemon",
    "ctl_spy003",
    "ctl_spy001",
    "ctl_spy001_dN1dC2",
    "ctl_dog",
    "ctl_snoop",
    "ctl_snoopjr_snoopc",
}
KD_SHARP_NEG = {
    "ctl_spy001_sdytag",
    "ctl_spy001_f75v_f92a_i3y",
    "ctl_lemon_dead",
    "ctl_snoopjr_dogc_nonreactive",
    "ctl_dnipb1_split",
    "ctl_3kptN",
    "ctl_3phs",
}

# 2) kd_binding_all: all functional cognate binders (GOOD/MID excl. rim-clash sdytag) vs binding/folding defects
#    (excludes pure catalytic-triad knockouts ctl_spy001_e77d and ctl_spy003_e77q which preserve Tag binding)
KD_BIND_POS = {
    "ctl_lemon",
    "ctl_spy003",
    "ctl_spy001",
    "ctl_spy001_dN1dC2",
    "ctl_dog",
    "ctl_snoop",
    "ctl_snoopjr_snoopc",
    "ctl_sdy_dang_short",
    "ctl_dog_r2c",
    "ctl_sdy_wt_short",
    "ctl_sdy_dang_long",
    "ctl_r2",
}
KD_BIND_NEG = {
    "ctl_spy001_sdytag",
    "ctl_spy001_f75v_f92a_i3y",
    "ctl_dnipb2_split",
    "ctl_dnipb1_split",
    "ctl_lemon_dead",
    "ctl_3kptN",
    "ctl_snoopjr_dogc_nonreactive",
    "ctl_3phs",
}


def select_top5_holo_per_system(
    panel: list[dict[str, Any]],
    models_tsv: Path,
) -> list[dict[str, Any]]:
    """Select the top-ranked AF3 holo model per seed (5 seeds/system = 110 models)."""
    by_cid_seed: dict[str, dict[str, list[dict[str, str]]]] = defaultdict(lambda: defaultdict(list))
    with models_tsv.open() as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row.get("engine") != "AF3" or row.get("category") != "holo":
                continue
            seed = row["sample"].split("_")[0]
            by_cid_seed[row["control_id"]][seed].append(row)

    tasks: list[dict[str, Any]] = []
    for p in panel:
        cid = p["control_id"]
        seed_map = by_cid_seed.get(cid, {})
        if len(seed_map) != 5:
            raise RuntimeError(f"Expected 5 seeds for {cid}, found {len(seed_map)}")
        for seed in sorted(seed_map.keys()):
            best = max(
                seed_map[seed],
                key=lambda r: (
                    float(r["ranking_score"]),
                    float(r["ipsae"]),
                    float(r["iptm"]),
                    r["sample"],
                ),
            )
            tasks.append({
                "control_id": cid,
                "short_id": p["short_id"],
                "tier": p["tier"],
                "chemistry": p["chemistry"],
                "log10_k2_all": p["log10_k2_all"],
                "cat_axis1b": p["cat_axis1b"],
                "sample": best["sample"],
                "seed": seed,
                "af3_ptm": float(best["ptm"]),
                "af3_iptm": float(best["iptm"]),
                "af3_ipsae": float(best["ipsae"]),
                "af3_ranking_score": float(best["ranking_score"]),
                "d_nz_cg_A": float(best["d_nz_cg_A"]) if best["d_nz_cg_A"] not in ("", "nan", "NaN") else float("nan"),
                "cif_path": best["cif_path"],
            })
    return tasks


def _cif_to_pdb(cif_path: Path, pdb_path: Path) -> None:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("x", str(cif_path))
    model = struct[0]

    class _ProteinAB(Bio.PDB.Select):
        def accept_chain(self, chain: Bio.PDB.Chain.Chain) -> int:
            return 1 if chain.id in ("A", "B") else 0

        def accept_residue(self, residue: Bio.PDB.Residue.Residue) -> int:
            return 1 if residue.id[0] == " " else 0

    io = Bio.PDB.PDBIO()
    io.set_structure(model)
    io.save(str(pdb_path), _ProteinAB())


def _run_rosetta_ia_worker(task: dict[str, Any], tmp_root: str) -> dict[str, Any]:
    t0 = time.time()
    cif_path = Path(task["cif_path"])
    if not cif_path.exists():
        raise FileNotFoundError(f"Missing CIF: {cif_path}")

    with tempfile.TemporaryDirectory(prefix=f"kd_{task['short_id']}_{task['seed']}_", dir=tmp_root) as td:
        tdir = Path(td)
        pdb_path = tdir / "complex.pdb"
        xml_path = tdir / "ia.xml"
        sc_path = tdir / "score.sc"
        _cif_to_pdb(cif_path, pdb_path)
        xml_path.write_text(ROSETTA_XML)

        cmd = [
            ROSETTA_SCRIPTS_BIN,
            "-database", ROSETTA_DB,
            "-s", str(pdb_path),
            "-parser:protocol", str(xml_path),
            "-relax:constrain_relax_to_start_coords",
            "-relax:coord_constrain_sidechains", "false",
            "-nstruct", "1",
            "-out:file:score_only", str(sc_path),
            "-ignore_unrecognized_res",
            "-mute", "all",
            "-overwrite",
        ]
        env = os.environ.copy()
        env["CUDA_VISIBLE_DEVICES"] = ""
        proc = subprocess.run(cmd, cwd=td, env=env, capture_output=True, text=True)
        if proc.returncode != 0 or not sc_path.exists():
            raise RuntimeError(
                f"Rosetta failed for {task['control_id']} {task['sample']} rc={proc.returncode}: "
                f"{proc.stdout[-400:]} {proc.stderr[-400:]}"
            )

        lines = [ln for ln in sc_path.read_text().splitlines() if ln.startswith("SCORE:")]
        if len(lines) < 2:
            raise RuntimeError(f"Malformed score.sc for {task['control_id']} {task['sample']}")
        hdr = lines[0].split()
        vals = lines[-1].split()
        sc_row = dict(zip(hdr, vals))

        dg_sep = float(sc_row["dG_separated"])
        dsasa = float(sc_row["dSASA_int"])
        dg_per_dsasa = dg_sep / dsasa if dsasa > 0 else float("nan")
        wall_s = time.time() - t0

        return {
            **task,
            "dG_separated": dg_sep,
            "dG_sep_dSASA": dg_per_dsasa,
            "dG_sep_dSASAx100": float(sc_row["dG_separated/dSASAx100"]),
            "sc_value": float(sc_row["sc_value"]),
            "packstat": float(sc_row["packstat"]),
            "delta_unsatHbonds": float(sc_row["delta_unsatHbonds"]),
            "dSASA_int": dsasa,
            "dSASA_hphobic": float(sc_row["dSASA_hphobic"]),
            "dSASA_polar": float(sc_row["dSASA_polar"]),
            "hbonds_int": float(sc_row["hbonds_int"]),
            "total_score": float(sc_row["total_score"]),
            "fa_rep": float(sc_row["fa_rep"]),
            "wall_s": wall_s,
        }


def _add_missing_terminal_oxt(topology: Any, positions: Any) -> tuple[Any, Any]:
    import openmm.app as app
    import openmm.unit as unit

    pos_nm = np.asarray(positions.value_in_unit(unit.nanometer), dtype=np.float64)
    new_top = app.Topology()
    new_pos: list[np.ndarray] = []
    atom_map: dict[Any, Any] = {}
    for chain in topology.chains():
        nc = new_top.addChain(chain.id)
        residues = list(chain.residues())
        for r_idx, res in enumerate(residues):
            nr = new_top.addResidue(res.name, nc, res.id, res.insertionCode)
            res_atoms: dict[str, Any] = {}
            for atom in res.atoms():
                na = new_top.addAtom(atom.name, atom.element, nr)
                atom_map[atom] = na
                new_pos.append(pos_nm[atom.index])
                res_atoms[atom.name] = atom
            if r_idx == len(residues) - 1 and "OXT" not in res_atoms and all(k in res_atoms for k in ("CA", "C", "O")):
                c_pos = pos_nm[res_atoms["C"].index]
                o_pos = pos_nm[res_atoms["O"].index]
                ca_pos = pos_nm[res_atoms["CA"].index]
                v_cc = c_pos - ca_pos
                v_cc /= np.linalg.norm(v_cc)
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


def _run_gbn2_worker(cif_path_str: str, max_iters: int = 200, cpu_threads: int = 2) -> dict[str, float]:
    import openmm
    import openmm.app as app
    import openmm.unit as unit

    t0 = time.time()
    kappa_015m = 50.33355 * math.sqrt(0.15 / 78.5 / 300.0) * 7.3
    k_rest = 5.0 * 4.184 * 100.0
    ff = app.ForceField("amber19/protein.ff19SB.xml", "implicit/gbn2.xml")
    cif = app.PDBxFile(cif_path_str)
    nt, npos = _add_missing_terminal_oxt(cif.topology, cif.positions)
    mod = app.Modeller(nt, npos)
    mod.addHydrogens(ff, pH=7.4)

    sc = ff.createSystem(mod.topology, nonbondedMethod=app.NoCutoff, implicitSolventKappa=kappa_015m)
    for f in sc.getForces():
        fn = type(f).__name__
        if "Nonbonded" in fn:
            f.setForceGroup(1)
        elif "GB" in fn:
            f.setForceGroup(2)
        else:
            f.setForceGroup(0)
    rest = openmm.CustomExternalForce("0.5 * k * ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)")
    rest.addGlobalParameter("k", k_rest)
    rest.addPerParticleParameter("x0")
    rest.addPerParticleParameter("y0")
    rest.addPerParticleParameter("z0")
    pnm = mod.positions.value_in_unit(unit.nanometer)
    for a in mod.topology.atoms():
        if a.element is not None and a.element.symbol != "H":
            rest.addParticle(a.index, list(pnm[a.index]))
    rest.setForceGroup(3)
    sc.addForce(rest)

    plat = openmm.Platform.getPlatformByName("CPU")
    props = {"Threads": str(cpu_threads)}
    ctx = openmm.Context(sc, openmm.VerletIntegrator(0.001 * unit.picoseconds), plat, props)
    ctx.setPositions(mod.positions)
    openmm.LocalEnergyMinimizer.minimize(ctx, maxIterations=max_iters)
    mpos = ctx.getState(getPositions=True).getPositions()
    ctx.setParameter("k", 0.0)
    etot_c = ctx.getState(getEnergy=True, groups={0, 1, 2}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    enb_c = ctx.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
    egb_c = ctx.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

    etot_m, enb_m, egb_m = 0.0, 0.0, 0.0
    for cid in [c.id for c in mod.topology.chains()]:
        m = app.Modeller(mod.topology, mpos)
        m.delete([c for c in m.topology.chains() if c.id != cid])
        sm = ff.createSystem(m.topology, nonbondedMethod=app.NoCutoff, implicitSolventKappa=kappa_015m)
        for f in sm.getForces():
            fn = type(f).__name__
            if "Nonbonded" in fn:
                f.setForceGroup(1)
            elif "GB" in fn:
                f.setForceGroup(2)
            else:
                f.setForceGroup(0)
        cm = openmm.Context(sm, openmm.VerletIntegrator(0.001 * unit.picoseconds), plat, props)
        cm.setPositions(m.positions)
        etot_m += cm.getState(getEnergy=True, groups={0, 1, 2}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        enb_m += cm.getState(getEnergy=True, groups={1}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)
        egb_m += cm.getState(getEnergy=True, groups={2}).getPotentialEnergy().value_in_unit(unit.kilocalories_per_mole)

    return {
        "cif_path": cif_path_str,
        "dG_MMGBSA_total": etot_c - etot_m,
        "dG_MMGBSA_nb": enb_c - enb_m,
        "dG_MMGBSA_gb": egb_c - egb_m,
        "gbn2_wall_s": time.time() - t0,
    }


def _fmt(v: Any, nd: int = 4) -> str:
    if v is None:
        return ""
    if isinstance(v, float):
        return "" if not math.isfinite(v) else f"{v:.{nd}f}"
    return str(v)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-json", type=Path, default=DEFAULT_PANEL_JSON)
    ap.add_argument("--tier1-models-tsv", type=Path, default=DEFAULT_TIER1_MODELS_TSV)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--tmp-root", type=Path, default=Path("<DATA_ROOT>/tmp/kd_proxy_xval"))
    ap.add_argument("--workers", type=int, default=48)
    ap.add_argument("--recompute-summary", action="store_true", help="Recompute panel/summary from existing kd_proxy_n22_per_model.tsv")
    ap.add_argument("--with-openmm-gbn2", action="store_true", help="Also run OpenMM ff19SB+GBn2 (150 mM salt) MM/GBSA on work CPU")
    ap.add_argument("--gbn2-max-iters", type=int, default=200)
    ap.add_argument("--gbn2-threads", type=int, default=2)
    args = ap.parse_args()

    panel = json.loads(args.panel_json.read_text())
    args.out_dir.mkdir(parents=True, exist_ok=True)
    pm_path = args.out_dir / "kd_proxy_n22_per_model.tsv"

    if args.recompute_summary:
        if not pm_path.exists():
            raise FileNotFoundError(f"Missing per-model TSV for --recompute-summary: {pm_path}")
        per_model_rows = []
        with pm_path.open() as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                parsed: dict[str, Any] = dict(row)
                for col in ("af3_ptm", "af3_iptm", "af3_ipsae", "af3_ranking_score", "d_nz_cg_A", *ROSETTA_METRICS, *GBN2_METRICS, "wall_s"):
                    parsed[col] = float(row[col]) if row.get(col, "") != "" else float("nan")
                per_model_rows.append(parsed)
        mean_wall = float(np.mean([r["wall_s"] for r in per_model_rows if math.isfinite(r["wall_s"])]))
    else:
        tasks = select_top5_holo_per_system(panel, args.tier1_models_tsv)
        args.tmp_root.mkdir(parents=True, exist_ok=True)

        print(f"[Kd-Proxy] Running Rosetta FastRelax+InterfaceAnalyzer on {len(tasks)} AF3 holo models ({args.workers} workers)...", flush=True)
        t_all = time.time()
        per_model_rows = []
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_run_rosetta_ia_worker, t, str(args.tmp_root)): t for t in tasks}
            done = 0
            for fut in as_completed(futs):
                res = fut.result()
                per_model_rows.append(res)
                done += 1
                if done % 22 == 0 or done == len(tasks):
                    print(f"  progress: {done}/{len(tasks)} ({time.time() - t_all:.1f}s)", flush=True)

        # Sort deterministically by panel order and sample
        order = {p["control_id"]: i for i, p in enumerate(panel)}
        per_model_rows.sort(key=lambda r: (order[r["control_id"]], r["sample"]))
        mean_wall = float(np.mean([r["wall_s"] for r in per_model_rows]))
        total_wall = time.time() - t_all
        print(f"[Kd-Proxy] Completed {len(per_model_rows)} models in {total_wall:.1f}s (mean {mean_wall:.2f} s/model CPU).", flush=True)

    has_gbn2 = all(math.isfinite(float(r.get("dG_MMGBSA_total", float("nan")))) for r in per_model_rows)
    if args.with_openmm_gbn2:
        print(f"[Kd-Proxy] Running OpenMM ff19SB+GBn2 (150 mM, max_iters={args.gbn2_max_iters}, threads={args.gbn2_threads}) on {len(per_model_rows)} models ({args.workers} workers)...", flush=True)
        tg = time.time()
        gbn2_map: dict[str, dict[str, float]] = {}
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futs = {ex.submit(_run_gbn2_worker, r["cif_path"], args.gbn2_max_iters, args.gbn2_threads): r["cif_path"] for r in per_model_rows}
            done = 0
            for fut in as_completed(futs):
                gr = fut.result()
                gbn2_map[gr["cif_path"]] = gr
                done += 1
                if done % 22 == 0 or done == len(per_model_rows):
                    print(f"  gbn2 progress: {done}/{len(per_model_rows)} ({time.time() - tg:.1f}s)", flush=True)
        for r in per_model_rows:
            gr = gbn2_map[r["cif_path"]]
            for k in GBN2_METRICS:
                r[k] = gr[k]
        has_gbn2 = True
        mean_gbn2_wall = float(np.mean([r["gbn2_wall_s"] for r in per_model_rows]))
        print(f"[Kd-Proxy] OpenMM GBn2 completed in {time.time() - tg:.1f}s (mean {mean_gbn2_wall:.2f} s/model CPU).", flush=True)

    if not args.recompute_summary or args.with_openmm_gbn2:
        pm_cols = [
            "control_id", "short_id", "tier", "chemistry", "sample",
            "af3_ptm", "af3_iptm", "af3_ipsae", "af3_ranking_score", "d_nz_cg_A",
            *ROSETTA_METRICS,
            *(GBN2_METRICS if has_gbn2 else []),
            "wall_s", "cif_path",
        ]
        with pm_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=pm_cols, delimiter="\t")
            w.writeheader()
            for r in per_model_rows:
                w.writerow({c: _fmt(r.get(c)) if isinstance(r.get(c), float) else r.get(c, "") for c in pm_cols})

    # Aggregate per-system table (kd_proxy_n22_panel.tsv)
    by_cid: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in per_model_rows:
        by_cid[r["control_id"]].append(r)

    agg_metrics = ["af3_ipsae", "af3_iptm", *ROSETTA_METRICS, *(["dG_MMGBSA_total", "dG_MMGBSA_nb", "dG_MMGBSA_gb"] if has_gbn2 else [])]
    panel_rows: list[dict[str, Any]] = []
    for p in panel:
        cid = p["control_id"]
        sub = by_cid[cid]
        row: dict[str, Any] = {
            "control_id": cid,
            "short_id": p["short_id"],
            "tier": p["tier"],
            "chemistry": p["chemistry"],
            "log10_k2_all": p["log10_k2_all"] if p["log10_k2_all"] is not None else "",
            "cat_axis1b": p["cat_axis1b"] if p["cat_axis1b"] is not None else "",
            "n_models": len(sub),
            "mean_wall_s": round(float(np.mean([x["wall_s"] for x in sub])), 2),
        }
        for m in agg_metrics:
            vals = [float(x[m]) for x in sub if math.isfinite(float(x[m]))]
            row[m] = round(float(np.mean(vals)), 4) if vals else float("nan")
            row[f"{m}_sd"] = round(float(np.std(vals, ddof=1)), 4) if len(vals) > 1 else 0.0
        panel_rows.append(row)

    panel_path = args.out_dir / "kd_proxy_n22_panel.tsv"
    panel_cols = ["control_id", "short_id", "tier", "chemistry", "log10_k2_all", "cat_axis1b", "n_models", "mean_wall_s"]
    for m in agg_metrics:
        panel_cols.extend([m, f"{m}_sd"])
    with panel_path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=panel_cols, delimiter="\t")
        w.writeheader()
        for r in panel_rows:
            w.writerow({c: _fmt(r[c]) if isinstance(r[c], float) else r[c] for c in panel_cols})

    # Compute AUROC / MW p / Spearman / FPR / FNR summaries (kd_proxy_n22_summary.tsv)
    summary_rows: list[dict[str, Any]] = []
    bench_defs = [
        ("kd_sharp_controls", "N14_sharp_Kd", lambda r: 1 if r["control_id"] in KD_SHARP_POS else (0 if r["control_id"] in KD_SHARP_NEG else None)),
        ("kd_binding_all", "N20_bind_vs_defect", lambda r: 1 if r["control_id"] in KD_BIND_POS else (0 if r["control_id"] in KD_BIND_NEG else None)),
        ("cat_axis1b", "N22_all_func", lambda r: int(r["cat_axis1b"]) if r["cat_axis1b"] in (0, 1) else None),
    ]
    eval_metrics = [
        ("af3_ipsae", "higher_is_pos"),
        ("af3_iptm", "higher_is_pos"),
        ("dG_separated", "lower_is_pos"),
        ("dG_sep_dSASA", "lower_is_pos"),
        ("sc_value", "higher_is_pos"),
        ("packstat", "higher_is_pos"),
        ("delta_unsatHbonds", "lower_is_pos"),
        ("dSASA_int", "higher_is_pos"),
        ("dSASA_hphobic", "higher_is_pos"),
        ("hbonds_int", "higher_is_pos"),
    ]
    if has_gbn2:
        eval_metrics.extend([
            ("dG_MMGBSA_total", "lower_is_pos"),
            ("dG_MMGBSA_nb", "lower_is_pos"),
            ("dG_MMGBSA_gb", "lower_is_pos"),
        ])
    for task_name, ds_name, label_fn in bench_defs:
        sub_rows = [(r, label_fn(r)) for r in panel_rows]
        sub_rows = [(r, y) for r, y in sub_rows if y is not None]
        labels = [y for _, y in sub_rows]
        cont = [float(r["log10_k2_all"]) if r["log10_k2_all"] != "" else float("nan") for r, _ in sub_rows]
        for m, fdir in eval_metrics:
            scores = [float(r[m]) for r, _ in sub_rows]
            summary_rows.append(
                compute_classification_metrics(
                    scores,
                    labels,
                    task=task_name,
                    dataset=ds_name,
                    method=m,
                    cont_targets=cont,
                    runtime_sec_per_struct=mean_wall,
                    fixed_direction=fdir,
                    n_boot=2000,
                    seed=42,
                )
            )

    summary_path = args.out_dir / "kd_proxy_n22_summary.tsv"
    write_summary_tsv(summary_path, summary_rows)
    print(f"[Kd-Proxy] Wrote:\n  {pm_path}\n  {panel_path}\n  {summary_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
