#!/usr/bin/env python3
"""
Pillar 4 Stage 4.2: Fast Cropped Active-Site Reactive MLIP (AIMNet2 + AIMNet2-rxn) on CPU.

Two-step design:
  1. Cluster Builder (runs in mtgase_prep / OpenMM env):
     - Carves triad (Lys, Asx, Glu/Asp/Gln) + 1st-shell residues (heavy atom <= 5.0 A of triad sidechains)
     - Uses OpenMM Modeller.addHydrogens(amber14-all.xml) with neutral shell (ASH/GLH/LYN)
       and reactive RC_neut triad [Lys-NH2, Glu/Asp/Gln, Asx-COOH/CONH2]
     - Caps each residue cleanly at CA (replaces backbone N, C with cap-H at 1.09 A along CA->N, CA->C;
       skips GLY/PRO non-triad shell residues or caps PRO cleanly)
     - Generates 3 IDENTICAL-STOICHIOMETRY net-neutral (q=0) states:
         * RC_ion: moves 1 H from Asx-COOH (Lys-Asp) or Glu-COOH (Lys-Asn) onto Lys-NH2 -> Lys-NH3+
         * RC_neut: neutral pre-attack state [Lys-NH2, acid-COOH, Asx]
         * TI_neut: concerted tetrahedral intermediate (Lys-NZ moved to 1.54 A from Asx-CG,
                    1 Lys-NH proton transferred to Asx-OD1, Asx-CG pyramidalized)
  2. MLIP Optimizer (runs in torch / aimnet env across <= 24 CPU workers):
     - Runs AIMNet2 ('aimnet2-rxn' AND/OR 'aimnet2') L-BFGS with FixAtoms on CA & cap-H atoms
     - For TI_neut: 20 restrained steps (NZ-CG -> 1.54 A) + 45 unrestrained steps
     - Reports dE_PT_kcal, dE_TI_kcal, dE_chem_kcal, TI_d_NZ_CG_opt, TI_intact, TI_shuttle_reach_A
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
PREP_PY = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python"
TORCH_PY = "<DATA_ROOT>/miniforge3/envs/torch/bin/python"
TORCH_DEPS = "<DATA_ROOT>/peptide_tag/_sota_pydeps_torch"
EV_TO_KCAL = 23.060548

CLUSTER_BUILDER_CODE = r"""
import json, sys
from pathlib import Path
import numpy as np
import Bio.PDB
import openmm.app as app

NEUTRAL_VAR = {"ASP": "ASH", "GLU": "GLH", "LYS": "LYN"}
# Simple residue heavy atoms to keep when building shell
def build_one(job):
    cif_p = job["cif_path"]
    s = Bio.PDB.MMCIFParser(QUIET=True).get_structure("x", cif_p)[0]
    k_key = (job["lys_chain"], int(job["lys_idx"]))
    a_key = (job["asx_chain"], int(job["asx_idx"]))
    e_key = (job["glu_chain"], int(job["glu_idx"]))
    triad_keys = {k_key, a_key, e_key}

    # Verify triad sidechain atoms exist
    tri_pts = []
    for key in (k_key, a_key, e_key):
        if key[0] not in s or key[1] not in s[key[0]]:
            return None
        res = s[key[0]][key[1]]
        for an in ("NZ", "CG", "OE1", "OE2", "OD1", "OD2", "ND2", "NE2"):
            if an in res:
                tri_pts.append(np.asarray(res[an].get_coord(), dtype=float))
    if not tri_pts:
        return None
    tri_arr = np.asarray(tri_pts, dtype=float)

    # Distance of Lys-NZ to Asx-CG
    if "NZ" not in s[k_key[0]][k_key[1]] or "CG" not in s[a_key[0]][a_key[1]]:
        return None
    d_nz_cg = float(np.linalg.norm(
        s[k_key[0]][k_key[1]]["NZ"].get_coord() - s[a_key[0]][a_key[1]]["CG"].get_coord()
    ))
    if d_nz_cg > 7.5:
        return None

    # Find shell residues within 4.5 A of triad polar centers (limit <= 10 shell residues for speed)
    shell_cands = []
    for ch in s:
        for res in ch:
            key = (ch.id, int(res.id[1]))
            if key in triad_keys:
                continue
            rn = res.get_resname().strip().upper()
            if rn in ("GLY", "PRO", "ARG", "HIS"):
                # keep HIS/ARG/PRO only if super close; easier to skip ARG(+1)/PRO ring issues
                continue
            pts = [np.asarray(a.get_coord(), dtype=float) for a in res if a.get_name().strip() not in ("N","CA","C","O","OXT")]
            if not pts:
                continue
            dmin = float(np.min(np.linalg.norm(np.asarray(pts)[:, None, :] - tri_arr[None, :, :], axis=2)))
            if dmin <= 4.5:
                shell_cands.append((dmin, key))
    shell_cands.sort(key=lambda x: x[0])
    keep_keys = triad_keys | {x[1] for x in shell_cands[:8]}

    # Protonate WHOLE intact protein first so OpenMM recognizes internal peptide bonds cleanly!
    tmp_pdb = Path(job["tmp_pdb"])
    io = Bio.PDB.PDBIO()
    io.set_structure(s)
    io.save(str(tmp_pdb))

    pdb_obj = app.PDBFile(str(tmp_pdb))
    mod = app.Modeller(pdb_obj.topology, pdb_obj.positions)
    ff = app.ForceField("amber14-all.xml")

    # Protonate kept ionizable residues as neutral (ASH, GLH, LYN) -> exact RC_neut stoichiometry q=0!
    variants = []
    for ch in mod.topology.chains():
        for r in ch.residues():
            key = (ch.id, int(r.id))
            rn = r.name.upper()
            if key in keep_keys:
                variants.append(NEUTRAL_VAR.get(rn, None))
            else:
                variants.append(None)
    mod.addHydrogens(ff, variants=variants)

    # Extract coordinates & atom info only for keep_keys, capping backbone at CA (replace N, C with H at 1.09 A)
    syms = []
    coords = []
    fixed_idx = []
    triad_atom_map = {}

    pos_A = np.array([[p.x, p.y, p.z] for p in mod.positions], dtype=float) * 10.0  # nm -> A

    for ch in mod.topology.chains():
        for res in ch.residues():
            orig_key = (ch.id, int(res.id))
            if orig_key not in keep_keys:
                continue
            role = "K" if orig_key == k_key else ("A" if orig_key == a_key else ("E" if orig_key == e_key else "S"))
            atoms_list = list(res.atoms())
            by_name = {a.name: (a.index, pos_A[a.index], a.element.symbol if a.element else "H") for a in atoms_list}
            if "CA" not in by_name or "N" not in by_name or "C" not in by_name:
                continue
            ca_xyz = by_name["CA"][1]
            n_xyz = by_name["N"][1]
            c_xyz = by_name["C"][1]
            # Cap H replacing N and C
            u_n = (n_xyz - ca_xyz) / max(1e-6, float(np.linalg.norm(n_xyz - ca_xyz)))
            u_c = (c_xyz - ca_xyz) / max(1e-6, float(np.linalg.norm(c_xyz - ca_xyz)))
            h_cap_n = ca_xyz + 1.09 * u_n
            h_cap_c = ca_xyz + 1.09 * u_c

            # Add CA (fixed) + cap Hs (fixed)
            ca_idx = len(syms)
            syms.append("C"); coords.append(ca_xyz); fixed_idx.append(ca_idx)
            for cap_xyz in (h_cap_n, h_cap_c):
                fixed_idx.append(len(syms))
                syms.append("H"); coords.append(cap_xyz)

            skip_bb = {"N", "CA", "C", "O", "OXT", "H", "H1", "H2", "H3"}
            for a in atoms_list:
                an = a.name
                if an in skip_bb:
                    continue
                el = a.element.symbol if a.element else an[0]
                idx_out = len(syms)
                syms.append(el)
                coords.append(pos_A[a.index])
                if role == "S" and an in ("HA", "CB"):
                    fixed_idx.append(idx_out)
                if role in ("K", "A", "E"):
                    triad_atom_map[f"{role}_{an}"] = idx_out

    coords = np.asarray(coords, dtype=float)
    # Build 3 states: RC_neut, RC_ion, TI_neut
    c_neut = coords.copy()
    c_ion = coords.copy()
    c_ti = coords.copy()

    # Locate proton donor in RC_neut -> RC_ion
    # Lys-Asp: A_HD2 (or A_OD2 H); Lys-Asn: E_HE2 (or E_HD2 if Asp general acid)
    k_nz = triad_atom_map.get("K_NZ")
    a_cg = triad_atom_map.get("A_CG")
    a_od1 = triad_atom_map.get("A_OD1")
    if k_nz is None or a_cg is None or a_od1 is None:
        return None

    # Find Lys HZ atoms
    k_hzs = [v for k, v in triad_atom_map.items() if k.startswith("K_HZ")]
    if len(k_hzs) < 2:
        return None

    # Find acid proton to transfer for RC_ion: prefer A_HD2 (Asp electrophile), else E_HE2 / E_HD2
    h_don = triad_atom_map.get("A_HD2") or triad_atom_map.get("E_HE2") or triad_atom_map.get("E_HD2")
    if h_don is None:
        return None

    # In RC_ion: place h_don onto K_NZ along tetrahedral direction away from K_CE
    k_ce = triad_atom_map.get("K_CE")
    if k_ce is not None:
        v_ce_nz = c_ion[k_nz] - c_ion[k_ce]
        v_ce_nz /= max(1e-6, float(np.linalg.norm(v_ce_nz)))
        # opposite average of existing HZ vectors
        v_hz = np.mean([c_ion[i] - c_ion[k_nz] for i in k_hzs], axis=0)
        u_pt = v_ce_nz - 0.5 * v_hz
        u_pt /= max(1e-6, float(np.linalg.norm(u_pt)))
        c_ion[h_don] = c_ion[k_nz] + 1.02 * u_pt

    # In TI_neut: move K_NZ (+ its 2 HZ) along vector to 1.56 A from A_CG; transfer 1 K_HZ to A_OD1
    v_cg_nz = c_ti[k_nz] - c_ti[a_cg]
    d_cur = max(1e-6, float(np.linalg.norm(v_cg_nz)))
    u_attack = v_cg_nz / d_cur
    shift = (c_ti[a_cg] + 1.56 * u_attack) - c_ti[k_nz]
    c_ti[k_nz] += shift
    for i in k_hzs:
        c_ti[i] += shift
    # Move k_hzs[0] to A_OD1 (1.00 A toward K_NZ/E)
    u_od1 = c_ti[k_nz] - c_ti[a_od1]
    u_od1 /= max(1e-6, float(np.linalg.norm(u_od1)))
    c_ti[k_hzs[0]] = c_ti[a_od1] + 1.00 * u_od1

    return {
        "model_uid": job["model_uid"],
        "syms": syms,
        "fixed_idx": sorted(set(fixed_idx)),
        "c_neut": c_neut.tolist(),
        "c_ion": c_ion.tolist(),
        "c_ti": c_ti.tolist(),
        "triad_atom_map": triad_atom_map,
        "n_atoms": len(syms),
    }

jobs = json.loads(open(sys.argv[1]).read())
out = {}
for j in jobs:
    try:
        res = build_one(j)
        if res is not None:
            out[j["model_uid"]] = res
    except Exception as e:
        print("WARN build failed", j["model_uid"], e, file=sys.stderr)
open(sys.argv[2], "w").write(json.dumps(out))
"""

AIMNET_OPT_CODE = r"""
import json, sys, time, warnings
warnings.filterwarnings("ignore")
import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms, Hookean
from ase.optimize import LBFGS
from aimnet.calculators import AIMNet2Calculator, AIMNet2ASE

EV_TO_KCAL = 23.060548

def opt_state(syms, pos, fixed_idx, calc, max_steps=65, fmax=0.08, ti_bond=None):
    atoms = Atoms(symbols=syms, positions=np.array(pos, dtype=float))
    atoms.calc = AIMNet2ASE(calc, charge=0)
    cons = [FixAtoms(indices=fixed_idx)]
    if ti_bond is not None:
        i_nz, i_cg = ti_bond
        # Restrain NZ-CG near 1.55 A for 20 steps, then relax unrestrained
        atoms.set_constraint(cons + [Hookean(a1=i_nz, a2=i_cg, rt=1.60, k=15.0)])
        dyn = LBFGS(atoms, logfile=None)
        dyn.run(fmax=0.15, steps=20)
        atoms.set_constraint(cons)
        dyn2 = LBFGS(atoms, logfile=None)
        dyn2.run(fmax=fmax, steps=45)
    else:
        atoms.set_constraint(cons)
        dyn = LBFGS(atoms, logfile=None)
        dyn.run(fmax=fmax, steps=max_steps)
    e_kcal = float(atoms.get_potential_energy()) * EV_TO_KCAL
    return e_kcal, atoms.get_positions()

data = json.loads(open(sys.argv[1]).read())
mname = sys.argv[3]
calc = AIMNet2Calculator(mname, device="cpu")
out = {}
for uid, d in data.items():
    t0 = time.time()
    syms = d["syms"]
    fixed = d["fixed_idx"]
    tmap = d["triad_atom_map"]
    i_nz, i_cg = tmap["K_NZ"], tmap["A_CG"]
    e_ion, p_ion = opt_state(syms, d["c_ion"], fixed, calc)
    e_neut, p_neut = opt_state(syms, d["c_neut"], fixed, calc)
    e_ti, p_ti = opt_state(syms, d["c_ti"], fixed, calc, ti_bond=(i_nz, i_cg))

    d_nz_cg_ti = float(np.linalg.norm(p_ti[i_nz] - p_ti[i_cg]))
    ti_intact = int(d_nz_cg_ti <= 1.75)

    # Check general acid/base reach in TI_neut to K_NZ and Asx leaving/oxyanion O
    e_oxy = [tmap[k] for k in ("E_OE1", "E_OE2", "E_OD1", "E_OD2") if k in tmap]
    a_oxy = [tmap[k] for k in ("A_OD1", "A_OD2", "A_ND2") if k in tmap]
    d_e_k = min(float(np.linalg.norm(p_ti[eo] - p_ti[i_nz])) for eo in e_oxy) if e_oxy else float("nan")
    d_e_a = min(float(np.linalg.norm(p_ti[eo] - p_ti[ao])) for eo in e_oxy for ao in a_oxy) if (e_oxy and a_oxy) else float("nan")

    out[uid] = {
        "n_atoms": d["n_atoms"],
        "dE_PT_kcal": round(e_neut - e_ion, 3),
        "dE_TI_kcal": round(e_ti - e_neut, 3),
        "dE_chem_kcal": round(e_ti - min(e_ion, e_neut), 3),
        "TI_d_NZ_CG_opt": round(d_nz_cg_ti, 3),
        "TI_intact": ti_intact,
        "TI_d_acid_NZ": round(d_e_k, 3) if np.isfinite(d_e_k) else None,
        "TI_d_acid_Asx": round(d_e_a, 3) if np.isfinite(d_e_a) else None,
        "rt_s": round(time.time() - t0, 2),
    }
open(sys.argv[2], "w").write(json.dumps(out, indent=2))
"""


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", type=Path, default=REPO_ROOT / "results" / "xval_sota" / "master_benchmark_manifest.json")
    ap.add_argument("--out-dir", type=Path, default=REPO_ROOT / "results" / "xval_sota")
    ap.add_argument("--controls", nargs="*", default=None, help="Optional subset of control_ids for dry test")
    ap.add_argument("--model", default="aimnet2-rxn")
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    manifest = json.loads(args.manifest.read_text())
    if args.controls:
        keep = set(args.controls)
        manifest = [e for e in manifest if e["control_id"] in keep]

    wdir = Path("<DATA_ROOT>/tmp/p4_aimnet_work")
    wdir.mkdir(parents=True, exist_ok=True)
    jobs = []
    for e in manifest:
        if not e["cif_paths"]:
            continue
        uid = f"{e['control_id']}__seed0"
        jobs.append({
            "model_uid": uid,
            "control_id": e["control_id"],
            "cif_path": e["cif_paths"][0],
            "tmp_pdb": str(wdir / f"{uid}.pdb"),
            "lys_chain": e["lys_chain"], "lys_idx": e["lys_idx"],
            "asx_chain": e["asx_chain"], "asx_idx": e["asx_idx"],
            "glu_chain": e["glu_chain"], "glu_idx": e["glu_idx"],
        })

    j_in = wdir / "build_in.json"
    j_clusters = wdir / "clusters.json"
    j_in.write_text(json.dumps(jobs))
    print(f"[AIMNet] Building cropped clusters for {len(jobs)} structures...", flush=True)
    subprocess.run([PREP_PY, "-c", CLUSTER_BUILDER_CODE, str(j_in), str(j_clusters)], check=True)
    clusters = json.loads(j_clusters.read_text())
    print(f"[AIMNet] Built {len(clusters)}/{len(jobs)} clusters", flush=True)

    # Shard clusters across workers in torch env
    keys = sorted(clusters.keys())
    n_w = min(args.workers, max(1, len(keys)))
    shards = [keys[i::n_w] for i in range(n_w)]
    env = dict(os.environ)
    env["PYTHONPATH"] = TORCH_DEPS
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"

    def _run_shard(idx: int, skeys: list[str]) -> dict[str, Any]:
        si = wdir / f"opt_in_{idx}.json"
        so = wdir / f"opt_out_{idx}.json"
        si.write_text(json.dumps({k: clusters[k] for k in skeys}))
        subprocess.run([TORCH_PY, "-c", AIMNET_OPT_CODE, str(si), str(so), args.model], env=env, check=True)
        return json.loads(so.read_text())

    from concurrent.futures import ThreadPoolExecutor
    results = {}
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=n_w) as ex:
        futs = [ex.submit(_run_shard, i, sk) for i, sk in enumerate(shards) if sk]
        for f in futs:
            results.update(f.result())
    print(f"[AIMNet] {args.model} finished {len(results)} clusters in {time.time()-t0:.1f} s", flush=True)

    out_tsv = args.out_dir / f"p4_aimnet_{args.model.replace('-','_')}.tsv"
    rows = []
    for e in manifest:
        uid = f"{e['control_id']}__seed0"
        if uid not in results:
            continue
        r = {"dataset": e["dataset"], "control_id": e["control_id"], "tier": e["tier"], "model": args.model, **results[uid]}
        rows.append(r)
    if rows:
        cols = list(rows[0].keys())
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} rows -> {out_tsv}")
        for r in rows:
            print(" ", r)


if __name__ == "__main__":
    main()
