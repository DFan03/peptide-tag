#!/usr/bin/env python3
"""
Arm 2 (BG-SOL) Two-Stage Core/Pocket-Protected MPNN Resurfacing Runner.
For each BoltzGen-generated backbone CIF/PDB:
  1. Computes Catcher apo rASA via Shrake-Rupley (1.4 A probe).
  2. Fixes motif catalytic triad residues.
  3. Runs ProteinMPNN (--omit_AA C) on core/twilight (apo_rASA < 0.15) + 4.5 A pocket.
  4. Runs SolubleMPNN (--omit_AA C; omit W/F on Catcher rim <= 6 A from Tag; acidic bias)
     on solvent-exposed Catcher surface (apo_rASA >= 0.15) to produce 8 sequences/backbone.
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, ShrakeRupley


PROTEINMPNN_PY = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
PROTEINMPNN_CKPT = "<DATA_ROOT>/pd/tools/LigandMPNN/model_params/proteinmpnn_v_48_020.pt"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/tools/LigandMPNN/model_params/solublempnn_v_48_020.pt"


def compute_catcher_masks(struct_path: Path, fixed_res_A: list[int]) -> dict:
    parser = MMCIFParser(QUIET=True) if struct_path.suffix == ".cif" else PDBParser(QUIET=True)
    struct = parser.get_structure("design", str(struct_path))
    model = struct[0]
    sr = ShrakeRupley()
    # Compute apo rASA on Catcher chain A alone
    chain_a = model["A"]
    sr.compute(chain_a, level="R")
    max_sasa = 180.0

    tag_coords = np.array([a.get_coord() for a in model["B"].get_atoms() if a.element != "H"])
    core_twilight, surface_rim, surface_outer = [], [], []

    for res in chain_a.get_residues():
        rnum = res.id[1]
        if rnum in fixed_res_A:
            continue
        rasa = float(getattr(res, "sasa", 0.0)) / max_sasa
        rcoords = np.array([a.get_coord() for a in res.get_atoms() if a.element != "H"])
        min_d_tag = float(np.linalg.norm(rcoords[:, None, :] - tag_coords[None, :, :], axis=-1).min())
        rid = f"A{rnum}"
        if rasa < 0.15 or min_d_tag <= 4.5:
            core_twilight.append(rid)
        elif min_d_tag <= 6.0:
            surface_rim.append(rid)
        else:
            surface_outer.append(rid)
    return {
        "core_twilight": core_twilight,
        "surface_rim": surface_rim,
        "surface_outer": surface_outer,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--fixed-catcher-res", type=str, default="1,2,3")
    ap.add_argument("--num-seqs", type=int, default=8)
    args = ap.parse_args()
    fixed_res = [int(x) for x in args.fixed_catcher_res.split(",") if x.strip()]
    args.out_dir.mkdir(parents=True, exist_ok=True)
    structs = sorted(list(args.input_dir.glob("*.cif")) + list(args.input_dir.glob("*.pdb")))
    for sp in structs:
        pdb_out = args.out_dir / f"{sp.stem}.pdb"
        if sp.suffix == ".cif":
            s = MMCIFParser(QUIET=True).get_structure("d", str(sp))
            io = PDBIO()
            io.set_structure(s)
            io.save(str(pdb_out))
        else:
            pdb_out = sp
        masks = compute_catcher_masks(pdb_out, fixed_res)
        # Stage 1: ProteinMPNN on core/twilight (<0.15 rASA) + 4.5 A pocket
        stage1_dir = args.out_dir / "stage1_core" / sp.stem
        if masks["core_twilight"]:
            subprocess.run([
                MPNN_PYTHON, PROTEINMPNN_PY,
                "--model_type", "protein_mpnn",
                "--checkpoint_protein_mpnn", PROTEINMPNN_CKPT,
                "--pdb_path", str(pdb_out),
                "--redesigned_residues", " ".join(masks["core_twilight"]),
                "--omit_AA", "C",
                "--batch_size", "1",
                "--number_of_batches", "1",
                "--temperature", "0.1",
                "--out_folder", str(stage1_dir),
            ], check=True)
        # Stage 2: SolubleMPNN on outer surface (rASA >= 0.15), banning C + rim W/F
        omit_per_res = {r: "CWF" for r in masks["surface_rim"]}
        omit_json = args.out_dir / f"{sp.stem}_omit.json"
        omit_json.write_text(json.dumps(omit_per_res))
        bias_json = args.out_dir / f"{sp.stem}_bias.json"
        bias_outer = {r: {"D": 0.45, "E": 0.55, "K": -0.25, "R": -0.25} for r in masks["surface_outer"]}
        bias_json.write_text(json.dumps(bias_outer))
        stage2_dir = args.out_dir / "stage2_surface" / sp.stem
        surf_res = masks["surface_rim"] + masks["surface_outer"]
        if surf_res:
            subprocess.run([
                MPNN_PYTHON, PROTEINMPNN_PY,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
                "--pdb_path", str(pdb_out),
                "--redesigned_residues", " ".join(surf_res),
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_json),
                "--bias_AA_per_residue", str(bias_json),
                "--batch_size", str(args.num_seqs),
                "--number_of_batches", "1",
                "--temperature", "0.1",
                "--out_folder", str(stage2_dir),
            ], check=True)


if __name__ == "__main__":
    main()
