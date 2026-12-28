#!/usr/bin/env python3
"""
Arm 3 (RFD4-PMPNN) & Arm 4 (RFD4-LIG) Core/Pocket-Protected Sequence Design Runner.
Threads Stage-1 core/pocket/twilight sequence onto PDB before Stage-2 SolubleMPNN
and verifies 100% retention of motif triad + Stage-1 core/pocket sequence.
"""
from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, ShrakeRupley


LIGANDMPNN_PY = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
PROTEINMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/proteinmpnn_v_48_020.pt"
LIGANDMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_v_32_010_25.pt"
SOLUBLEMPNN_CKPT = "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt"

THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M",
}
ONE_TO_THREE = {v: k for k, v in THREE_TO_ONE.items() if k != "MSE"}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def parse_fasta_chain_a(fasta_path: Path) -> List[str]:
    seqs: List[str] = []
    curr_parts: List[str] = []
    for line in fasta_path.read_text().splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if curr_parts:
                seqs.append("".join(curr_parts).split(":")[0].split("/")[0])
                curr_parts = []
        else:
            curr_parts.append(s)
    if curr_parts:
        seqs.append("".join(curr_parts).split(":")[0].split("/")[0])
    return seqs[1:] if len(seqs) > 1 else seqs


def extract_chain_a_seq(struct_path: Path) -> Tuple[str, List[int]]:
    parser = MMCIFParser(QUIET=True) if struct_path.suffix == ".cif" else PDBParser(QUIET=True)
    model = parser.get_structure("s", str(struct_path))[0]
    resnums, chars = [], []
    for res in model["A"].get_residues():
        if res.id[0] != " ":
            continue
        resnums.append(int(res.id[1]))
        chars.append(THREE_TO_ONE.get(res.resname.strip(), "G"))
    return "".join(chars), resnums


def thread_sequence_onto_pdb(src_pdb: Path, dst_pdb: Path, chain_a_seq: str) -> None:
    struct = PDBParser(QUIET=True).get_structure("s", str(src_pdb))
    res_list = [r for r in struct[0]["A"].get_residues() if r.id[0] == " "]
    if len(res_list) != len(chain_a_seq):
        raise ValueError(f"Length mismatch threading {len(chain_a_seq)} onto {len(res_list)} in {src_pdb}")
    for res, aa in zip(res_list, chain_a_seq):
        new3 = ONE_TO_THREE[aa]
        if res.resname.strip() != new3:
            res.resname = new3
            for aname in [a.get_id() for a in list(res.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O", "CB")]:
                res.detach_child(aname)
            if new3 == "GLY" and "CB" in res:
                res.detach_child("CB")
    io = PDBIO()
    io.set_structure(struct)
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dst_pdb))


def partition_catcher_residues(
    struct_path: Path,
    fixed_res_A: List[int],
    triad_res_A: List[int],
    self_lock_ban_aa: str,
) -> Dict[str, object]:
    parser = MMCIFParser(QUIET=True) if struct_path.suffix == ".cif" else PDBParser(QUIET=True)
    struct = parser.get_structure("rfd4", str(struct_path))
    model = struct[0]
    chain_a = model["A"]
    ShrakeRupley().compute(chain_a, level="R")

    context_atoms = []
    for cid in ("B", "W", "X", "Y"):
        if cid in model:
            context_atoms.extend([a.get_coord() for a in model[cid].get_atoms() if a.element != "H"])
    ctx_coords = np.array(context_atoms, dtype=np.float64)

    res_list = [r for r in chain_a.get_residues() if r.id[0] == " "]
    resnums = [int(r.id[1]) for r in res_list]
    tail_set = set(resnums[:6] + resnums[-6:])

    triad_pts = []
    for r in res_list:
        if int(r.id[1]) in triad_res_A:
            triad_pts.extend([a.get_coord() for a in r.get_atoms() if a.element != "H"])
    triad_center = np.mean(triad_pts, axis=0) if triad_pts else np.mean([r["CA"].get_coord() for r in res_list if "CA" in r], axis=0)

    core_count = 0
    twilight_count = 0
    surface_count = 0
    core_pocket_twilight: List[str] = []
    surface_rim: List[str] = []
    surface_outer: List[str] = []
    rim_all: List[str] = []
    self_lock_ban: List[str] = []

    for res in res_list:
        rnum = int(res.id[1])
        aa = THREE_TO_ONE.get(res.resname.strip(), "A")
        max_asa = MAX_ASA.get(aa, 129.0)
        rasa = float(getattr(res, "sasa", 0.0)) / max_asa
        rcoords = np.array([a.get_coord() for a in res.get_atoms() if a.element != "H"])
        min_d_ctx = float(np.linalg.norm(rcoords[:, None, :] - ctx_coords[None, :, :], axis=-1).min())
        ca_xyz = res["CA"].get_coord() if "CA" in res else rcoords.mean(axis=0)
        d_triad = float(np.linalg.norm(ca_xyz - triad_center))
        rid = f"A{rnum}"

        if rasa < 0.05:
            core_count += 1
        elif rasa < 0.15:
            twilight_count += 1
        else:
            surface_count += 1

        if rnum not in fixed_res_A:
            if rasa >= 0.10 and min_d_ctx <= 6.0:
                rim_all.append(rid)
            if rnum in tail_set or d_triad < 16.0:
                self_lock_ban.append(rid)
            if min_d_ctx <= 4.5 or rasa < 0.15:
                core_pocket_twilight.append(rid)
            elif min_d_ctx <= 6.0:
                surface_rim.append(rid)
            else:
                surface_outer.append(rid)

    return {
        "resnums": resnums,
        "core_pocket_twilight": core_pocket_twilight,
        "surface_rim": surface_rim,
        "surface_outer": surface_outer,
        "rim_all_ge0p10": rim_all,
        "self_lock_ban": self_lock_ban,
        "counts": {"core_lt0p05": core_count, "twilight_0p05_0p15": twilight_count, "surface_ge0p15": surface_count},
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--arm", choices=["arm3_rfd4_pmpnn", "arm4_rfd4_lig"], required=True)
    ap.add_argument("--meta-json", type=Path, required=True)
    ap.add_argument("--num-seqs", type=int, default=8)
    args = ap.parse_args()

    meta = json.loads(args.meta_json.read_text())
    fixed_res = [int(x) for x in meta["fixed_catcher_res"]]
    triad_res = [int(x) for x in meta["triad_res"]]
    expected_motif_aa = {int(k): str(v) for k, v in meta["expected_motif_aa"].items()}
    self_lock_ban_aa = str(meta["self_lock_ban_aa"])

    args.out_dir.mkdir(parents=True, exist_ok=True)
    structs = sorted(list(args.input_dir.rglob("*.cif")) + list(args.input_dir.rglob("*.pdb")))
    if not structs:
        raise FileNotFoundError(f"No structures found in {args.input_dir}")

    summary_rows = []
    for sp in structs:
        pdb_bb = args.out_dir / "backbones_pdb" / f"{sp.stem}.pdb"
        pdb_bb.parent.mkdir(parents=True, exist_ok=True)
        if sp.suffix == ".cif":
            s = MMCIFParser(QUIET=True).get_structure("d", str(sp))
            for ch in s[0]:
                for r in list(ch.get_residues()):
                    if r.resname.strip() == "NH3" and r.id[0] == " ":
                        r.id = ("H_NH3", r.id[1], r.id[2])
            io = PDBIO()
            io.set_structure(s)
            io.save(str(pdb_bb))
        else:
            pdb_bb.write_text(sp.read_text())

        parts = partition_catcher_residues(pdb_bb, fixed_res, triad_res, self_lock_ban_aa)
        resnums: List[int] = parts["resnums"]  # type: ignore[assignment]
        rnum_to_idx = {r: i for i, r in enumerate(resnums)}
        core_and_pocket: List[str] = parts["core_pocket_twilight"]  # type: ignore[assignment]

        omit_s1: Dict[str, str] = {}
        for rid in parts["rim_all_ge0p10"]:  # type: ignore[iterable]
            omit_s1[rid] = "CWF"
        for rid in parts["self_lock_ban"]:  # type: ignore[iterable]
            omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "") + self_lock_ban_aa)))
        omit_s1_json = args.out_dir / f"{sp.stem}_s1_omit.json"
        omit_s1_json.write_text(json.dumps(omit_s1))

        stage1_dir = args.out_dir / "stage1_pocket_core" / sp.stem
        threaded_pdb = args.out_dir / "stage1_threaded" / f"{sp.stem}.pdb"
        if core_and_pocket:
            if args.arm == "arm3_rfd4_pmpnn":
                cmd = [
                    MPNN_PYTHON, LIGANDMPNN_PY,
                    "--model_type", "protein_mpnn",
                    "--checkpoint_protein_mpnn", PROTEINMPNN_CKPT,
                    "--pdb_path", str(pdb_bb),
                    "--chains_to_design", "A",
                    "--redesigned_residues", " ".join(core_and_pocket),
                    "--omit_AA", "C",
                    "--omit_AA_per_residue", str(omit_s1_json),
                    "--pack_side_chains", "1",
                    "--checkpoint_path_sc", "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt",
                    "--number_of_packs_per_design", "1",
                    "--repack_everything", "0",
                    "--pack_with_ligand_context", "1",
                    "--batch_size", "1",
                    "--number_of_batches", "1",
                    "--temperature", "0.1",
                    "--out_folder", str(stage1_dir),
                ]
            else:
                cmd = [
                    MPNN_PYTHON, LIGANDMPNN_PY,
                    "--model_type", "ligand_mpnn",
                    "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
                    "--ligand_mpnn_use_atom_context", "1",
                    "--ligand_mpnn_use_side_chain_context", "1",
                    "--pdb_path", str(pdb_bb),
                    "--chains_to_design", "A",
                    "--redesigned_residues", " ".join(core_and_pocket),
                    "--omit_AA", "C",
                    "--omit_AA_per_residue", str(omit_s1_json),
                    "--pack_side_chains", "1",
                    "--checkpoint_path_sc", "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt",
                    "--number_of_packs_per_design", "1",
                    "--repack_everything", "0",
                    "--pack_with_ligand_context", "1",
                    "--batch_size", "1",
                    "--number_of_batches", "1",
                    "--temperature", "0.1",
                    "--out_folder", str(stage1_dir),
                ]
            subprocess.run(cmd, check=True)
            stage1_seq = parse_fasta_chain_a(stage1_dir / "seqs" / f"{pdb_bb.stem}.fa")[0]
            packed_s1 = stage1_dir / "packed" / f"{pdb_bb.stem}_packed_1_1.pdb"
            threaded_pdb.parent.mkdir(parents=True, exist_ok=True)
            if packed_s1.exists():
                threaded_pdb.write_text(packed_s1.read_text())
            else:
                thread_sequence_onto_pdb(pdb_bb, threaded_pdb, stage1_seq)
        else:
            stage1_seq, _ = extract_chain_a_seq(pdb_bb)
            thread_sequence_onto_pdb(pdb_bb, threaded_pdb, stage1_seq)

        for rnum, exp_aa in expected_motif_aa.items():
            got = stage1_seq[rnum_to_idx[rnum]]
            if got != exp_aa:
                raise RuntimeError(f"Stage-1 mutated motif A{rnum}: expected {exp_aa}, got {got} ({sp.stem})")

        # Stage 2: SolubleMPNN on outer Catcher surface (rASA >= 0.15)
        omit_s2 = dict(omit_s1)
        omit_json = args.out_dir / f"{sp.stem}_s2_omit.json"
        omit_json.write_text(json.dumps(omit_s2))

        ban_set = set(parts["self_lock_ban"])  # type: ignore[arg-type]
        bias_outer = {}
        for rid in parts["surface_outer"]:  # type: ignore[iterable]
            b = {"D": 0.45, "E": 0.55, "K": -0.25, "R": -0.25}
            if rid in ban_set and self_lock_ban_aa in b:
                del b[self_lock_ban_aa]
            bias_outer[rid] = b
        bias_json = args.out_dir / f"{sp.stem}_s2_bias.json"
        bias_json.write_text(json.dumps(bias_outer))

        stage2_dir = args.out_dir / "stage2_surface" / sp.stem
        surf = list(parts["surface_rim"]) + list(parts["surface_outer"])  # type: ignore[arg-type]
        final_dir = args.out_dir / "final_designs"
        final_dir.mkdir(parents=True, exist_ok=True)
        if surf:
            subprocess.run([
                MPNN_PYTHON, LIGANDMPNN_PY,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
                "--pdb_path", str(threaded_pdb),
                "--chains_to_design", "A",
                "--redesigned_residues", " ".join(surf),
                "--omit_AA", "C",
                "--omit_AA_per_residue", str(omit_json),
                "--bias_AA_per_residue", str(bias_json),
                "--pack_side_chains", "1",
                "--checkpoint_path_sc", "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt",
                "--number_of_packs_per_design", "1",
                "--repack_everything", "0",
                "--pack_with_ligand_context", "1",
                "--batch_size", str(args.num_seqs),
                "--number_of_batches", "1",
                "--temperature", "0.1",
                "--out_folder", str(stage2_dir),
            ], check=True)
            s2_seqs = parse_fasta_chain_a(stage2_dir / "seqs" / f"{threaded_pdb.stem}.fa")
        else:
            s2_seqs = [stage1_seq] * args.num_seqs

        # Programmatic Stage-1 -> Stage-2 merge & invariant audit
        core_idxs = [rnum_to_idx[int(rid[1:])] for rid in core_and_pocket]
        rim_idxs = [rnum_to_idx[int(rid[1:])] for rid in parts["rim_all_ge0p10"]]  # type: ignore[iterable]
        tail_idxs = [0, 1, 2, 3, 4, 5, len(resnums) - 6, len(resnums) - 5, len(resnums) - 4, len(resnums) - 3, len(resnums) - 2, len(resnums) - 1]
        for s_idx, s2_seq in enumerate(s2_seqs):
            if "C" in s2_seq:
                raise RuntimeError(f"Cys detected in {sp.stem} seq {s_idx}: {s2_seq}")
            for rnum, exp_aa in expected_motif_aa.items():
                if s2_seq[rnum_to_idx[rnum]] != exp_aa:
                    raise RuntimeError(f"Stage-2 mutated motif A{rnum} in {sp.stem} seq {s_idx}")
            for ci in core_idxs:
                if s2_seq[ci] != stage1_seq[ci]:
                    raise RuntimeError(f"Stage-2 overwrote Stage-1 core idx {ci} in {sp.stem} seq {s_idx}")
            for ri in rim_idxs:
                if s2_seq[ri] in ("W", "F"):
                    raise RuntimeError(f"Rim W/F detected at idx {ri} in {sp.stem} seq {s_idx}")
            for ti in tail_idxs:
                if ti not in [rnum_to_idx[r] for r in fixed_res] and s2_seq[ti] == self_lock_ban_aa:
                    raise RuntimeError(f"Forbidden tail {self_lock_ban_aa} at idx {ti} in {sp.stem} seq {s_idx}")

            packed_s2 = stage2_dir / "packed" / f"{threaded_pdb.stem}_packed_{s_idx + 1}_1.pdb"
            final_pdb = final_dir / f"{sp.stem}_seq{s_idx + 1}.pdb"
            if packed_s2.exists():
                final_pdb.write_text(packed_s2.read_text())
            else:
                thread_sequence_onto_pdb(threaded_pdb, final_pdb, s2_seq)

        summary_rows.append({
            "backbone": sp.stem,
            "stage1_seq": stage1_seq,
            "stage2_seqs": s2_seqs,
            "num_seqs": len(s2_seqs),
            "counts": parts["counts"],
            "merge_verified": True,
        })

    (args.out_dir / "merge_audit.json").write_text(json.dumps(summary_rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
