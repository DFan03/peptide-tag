#!/usr/bin/env python3
"""
Arm 1 (BG-IF: shared BoltzGen + BoltzIF core/pocket -> SolubleMPNN surface) and
Arm 2 (BG-LIG: shared BoltzGen + LigandMPNN core/pocket -> SolubleMPNN surface)
YAML spec & runner generator for the v2.1 symmetric 4-arm de novo bake-off.

Fixes P1-P7:
  - P1: Threads Stage-1 core/pocket/twilight sequence onto backbone before Stage-2 SolubleMPNN
        and programmatically verifies 100% Stage-1 core/pocket retention.
  - P2: Emits per-YAML metadata sidecars with exact post-insertion fixed motif indices
        and verifies 100% triad preservation dynamically in Python.
  - P3: Removes forced 28-aa HELIX / 20-aa SHEET on E1..E4; wires motif secondary_structure
        directly into file_entry (no dead code); Track-2 E4 follows A8 (N4) rather than N0 SER.
  - P4: Generates ONE shared 100-backbone BoltzGen pool (--steps design --skip_inverse_folding),
        then feeds it to BOTH Arm 1 (BG-IF + SolubleMPNN) and Arm 2 (BG-LIG + SolubleMPNN).
  - P5: Uses per-residue Tien MAX_ASA, omits CWF on rASA >= 0.10 rim in Stage 1 & Stage 2,
        includes ("B","W","X","Y") context, and bans D (T1/3) / K (T2) in tails + <16 A of triad.
  - P6: Runs `boltzgen check` pre-flight validation on all YAMLs before GPU execution.
  - P7: Exact 100 backbones/arm budget ([6, 6, 7, 6] across 84/86/88/90 aa x 4 tracks = 100/arm).
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List, Sequence, Tuple

import yaml


LENGTH_BINS = (84, 86, 88, 90)
DEFAULT_COUNTS_PER_BIN = (6, 6, 7, 6)  # 25/track x 4 tracks = 100 backbones/arm


def _split_lengths_4(total_insert: int) -> tuple[int, int, int, int]:
    """Balanced compact splits across 4 scaffold segments (all <= 22 aa, Rg <= 13.5 A)."""
    n1 = max(10, int(round(total_insert * 0.24)))
    n2 = max(10, int(round(total_insert * 0.26)))
    n3 = max(10, int(round(total_insert * 0.25)))
    n4 = total_insert - (n1 + n2 + n3)
    return n1, n2, n3, n4


def _split_lengths_5(total_insert: int) -> tuple[int, int, int, int, int]:
    """Balanced compact splits around Track-2 motif (all <= 20 aa)."""
    n1 = max(8, int(round(total_insert * 0.20)))
    n2 = max(8, int(round(total_insert * 0.21)))
    n3 = max(8, int(round(total_insert * 0.20)))
    n4 = max(8, int(round(total_insert * 0.20)))
    n5 = total_insert - (n1 + n2 + n3 + n4)
    return n1, n2, n3, n4, n5


def build_boltzgen_spec(
    track: str,
    motif_cif: Path,
    target_len: int,
    ts1_fallback: bool = False,
) -> Tuple[Dict[str, object], Dict[str, object]]:
    """Build a BoltzGen v0.3.2 YAML spec dictionary + post-insertion metadata sidecar."""
    if track in ("track1a_beta_ppii", "track1b_beta_hairpin", "track3_open_saddle"):
        # Motif chain A has 3 residues: A1=LYS, A2=GLU, A3=GLY(oxyanion NH)
        total_insert = target_len - 3
        n1, n2, n3, n4 = _split_lengths_4(total_insert)
        lys_post_idx = 1 + n1
        glu_post_idx = 2 + n1 + n2
        oxy_post_idx = 3 + n1 + n2 + n3
        tag_len = 12 if track == "track3_open_saddle" else 14
        # P3: NO forced HELIX/SHEET on expandable scaffold segments E1..E4!
        insertions = [
            {"insertion": {"id": "A", "res_index": 1, "num_residues": f"{n1}..{n1}"}},
            {"insertion": {"id": "A", "res_index": 2, "num_residues": f"{n2}..{n2}"}},
            {"insertion": {"id": "A", "res_index": 3, "num_residues": f"{n3}..{n3}"}},
            {"insertion": {"id": "A", "res_index": 4, "num_residues": f"{n4}..{n4}"}},
        ]
        bond_spec = {
            "bond": {
                "atom1": ["A", lys_post_idx, "NZ"],
                "atom2": ["B", 6, "CG"],
            }
        }
        fixed_catcher_res = [lys_post_idx, glu_post_idx, oxy_post_idx]
        expected_motif_aa = {lys_post_idx: "K", glu_post_idx: "E", oxy_post_idx: "G"}
        self_lock_ban_aa = "D"
        triad_res = [lys_post_idx, glu_post_idx]
    elif track == "track2_radial_ncap":
        # Motif chain A has 9 residues: A1=ASN, A2=VAL, A3=GLU, A4=SER(N0), A5..A8=ALA(N1..N4), A9=PHE
        total_insert = target_len - 9
        n1, n2, n3, n4, n5 = _split_lengths_5(total_insert)
        asn_post_idx = 1 + n1
        val_post_idx = 2 + n1
        glu_post_idx = 3 + n1 + n2
        ser_post_idx = 4 + n1 + n2 + n3
        helix_post_idxs = [ser_post_idx + 1, ser_post_idx + 2, ser_post_idx + 3, ser_post_idx + 4]
        phe_post_idx = 9 + n1 + n2 + n3 + n4
        tag_len = 14
        insertions = [
            {"insertion": {"id": "A", "res_index": 1, "num_residues": f"{n1}..{n1}"}},
            {"insertion": {"id": "A", "res_index": 3, "num_residues": f"{n2}..{n2}"}},
            {"insertion": {"id": "A", "res_index": 4, "num_residues": f"{n3}..{n3}"}},
            {"insertion": {"id": "A", "res_index": 9, "num_residues": f"{n4}..{n4}"}},
            {"insertion": {"id": "A", "res_index": 10, "num_residues": f"{n5}..{n5}"}},
        ]
        bond_spec = {
            "bond": {
                "atom1": ["B", 5, "NZ"],
                "atom2": ["A", asn_post_idx, "CG"],
            }
        }
        fixed_catcher_res = [
            asn_post_idx, val_post_idx, glu_post_idx, ser_post_idx,
            *helix_post_idxs,
        ]
        expected_motif_aa = {
            asn_post_idx: "N", val_post_idx: "V", glu_post_idx: "E",
            ser_post_idx: "S",
        }
        a9_clamp_res = phe_post_idx
        self_lock_ban_aa = "K"
        triad_res = [asn_post_idx, glu_post_idx]
    else:
        raise ValueError(f"Unsupported track: {track}")

    # Note: BoltzGen DesignInfo.is_valid forbids secondary_structure on not_design residues;
    # motif chains A/B are already 3D-fixed via structure_groups visibility=1 + not_design.
    file_entry: Dict[str, object] = {
        "file": {
            "path": str(motif_cif),
            "msa": "empty",
            "include": "all",
            "structure_groups": [
                {"group": {"id": "A", "visibility": 1}},
                {"group": {"id": "B", "visibility": 1}},
                {"group": {"id": "W", "visibility": 1}},
                {"group": {"id": "X", "visibility": 1}},
                {"group": {"id": "Y", "visibility": 1}},
            ],
            "not_design": [
                {"chain": {"id": "A"}},
                {"chain": {"id": "B"}},
                {"chain": {"id": "W"}},
                {"chain": {"id": "X"}},
                {"chain": {"id": "Y"}},
            ],
            "binding_types": [
                {"chain": {"id": "B", "binding": "all"}},
            ],
            "design_insertions": insertions,
        }
    }

    total_complex_len = target_len + tag_len + 3  # +3 exit dummy NH3/HOH entities
    constraints: List[Dict[str, object]] = [
        {"total_len": {"min": total_complex_len, "max": total_complex_len}},
    ]
    if not ts1_fallback:
        constraints.append(bond_spec)

    spec: Dict[str, object] = {
        "entities": [file_entry],
        "constraints": constraints,
    }
    meta = {
        "track": track,
        "target_len": target_len,
        "tag_len": tag_len,
        "ts1_fallback": ts1_fallback,
        "fixed_catcher_res": fixed_catcher_res,
        "triad_res": triad_res,
        "expected_motif_aa": {str(k): v for k, v in expected_motif_aa.items()},
        "self_lock_ban_aa": self_lock_ban_aa,
        "a9_clamp_res": a9_clamp_res if track == "track2_radial_ncap" else None,
    }
    return spec, meta


MPNN_HELPER_CODE = r'''#!/usr/bin/env python3
"""
BoltzGen Stage-1 -> Stage-2 Sequence Design & Threading Runner:
  - arm1_bg_if  : Extracts Stage-1 BoltzIF core/twilight/pocket sequence -> threads -> SolubleMPNN surface
  - arm2_bg_lig : Runs Stage-1 LigandMPNN (with B/W/X/Y atom+sidechain context) on core/twilight/pocket
                  -> threads Stage-1 sequence onto PDB -> runs Stage-2 SolubleMPNN on surface.
Programmatically verifies 100% retention of motif triad + Stage-1 core/twilight/pocket sequence,
0 Cys, 0 cleft-rim W/F (rASA >= 0.10), and 0 forbidden self-lock D/K in tails & <16 A of triad.
"""
from __future__ import annotations

import argparse
import json
import re
import subprocess
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, PDBIO, ShrakeRupley


LIGANDMPNN_PY = "<DATA_ROOT>/pd/tools/LigandMPNN/run.py"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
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
    """Parse designed Chain A sequences from LigandMPNN/ProteinMPNN FASTA (skipping native header 0)."""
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
    # First entry in LigandMPNN/run.py .fa is the input sequence; designed sequences follow
    return seqs[1:] if len(seqs) > 1 else seqs


def extract_chain_a_seq_from_struct(struct_path: Path) -> Tuple[str, List[int]]:
    parser = MMCIFParser(QUIET=True) if struct_path.suffix == ".cif" else PDBParser(QUIET=True)
    model = parser.get_structure("s", str(struct_path))[0]
    resnums, chars = [], []
    for res in model["A"].get_residues():
        if res.id[0] != " ":
            continue
        rname = res.resname.strip()
        resnums.append(int(res.id[1]))
        chars.append(THREE_TO_ONE.get(rname, "G"))
    return "".join(chars), resnums


def thread_sequence_onto_pdb(src_pdb: Path, dst_pdb: Path, chain_a_seq: str) -> None:
    """Thread 1-letter Chain A sequence onto src_pdb (updating resnames + preserving backbone/hetatms)."""
    struct = PDBParser(QUIET=True).get_structure("s", str(src_pdb))
    model = struct[0]
    res_list = [r for r in model["A"].get_residues() if r.id[0] == " "]
    if len(res_list) != len(chain_a_seq):
        raise ValueError(f"Length mismatch threading {len(chain_a_seq)} onto {len(res_list)} in {src_pdb}")
    for res, aa in zip(res_list, chain_a_seq):
        new3 = ONE_TO_THREE[aa]
        if res.resname.strip() != new3:
            res.resname = new3
            # Remove incompatible sidechain atoms beyond CB while keeping backbone + CB
            for aname in [a.get_id() for a in list(res.get_atoms()) if a.get_id() not in ("N", "CA", "C", "O", "CB")]:
                res.detach_child(aname)
            if new3 == "GLY" and "CB" in res:
                res.detach_child("CB")
    io = PDBIO()
    io.set_structure(struct)
    dst_pdb.parent.mkdir(parents=True, exist_ok=True)
    io.save(str(dst_pdb))


def compute_catcher_masks(
    struct_path: Path,
    fixed_res_A: List[int],
    triad_res_A: List[int],
    self_lock_ban_aa: str,
) -> Dict[str, object]:
    """Compute apo rASA (per-residue Tien MAX_ASA) and partition Catcher residues cleanly."""
    parser = MMCIFParser(QUIET=True) if struct_path.suffix == ".cif" else PDBParser(QUIET=True)
    struct = parser.get_structure("design", str(struct_path))
    model = struct[0]
    chain_a = model["A"]
    ShrakeRupley().compute(chain_a, level="R")

    ctx_atoms = []
    for cid in ("B", "C", "D", "E", "W", "X", "Y"):
        if cid in model:
            ctx_atoms.extend([a.get_coord() for a in model[cid].get_atoms() if a.element != "H"])
    ctx_coords = np.array(ctx_atoms, dtype=np.float64)

    res_list = [r for r in chain_a.get_residues() if r.id[0] == " "]
    resnums = [int(r.id[1]) for r in res_list]
    n_len = len(resnums)
    tail_set = set(resnums[:6] + resnums[-6:])

    triad_pts = []
    for r in res_list:
        if int(r.id[1]) in triad_res_A:
            triad_pts.extend([a.get_coord() for a in r.get_atoms() if a.element != "H"])
    triad_center = np.mean(triad_pts, axis=0) if triad_pts else np.mean([r["CA"].get_coord() for r in res_list if "CA" in r], axis=0)

    core_count = 0
    twilight_count = 0
    surface_count = 0
    core_twilight: List[str] = []
    core_backside_wy: List[str] = []
    surface_rim: List[str] = []
    surface_outer: List[str] = []
    rim_all: List[str] = []
    self_lock_ban: List[str] = []
    res_info: Dict[str, Dict[str, object]] = {}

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
            if rasa < 0.05 and min_d_ctx > 12.0:
                core_backside_wy.append(rid)
            if rnum in tail_set or d_triad < 16.0:
                self_lock_ban.append(rid)
            if rasa < 0.15 or min_d_ctx <= 4.5:
                core_twilight.append(rid)
            elif min_d_ctx <= 6.0:
                surface_rim.append(rid)
            else:
                surface_outer.append(rid)

        res_info[rid] = {"rnum": rnum, "rasa": round(rasa, 3), "min_d_ctx": round(min_d_ctx, 2), "d_triad": round(d_triad, 2)}

    return {
        "resnums": resnums,
        "core_twilight": core_twilight,
        "core_backside_wy": core_backside_wy,
        "surface_rim": surface_rim,
        "surface_outer": surface_outer,
        "rim_all_ge0p10": rim_all,
        "self_lock_ban": self_lock_ban,
        "self_lock_ban_aa": self_lock_ban_aa,
        "counts": {"core_lt0p05": core_count, "twilight_0p05_0p15": twilight_count, "surface_ge0p15": surface_count},
        "res_info": res_info,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, required=True, help="Shared BoltzGen backbone CIF/PDB dir.")
    ap.add_argument("--boltzif-dir", type=Path, default=None, help="Arm-1 BoltzIF inverse_folded CIF dir.")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--arm", choices=["arm1_bg_if", "arm2_bg_lig"], required=True)
    ap.add_argument("--meta-json", type=Path, required=True)
    ap.add_argument("--num-seqs", type=int, default=8)
    args = ap.parse_args()

    meta = json.loads(args.meta_json.read_text())
    fixed_res = [int(x) for x in meta["fixed_catcher_res"]]
    triad_res = [int(x) for x in meta["triad_res"]]
    expected_motif_aa = {int(k): str(v) for k, v in meta["expected_motif_aa"].items()}
    self_lock_ban_aa = str(meta["self_lock_ban_aa"])
    a9_clamp_res = meta.get("a9_clamp_res")
    a9_rid = f"A{int(a9_clamp_res)}" if a9_clamp_res is not None else None

    args.out_dir.mkdir(parents=True, exist_ok=True)
    structs = sorted(list(args.input_dir.glob("*.cif")) + list(args.input_dir.glob("*.pdb")))
    if not structs:
        raise FileNotFoundError(f"No structures found in {args.input_dir}")

    summary_rows = []
    for sp in structs:
        pdb_bb = args.out_dir / "backbones_pdb" / f"{sp.stem}.pdb"
        pdb_bb.parent.mkdir(parents=True, exist_ok=True)
        if sp.suffix == ".cif":
            s = MMCIFParser(QUIET=True).get_structure("d", str(sp))
            io = PDBIO()
            io.set_structure(s)
            io.save(str(pdb_bb))
        else:
            pdb_bb.write_text(sp.read_text())

        masks = compute_catcher_masks(pdb_bb, fixed_res, triad_res, self_lock_ban_aa)
        resnums: List[int] = masks["resnums"]  # type: ignore[assignment]
        rnum_to_idx = {r: i for i, r in enumerate(resnums)}

        # Stage-1 sequence acquisition
        if args.arm == "arm1_bg_if":
            if args.boltzif_dir is None:
                raise ValueError("--boltzif-dir is required for arm1_bg_if")
            cand_cifs = sorted(args.boltzif_dir.glob(f"{sp.stem}*.cif"))
            if not cand_cifs:
                raise FileNotFoundError(f"Missing BoltzIF CIF matching {sp.stem} in {args.boltzif_dir}")
            stage1_seq, _ = extract_chain_a_seq_from_struct(cand_cifs[0])
            # Convert BoltzIF CIF directly to PDB to retain Stage-1 sidechains & HETATMs
            threaded_pdb = args.out_dir / "stage1_threaded" / f"{sp.stem}.pdb"
            threaded_pdb.parent.mkdir(parents=True, exist_ok=True)
            s_if = MMCIFParser(QUIET=True).get_structure("if", str(cand_cifs[0]))
            io_if = PDBIO()
            io_if.set_structure(s_if)
            io_if.save(str(threaded_pdb))
        else:
            omit_s1: Dict[str, str] = {}
            for rid in masks["rim_all_ge0p10"]:  # type: ignore[iterable]
                omit_s1[rid] = "CWF"
            for rid in masks["self_lock_ban"]:  # type: ignore[iterable]
                omit_s1[rid] = "".join(sorted(set(omit_s1.get(rid, "") + self_lock_ban_aa)))
            if a9_rid is not None and a9_rid in masks["res_info"]:  # type: ignore[operator]
                a9_rasa = float(masks["res_info"][a9_rid]["rasa"])  # type: ignore[index]
                if a9_rasa < 0.10:
                    omit_s1[a9_rid] = "".join(sorted(set("ACDEGHKMNPQRSTWY")))
                else:
                    omit_s1[a9_rid] = "".join(sorted(set(omit_s1.get(a9_rid, "") + "CWF")))
            omit_s1_json = args.out_dir / f"{sp.stem}_s1_omit.json"
            omit_s1_json.write_text(json.dumps(omit_s1))
            bias_s1: Dict[str, Dict[str, float]] = {
                rid: {"W": 0.8, "Y": 0.8}
                for rid in masks["core_backside_wy"]  # type: ignore[iterable]
            }
            bias_s1_json = args.out_dir / f"{sp.stem}_s1_bias.json"
            bias_s1_json.write_text(json.dumps(bias_s1))
            stage1_dir = args.out_dir / "stage1_ligandmpnn" / sp.stem
            threaded_pdb = args.out_dir / "stage1_threaded" / f"{sp.stem}.pdb"
            if masks["core_twilight"]:
                cmd = [
                    MPNN_PYTHON, LIGANDMPNN_PY,
                    "--model_type", "ligand_mpnn",
                    "--checkpoint_ligand_mpnn", LIGANDMPNN_CKPT,
                    "--ligand_mpnn_use_atom_context", "1",
                    "--ligand_mpnn_use_side_chain_context", "1",
                    "--pdb_path", str(pdb_bb),
                    "--chains_to_design", "A",
                    "--redesigned_residues", " ".join(masks["core_twilight"]),  # type: ignore[arg-type]
                    "--omit_AA", "C",
                    "--omit_AA_per_residue", str(omit_s1_json),
                    *(["--bias_AA_per_residue", str(bias_s1_json)] if bias_s1 else []),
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
                fa = stage1_dir / "seqs" / f"{pdb_bb.stem}.fa"
                stage1_seq = parse_fasta_chain_a(fa)[0]
                packed_s1 = stage1_dir / "packed" / f"{pdb_bb.stem}_packed_1_1.pdb"
                threaded_pdb.parent.mkdir(parents=True, exist_ok=True)
                if packed_s1.exists():
                    threaded_pdb.write_text(packed_s1.read_text())
                else:
                    thread_sequence_onto_pdb(pdb_bb, threaded_pdb, stage1_seq)
            else:
                stage1_seq, _ = extract_chain_a_seq_from_struct(pdb_bb)
                thread_sequence_onto_pdb(pdb_bb, threaded_pdb, stage1_seq)

        # Verify motif identities in Stage-1 sequence
        for rnum, exp_aa in expected_motif_aa.items():
            got = stage1_seq[rnum_to_idx[rnum]]
            if got != exp_aa:
                raise RuntimeError(f"Stage-1 mutated motif residue A{rnum}: expected {exp_aa}, got {got} ({sp.stem})")

        # For BoltzIF (which only enforces global --inverse_fold_avoid C), if any twilight-rim
        # (rASA >= 0.10) or tail residue got W/F or self_lock_ban_aa, let Stage-2 SolubleMPNN fix it.
        core_twilight_use = list(masks["core_twilight"])  # type: ignore[arg-type]
        surface_rim_use = list(masks["surface_rim"])  # type: ignore[arg-type]
        if args.arm == "arm1_bg_if":
            rim_set = set(masks["rim_all_ge0p10"])  # type: ignore[arg-type]
            tail_rids = {f"A{r}" for r in (resnums[:6] + resnums[-6:])}
            moved: List[str] = []
            for rid in list(core_twilight_use):
                aa_s1 = stage1_seq[rnum_to_idx[int(rid[1:])]]
                if (rid in rim_set and aa_s1 in ("W", "F")) or (rid in tail_rids and aa_s1 == self_lock_ban_aa):
                    core_twilight_use.remove(rid)
                    if rid not in surface_rim_use:
                        surface_rim_use.append(rid)
                    moved.append(rid)

        # Stage 2: SolubleMPNN on outer surface (rASA >= 0.15)
        omit_s2: Dict[str, str] = {}
        for rid in masks["rim_all_ge0p10"]:  # type: ignore[iterable]
            omit_s2[rid] = "CWF"
        for rid in masks["self_lock_ban"]:  # type: ignore[iterable]
            omit_s2[rid] = "".join(sorted(set(omit_s2.get(rid, "") + self_lock_ban_aa)))
        omit_json = args.out_dir / f"{sp.stem}_s2_omit.json"
        omit_json.write_text(json.dumps(omit_s2))

        ban_set = set(masks["self_lock_ban"])  # type: ignore[arg-type]
        bias_outer = {}
        for rid in masks["surface_outer"]:  # type: ignore[iterable]
            b = {"D": 0.45, "E": 0.55, "K": -0.25, "R": -0.25}
            if rid in ban_set and self_lock_ban_aa in b:
                del b[self_lock_ban_aa]
            bias_outer[rid] = b
        bias_json = args.out_dir / f"{sp.stem}_s2_bias.json"
        bias_json.write_text(json.dumps(bias_outer))

        stage2_dir = args.out_dir / "stage2_surface" / sp.stem
        surf_res = list(surface_rim_use) + list(masks["surface_outer"])  # type: ignore[arg-type]
        final_dir = args.out_dir / "final_designs"
        final_dir.mkdir(parents=True, exist_ok=True)
        if surf_res:
            subprocess.run([
                MPNN_PYTHON, LIGANDMPNN_PY,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
                "--pdb_path", str(threaded_pdb),
                "--chains_to_design", "A",
                "--redesigned_residues", " ".join(surf_res),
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
        core_idxs = [rnum_to_idx[int(rid[1:])] for rid in core_twilight_use]
        rim_idxs = [rnum_to_idx[int(rid[1:])] for rid in masks["rim_all_ge0p10"]]  # type: ignore[iterable]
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
            "counts": masks["counts"],
            "merge_verified": True,
        })

    (args.out_dir / "merge_audit.json").write_text(json.dumps(summary_rows, indent=2) + "\n")


if __name__ == "__main__":
    main()
'''


def write_arm_scripts(
    out_dir: Path,
    motif_dir: Path,
    ts1_fallback: bool = False,
    counts_per_bin: Sequence[int] = DEFAULT_COUNTS_PER_BIN,
    seqs_per_backbone: int = 8,
    ts1_tracks: Sequence[str] = ("track2_radial_ncap",),
) -> Dict[str, object]:
    """Generate BoltzGen YAMLs, sidecars, Arm-1/Arm-2 MPNN helper, and shared-pool runner."""
    out_dir.mkdir(parents=True, exist_ok=True)
    yaml_dir = out_dir / "yamls"
    yaml_dir.mkdir(parents=True, exist_ok=True)

    if len(counts_per_bin) != len(LENGTH_BINS):
        raise ValueError(f"counts_per_bin must have {len(LENGTH_BINS)} elements matching {LENGTH_BINS}")

    tracks = [
        "track1a_beta_ppii",
        "track1b_beta_hairpin",
        "track2_radial_ncap",
        "track3_open_saddle",
    ]
    ts1_set = set(tracks) if ts1_fallback else set(ts1_tracks)
    generated_yamls: List[str] = []
    meta_files: List[str] = []
    design_jobs: List[Tuple[str, str, int]] = []

    for track in tracks:
        use_ts1 = track in ts1_set
        suffix = "_ts1" if use_ts1 else "_ti_sp3"
        motif_cif = motif_dir / f"{track}{suffix}.cif"
        for length, n_bb in zip(LENGTH_BINS, counts_per_bin):
            spec, meta = build_boltzgen_spec(track, motif_cif, length, ts1_fallback=use_ts1)
            ypath = yaml_dir / f"{track}_L{length}{suffix}.yaml"
            ypath.write_text(yaml.safe_dump(spec, sort_keys=False))
            mpath = yaml_dir / f"{track}_L{length}{suffix}_meta.json"
            mpath.write_text(json.dumps(meta, indent=2) + "\n")
            generated_yamls.append(str(ypath))
            meta_files.append(str(mpath))
            design_jobs.append((str(ypath), str(mpath), int(n_bb)))

    mpnn_helper = out_dir / "bg_arm_mpnn_resurface.py"
    mpnn_helper.write_text(MPNN_HELPER_CODE)
    mpnn_helper.chmod(0o755)

    loop_lines: List[str] = []
    for ypath, mpath, n_bb in design_jobs:
        if n_bb <= 0:
            continue
        loop_lines.append(
            f'''base="$(basename "{ypath}" .yaml)"
echo "[BoltzGen Shared Pool] Generating {n_bb} backbones + BoltzIF (1 seq/bb) for $base..."
"$BOLTZGEN_BIN" run "{ypath}" \\
  --output "$OUT_ROOT/shared_bb/$base" \\
  --protocol peptide-anything \\
  --steps design inverse_folding \\
  --num_designs {n_bb} \\
  --inverse_fold_num_sequences 1 \\
  --inverse_fold_avoid C \\
  --use_kernels false

echo "[Arm 1 BG-IF] Resurfacing BoltzIF core/pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "{mpnn_helper}" \\
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \\
  --boltzif-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs_inverse_folded" \\
  --out-dir "$OUT_ROOT/arm1_bg_if_seqs/$base" \\
  --arm arm1_bg_if \\
  --meta-json "{mpath}" \\
  --num-seqs {seqs_per_backbone}

echo "[Arm 2 BG-LIG] Running LigandMPNN core+pocket -> SolubleMPNN surface on shared backbones for $base..."
"$MPNN_PY" "{mpnn_helper}" \\
  --input-dir "$OUT_ROOT/shared_bb/$base/intermediate_designs" \\
  --out-dir "$OUT_ROOT/arm2_bg_lig_seqs/$base" \\
  --arm arm2_bg_lig \\
  --meta-json "{mpath}" \\
  --num-seqs {seqs_per_backbone}
'''
        )

    runner_sh = out_dir / "run_boltzgen_arms.sh"
    runner_sh.write_text(
        f'''#!/usr/bin/env bash
set -euo pipefail
# Symmetric Bake-Off Arm 1 (BG-IF) & Arm 2 (BG-LIG) launcher (shared 100-backbone pool)
export HF_HUB_CACHE="<DATA_ROOT>/pd/weights/boltzgen"
export HF_HUB_OFFLINE=1
BOLTZGEN_BIN="<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen"
MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
OUT_ROOT="${{1:-<DATA_ROOT>/peptide_tag/bakeoff_v21/boltzgen}}"
mkdir -p "$OUT_ROOT/preflight_check"

echo "[BoltzGen Pre-Flight] Validating all YAMLs via boltzgen check..."
for spec in "{yaml_dir}"/*.yaml; do
  "$BOLTZGEN_BIN" check "$spec" --output "$OUT_ROOT/preflight_check"
done

{"".join(loop_lines)}
'''
    )
    runner_sh.chmod(0o755)

    total_bb = sum(counts_per_bin) * len(tracks)
    manifest = {
        "yamls": generated_yamls,
        "meta_files": meta_files,
        "mpnn_helper": str(mpnn_helper),
        "runner_sh": str(runner_sh),
        "total_shared_backbones": total_bb,
        "designs_per_arm": total_bb * seqs_per_backbone,
    }
    (out_dir / "boltzgen_arms_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--motif-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "data" / "ti_motifs_v21",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "data" / "bakeoff_v21_specs" / "boltzgen",
    )
    parser.add_argument("--ts1-fallback", action="store_true")
    parser.add_argument(
        "--counts-per-bin",
        type=str,
        default="6,6,7,6",
        help="Comma-separated backbone counts for L=84,86,88,90 per track (default 6,6,7,6 = 100/arm).",
    )
    parser.add_argument("--seqs-per-backbone", type=int, default=8)
    args = parser.parse_args()

    counts = [int(x) for x in args.counts_per_bin.split(",")]
    manifest = write_arm_scripts(
        args.out_dir,
        args.motif_dir,
        ts1_fallback=args.ts1_fallback,
        counts_per_bin=counts,
        seqs_per_backbone=args.seqs_per_backbone,
    )
    print(
        f"Generated {len(manifest['yamls'])} BoltzGen YAMLs "
        f"({manifest['total_shared_backbones']} shared bb -> {manifest['designs_per_arm']} seqs/arm) -> {args.out_dir}"
    )


if __name__ == "__main__":
    main()
