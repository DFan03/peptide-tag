#!/usr/bin/env python3
"""
Arm 3 (RFD4-PMPNN: RFD4-Proteina + core/pocket ProteinMPNN -> SolubleMPNN surface) and
Arm 4 (RFD4-LIG: RFD4-Proteina + core/pocket LigandMPNN -> SolubleMPNN surface)
condition-spec YAML & runner generator for the v2.1 symmetric 4-arm de novo bake-off.

Fixes P1-P8:
  - P1: Threads Stage-1 core/pocket/twilight sequence onto backbone before Stage-2 SolubleMPNN
        and programmatically verifies 100% Stage-1 core/pocket retention.
  - P2: Emits per-YAML metadata sidecars with exact post-insertion fixed motif indices
        and verifies 100% triad preservation dynamically in Python.
  - P3: Removes C_SEC from all expandable scaffold segments E1..E5; keeps C_SEC strictly on
        motif residues (Track-2 E4 placed after A8 N4 without SHEET; E3 before N0 SER free);
        fixes Track-2 C_HB on A/*/4/OG from DONOR to BOTH.
  - P4: Uses verified <DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ checkpoints
        and shared 100-backbone RFD4 pool across Arm 3 and Arm 4.
  - P5: Uses per-residue Tien MAX_ASA, ("B","W","X","Y") full context, rASA >= 0.10 rim CWF
        omit in Stage 1 & Stage 2, and self-lock D (T1/3) / K (T2) tail + <16 A omit.
  - P7: Exact 100 backbones/arm budget ([6, 6, 7, 6] across 84/86/88/90 aa x 4 tracks).
  - P8: Asserts 0 warnings/errors from write_condition_spec_cifs.py before GPU launch.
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
    """Balanced compact splits across 4 scaffold segments (all <= 22 aa)."""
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


def build_rfd4_spec(
    track: str,
    motif_cif: Path,
    target_len: int,
) -> Tuple[Dict[str, Dict[str, object]], Dict[str, object]]:
    """Build an RFD4-Proteina v0.0.3 condition-spec dictionary + post-insertion sidecar."""
    if track in ("track1a_beta_ppii", "track1b_beta_hairpin", "track3_open_saddle"):
        # Chain A has 3 motif residues: A1=LYS, A2=GLU, A3=GLY(oxyanion NH)
        rem = target_len - 3
        n1, n2, n3, n4 = _split_lengths_4(rem)
        lys_post_idx = 1 + n1
        glu_post_idx = 2 + n1 + n2
        tag_len = 12 if track == "track3_open_saddle" else 14
        contig = f"E1:{n1}, A1, E2:{n2}, A2, E3:{n3}, A3, E4:{n4}, /0, B1-{tag_len}, /0, W1, /0, X1, /0, Y1"

        if track == "track1b_beta_hairpin":
            tag_sheet_sel = [{"select": "sel('B/*/[3-6, 9-12]')"}]
            tag_loop_sel = [{"select": "sel('B/*/[1-2, 7-8, 13-14]')"}]
        elif track == "track1a_beta_ppii":
            tag_sheet_sel = [{"select": "sel('B/*/[3-6]')"}]
            tag_loop_sel = [{"select": "sel('B/*/[1-2, 7-8, 13-14]')"}]
        else:
            tag_sheet_sel = [{"select": "sel('B/*/[3-6]')"}]
            tag_loop_sel = [{"select": "sel('B/*/[1-2, 11-12]')"}]

        # P3: NO C_SEC on expandable scaffold segments E1..E4!
        conditions: Dict[str, object] = {
            "C_CRDGRP": {
                1: [
                    {"select": "sel('A/*/[1, 2]')"},
                    {"select": "sel('A/*/3/[N,CA,C,O]')"},
                    {"select": "sel('B')"},
                    {"select": "sel('W')"},
                    {"select": "sel('X')"},
                    {"select": "sel('Y')"},
                ]
            },
            "C_SEQ": {
                True: [
                    {"select": "sel('A/*/[1, 2]')"},
                    {"select": "sel('B')"},
                ]
            },
            "C_RAS": {
                "BURIED": [
                    {"select": "sel('A/*/[1, 2]')"},
                ]
            },
            "C_HB": {
                "BOTH": [
                    {"select": "sel('A/*/2/[OE1,OE2]')"},
                ],
                "DONOR": [
                    {"select": "sel('A/*/3/N')"},
                ],
                "ACCEPTOR": [
                    {"select": "sel('B/*/6/OD1')"},
                ],
            },
            "C_SEC": {
                "SHEET": [
                    {"select": "sel('A/*/[1, 3]')"},
                    *tag_sheet_sel,
                ],
                "LOOP": [
                    {"select": "sel('A/*/2')"},
                    *tag_loop_sel,
                ],
            },
            "C_SEQ_PROB_CYS": {
                0.0: [
                    {"select": "sel('A')"},
                    {"select": "sel('B')"},
                ]
            },
        }
        fixed_catcher_res = [lys_post_idx, glu_post_idx]
        expected_motif_aa = {lys_post_idx: "K", glu_post_idx: "E"}
        self_lock_ban_aa = "D"
        triad_res = [lys_post_idx, glu_post_idx]
    elif track == "track2_radial_ncap":
        # Chain A has 9 motif residues: A1=ASN, A2=VAL, A3=GLU, A4=SER(N0), A5..A8=ALA(N1..N4), A9=PHE
        rem = target_len - 9
        n1, n2, n3, n4, n5 = _split_lengths_5(rem)
        asn_post_idx = 1 + n1
        val_post_idx = 2 + n1
        glu_post_idx = 3 + n1 + n2
        ser_post_idx = 4 + n1 + n2 + n3
        phe_post_idx = 9 + n1 + n2 + n3 + n4
        tag_len = 14
        contig = (
            f"E1:{n1}, A1-2, E2:{n2}, A3, E3:{n3}, A4-8, E4:{n4}, A9, E5:{n5}, "
            f"/0, B1-14, /0, W1, /0, X1, /0, Y1"
        )
        # P3: Fix C_HB on A/*/4/OG -> BOTH; remove C_SEC from E1..E5 (free compact fold + radial N-cap)
        conditions = {
            "C_CRDGRP": {
                1: [
                    {"select": "sel('A/*/[1, 2, 3, 4]')"},
                    {"select": "sel('A/*/9/[N,CA,C,O]')"},
                    {"select": "sel('A/*/[5-8]/[N,CA,C,O]')"},  # N1..N4 helix backbone-only
                    {"select": "sel('B')"},
                    {"select": "sel('W')"},
                    {"select": "sel('X')"},
                    {"select": "sel('Y')"},
                ]
            },
            "C_SEQ": {
                True: [
                    {"select": "sel('A/*/[1, 2, 3, 4]')"},
                    {"select": "sel('B')"},
                ]
            },
            "C_RAS": {
                "BURIED": [
                    {"select": "sel('A/*/[1, 3, 9]')"},
                ]
            },
            "C_HB": {
                "BOTH": [
                    {"select": "sel('A/*/3/[OE1,OE2]')"},
                    {"select": "sel('A/*/4/OG')"},
                ],
                "DONOR": [
                    {"select": "sel('A/*/5/N')"},
                ],
                "ACCEPTOR": [
                    {"select": "sel('A/*/1/OD1')"},
                ],
            },
            "C_SEC": {
                "SHEET": [
                    {"select": "sel('A/*/[1, 2]')"},
                    {"select": "sel('B/*/[3-6]')"},
                ],
                "HELIX": [
                    {"select": "sel('A/*/[5-8]')"},
                ],
                "LOOP": [
                    {"select": "sel('A/*/[3, 4]')"},
                    {"select": "sel('B/*/[1-2, 7-8, 13-14]')"},
                ],
            },
            "C_SEQ_PROB_CYS": {
                0.0: [
                    {"select": "sel('A')"},
                    {"select": "sel('B')"},
                ]
            },
        }
        fixed_catcher_res = [asn_post_idx, val_post_idx, glu_post_idx, ser_post_idx]
        expected_motif_aa = {
            asn_post_idx: "N", val_post_idx: "V", glu_post_idx: "E",
            ser_post_idx: "S",
        }
        a9_clamp_res = phe_post_idx
        self_lock_ban_aa = "K"
        triad_res = [asn_post_idx, glu_post_idx]
    else:
        raise ValueError(f"Unsupported track: {track}")

    design_name = f"{track}_L{target_len}"
    spec = {
        design_name: {
            "input": str(motif_cif),
            "input_as_annotated_cif": False,
            "contig": contig,
            "conditions": conditions,
        }
    }
    meta = {
        "track": track,
        "target_len": target_len,
        "tag_len": tag_len,
        "fixed_catcher_res": fixed_catcher_res,
        "triad_res": triad_res,
        "expected_motif_aa": {str(k): v for k, v in expected_motif_aa.items()},
        "self_lock_ban_aa": self_lock_ban_aa,
        "a9_clamp_res": a9_clamp_res if track == "track2_radial_ncap" else None,
    }
    return spec, meta


RFD4_MPNN_HELPER_CODE = r'''#!/usr/bin/env python3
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
    core_backside_wy: List[str] = []
    surface_rim: List[str] = []
    surface_outer: List[str] = []
    rim_all: List[str] = []
    self_lock_ban: List[str] = []
    res_rasa: Dict[str, float] = {}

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
        res_rasa[rid] = round(rasa, 3)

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
            if min_d_ctx <= 4.5 or rasa < 0.15:
                core_pocket_twilight.append(rid)
            elif min_d_ctx <= 6.0:
                surface_rim.append(rid)
            else:
                surface_outer.append(rid)

    return {
        "resnums": resnums,
        "core_pocket_twilight": core_pocket_twilight,
        "core_backside_wy": core_backside_wy,
        "surface_rim": surface_rim,
        "surface_outer": surface_outer,
        "rim_all_ge0p10": rim_all,
        "self_lock_ban": self_lock_ban,
        "res_rasa": res_rasa,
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
    a9_clamp_res = meta.get("a9_clamp_res")
    a9_rid = f"A{int(a9_clamp_res)}" if a9_clamp_res is not None else None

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
        if a9_rid is not None and a9_rid in parts["res_rasa"]:  # type: ignore[operator]
            a9_rasa = float(parts["res_rasa"][a9_rid])  # type: ignore[index]
            if a9_rasa < 0.10:
                omit_s1[a9_rid] = "".join(sorted(set("ACDEGHKMNPQRSTWY")))
            else:
                omit_s1[a9_rid] = "".join(sorted(set(omit_s1.get(a9_rid, "") + "CWF")))
        omit_s1_json = args.out_dir / f"{sp.stem}_s1_omit.json"
        omit_s1_json.write_text(json.dumps(omit_s1))

        bias_s1: Dict[str, Dict[str, float]] = {
            rid: {"W": 0.8, "Y": 0.8}
            for rid in parts["core_backside_wy"]  # type: ignore[iterable]
        }
        bias_s1_json = args.out_dir / f"{sp.stem}_s1_bias.json"
        bias_s1_json.write_text(json.dumps(bias_s1))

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
'''


def write_rfd4_arms(
    out_dir: Path,
    motif_dir: Path,
    counts_per_bin: Sequence[int] = DEFAULT_COUNTS_PER_BIN,
    seqs_per_backbone: int = 8,
) -> Dict[str, object]:
    """Generate RFD4 condition-spec YAMLs, sidecars, and Arm-3/Arm-4 runners."""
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
    yaml_files: List[str] = []
    meta_files: List[str] = []
    design_jobs: List[Tuple[str, str, int]] = []

    for track in tracks:
        motif_cif = motif_dir / f"{track}_ti_sp3_rfd4.cif"
        for length, n_bb in zip(LENGTH_BINS, counts_per_bin):
            spec, meta = build_rfd4_spec(track, motif_cif, length)
            ypath = yaml_dir / f"{track}_L{length}_rfd4.yaml"
            ypath.write_text(yaml.safe_dump(spec, sort_keys=False))
            mpath = yaml_dir / f"{track}_L{length}_rfd4_meta.json"
            mpath.write_text(json.dumps(meta, indent=2) + "\n")
            yaml_files.append(str(ypath))
            meta_files.append(str(mpath))
            design_jobs.append((str(ypath), str(mpath), int(n_bb)))

    mpnn_helper = out_dir / "rfd4_mpnn_arms.py"
    mpnn_helper.write_text(RFD4_MPNN_HELPER_CODE)
    mpnn_helper.chmod(0o755)

    preflight_lines = [
        f'''echo "[RFD4 Pre-Flight] Validating condition-spec CIFs for $(basename "{ypath}" .yaml)..."
if ! out=$(PYTHONWARNINGS="ignore" "$RFD4_PY" "$RFD4_REPO/scripts/write_condition_spec_cifs.py" "{ypath}" --out-dir "$OUT_ROOT/validated_cifs/$(basename "{ypath}" .yaml)" 2>&1); then
  echo "$out"
  exit 1
fi
echo "$out"
if echo "$out" | grep -vE "torch/jit/_script\.py|warnings\.warn\(" | grep -qiE "WARNING|ERROR|Exception|Traceback"; then
  echo "FAIL: write_condition_spec_cifs.py emitted warning/error for {ypath}"
  exit 1
fi
'''
        for ypath, _, n_bb in design_jobs if n_bb > 0
    ]

    loop_lines = []
    for ypath, mpath, n_bb in design_jobs:
        if n_bb <= 0:
            continue
        loop_lines.append(
            f'''base="$(basename "{ypath}" .yaml)"
echo "[RFD4 Shared Pool] Generating {n_bb} backbones for $base..."
"$RFD4_GEN" \\
  inputs="{ypath}" \\
  recycle_strategy=medium/midpeak \\
  num_replicates={n_bb} \\
  batch_size={min(4, n_bb)} \\
  prevalidate_inputs=true \\
  out_dir="$OUT_ROOT/shared_bb/$base" \\
  '~metrics'

echo "[Arm 3 RFD4-PMPNN] ProteinMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "{mpnn_helper}" \\
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \\
  --out-dir "$OUT_ROOT/arm3_rfd4_pmpnn_seqs/$base" \\
  --arm arm3_rfd4_pmpnn \\
  --meta-json "{mpath}" \\
  --num-seqs {seqs_per_backbone}

echo "[Arm 4 RFD4-LIG] LigandMPNN core+pocket -> SolubleMPNN surface for $base..."
"$MPNN_PY" "{mpnn_helper}" \\
  --input-dir "$OUT_ROOT/shared_bb/$base/inference_samples" \\
  --out-dir "$OUT_ROOT/arm4_rfd4_lig_seqs/$base" \\
  --arm arm4_rfd4_lig \\
  --meta-json "{mpath}" \\
  --num-seqs {seqs_per_backbone}
'''
        )

    runner_sh = out_dir / "run_rfd4_arms.sh"
    runner_sh.write_text(
        f'''#!/usr/bin/env bash
set -euo pipefail
# Symmetric Bake-Off Arm 3 (RFD4-PMPNN) & Arm 4 (RFD4-LIG) launcher (shared 100-backbone pool)
export HF_HOME="<DATA_ROOT>/hf_cache"
export HF_HUB_OFFLINE=1
RFD4_REPO="<DATA_ROOT>/pd/tools/rfd4_proteina"
RFD4_PY="<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
RFD4_GEN="<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
MPNN_PY="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
OUT_ROOT="${{1:-<DATA_ROOT>/peptide_tag/bakeoff_v21/rfd4}}"
mkdir -p "$OUT_ROOT"

{"".join(preflight_lines)}
{"".join(loop_lines)}
'''
    )
    runner_sh.chmod(0o755)

    total_bb = sum(counts_per_bin) * len(tracks)
    manifest = {
        "yamls": yaml_files,
        "meta_files": meta_files,
        "mpnn_helper": str(mpnn_helper),
        "runner_sh": str(runner_sh),
        "total_shared_backbones": total_bb,
        "designs_per_arm": total_bb * seqs_per_backbone,
    }
    (out_dir / "rfd4_arms_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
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
        default=Path(__file__).resolve().parents[2] / "data" / "bakeoff_v21_specs" / "rfd4",
    )
    parser.add_argument(
        "--counts-per-bin",
        type=str,
        default="6,6,7,6",
        help="Comma-separated backbone counts for L=84,86,88,90 per track (default 6,6,7,6 = 100/arm).",
    )
    parser.add_argument("--seqs-per-backbone", type=int, default=8)
    args = parser.parse_args()

    counts = [int(x) for x in args.counts_per_bin.split(",")]
    manifest = write_rfd4_arms(
        args.out_dir,
        args.motif_dir,
        counts_per_bin=counts,
        seqs_per_backbone=args.seqs_per_backbone,
    )
    print(
        f"Generated {len(manifest['yamls'])} RFD4 specs "
        f"({manifest['total_shared_backbones']} shared bb -> {manifest['designs_per_arm']} seqs/arm) -> {args.out_dir}"
    )


if __name__ == "__main__":
    main()
