#!/usr/bin/env python3
"""Wave-3 v3.2 Track 3A1: Lead 1 (armC_c1_h1_cath__bb06__s03) Maturation + Rim-Shave.

Two complementary branches -> Top 16 balanced bb06 matured designs (8 panel + 8 RFD4 rim-shave):
  (a) Focused Variant Panel (fixed backbone, 64 multi-state MPNN designs across A74 in {A, S, Q}):
      - Neutralizes A74K -> {A, S, Q} (removes +1 trap & opens 0.814 A water-exit pore)
      - Polarizes sticky rim A25Y/A27H/A28L/A37L -> {D, E, Q, N, S, T}
      - Freezes catalytic triad (A16K, A77E, B6D) + A89G + B9G + dual-Tyr oxyanion (A20Y, A73Y)
      - Redesigns B3-B5 (drops B5D/E, favors hydrophobic anchor at B3/B4)
      - Redesigns B10-B13 C-arm latch (target BSA >= 1450 A^2) + Catcher pocket
  (b) RFD4 Partial-Diffusion Rim-Shave (A22-A33, 12 backbones x 4 seqs = 48 designs):
      - Shaves A26D-A29A steric rim (hs_max <= 1.0 A) while pinning A1-21, A34-102, B1-14
      - Same multi-state MPNN + A74 in {A, S, Q} + rim polarization + C-arm latch
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE2B_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import write_pdb_and_cif  # noqa: E402
from multistate_mpnn_v31 import run_multistate_design_for_backbone  # noqa: E402
from score_wave2_v31 import compute_halfspace_metrics, score_complex_v31  # noqa: E402

RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
RFD4_PYTHON = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"

DEFAULT_DESIGN_PDB = Path(
    "<DATA_ROOT>/peptide_tag/wave2B_v31/armAC/mpnn/armC_c1_h1_cath__bb06/final_designs/armC_c1_h1_cath__bb06_s1_2.pdb"
)
DEFAULT_AF3_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave2B_v31/af3_stage1/preds/armC_c1_h1_cath__bb06__s03__holo/seed-101_sample-3/armC_c1_h1_cath__bb06__s03__holo_seed-101_sample-3_model.cif"
)
DEFAULT_META_JSON = Path(
    "<DATA_ROOT>/peptide_tag/wave2B_v31/armAC/holo_pdbs/armC_c1_h1_cath/armC_c1_h1_cath__bb06_meta.json"
)


def _kabsch_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    pa = a - a.mean(axis=0)
    pb = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(pa.T @ pb)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1.0
        r = vt.T @ u.T
    return float(np.sqrt(np.mean(np.sum((pa @ r.T - pb) ** 2, axis=1))))


def _extract_clean_two_chain_pdb(src_path: Path, out_pdb: Path, out_cif: Optional[Path] = None) -> Path:
    """Convert PDB/CIF to clean canonical 2-chain A (1..N_A) + B (1..N_B) PDB (and optional RFD4 CIF)."""
    parser = MMCIFParser(QUIET=True) if src_path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    src = parser.get_structure("src", str(src_path))[0]
    chains_dict: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]] = {}
    for cid in ("A", "B"):
        res_list: List[Tuple[str, Dict[str, np.ndarray]]] = []
        for r in [res for res in src[cid].get_residues() if res.id[0] == " "]:
            adict = {a.get_id(): np.asarray(a.get_coord(), dtype=np.float64) for a in r.get_atoms() if a.element != "H"}
            res_list.append((r.resname.strip().upper(), adict))
        chains_dict[cid] = res_list
    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    cif_target = out_cif or out_pdb.with_suffix(".cif")
    write_pdb_and_cif(chains_dict, None, out_pdb, cif_target)
    return out_pdb


def _build_bb06_mature_meta(base_meta: Dict[str, Any]) -> Dict[str, Any]:
    """Return bb06 metadata locking triad + A89G + B9G + dual-Tyr A20Y/A73Y oxyanion hole."""
    meta = dict(base_meta)
    meta["triad_catcher_res"] = [16, 77]
    meta["oxy_catcher_res"] = 89
    meta["cat_tag_res"] = 6
    meta["c1_latch"] = True
    meta["expected_catcher_aa"] = {"16": "K", "20": "Y", "73": "Y", "77": "E", "89": "G"}
    meta["preserve_sc_catcher_res"] = [16, 20, 73, 77]
    meta["expected_tag_aa"] = {"6": "D", "9": "G"}
    meta["tag_latch_rnums"] = [10, 11, 12, 13]
    return meta


def _bb06_mpnn_overrides(a74_aa: str, shift: int = 0) -> Tuple[Dict[str, str], Dict[str, Dict[str, float]], Dict[str, str], List[str]]:
    """Return (allowed_aa_per_res, extra_bias, extra_omit, protect_stage2_rids) for bb06 maturation."""
    assert a74_aa in ("A", "S", "Q"), f"Invalid A74 target {a74_aa}"
    a74_r = 74 + shift
    a37_r = 37 + shift
    a73_r = 73 + shift
    allowed: Dict[str, str] = {
        f"A{a74_r}": a74_aa,
        f"A{a37_r}": "DEQNST",
    }
    if shift == 0:
        allowed.update({
            "A25": "DEQNST",
            "A27": "DEQNST",
            "A28": "DEQNST",
        })
    else:
        for rim_r in range(22, 22 + 12 + shift):
            allowed[f"A{rim_r}"] = "DEQNST"
    extra_omit = {
        "B5": "DE",  # Drop B5D/E tri-anionic repulsion adjacent to B6D
    }
    extra_bias: Dict[str, Dict[str, float]] = {
        "B3": {"V": 0.9, "I": 0.9, "L": 0.9, "F": 0.8, "Y": 0.7, "A": 0.5, "T": 0.4},
        "B4": {"V": 0.9, "I": 0.9, "L": 0.9, "F": 0.8, "Y": 0.7, "A": 0.4, "T": 0.4},
        "B10": {"V": 0.5, "I": 0.5, "L": 0.5, "T": 0.4, "S": 0.4, "Q": 0.4, "N": 0.4},
        "B11": {"P": 0.5, "V": 0.5, "I": 0.5, "L": 0.5, "T": 0.4, "Q": 0.4, "S": 0.4},
        "B12": {"V": 0.6, "I": 0.6, "L": 0.6, "F": 0.5, "Y": 0.5, "Q": 0.4, "N": 0.4, "S": 0.3, "T": 0.3},
        "B13": {"V": 0.6, "I": 0.6, "L": 0.6, "F": 0.5, "Y": 0.5, "Q": 0.5, "N": 0.5, "D": 0.3, "E": 0.3},
    }
    protect_s2 = list(allowed.keys()) + ["A20", f"A{a73_r}"]
    return allowed, extra_bias, extra_omit, protect_s2


def _build_rim_shave_yaml(input_pdb: Path, out_yaml: Path) -> Path:
    """Build RFD4 rim-shave YAML replacing protruding 12-aa A22-A33 with shorter E1:8-11 turn."""
    yaml_dict = {
        "bb06_rim_shave": {
            "input": str(input_pdb),
            "input_as_annotated_cif": False,
            "contig": "A1-21, E1:8-11, A34-102, /0, B1-14",
            "conditions": {
                "C_CRDGRP": {
                    1: [
                        {"select": "sel('A/*/[1-21]/[N,CA,C,O]')"},
                        {"select": "sel('A/*/[34-102]/[N,CA,C,O]')"},
                        {"select": "sel('A/*/16/[CA,CB,CG,CD,CE,NZ]')"},
                        {"select": "sel('A/*/20/[CA,CB,CG,CD1,CD2,CE1,CE2,CZ,OH]')"},
                        {"select": "sel('A/*/73/[CA,CB,CG,CD1,CD2,CE1,CE2,CZ,OH]')"},
                        {"select": "sel('A/*/77/[CA,CB,CG,CD,OE1,OE2]')"},
                        {"select": "sel('A/*/89/[N,CA,C,O]')"},
                        {"select": "sel('B/*/[1-14]/[N,CA,C,O]')"},
                        {"select": "sel('B/*/6/[CA,CB,CG,OD1,OD2]')"},
                    ]
                },
                "C_SEQ": {
                    True: [
                        {"select": "sel('A/*/[16, 20, 73, 77, 89]')"},
                        {"select": "sel('B/*/[6, 9]')"},
                    ]
                },
                "C_SEC": {
                    "HELIX": [{"select": "sel('B/*/[3-8]')"}],
                    "LOOP": [{"select": "sel('E1')"}, {"select": "sel('B/*/[1-2, 9-14]')"}],
                },
                "C_RAS": {
                    "BURIED": [{"select": "sel('A/*/[16, 77]')"}],
                },
                "C_SEQ_PROB_CYS": {
                    0.0: [{"select": "sel('A')"}, {"select": "sel('B')"}],
                },
            },
        }
    }
    out_yaml.parent.mkdir(parents=True, exist_ok=True)
    out_yaml.write_text(yaml.safe_dump(yaml_dict, sort_keys=False))
    return out_yaml


def _check_partial_backbone(gen_cif: Path, ref_pdb: Path, out_pdb: Path, base_meta: Dict[str, Any]) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Extract clean 2-chain PDB from RFD4 rim-shaved CIF & measure core cRMSD, C-N bonds, bb clashes, halfspace."""
    _extract_clean_two_chain_pdb(gen_cif, out_pdb)
    st_g = PDBParser(QUIET=True).get_structure("g", str(out_pdb))[0]
    st_r = PDBParser(QUIET=True).get_structure("r", str(ref_pdb))[0]
    res_ga = [r for r in st_g["A"].get_residues() if r.id[0] == " "]
    res_gb = [r for r in st_g["B"].get_residues() if r.id[0] == " "]
    res_ra = [r for r in st_r["A"].get_residues() if r.id[0] == " "]
    l_a = len(res_ga)
    shift = l_a - 102
    assert 98 <= l_a <= 102, f"Unexpected rim-shaved length {l_a}"
    assert len(res_gb) == 14, f"Expected 14 Tag residues, got {len(res_gb)}"

    # Fixed core: A1-21 (0..20) and A(34+shift)..l_a (33+shift..l_a-1) vs ref 0..20 and 33..101
    gen_core_idx = list(range(21)) + list(range(33 + shift, l_a))
    ref_core_idx = list(range(21)) + list(range(33, 102))
    ca_gf = np.asarray([res_ga[i]["CA"].get_coord() for i in gen_core_idx], dtype=np.float64)
    ca_rf = np.asarray([res_ra[i]["CA"].get_coord() for i in ref_core_idx], dtype=np.float64)
    fixed_crmsd = _kabsch_rmsd(ca_gf, ca_rf)

    # Stitch C-N bonds at A21-22 and A(33+shift)-(34+shift) + all Catcher C-N bonds
    cn_bonds = [
        float(np.linalg.norm(res_ga[i]["C"].get_coord() - res_ga[i + 1]["N"].get_coord()))
        for i in range(l_a - 1)
    ]
    stitch_cn_21_22 = cn_bonds[20]
    stitch_cn_33_34 = cn_bonds[32 + shift]
    bad_cn = [(i + 1, round(d, 3)) for i, d in enumerate(cn_bonds) if not (1.20 <= d <= 1.54)]

    # Backbone + CB clashes < 2.40 A (excluding intra/adjacent residues and valid N...O H-bonds >= 2.20 A)
    atoms_bb: List[Tuple[str, int, str, np.ndarray]] = []
    for cid, rlist in (("A", res_ga), ("B", res_gb)):
        for r in rlist:
            rn = int(r.id[1])
            for a in r.get_atoms():
                if a.get_id() in ("N", "CA", "C", "O", "CB"):
                    atoms_bb.append((cid, rn, a.get_id(), np.asarray(a.get_coord(), dtype=np.float64)))
    clashes = 0
    for i in range(len(atoms_bb)):
        c1, r1, a1, p1 = atoms_bb[i]
        for j in range(i + 1, len(atoms_bb)):
            c2, r2, a2, p2 = atoms_bb[j]
            if c1 == c2 and abs(r1 - r2) <= 1:
                continue
            d_ij = float(np.linalg.norm(p1 - p2))
            if {a1, a2} == {"N", "O"} and d_ij >= 2.20:
                continue
            if d_ij < 2.40:
                clashes += 1

    ca_a = np.asarray([r["CA"].get_coord() for r in res_ga], dtype=np.float64)
    ca_b = np.asarray([r["CA"].get_coord() for r in res_gb], dtype=np.float64)
    hs = compute_halfspace_metrics(ca_a, ca_b)

    per_meta = dict(base_meta)
    per_meta["target_catcher_len"] = l_a
    per_meta["shift_a34_102"] = shift
    per_meta["triad_catcher_res"] = [16, 77 + shift]
    per_meta["oxy_catcher_res"] = 89 + shift
    per_meta["expected_catcher_aa"] = {"16": "K", "20": "Y", str(73 + shift): "Y", str(77 + shift): "E", str(89 + shift): "G"}
    per_meta["preserve_sc_catcher_res"] = [16, 20, 73 + shift, 77 + shift]

    qc = {
        "pdb_path": str(out_pdb),
        "catcher_len": l_a,
        "shift_a34_102": shift,
        "fixed_core_crmsd_A": round(fixed_crmsd, 4),
        "stitch_cn_21_22_A": round(stitch_cn_21_22, 4),
        "stitch_cn_33_34_A": round(stitch_cn_33_34, 4),
        "bad_cn_count": len(bad_cn),
        "bb_clashes_lt2p4A": clashes,
        **hs,
    }
    return per_meta, qc


def _run_rfd4_partial(yaml_path: Path, out_dir: Path, n_bb: int, partial_frac: float, gpu_device: int) -> List[Path]:
    existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
    if len(existing) >= n_bb:
        return existing[:n_bb]
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    cmd = [
        RFD4_GEN,
        f"inputs={yaml_path}",
        "recycle_strategy=medium/midpeak",
        f"num_replicates={n_bb}",
        f"batch_size={min(4, n_bb)}",
        "prevalidate_inputs=true",
        f"out_dir={out_dir}",
        "~metrics",
    ]
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
    if len(cifs) < n_bb:
        raise RuntimeError(f"RFD4 rim-shave produced {len(cifs)} < {n_bb} CIFs in {out_dir}")
    return cifs[:n_bb]


def _preflight_rfd4_yaml(yaml_path: Path, partial_frac: float = 0.0) -> None:
    py_check = "\n".join([
        "import sys",
        "sys.path.insert(0, '<DATA_ROOT>/pd/tools/rfd4_proteina/src')",
        "from hydra import initialize_config_dir, compose",
        "from rfproteina.generate import get_dataset_from_cfg",
        "with initialize_config_dir(config_dir='<DATA_ROOT>/pd/tools/rfd4_proteina/configs', version_base=None):",
        f"    cfg = compose(config_name='inference', overrides=['inputs={yaml_path}', 'num_replicates=1', 'prevalidate_inputs=true', '~metrics'])",
        "    ds = get_dataset_from_cfg(cfg, 0)",
        "    _ = ds[0]",
        "print('BB06_PREFLIGHT_OK')",
    ])
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["ALLOW_BIOTITE_CCD"] = "True"
    proc = subprocess.run([RFD4_PYTHON, "-c", py_check], env=env, capture_output=True, text=True)
    if proc.returncode != 0 or "BB06_PREFLIGHT_OK" not in proc.stdout:
        raise RuntimeError(f"RFD4 bb06 preflight failed:\n{proc.stdout}\n{proc.stderr[-1200:]}")


def run_bb06_maturation(
    out_root: Path,
    design_pdb: Path,
    af3_holo_cif: Path,
    meta_json: Path,
    ref_pdb_dir: Path,
    sfgfp_pdb: Path,
    halotag_pdb: Path,
    gpu_device: int = 0,
    partial_frac: float = 0.35,
    dry_test: bool = False,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    if not dry_test and (out_root / "bb06_top16.json").exists():
        print(f"[3A1 bb06] Resume-skip: {out_root / 'bb06_top16.json'} exists", flush=True)
        return 0

    base_meta = json.loads(meta_json.read_text())
    meta = _build_bb06_mature_meta(base_meta)
    clean_af3_pdb = _extract_clean_two_chain_pdb(af3_holo_cif, out_root / "inputs" / "bb06_s03_af3_s3_clean.pdb")
    clean_af3_cif = clean_af3_pdb.with_suffix(".cif")
    clean_des_pdb = _extract_clean_two_chain_pdb(design_pdb, out_root / "inputs" / "bb06_s03_design_clean.pdb")
    mature_meta_p = out_root / "inputs" / "bb06_mature_meta.json"
    mature_meta_p.write_text(json.dumps(meta, indent=2) + "\n")

    rim_yaml = _build_rim_shave_yaml(clean_af3_cif, out_root / "specs" / "bb06_rim_shave.yaml")
    _preflight_rfd4_yaml(rim_yaml, partial_frac)
    print("[3A1 bb06] RFD4 partial-diffusion YAML preflight PASSED", flush=True)

    # (a) Focused Variant Panel (fixed backbone, across A74 in {A, S, Q})
    panel_records: List[Dict[str, Any]] = []
    if dry_test:
        # 1 MPNN dry-test on A74A + 2 RFD4 partial backbones
        panel_specs = [("af3_s3", clean_af3_pdb, "A", 4, 2, 3101)]
        n_rfd4_bb = 2
        rfd4_s1, rfd4_s2 = 4, 1
    else:
        # 64 designs across A74 in {A, S, Q} (af3_s3 + design backbone diversity)
        panel_specs = [
            ("af3_s3", clean_af3_pdb, "A", 12, 2, 3101),
            ("af3_s3", clean_af3_pdb, "S", 12, 2, 3102),
            ("af3_s3", clean_af3_pdb, "Q", 12, 2, 3103),
            ("des", clean_des_pdb, "A", 10, 1, 3104),
            ("des", clean_des_pdb, "S", 10, 1, 3105),
            ("des", clean_des_pdb, "Q", 10, 1, 3106),
        ]
        n_rfd4_bb = 12
        rfd4_s1, rfd4_s2 = 8, 1

    for src_tag, src_pdb, a74_aa, ns1, ns2, seed in panel_specs:
        allowed, extra_bias, extra_omit, protect_s2 = _bb06_mpnn_overrides(a74_aa)
        mpnn_dir = out_root / "panel_mpnn" / f"{src_tag}_A74{a74_aa}"
        mjson = mpnn_dir / "multistate_designs.json"
        if not mjson.exists() or dry_test:
            recs = run_multistate_design_for_backbone(
                src_pdb,
                meta,
                mpnn_dir,
                num_s1_seqs=ns1,
                num_s2_seqs=ns2,
                s1_temp=0.18,
                s2_temp=0.12,
                seed=seed,
                allowed_aa_per_res=allowed,
                extra_bias=extra_bias,
                extra_omit=extra_omit,
                protect_stage2_rids=protect_s2,
            )
        else:
            recs = json.loads(mjson.read_text())

        for k, rec in enumerate(recs, 1):
            ca_seq = rec["catcher_seq"]
            tb_seq = rec["tag_seq"]
            assert ca_seq[73] == a74_aa, f"A74 violation: {ca_seq[73]} != {a74_aa}"
            assert all(ca_seq[idx] in "DEQNST" for idx in (24, 26, 27, 36)), "Sticky rim polarization violation"
            assert tb_seq[4] not in "DE", f"B5D/E violation: {tb_seq}"
            panel_records.append({
                "design_id": f"bb06_panel_{src_tag}_A74{a74_aa}__s{k:02d}",
                "arm": "Wave3A1",
                "branch": "bb06_panel",
                "backbone_id": f"bb06_{src_tag}",
                "a74_variant": f"A74{a74_aa}",
                "subtrack": "armC_c1_h1",
                "chemistry": "MC_4H_std",
                "mode": "templated_2chain",
                "generator": "mpnn_panel",
                "meta_json": str(mature_meta_p),
                "pdb_path": rec["pdb_path"],
                "catcher_seq": ca_seq,
                "tag_seq": tb_seq,
            })

    # (b) RFD4 Rim-Shave (A22-A33 -> E1:8-11)
    cifs = _run_rfd4_partial(rim_yaml, out_root / "rfd4_rim_shave", n_bb=n_rfd4_bb, partial_frac=partial_frac, gpu_device=gpu_device)
    rim_bbs: List[Dict[str, Any]] = []
    for bb_i, cif_p in enumerate(cifs, 1):
        out_bb_pdb = out_root / "rim_shaved_pdbs" / f"bb06_rim_{bb_i:02d}.pdb"
        bb_meta_p = out_root / "rim_shaved_pdbs" / f"bb06_rim_{bb_i:02d}_meta.json"
        per_meta, chk = _check_partial_backbone(cif_p, clean_af3_pdb, out_bb_pdb, meta)
        bb_meta_p.write_text(json.dumps(per_meta, indent=2) + "\n")
        chk["backbone_id"] = f"bb06_rim_{bb_i:02d}"
        chk["meta_json"] = str(bb_meta_p)
        rim_bbs.append(chk)
    (out_root / "bb06_rim_shave_qc.json").write_text(json.dumps(rim_bbs, indent=2) + "\n")

    if dry_test:
        b0 = rim_bbs[0]
        print("[3A1 Dry Test RFD4 Rim-Shave]", json.dumps(b0, indent=2), flush=True)
        assert b0["fixed_core_crmsd_A"] <= 0.50, f"Fixed core cRMSD {b0['fixed_core_crmsd_A']} > 0.50 A"
        assert 1.25 <= b0["stitch_cn_21_22_A"] <= 1.45, f"Bad stitch C-N 21-22: {b0['stitch_cn_21_22_A']}"
        assert 1.25 <= b0["stitch_cn_33_34_A"] <= 1.45, f"Bad stitch C-N 33-34: {b0['stitch_cn_33_34_A']}"
        assert b0["bb_clashes_lt2p4A"] == 0, f"BB clashes={b0['bb_clashes_lt2p4A']}"
        assert b0["bad_cn_count"] == 0, f"bad_cn={b0['bad_cn_count']}"
        print(f"[3A1 Dry Test Panel] count={len(panel_records)} top_tag={panel_records[0]['tag_seq']} A74={panel_records[0]['catcher_seq'][73]}", flush=True)
        return 0

    rim_bbs.sort(key=lambda b: (int(b["bb_clashes_lt2p4A"] == 0 and b["bad_cn_count"] == 0), int(b["halfspace_max_A"] <= 1.0), -b["halfspace_max_A"], -b["fixed_core_crmsd_A"]), reverse=True)
    rim_records: List[Dict[str, Any]] = []
    a74_cycle = ("A", "S", "Q")
    for bb_idx, bb in enumerate(rim_bbs):
        if bb["bad_cn_count"] > 0 or bb["bb_clashes_lt2p4A"] > 0:
            continue
        a74_aa = a74_cycle[bb_idx % 3]
        per_meta = json.loads(Path(bb["meta_json"]).read_text())
        shift = int(per_meta.get("shift_a34_102", 0))
        allowed, extra_bias, extra_omit, protect_s2 = _bb06_mpnn_overrides(a74_aa, shift=shift)
        mpnn_dir = out_root / "rim_mpnn" / bb["backbone_id"]
        mjson = mpnn_dir / "multistate_designs.json"
        if not mjson.exists():
            recs = run_multistate_design_for_backbone(
                Path(bb["pdb_path"]),
                per_meta,
                mpnn_dir,
                num_s1_seqs=rfd4_s1,
                num_s2_seqs=rfd4_s2,
                s1_temp=0.18,
                s2_temp=0.12,
                seed=3200 + bb_idx,
                allowed_aa_per_res=allowed,
                extra_bias=extra_bias,
                extra_omit=extra_omit,
                protect_stage2_rids=protect_s2,
            )
        else:
            recs = json.loads(mjson.read_text())
        for k, rec in enumerate(recs[:4], 1):
            ca_seq = rec["catcher_seq"]
            tb_seq = rec["tag_seq"]
            assert ca_seq[73 + shift] == a74_aa, f"A74 violation on rim bb: {ca_seq[73 + shift]} != {a74_aa}"
            assert tb_seq[4] not in "DE", f"B5D/E violation on rim bb: {tb_seq}"
            rim_records.append({
                "design_id": f"{bb['backbone_id']}_A74{a74_aa}__s{k:02d}",
                "arm": "Wave3A1",
                "branch": "bb06_rim_shave",
                "backbone_id": bb["backbone_id"],
                "a74_variant": f"A74{a74_aa}",
                "subtrack": "armC_c1_h1",
                "chemistry": "MC_4H_std",
                "mode": "templated_2chain",
                "generator": "rfd4_partial",
                "meta_json": bb["meta_json"],
                "pdb_path": rec["pdb_path"],
                "catcher_seq": ca_seq,
                "tag_seq": tb_seq,
                "rim_hs_max_A": bb["halfspace_max_A"],
            })

    all_cands = panel_records + rim_records
    scored: List[Dict[str, Any]] = []
    for c in all_cands:
        try:
            sc = score_complex_v31(
                Path(c["pdb_path"]),
                subtrack=c["subtrack"],
                ref_pdb_dir=ref_pdb_dir,
                sfgfp_pdb=sfgfp_pdb,
                halotag_pdb=halotag_pdb,
            )
            scored.append({**c, **sc})
        except Exception as exc:
            print(f"[WARN] bb06 scoring failed for {c['design_id']}: {exc}", flush=True)

    (out_root / "bb06_all_scored.json").write_text(json.dumps(scored, indent=2) + "\n")

    def _rank_key(r: Dict[str, Any]) -> Tuple[Any, ...]:
        return (
            int(r["triad_found"] and int(r["cys_catcher"]) == 0 and r["tag_seq"].count("C") == 0),
            int(r["fto_pass"]),
            int(r["bsa_total_A2"] >= 1450.0),
            int(r["halfspace_max_A"] <= 1.0),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]) + int(r["geom_pass"]),
            round(0.01 * min(float(r["bsa_total_A2"]), 2000.0) - 0.5 * max(0.0, float(r["halfspace_max_A"])) - 5.0 * float(r["catcher_max_sym_tm"]), 4),
        )

    # Select 8 from panel (guarantee >=2 each of A74A, A74S, A74Q) + 8 from rim-shave (max 2/bb)
    panel_pool = sorted([r for r in scored if r["branch"] == "bb06_panel"], key=_rank_key, reverse=True)
    sel_panel: List[Dict[str, Any]] = []
    used: set[str] = set()
    for a74_v in ("A74A", "A74S", "A74Q"):
        hits = [r for r in panel_pool if r["a74_variant"] == a74_v and r["design_id"] not in used]
        for r in hits[:2]:
            sel_panel.append(r)
            used.add(r["design_id"])
    for r in panel_pool:
        if len(sel_panel) >= 8:
            break
        if r["design_id"] not in used:
            sel_panel.append(r)
            used.add(r["design_id"])

    rim_pool = sorted([r for r in scored if r["branch"] == "bb06_rim_shave"], key=_rank_key, reverse=True)
    sel_rim: List[Dict[str, Any]] = []
    bb_cnt: Dict[str, int] = defaultdict(int)
    for cap_bb in (1, 2, 99):
        for r in rim_pool:
            if len(sel_rim) >= 8:
                break
            if r["design_id"] in used or bb_cnt[r["backbone_id"]] >= cap_bb:
                continue
            sel_rim.append(r)
            used.add(r["design_id"])
            bb_cnt[r["backbone_id"]] += 1

    top16 = sel_panel + sel_rim
    top16_p = out_root / "bb06_top16.json"
    top16_p.write_text(json.dumps(top16, indent=2) + "\n")
    print(f"[3A1 bb06] COMPLETE in {time.time() - t0:.1f}s -> {len(top16)} designs ({top16_p})", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave3_v32/bb06_mature"))
    ap.add_argument("--design-pdb", type=Path, default=DEFAULT_DESIGN_PDB)
    ap.add_argument("--af3-holo-cif", type=Path, default=DEFAULT_AF3_HOLO_CIF)
    ap.add_argument("--meta-json", type=Path, default=DEFAULT_META_JSON)
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--partial-frac", type=float, default=0.35)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_bb06_maturation(
        args.out_root,
        args.design_pdb,
        args.af3_holo_cif,
        args.meta_json,
        args.ref_pdb_dir,
        args.sfgfp_pdb,
        args.halotag_pdb,
        gpu_device=args.gpu_device,
        partial_frac=args.partial_frac,
        dry_test=args.dry_test,
    )


if __name__ == "__main__":
    raise SystemExit(main())
