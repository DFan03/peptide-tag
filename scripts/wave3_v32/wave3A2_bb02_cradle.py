#!/usr/bin/env python3
"""Wave-3 v3.2 Track 3A2: Lead 3 (armA_a1_std_cath__bb02__s01) 3rd-Helix Cradle + Anti-Swap + C-Arm Maturation.

Two complementary branches -> Top 16 balanced bb02 designs (8 cradle + 8 direct):
  (a) RFD4 3rd-Helix Cradle + Glu45 Relax + Rim-Shave (16 backbones x 4 seqs = 64 designs):
      - Keeps core catalytic cleft (A19K, A66G oxyanion hole) + N-arm U-hairpin B1-B7 (SSYFSDI)
      - Adds 12-18 aa 3rd-helix C-arm cradle at C-term (L = 96-102 aa) packing against B9-B13
      - Relaxes A43-A46 (Glu45 loop) toward B6D (d(Glu_OE, Asp_CG/OD2) <= 3.3 A)
      - Shaves A52-A59 host-facing rim (hs_max -> <= 1.0 A) & drives symTM < 0.36 vs 9N2X:A
      - Stiffens non-oxyanion G62/G64 (bans G while keeping A66G locked) + D/E gatekeepers on
        apo2x swap interface (A46, A48, A63, A65, A68, A69, A70, A73, A74, A77) & beta-edge (25, 27, 46)
      - Co-designs amphipathic Tag C-arm B8-B13 (lowered +0.6 D/E bias)
  (b) Direct C-Arm & Gatekeeper Maturation on Original bb02 Backbone (32 designs):
      - Same G62/G64 stiffening, apo2x + beta-edge D/E gatekeepers, and amphipathic B8-B13 C-arm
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

from build_ti_motifs import THREE_TO_ONE, _norm, write_pdb_and_cif  # noqa: E402
from build_wave2_intact_specs import _build_ideal_helix_segment  # noqa: E402
from multistate_mpnn_v31 import run_multistate_design_for_backbone  # noqa: E402
from score_wave2_v31 import compute_halfspace_metrics, score_complex_v31  # noqa: E402

RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
RFD4_PYTHON = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"

DEFAULT_BB02_PDB = Path(
    "<DATA_ROOT>/peptide_tag/wave2B_v31/armAC/mpnn/armA_a1_std_cath__bb02/final_designs/armA_a1_std_cath__bb02_s5_2.pdb"
)
DEFAULT_BB02_META = Path(
    "<DATA_ROOT>/peptide_tag/wave2B_v31/armAC/holo_pdbs/armA_a1_std_cath/armA_a1_std_cath__bb02_meta.json"
)

# Exact apo2x domain-swap & beta-edge positions identified on bb02__s01
BB02_APO2X_SWAP_RES = (46, 48, 63, 65, 68, 69, 70, 73, 74, 77)
BB02_BETA_EDGE_RES = (25, 27, 46)


def _extract_clean_two_chain_pdb(src_path: Path, out_pdb: Path, out_cif: Optional[Path] = None, add_cradle_helix: bool = False) -> Path:
    parser = MMCIFParser(QUIET=True) if src_path.suffix.lower() == ".cif" else PDBParser(QUIET=True)
    src = parser.get_structure("src", str(src_path))[0]
    chains_dict: Dict[str, List[Tuple[str, Dict[str, np.ndarray]]]] = {}
    for cid in ("A", "B"):
        res_list: List[Tuple[str, Dict[str, np.ndarray]]] = []
        for r in [res for res in src[cid].get_residues() if res.id[0] == " "]:
            adict = {a.get_id(): np.asarray(a.get_coord(), dtype=np.float64) for a in r.get_atoms() if a.element != "H"}
            res_list.append((r.resname.strip().upper(), adict))
        chains_dict[cid] = res_list

    if add_cradle_helix:
        ca_a = np.asarray([rd["CA"] for _, rd in chains_dict["A"]], dtype=np.float64)
        ca_b = np.asarray([rd["CA"] for _, rd in chains_dict["B"]], dtype=np.float64)
        u_n = _norm(ca_b[0] - ca_b[3])
        u_c = _norm(ca_b[-1] - ca_b[-4])
        u_host = _norm(u_n + u_c)
        p_base = 0.5 * (ca_b[0] + ca_b[-1])
        carm_ca = ca_b[8:13]  # B9-B13
        carm_com = carm_ca.mean(axis=0)
        a84_ca = ca_a[-1]
        avoid_pts = np.vstack([
            np.asarray([xyz for cid_x in ("A", "B") for _, rd in chains_dict[cid_x] for xyz in rd.values()], dtype=np.float64)
        ])
        u_back = -u_host
        u_a84 = _norm(a84_ca - carm_com)
        u_lat = _norm(np.cross(u_back, u_a84))
        best_h, best_score = None, -1e9
        for off_b in (2.0, 4.5, 7.0, 9.5, 12.0):
            for off_a84 in (-4.0, 0.0, 4.0, 8.0, 12.0):
                for off_l in (-8.0, -4.0, 0.0, 4.0, 8.0):
                    orig = carm_com + off_b * u_back + off_a84 * u_a84 + off_l * u_lat
                    for s_b in (-0.6, 0.0, 0.6):
                        for s_a in (-0.8, 0.0, 0.8):
                            for s_l in (-0.8, 0.0, 0.8):
                                v = s_b * u_back + s_a * u_a84 + s_l * u_lat
                                if float(np.linalg.norm(v)) < 1e-6:
                                    continue
                                hd = _norm(v)
                                cand = _build_ideal_helix_segment(12, orig, hd, _norm(carm_com - orig), seq="A" * 12)
                                h_cas = np.asarray([rd["CA"] for _, rd in cand], dtype=np.float64)
                                hs_c = float(np.max((h_cas - p_base[None, :]) @ u_host))
                                if hs_c > 0.5:
                                    continue
                                h_pts = np.asarray([xyz for _, rd in cand for xyz in rd.values()], dtype=np.float64)
                                d_clr = float(np.linalg.norm(h_pts[:, None, :] - avoid_pts[None, :, :], axis=-1).min())
                                if d_clr < 2.6:
                                    continue
                                d_link = float(np.linalg.norm(h_cas[0] - a84_ca))
                                if not (6.0 <= d_link <= 18.0):
                                    continue
                                n_carm = int(np.sum(np.linalg.norm(h_cas[:, None, :] - carm_ca[None, :, :], axis=-1) <= 9.0))
                                if n_carm < 4:
                                    continue
                                sc = float(n_carm) - 0.25 * abs(d_link - 11.0) + 0.1 * min(d_clr, 5.0)
                                if sc > best_score:
                                    best_score = sc
                                    best_h = cand
        if best_h is None:
            raise RuntimeError("Failed to place clash-free backside 3rd-helix cradle near B9-B13")
        chains_dict["A"].extend(best_h)

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    cif_target = out_cif or out_pdb.with_suffix(".cif")
    write_pdb_and_cif(chains_dict, None, out_pdb, cif_target)
    return out_pdb


def _build_bb02_cradle_yaml(input_pdb: Path, out_yaml: Path) -> Path:
    """Build RFD4 extension/remodeling YAML:
    - Pins A1-42, A47-51, A60-84, A85-96 (backside 3rd-helix cradle), B1-14 + B6D
    - Relaxes A43-46 (E1:2, A45, E2:1) under C_HB A45/[OE1,OE2] so Glu45 closes to <=3.3 A
    - Trims protruding 8-aa A52-59 rim (span 4.75 A!) down to E3:2-4 (hs_max -> <= 1.0 A)
    - Bridges A84 -> E4:4-6 -> A85-96 -> L in [98, 102] aa packing directly against B9-B13
    """
    yaml_dict = {
        "bb02_cradle": {
            "input": str(input_pdb),
            "input_as_annotated_cif": False,
            "contig": "A1-42, E1:2, A45, E2:1, A47-51, E3:2-3, A60-84, E4:5-7, A85-96, /0, B1-14",
            "conditions": {
                "C_CRDGRP": {
                    1: [
                        {"select": "sel('A/*/[1-42]/[N,CA,C,O]')"},
                        {"select": "sel('A/*/19/[CA,CB,CG,CD,CE,NZ]')"},
                        {"select": "sel('A/*/[47-51]/[N,CA,C,O]')"},
                        {"select": "sel('A/*/[60-84]/[N,CA,C,O]')"},
                        {"select": "sel('A/*/66/[N,CA,C,O]')"},
                        {"select": "sel('A/*/[85-96]/[N,CA,C,O]')"},
                        {"select": "sel('B/*/[1-14]/[N,CA,C,O]')"},
                        {"select": "sel('B/*/6/[CA,CB,CG,OD1,OD2]')"},
                    ]
                },
                "C_SEQ": {
                    True: [
                        {"select": "sel('A/*/[19, 45, 66]')"},
                        {"select": "sel('B/*/[1-7]')"},
                    ]
                },
                "C_HB": {
                    "BOTH": [{"select": "sel('A/*/45/[OE1,OE2]')"}],
                    "DONOR": [{"select": "sel('A/*/66/N')"}],
                    "ACCEPTOR": [{"select": "sel('B/*/6/OD1')"}],
                },
                "C_RAS": {
                    "BURIED": [{"select": "sel('A/*/[19, 45]')"}],
                },
                "C_SEC": {
                    "HELIX": [{"select": "sel('A/*/[85-96]')"}],
                    "SHEET": [{"select": "sel('B/*/[2-6]')"}],
                    "LOOP": [{"select": "sel('E3')"}],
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


def _preflight_rfd4_yaml(yaml_path: Path) -> None:
    py_check = "\n".join([
        "import sys",
        "sys.path.insert(0, '<DATA_ROOT>/pd/tools/rfd4_proteina/src')",
        "from hydra import initialize_config_dir, compose",
        "from rfproteina.generate import get_dataset_from_cfg",
        "with initialize_config_dir(config_dir='<DATA_ROOT>/pd/tools/rfd4_proteina/configs', version_base=None):",
        f"    cfg = compose(config_name='inference', overrides=['inputs={yaml_path}', 'num_replicates=1', 'prevalidate_inputs=true', '~metrics'])",
        "    ds = get_dataset_from_cfg(cfg, 0)",
        "    _ = ds[0]",
        "print('BB02_PREFLIGHT_OK')",
    ])
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["ALLOW_BIOTITE_CCD"] = "True"
    proc = subprocess.run([RFD4_PYTHON, "-c", py_check], env=env, capture_output=True, text=True)
    if proc.returncode != 0 or "BB02_PREFLIGHT_OK" not in proc.stdout:
        raise RuntimeError(f"RFD4 bb02 preflight failed:\n{proc.stdout}\n{proc.stderr[-1200:]}")


def _run_rfd4_cradle(yaml_path: Path, out_dir: Path, n_bb: int, gpu_device: int) -> List[Path]:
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
        raise RuntimeError(f"RFD4 bb02 cradle produced {len(cifs)} < {n_bb} CIFs in {out_dir}")
    return cifs[:n_bb]


def _resolve_cradle_backbone(
    gen_cif: Path,
    ref_pdb: Path,
    base_meta: Dict[str, Any],
    out_pdb: Path,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Extract clean 2-chain PDB and resolve shifted A60-84 residue indices + Glu45 distance + C-arm contacts."""
    _extract_clean_two_chain_pdb(gen_cif, out_pdb)
    st_g = PDBParser(QUIET=True).get_structure("g", str(out_pdb))[0]
    st_r = PDBParser(QUIET=True).get_structure("r", str(ref_pdb))[0]
    res_ga = [r for r in st_g["A"].get_residues() if r.id[0] == " "]
    res_gb = [r for r in st_g["B"].get_residues() if r.id[0] == " "]
    res_ra = [r for r in st_r["A"].get_residues() if r.id[0] == " "]
    l_a = len(res_ga)

    # Identify where A60..A84 landed by rigid alignment of A1-42 onto ref A1-42 and finding A66G/A60-84 shift!
    # In contig A1-42(42), E1(2), A45(1), E2(1), A47-51(5), E3(6..8), A60-84(25), E4(12..18):
    # A45 is ALWAYS idx 45 (1-based), A47-51 are ALWAYS 47..51!
    # Find E3 length by locating A66G (GLY closest to ref A66 CA after aligning A1-42)
    ca_r_1_42 = np.asarray([res_ra[i]["CA"].get_coord() for i in range(42)], dtype=np.float64)
    ca_g_1_42 = np.asarray([res_ga[i]["CA"].get_coord() for i in range(42)], dtype=np.float64)
    cm, cr = ca_r_1_42.mean(axis=0), ca_g_1_42.mean(axis=0)
    u, _, vt = np.linalg.svd((ca_r_1_42 - cm).T @ (ca_g_1_42 - cr))
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1.0
        rot = vt.T @ u.T
    ref_a66_in_gen = (res_ra[65]["CA"].get_coord() - cm) @ rot.T + cr

    # Search GLY near ref_a66_in_gen in range 55..70 (1-based)
    best_oxy, best_d = 66, 99.0
    for r in res_ga[53:72]:
        if r.resname.strip() == "GLY":
            d = float(np.linalg.norm(r["CA"].get_coord() - ref_a66_in_gen))
            if d < best_d:
                best_d = d
                best_oxy = int(r.id[1])
    shift = best_oxy - 66  # delta applied to original A60..A84

    # Verify A19K, A45E, A66G
    assert res_ga[18].resname.strip() == "LYS", f"A19 is {res_ga[18].resname}"
    assert res_ga[44].resname.strip() == "GLU", f"A45 is {res_ga[44].resname}"
    assert res_ga[best_oxy - 1].resname.strip() == "GLY", f"A{best_oxy} is {res_ga[best_oxy-1].resname}"

    # Geometric measurements
    k_nz = res_ga[18]["NZ"].get_coord()
    e_oe = np.asarray([res_ga[44]["OE1"].get_coord(), res_ga[44]["OE2"].get_coord()], dtype=np.float64)
    d_cg = res_gb[5]["CG"].get_coord()
    d_od2 = res_gb[5]["OD2"].get_coord()
    d_ka = float(np.linalg.norm(k_nz - d_cg))
    d_e_od2 = float(np.linalg.norm(e_oe - d_od2[None, :], axis=-1).min())
    d_e_cg = float(np.linalg.norm(e_oe - d_cg[None, :], axis=-1).min())
    d_e_k = float(np.linalg.norm(e_oe - k_nz[None, :], axis=-1).min())
    d_oxy_n = float(np.linalg.norm(res_ga[best_oxy - 1]["N"].get_coord() - res_gb[5]["OD1"].get_coord()))

    ca_a = np.asarray([r["CA"].get_coord() for r in res_ga], dtype=np.float64)
    ca_b = np.asarray([r["CA"].get_coord() for r in res_gb], dtype=np.float64)
    hs = compute_halfspace_metrics(ca_a, ca_b)

    # C-arm (B9-13) proximity to Catcher C-term cradle (A(84+shift+1)..A(l_a))
    cradle_start_0 = 84 + shift
    cradle_ca = ca_a[cradle_start_0:]
    carm_ca = ca_b[8:13]  # B9-B13
    carm_cradle_contacts = int(np.sum(np.linalg.norm(cradle_ca[:, None, :] - carm_ca[None, :, :], axis=-1) <= 8.0)) if len(cradle_ca) else 0
    carm_all_contacts = int(np.sum(np.linalg.norm(ca_a[:, None, :] - carm_ca[None, :, :], axis=-1) <= 8.0))

    # Peptide C-N integrity & clashes
    bad_cn = sum(
        1 for i in range(l_a - 1)
        if not (1.20 <= float(np.linalg.norm(res_ga[i]["C"].get_coord() - res_ga[i + 1]["N"].get_coord())) <= 1.54)
    )

    per_meta = {
        **base_meta,
        "subtrack": "armA_a1_std",
        "target_catcher_len": l_a,
        "triad_catcher_res": [19, 45],
        "oxy_catcher_res": best_oxy,
        "s_adj_catcher_res": [25, 27, 46],
        "expected_catcher_aa": {"19": "K", "45": "E", str(best_oxy): "G"},
        "preserve_sc_catcher_res": [19, 45],
        "expected_tag_aa": {"1": "S", "2": "S", "3": "Y", "4": "F", "5": "S", "6": "D", "7": "I"},
        "preserve_sc_tag_res": [1, 2, 3, 4, 5, 6, 7],
        "tag_latch_rnums": [9, 10, 11, 12, 13],
        "g62_post": 62 + shift,
        "g64_post": 64 + shift,
        "shift_a60_84": shift,
    }
    qc = {
        "pdb_path": str(out_pdb),
        "catcher_len": l_a,
        "oxy_post": best_oxy,
        "shift_a60_84": shift,
        "bad_cn_count": bad_cn,
        "d_ka_A": round(d_ka, 3),
        "d_glu_od2_A": round(d_e_od2, 3),
        "d_glu_cg_A": round(d_e_cg, 3),
        "d_glu_k_A": round(d_e_k, 3),
        "d_oxy_n_od1_A": round(d_oxy_n, 3),
        "carm_cradle_ca_contacts_8A": carm_cradle_contacts,
        "carm_all_ca_contacts_8A": carm_all_contacts,
        **hs,
    }
    return per_meta, qc


def _bb02_mpnn_overrides(meta: Dict[str, Any]) -> Tuple[Dict[str, str], Dict[str, Dict[str, float]], Dict[str, str], List[str]]:
    """Build G62/G64 stiffening, apo2x + beta-edge D/E gatekeepers, and amphipathic B8-B13 C-arm latch."""
    shift = int(meta.get("shift_a60_84", 0))
    g62 = int(meta.get("g62_post", 62 + shift))
    g64 = int(meta.get("g64_post", 64 + shift))
    extra_omit: Dict[str, str] = {
        f"A{g62}": "G",
        f"A{g64}": "G",
    }
    extra_bias: Dict[str, Dict[str, float]] = {}

    # D/E gatekeepers on exact apo2x swap interface + beta-edge 25Y/27V/46L
    for orig_r in set(BB02_APO2X_SWAP_RES) | set(BB02_BETA_EDGE_RES):
        r_mapped = orig_r + shift if orig_r >= 60 else orig_r
        rid = f"A{r_mapped}"
        if r_mapped in (19, 45, int(meta["oxy_catcher_res"]), g62, g64):
            continue
        extra_omit[rid] = "".join(sorted(set(extra_omit.get(rid, "") + "VILMFW")))
        extra_bias[rid] = {"D": 1.1, "E": 1.1, "Q": 0.4, "N": 0.4, "S": 0.3, "T": 0.3}

    # Amphipathic C-arm B8-B13 latch (anti-EEVSE: omit poly-anionic bias, encourage hydrophobic/polar latch)
    for b_idx in range(9, 14):
        extra_bias[f"B{b_idx}"] = {"V": 0.6, "I": 0.6, "L": 0.6, "Y": 0.5, "F": 0.5, "Q": 0.4, "N": 0.4, "T": 0.4, "S": 0.3}
    extra_bias["B8"] = {"T": 0.5, "S": 0.4, "V": 0.3, "Q": 0.3}

    protect_s2 = [f"A{g62}", f"A{g64}", "A25", "A27", "A46"]
    return {}, extra_bias, extra_omit, protect_s2


def run_bb02_cradle(
    out_root: Path,
    bb02_pdb: Path,
    bb02_meta: Path,
    ref_pdb_dir: Path,
    sfgfp_pdb: Path,
    halotag_pdb: Path,
    gpu_device: int = 0,
    dry_test: bool = False,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    if not dry_test and (out_root / "bb02_top16.json").exists():
        print(f"[3A2 bb02] Resume-skip: {out_root / 'bb02_top16.json'} exists", flush=True)
        return 0

    base_meta = json.loads(bb02_meta.read_text())
    clean_bb02 = _extract_clean_two_chain_pdb(bb02_pdb, out_root / "inputs" / "bb02_s01_clean.pdb")
    cradle_tpl = _extract_clean_two_chain_pdb(bb02_pdb, out_root / "inputs" / "bb02_s01_cradle_tpl.pdb", add_cradle_helix=True)
    cradle_yaml = _build_bb02_cradle_yaml(cradle_tpl.with_suffix(".cif"), out_root / "specs" / "bb02_cradle.yaml")
    _preflight_rfd4_yaml(cradle_yaml)
    print("[3A2 bb02] RFD4 3rd-helix cradle YAML preflight PASSED", flush=True)

    # (a) RFD4 3rd-Helix Cradle + Glu45 Relax + Rim-Shave
    n_bb = 2 if dry_test else 16
    cifs = _run_rfd4_cradle(cradle_yaml, out_root / "rfd4_cradle", n_bb=n_bb, gpu_device=gpu_device)
    cradle_bbs: List[Dict[str, Any]] = []
    for bb_i, cif_p in enumerate(cifs, 1):
        out_bb_pdb = out_root / "cradle_pdbs" / f"bb02_cradle_{bb_i:02d}.pdb"
        meta_p = out_root / "cradle_pdbs" / f"bb02_cradle_{bb_i:02d}_meta.json"
        try:
            per_meta, qc = _resolve_cradle_backbone(cif_p, clean_bb02, base_meta, out_bb_pdb)
            meta_p.write_text(json.dumps(per_meta, indent=2) + "\n")
            qc["backbone_id"] = f"bb02_cradle_{bb_i:02d}"
            qc["meta_json"] = str(meta_p)
            cradle_bbs.append(qc)
        except Exception as exc:
            print(f"[WARN] Skipping bb02_cradle_{bb_i:02d}: {exc}", flush=True)
    (out_root / "bb02_cradle_qc.json").write_text(json.dumps(cradle_bbs, indent=2) + "\n")

    if dry_test:
        assert cradle_bbs, "bb02 dry test produced 0 valid cradle backbones!"
        passing_dry = [b for b in cradle_bbs if b["bad_cn_count"] == 0]
        assert passing_dry, f"No bad_cn==0 cradle bb in dry test: {cradle_bbs}"
        b0 = max(passing_dry, key=lambda b: (-b["d_glu_od2_A"], b["carm_cradle_ca_contacts_8A"], -b["halfspace_max_A"]))
        print("[3A2 Dry Test Cradle]", json.dumps(b0, indent=2), flush=True)
        assert 94 <= b0["catcher_len"] <= 104, f"Unexpected L={b0['catcher_len']}"
        assert b0["bad_cn_count"] == 0, f"bad_cn={b0['bad_cn_count']}"
        # Run 1 MPNN dry test on b0
        m0 = json.loads(Path(b0["meta_json"]).read_text())
        _, extra_bias, extra_omit, protect_s2 = _bb02_mpnn_overrides(m0)
        recs = run_multistate_design_for_backbone(
            Path(b0["pdb_path"]),
            m0,
            out_root / "dry_mpnn",
            num_s1_seqs=4,
            num_s2_seqs=1,
            seed=3301,
            extra_bias=extra_bias,
            extra_omit=extra_omit,
            protect_stage2_rids=protect_s2,
        )
        assert recs, "bb02 dry-test MPNN returned 0 designs"
        r0 = recs[0]
        assert r0["tag_seq"][:7] == "SSYFSDI", f"N-arm mutated: {r0['tag_seq']}"
        assert r0["catcher_seq"][int(m0["g62_post"]) - 1] != "G", "G62 not stiffened!"
        assert r0["catcher_seq"][int(m0["g64_post"]) - 1] != "G", "G64 not stiffened!"
        assert r0["catcher_seq"][int(m0["oxy_catcher_res"]) - 1] == "G", "A66G mutated!"
        print(f"[3A2 Dry Test MPNN] OK: L={len(r0['catcher_seq'])}, Tag={r0['tag_seq']}", flush=True)
        return 0

    cradle_bbs.sort(
        key=lambda b: (
            int(b["bad_cn_count"] == 0),
            int(b["d_glu_od2_A"] <= 3.6 or b["d_glu_cg_A"] <= 4.0),
            int(b["halfspace_max_A"] <= 1.0),
            int(b["carm_cradle_ca_contacts_8A"] >= 2),
            -b["d_glu_od2_A"] - 0.3 * max(0.0, b["halfspace_max_A"]) + 0.2 * b["carm_cradle_ca_contacts_8A"],
        ),
        reverse=True,
    )

    cradle_records: List[Dict[str, Any]] = []
    for bb_idx, bb in enumerate(cradle_bbs):
        if bb["bad_cn_count"] > 0:
            continue
        per_meta = json.loads(Path(bb["meta_json"]).read_text())
        _, extra_bias, extra_omit, protect_s2 = _bb02_mpnn_overrides(per_meta)
        mpnn_dir = out_root / "cradle_mpnn" / bb["backbone_id"]
        mjson = mpnn_dir / "multistate_designs.json"
        if not mjson.exists():
            recs = run_multistate_design_for_backbone(
                Path(bb["pdb_path"]),
                per_meta,
                mpnn_dir,
                num_s1_seqs=8,
                num_s2_seqs=1,
                s1_temp=0.18,
                s2_temp=0.12,
                seed=3400 + bb_idx,
                extra_bias=extra_bias,
                extra_omit=extra_omit,
                protect_stage2_rids=protect_s2,
            )
        else:
            recs = json.loads(mjson.read_text())
        for k, rec in enumerate(recs[:4], 1):
            ca_seq = rec["catcher_seq"]
            tb_seq = rec["tag_seq"]
            assert tb_seq[:7] == "SSYFSDI", f"N-arm mutated: {tb_seq}"
            assert ca_seq[int(per_meta["oxy_catcher_res"]) - 1] == "G"
            assert ca_seq[int(per_meta["g62_post"]) - 1] != "G"
            assert ca_seq[int(per_meta["g64_post"]) - 1] != "G"
            cradle_records.append({
                "design_id": f"{bb['backbone_id']}__s{k:02d}",
                "arm": "Wave3A2",
                "branch": "bb02_cradle",
                "backbone_id": bb["backbone_id"],
                "subtrack": "armA_a1_std",
                "chemistry": "MC_4H_std",
                "mode": "templated_2chain",
                "generator": "rfd4_cradle",
                "meta_json": bb["meta_json"],
                "pdb_path": rec["pdb_path"],
                "catcher_seq": ca_seq,
                "tag_seq": tb_seq,
                "d_glu_od2_bb_A": bb["d_glu_od2_A"],
                "carm_cradle_contacts": bb["carm_cradle_ca_contacts_8A"],
            })

    # (b) Direct C-arm & gatekeeper maturation on original bb02 backbone (32 designs = 2 seeds x 16)
    direct_meta = {
        **base_meta,
        "subtrack": "armA_a1_std",
        "target_catcher_len": 84,
        "triad_catcher_res": [19, 45],
        "oxy_catcher_res": 66,
        "s_adj_catcher_res": [25, 27, 46],
        "expected_catcher_aa": {"19": "K", "45": "E", "66": "G"},
        "preserve_sc_catcher_res": [19, 45],
        "expected_tag_aa": {"1": "S", "2": "S", "3": "Y", "4": "F", "5": "S", "6": "D", "7": "I"},
        "preserve_sc_tag_res": [1, 2, 3, 4, 5, 6, 7],
        "tag_latch_rnums": [9, 10, 11, 12, 13],
        "g62_post": 62,
        "g64_post": 64,
        "shift_a60_84": 0,
    }
    direct_meta_p = out_root / "inputs" / "bb02_direct_meta.json"
    direct_meta_p.write_text(json.dumps(direct_meta, indent=2) + "\n")
    _, d_bias, d_omit, d_prot = _bb02_mpnn_overrides(direct_meta)

    direct_records: List[Dict[str, Any]] = []
    for batch_i, seed in enumerate((3501, 3502), 1):
        mpnn_dir = out_root / "direct_mpnn" / f"batch_{batch_i}"
        mjson = mpnn_dir / "multistate_designs.json"
        if not mjson.exists():
            recs = run_multistate_design_for_backbone(
                clean_bb02,
                direct_meta,
                mpnn_dir,
                num_s1_seqs=16,
                num_s2_seqs=2,
                s1_temp=0.18,
                s2_temp=0.12,
                seed=seed,
                extra_bias=d_bias,
                extra_omit=d_omit,
                protect_stage2_rids=d_prot,
            )
        else:
            recs = json.loads(mjson.read_text())
        for k, rec in enumerate(recs[:16], 1):
            ca_seq = rec["catcher_seq"]
            tb_seq = rec["tag_seq"]
            assert tb_seq[:7] == "SSYFSDI"
            assert ca_seq[65] == "G" and ca_seq[61] != "G" and ca_seq[63] != "G"
            direct_records.append({
                "design_id": f"bb02_direct_b{batch_i}__s{k:02d}",
                "arm": "Wave3A2",
                "branch": "bb02_direct",
                "backbone_id": "bb02_orig",
                "subtrack": "armA_a1_std",
                "chemistry": "MC_4H_std",
                "mode": "templated_2chain",
                "generator": "mpnn_direct",
                "meta_json": str(direct_meta_p),
                "pdb_path": rec["pdb_path"],
                "catcher_seq": ca_seq,
                "tag_seq": tb_seq,
            })

    all_cands = cradle_records + direct_records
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
            print(f"[WARN] bb02 scoring failed for {c['design_id']}: {exc}", flush=True)

    (out_root / "bb02_all_scored.json").write_text(json.dumps(scored, indent=2) + "\n")

    def _rank_cradle(r: Dict[str, Any]) -> Tuple[Any, ...]:
        return (
            int(r["triad_found"] and int(r["cys_catcher"]) == 0 and r["tag_seq"].count("C") == 0),
            int(float(r["catcher_max_sym_tm"]) < 0.36),
            int(r["fto_pass"]),
            int(r["halfspace_max_A"] <= 1.0),
            int(float(r.get("d_glu_od2_bb_A", 9.9)) <= 3.6),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]) + int(r["geom_pass"]),
            -float(r["catcher_max_sym_tm"]) + 0.002 * float(r["bsa_total_A2"]),
        )

    def _rank_direct(r: Dict[str, Any]) -> Tuple[Any, ...]:
        ca_s = r["catcher_seq"]
        de_gk = sum(1 for idx1 in (set(BB02_APO2X_SWAP_RES) | set(BB02_BETA_EDGE_RES)) if ca_s[idx1 - 1] in "DE")
        carm_non_ee = sum(1 for aa in r["tag_seq"][8:13] if aa not in "DE")
        return (
            int(r["triad_found"] and int(r["cys_catcher"]) == 0 and r["tag_seq"].count("C") == 0),
            int(de_gk >= 5 and carm_non_ee >= 3),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]),
            de_gk + carm_non_ee,
            -abs(float(r["pI"]) - 4.65),
        )

    cradle_pool = sorted([r for r in scored if r["branch"] == "bb02_cradle"], key=_rank_cradle, reverse=True)
    sel_cradle: List[Dict[str, Any]] = []
    used: set[str] = set()
    bb_cnt: Dict[str, int] = defaultdict(int)
    for cap_bb in (1, 2, 99):
        for r in cradle_pool:
            if len(sel_cradle) >= 8:
                break
            if r["design_id"] in used or bb_cnt[r["backbone_id"]] >= cap_bb:
                continue
            sel_cradle.append(r)
            used.add(r["design_id"])
            bb_cnt[r["backbone_id"]] += 1

    direct_pool = sorted([r for r in scored if r["branch"] == "bb02_direct"], key=_rank_direct, reverse=True)
    sel_direct: List[Dict[str, Any]] = []
    seen_carm: set[str] = set()
    for unique_carm in (True, False):
        for r in direct_pool:
            if len(sel_direct) >= 8:
                break
            if r["design_id"] in used:
                continue
            carm = r["tag_seq"][7:13]
            if unique_carm and carm in seen_carm:
                continue
            sel_direct.append(r)
            used.add(r["design_id"])
            seen_carm.add(carm)

    top16 = sel_cradle + sel_direct
    top16_p = out_root / "bb02_top16.json"
    top16_p.write_text(json.dumps(top16, indent=2) + "\n")
    print(f"[3A2 bb02] COMPLETE in {time.time() - t0:.1f}s -> {len(top16)} designs ({top16_p})", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave3_v32/bb02_cradle"))
    ap.add_argument("--bb02-pdb", type=Path, default=DEFAULT_BB02_PDB)
    ap.add_argument("--bb02-meta", type=Path, default=DEFAULT_BB02_META)
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_bb02_cradle(
        args.out_root,
        args.bb02_pdb,
        args.bb02_meta,
        args.ref_pdb_dir,
        args.sfgfp_pdb,
        args.halotag_pdb,
        gpu_device=args.gpu_device,
        dry_test=args.dry_test,
    )


if __name__ == "__main__":
    raise SystemExit(main())
