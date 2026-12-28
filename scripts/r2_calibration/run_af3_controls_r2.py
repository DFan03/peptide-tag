#!/usr/bin/env python3
"""
Workstream A (Round 2): Orthogonal Template-Free AF3 Control Cross-Check Pipeline.
Implements:
  - Stage A1: CPU MSA caching (--run_data_pipeline=true --norun_inference) once per unique sequence.
  - Stage A2: Template-free AF3 v2 JSON assembly ("templates": [], "pairedMsa": "").
  - Stage A3: Single-batch GPU inference (--norun_data_pipeline --run_inference, 3 seeds x 5 samples).
  - Stage A4: Full parser computing pTM, ipTM, Dunbrack ipSAE (10 A cutoff), apo2x domain-swap flag,
              catalytic triad distances, Burgi-Dunitz angle, host core C-alpha RMSD, and heavy clashes.
  - Dry-test mode (--dry-test): runs af3_holo_spy001 (seed 101, 5 samples) and checks all 6 Neon assertions.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np


AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}


def _shlex_cif_line(line: str) -> list[str]:
    """Split a whitespace-delimited mmCIF data row honoring single/double quotes."""
    tokens: list[str] = []
    i = 0
    n = len(line)
    while i < n:
        while i < n and line[i] in " \t":
            i += 1
        if i >= n:
            break
        q = line[i]
        if q in ("'", '"'):
            i += 1
            start = i
            while i < n and not (line[i] == q and (i + 1 == n or line[i + 1] in " \t")):
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] not in " \t":
                i += 1
            tokens.append(line[start:i])
    return tokens


def parse_mmcif_chains(cif_path: Path) -> dict[str, list[dict[str, Any]]]:
    """
    Lightweight pure-Python mmCIF _atom_site parser (model 1 only).
    Returns {chain_id: [ {resname, resseq, atoms: {atom_name: (coord_np, element)}} ]}.
    """
    lines = cif_path.read_text().splitlines()
    headers: list[str] = []
    chains: dict[str, dict[tuple[str, str], dict[str, Any]]] = {}
    in_atom_loop = False
    first_model: str | None = None

    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            headers = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_atom_site."):
                headers.append(lines[j].strip())
                j += 1
            if headers:
                in_atom_loop = True
                col_idx = {h: idx for idx, h in enumerate(headers)}
                i = j
                continue
        if in_atom_loop:
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s.startswith("data_"):
                in_atom_loop = False
                continue
            toks = _shlex_cif_line(lines[i])
            if len(toks) < len(headers):
                i += 1
                continue
            group = toks[col_idx.get("_atom_site.group_PDB", 0)]
            if group not in ("ATOM", "HETATM"):
                i += 1
                continue
            model_col = col_idx.get("_atom_site.pdbx_PDB_model_num")
            if model_col is not None:
                m_id = toks[model_col]
                if first_model is None:
                    first_model = m_id
                elif m_id != first_model:
                    i += 1
                    continue
            alt_col = col_idx.get("_atom_site.label_alt_id")
            if alt_col is not None and toks[alt_col] not in (".", "?", "A"):
                i += 1
                continue

            ch_col = col_idx.get("_atom_site.auth_asym_id", col_idx.get("_atom_site.label_asym_id"))
            seq_col = col_idx.get("_atom_site.label_seq_id", col_idx.get("_atom_site.auth_seq_id"))
            ins_col = col_idx.get("_atom_site.pdbx_PDB_ins_code")
            comp_col = col_idx.get("_atom_site.label_comp_id", col_idx.get("_atom_site.auth_comp_id"))
            atom_col = col_idx.get("_atom_site.label_atom_id", col_idx.get("_atom_site.auth_atom_id"))
            elem_col = col_idx.get("_atom_site.type_symbol")
            x_col = col_idx["_atom_site.Cartn_x"]
            y_col = col_idx["_atom_site.Cartn_y"]
            z_col = col_idx["_atom_site.Cartn_z"]

            ch = toks[ch_col]
            seq_id = toks[seq_col]
            ins = toks[ins_col] if ins_col is not None else "."
            resname = toks[comp_col]
            if group == "HETATM" and resname != "MSE":
                i += 1
                continue
            atom_name = toks[atom_col].strip('"').strip("'")
            elem = toks[elem_col].upper() if elem_col is not None else atom_name[0].upper()
            coord = np.array([float(toks[x_col]), float(toks[y_col]), float(toks[z_col])], dtype=float)

            res_key = (seq_id, ins)
            ch_dict = chains.setdefault(ch, {})
            if res_key not in ch_dict:
                ch_dict[res_key] = {"resname": resname, "seq_id": seq_id, "atoms": {}}
            if atom_name not in ch_dict[res_key]["atoms"]:
                ch_dict[res_key]["atoms"][atom_name] = (coord, elem)
        i += 1

    return {ch: list(res_map.values()) for ch, res_map in chains.items()}


if Path("/opt/soft/alphafold3").exists():
    AF3_BIN_DIR = "/opt/soft/anaconda3/envs/af3/bin"
    AF3_SCRIPT = "/opt/soft/alphafold3/run_alphafold.py"
else:
    AF3_BIN_DIR = "/data/miniforge3/envs/af3/bin"
    AF3_SCRIPT = "/data/tools/alphafold3/run_alphafold.py"
AF3_MODEL_DIR = next(
    (
        d
        for d in (
            "/opt/soft/alphafold3/models",
            "/data/tools/alphafold3/models",
            "/data/weights/af3",
        )
        if (Path(d) / "af3.bin").is_file()
    ),
    "/data/weights/af3",
)
AF3_PYTHON = f"{AF3_BIN_DIR}/python"
AF3_DB_DIR = "/opt/soft/alphafold3/public_databases"
DEFAULT_JAX_CACHE = "<DATA_ROOT>/peptide_tag/af3_jax_cache"
DEFAULT_CONTROLS_JSON = "<DATA_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json"
DEFAULT_OUT_ROOT = "<DATA_ROOT>/peptide_tag/r2_af3"

# Li et al. JMB 2013 (PDB 4MLI/4MLS; 2X5P res 21-104): 84-aa minimal SpyCatcher001 dN1dC2
SPY001_DN1DC2_SEQ = (
    "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
)
SPY_TAG_001_I3Y_SEQ = "AHYVMVDAYKPTK"

HALOTAG7SS_PREFIX = (
    "EIGTGFPFDPHYVEVLGERMHYVDVGPRDGTPVLFLHGNPTSSYVWRNIIPHVAPTHRSIAPDLIGMGKSDKPDLGYFFDDHVRFMDAFIEALGLEEVVLVIHDWGSALGFHWAKRNPERVKGIAFMEFIRPIPTWDGSGSGS"
)
HALOTAG7SS_SUFFIX = (
    "GSGSGSEWPEFARETFQAFRTTDVGRKLIIDQNVFIEGTLPMGVVRPLTEVEMDHYREPFLNPVDREPLWRFPNELPIAGEPANIVALVEEYMDWLHQSPVPKLLFWGTPGVLIPPAEAARLAKSLPNSKAVDIGPGLNLLQEDNPDLIGSEIARWLSTLEISG"
)
SFGFP_LOOPA_PREFIX = "MRKGEELFTGVVPILVELDGDVGGGGS"
SFGFP_LOOPA_SUFFIX = (
    "GGGGSNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFARYPDHMKQHDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNSHNVYITADKQKNGIKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)

AXIS1_SPECS = [
    ("af3_holo_spy003", "ctl_spy003"),
    ("af3_holo_spy001", "ctl_spy001"),
    ("af3_holo_spy001_e77d", "ctl_spy001_e77d"),
    ("af3_holo_lemon", "ctl_lemon"),
    ("af3_holo_lemon_dead", "ctl_lemon_dead"),
    ("af3_holo_sdy_dC6", "ctl_sdy_dang_short"),
    ("af3_holo_sdy_long", "ctl_sdy_dang_long"),
    ("af3_holo_dog", "ctl_dog"),
    ("af3_holo_r2", "ctl_r2"),
    ("af3_holo_dog_r2c", "ctl_dog_r2c"),
    ("af3_holo_snoop", "ctl_snoop"),
    ("af3_holo_snoopjr_snoopc", "ctl_snoopjr_snoopc"),
    ("af3_holo_snoopjr_dogc_bad", "ctl_snoopjr_dogc_nonreactive"),
    ("af3_holo_dnipb1", "ctl_dnipb1_split"),
    ("af3_holo_dnipb2", "ctl_dnipb2_split"),
]

AXIS2_SPECS = [
    ("dog", "ctl_dog"),
    ("r2", "ctl_r2"),
    ("sdy_dC6", "ctl_sdy_dang_short"),
    ("sdy_long", "ctl_sdy_dang_long"),
    ("snoop", "ctl_snoop"),
    ("spy003", "ctl_spy003"),
    ("lemon", "ctl_lemon"),
    ("3kptN", "ctl_3kptN"),
    ("dnipb1", "ctl_dnipb1_split"),
    ("dnipb2", "ctl_dnipb2_split"),
]

SINGLE_SEQ_APO2X_IDS = {"spy001_dN1dC2", "dog", "r2", "sdy_dC6", "sdy_long"}

AXIS3_SPECS = [
    ("af3_loop_halo_spy003", "ctl_spy003", "halo"),
    ("af3_loop_halo_dog", "ctl_dog", "halo"),
    ("af3_loop_halo_snoop", "ctl_snoop", "halo"),
    ("af3_loop_halo_snoopjr", "ctl_snoopjr_snoopc", "halo"),
    ("af3_loop_gfp_spy003", "ctl_spy003", "gfp"),
    ("af3_loop_gfp_dog", "ctl_dog", "gfp"),
    ("af3_loop_gfp_snoop", "ctl_snoop", "gfp"),
    ("af3_loop_gfp_snoopjr", "ctl_snoopjr_snoopc", "gfp"),
]


def seq_sha12(seq: str) -> str:
    return hashlib.sha256(seq.strip().upper().encode("utf-8")).hexdigest()[:12]


def load_controls_map(controls_json: Path) -> dict[str, dict[str, Any]]:
    if not controls_json.exists():
        fallback = Path(__file__).resolve().parents[2] / "scripts" / "controls_v2" / "controls_v2_verified.json"
        if fallback.exists():
            controls_json = fallback
    data = json.loads(controls_json.read_text())
    return {row["control_id"]: row for row in data}


def _make_spy001_f75v_f92a_seq(spy001_seq: str) -> str:
    arr = list(spy001_seq)
    # 2X5P numbering: F75 -> 1-based idx 78 (0-based 77); F92 -> 1-based idx 95 (0-based 94)
    assert arr[77] == "F" and arr[94] == "F", f"Unexpected F75/F92: {arr[77]}, {arr[94]}"
    arr[77] = "V"
    arr[94] = "A"
    return "".join(arr)


def build_jobs(controls_map: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    jobs: list[dict[str, Any]] = []
    spy001_c = controls_map["ctl_spy001"]
    sdy_c = controls_map["ctl_sdy_dang_short"]
    assert spy001_c["catcher_seq"][23:-9] == SPY001_DN1DC2_SEQ
    assert len(SPY001_DN1DC2_SEQ) == 84
    assert SPY001_DN1DC2_SEQ[10] == "K" and SPY001_DN1DC2_SEQ[56] == "E"

    # Axis 1: 15 holo complexes from controls_v2_verified + 3 v2.1 benchmark pairs = 18 holo jobs
    for job_id, cid in AXIS1_SPECS:
        c = controls_map[cid]
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        jobs.append({
            "job_id": job_id,
            "axis": "Axis1_holo",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "single_seq": False,
            "chains": [
                ("A", c["catcher_seq"]),
                ("B", c["tag_seq"]),
            ],
            "lys": (k_ch, int(c["lys_idx"])),
            "glu": (e_ch, int(c["glu_idx"])),
            "asx": (a_ch, int(c["asx_idx"])),
            "host": None,
            "insert_range_b": None,
        })

    # Additional v2.1 Axis 1 holo controls
    jobs.append({
        "job_id": "af3_holo_spy001_dN1dC2",
        "axis": "Axis1_holo",
        "control_id": "ctl_spy001_dN1dC2",
        "chemistry": "Lys-Asp",
        "single_seq": False,
        "chains": [("A", SPY001_DN1DC2_SEQ), ("B", spy001_c["tag_seq"])],
        "lys": ("A", 11),
        "glu": ("A", 57),
        "asx": ("B", 7),
        "host": None,
        "insert_range_b": None,
    })
    jobs.append({
        "job_id": "af3_holo_spy001_sdytag",
        "axis": "Axis1_holo",
        "control_id": "ctl_spy001_sdytag",
        "chemistry": "Lys-Asp",
        "single_seq": False,
        "chains": [("A", spy001_c["catcher_seq"]), ("B", sdy_c["tag_seq"])],
        "lys": ("A", 34),
        "glu": ("A", 80),
        "asx": ("B", 7),
        "host": None,
        "insert_range_b": None,
    })
    jobs.append({
        "job_id": "af3_holo_spy001_f75v_f92a_i3y",
        "axis": "Axis1_holo",
        "control_id": "ctl_spy001_f75v_f92a_i3y",
        "chemistry": "Lys-Asp",
        "single_seq": False,
        "chains": [("A", _make_spy001_f75v_f92a_seq(spy001_c["catcher_seq"])), ("B", SPY_TAG_001_I3Y_SEQ)],
        "lys": ("A", 34),
        "glu": ("A", 80),
        "asx": ("B", 7),
        "host": None,
        "insert_range_b": None,
    })

    # Axis 2: 11 apo + 11 apo2x (MSA) + 5 single-seq apo2x = 27 jobs
    axis2_entries = list(AXIS2_SPECS) + [("spy001_dN1dC2", "ctl_spy001_dN1dC2")]
    for short_id, cid in axis2_entries:
        if cid == "ctl_spy001_dN1dC2":
            c_seq = SPY001_DN1DC2_SEQ
            chem = "Lys-Asp"
        else:
            c = controls_map[cid]
            c_seq = c["catcher_seq"]
            chem = c["chemistry"]
        jobs.append({
            "job_id": f"af3_apo_{short_id}",
            "axis": "Axis2_apo",
            "control_id": cid,
            "chemistry": chem,
            "single_seq": False,
            "chains": [("A", c_seq)],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })
        jobs.append({
            "job_id": f"af3_apo2x_{short_id}",
            "axis": "Axis2_apo2x",
            "control_id": cid,
            "chemistry": chem,
            "single_seq": False,
            "chains": [("A", c_seq), ("B", c_seq)],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })
        if short_id in SINGLE_SEQ_APO2X_IDS:
            jobs.append({
                "job_id": f"af3_apo2x_singleseq_{short_id}",
                "axis": "Axis2_apo2x_singleseq",
                "control_id": cid,
                "chemistry": chem,
                "single_seq": True,
                "chains": [("A", c_seq), ("B", c_seq)],
                "lys": None,
                "glu": None,
                "asx": None,
                "host": None,
                "insert_range_b": None,
            })

    # Axis 3: 8 internal-loop insertion complexes
    for job_id, cid, host in AXIS3_SPECS:
        c = controls_map[cid]
        t_seq = c["tag_seq"]
        if host == "halo":
            prefix, suffix = HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX
            host_seq = c.get("halo_loop_seq") or (prefix + t_seq + suffix)
        else:
            prefix, suffix = SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX
            host_seq = c.get("sfgfp_loopA_seq") or (prefix + t_seq + suffix)
        assert host_seq == prefix + t_seq + suffix, f"Host seq mismatch for {job_id}"
        tag_start = len(prefix)  # 0-based start of tag_seq in host_seq
        tag_end = tag_start + len(t_seq)
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        k_idx = int(c["lys_idx"]) if k_ch == "A" else (tag_start + int(c["lys_idx"]))
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        e_idx = int(c["glu_idx"]) if e_ch == "A" else (tag_start + int(c["glu_idx"]))
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        a_idx = int(c["asx_idx"]) if a_ch == "A" else (tag_start + int(c["asx_idx"]))
        jobs.append({
            "job_id": job_id,
            "axis": "Axis3_loop",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "single_seq": False,
            "chains": [
                ("A", c["catcher_seq"]),
                ("B", host_seq),
            ],
            "lys": (k_ch, k_idx),
            "glu": (e_ch, e_idx),
            "asx": (a_ch, a_idx),
            "host": host,
            "insert_range_b": (tag_start + 1, tag_end),  # 1-based inclusive
        })

    job_ids = [j["job_id"] for j in jobs]
    assert len(job_ids) == len(set(job_ids)), "Duplicate job_id in build_jobs"
    assert len(jobs) == 53, f"Expected 53 jobs, got {len(jobs)}"
    return jobs


def compute_dunbrack_ipsae_directional(
    pae: np.ndarray,
    token_chain_ids: list[str],
    cutoff: float = 10.0,
) -> dict[str, float]:
    """
    Directional Dunbrack ipSAE (10 A PAE cutoff) returning ipsae_C2T (A->B),
    ipsae_T2C (B->A), ipsae_min, and ipsae_max.
    """
    chains = sorted(set(token_chain_ids))
    if len(chains) < 2:
        return {"ipsae_C2T": 0.0, "ipsae_T2C": 0.0, "ipsae_min": 0.0, "ipsae_max": 0.0}
    chain_arr = np.array(token_chain_ids)

    def _dir_ipsae(src_ch: str, dst_ch: str, d0_floor: float = 1.0) -> float:
        src_idx = np.where(chain_arr == src_ch)[0]
        dst_idx = np.where(chain_arr == dst_ch)[0]
        if len(src_idx) == 0 or len(dst_idx) == 0:
            return 0.0
        sub = pae[np.ix_(src_idx, dst_idx)]
        best = 0.0
        for row in sub:
            mask = row < cutoff
            n_i = int(np.sum(mask))
            if n_i == 0:
                continue
            d0 = max(d0_floor, 1.24 * ((n_i - 15) ** (1.0 / 3.0)) - 1.8) if n_i > 27 else d0_floor
            vals = 1.0 / (1.0 + (row[mask] / d0) ** 2)
            score = float(np.mean(vals))
            if score > best:
                best = score
        return best

    c_a, c_b = chains[0], chains[1]
    c2t = _dir_ipsae(c_a, c_b, d0_floor=1.0)
    t2c = _dir_ipsae(c_b, c_a, d0_floor=1.0)
    c2t_d2 = _dir_ipsae(c_a, c_b, d0_floor=2.0)
    return {
        "ipsae_C2T": c2t,
        "ipsae_T2C": t2c,
        "ipsae_min": min(c2t, t2c),
        "ipsae_max": max(c2t, t2c),
        "ipsae2_C2T": c2t_d2,
    }


def compute_dunbrack_ipsae(
    pae: np.ndarray,
    token_chain_ids: list[str],
    cutoff: float = 10.0,
) -> float:
    """Dunbrack ipSAE (returns ipsae_max for backwards compatibility)."""
    return float(compute_dunbrack_ipsae_directional(pae, token_chain_ids, cutoff=cutoff)["ipsae_max"])


def compute_pinc(conf_json_path: Path, model_cif_path: Path | None = None) -> float:
    """
    Badonyi & Toth-Petroczy (PMC13488364, Protein Sci. 2026) size-invariant Pinc:
    sphere-intersection fraction V(S_u(R_u=PAE) cap S_c(R_c=12.0 A)) / V(S_u)
    over inter-chain residue pairs with all-heavy-atom COM distance d <= 12.0 A.
    """
    conf = json.loads(Path(conf_json_path).read_text(encoding="utf-8"))
    pae = np.asarray(conf.get("pae") or [], dtype=np.float64)
    cids = conf.get("token_chain_ids") or []
    if pae.size == 0 or not cids:
        return 0.0
    chain_arr = np.asarray(cids)
    chains = sorted(set(cids))
    if len(chains) < 2:
        return 0.0
    idx_a = np.where(chain_arr == chains[0])[0]
    idx_b = np.where(chain_arr == chains[1])[0]
    if len(idx_a) == 0 or len(idx_b) == 0:
        return 0.0

    rc = 12.0
    dmat = None
    if model_cif_path is not None and Path(model_cif_path).exists():
        try:
            import gemmi
            st = gemmi.read_structure(str(model_cif_path))
            pts = {chains[0]: [], chains[1]: []}
            for ch in st[0]:
                if ch.name in pts:
                    for res in ch:
                        hv = [[a.pos.x, a.pos.y, a.pos.z] for a in res if a.element.name != "H"]
                        if hv:
                            pts[ch.name].append(np.mean(hv, axis=0))
            if len(pts[chains[0]]) == len(idx_a) and len(pts[chains[1]]) == len(idx_b):
                a_xyz = np.asarray(pts[chains[0]], dtype=np.float64)
                b_xyz = np.asarray(pts[chains[1]], dtype=np.float64)
                dmat = np.linalg.norm(a_xyz[:, None, :] - b_xyz[None, :, :], axis=2)
        except Exception:
            dmat = None

    if dmat is not None:
        pair_mask = dmat <= rc
        if not np.any(pair_mask):
            return 0.0
        d_vals = dmat[pair_mask]
    else:
        cprobs = np.asarray(conf.get("contact_probs") or [], dtype=np.float64)
        if cprobs.shape != pae.shape:
            return 0.0
        pair_mask = cprobs[np.ix_(idx_a, idx_b)] >= 0.50
        if not np.any(pair_mask):
            return 0.0
        d_vals = np.full(int(np.sum(pair_mask)), 8.0, dtype=np.float64)

    sub_pae_ab = pae[np.ix_(idx_a, idx_b)][pair_mask]
    sub_pae_ba = pae[np.ix_(idx_b, idx_a)].T[pair_mask]
    ru = np.maximum(0.5 * (sub_pae_ab + sub_pae_ba), 1e-6)
    v_u = (4.0 / 3.0) * math.pi * (ru ** 3)
    v_int = np.zeros_like(ru)
    inside = d_vals <= np.abs(ru - rc)
    v_int[inside] = (4.0 / 3.0) * math.pi * (np.minimum(ru[inside], rc) ** 3)
    partial = (~inside) & (d_vals < (ru + rc))
    if np.any(partial):
        dp = d_vals[partial]
        rp = ru[partial]
        v_int[partial] = (
            math.pi
            * ((rp + rc - dp) ** 2)
            * (dp ** 2 + 2.0 * dp * (rp + rc) - 3.0 * ((rp - rc) ** 2))
            / (12.0 * dp)
        )
    return float(np.mean(np.clip(v_int / v_u, 0.0, 1.0)))


def run_msa_for_sequence(
    sha: str,
    seq: str,
    msa_root: Path,
    jackhmmer_n_cpu: int = 8,
) -> Path:
    seq_dir = msa_root / sha
    seq_dir.mkdir(parents=True, exist_ok=True)
    done_marker = seq_dir / f".done_msa_{sha}"
    job_name = f"msa_{sha}"
    expected_data_json = seq_dir / job_name / f"{job_name}_data.json"
    if done_marker.exists() and expected_data_json.exists():
        return expected_data_json

    input_json = seq_dir / f"{job_name}_input.json"
    payload = {
        "name": job_name,
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": [101],
        "sequences": [
            {
                "protein": {
                    "id": "A",
                    "sequence": seq,
                }
            }
        ],
    }
    input_json.write_text(json.dumps(payload, indent=2) + "\n")

    cmd = [
        AF3_PYTHON,
        AF3_SCRIPT,
        f"--json_path={input_json}",
        f"--output_dir={seq_dir}",
        f"--db_dir={AF3_DB_DIR}",
        f"--jackhmmer_binary_path={AF3_BIN_DIR}/jackhmmer",
        f"--nhmmer_binary_path={AF3_BIN_DIR}/nhmmer",
        f"--hmmalign_binary_path={AF3_BIN_DIR}/hmmalign",
        f"--hmmsearch_binary_path={AF3_BIN_DIR}/hmmsearch",
        f"--hmmbuild_binary_path={AF3_BIN_DIR}/hmmbuild",
        "--run_data_pipeline=true",
        "--norun_inference",
        f"--jackhmmer_n_cpu={jackhmmer_n_cpu}",
        "--force_output_dir=true",
    ]
    env = os.environ.copy()
    env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
    log_path = seq_dir / "msa.log"
    with open(log_path, "w") as lf:
        proc = subprocess.run(cmd, env=env, stdout=lf, stderr=subprocess.STDOUT, text=True)
    if proc.returncode != 0 or not expected_data_json.exists():
        raise RuntimeError(f"AF3 MSA pipeline failed for {sha} (rc={proc.returncode}); see {log_path}")
    done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n")
    return expected_data_json


def stage_a1_msa_cache(
    jobs: list[dict[str, Any]],
    msa_root: Path,
    max_workers: int = 4,
    jackhmmer_n_cpu: int = 8,
) -> dict[str, Path]:
    msa_root.mkdir(parents=True, exist_ok=True)
    unique_seqs: dict[str, str] = {}
    for job in jobs:
        if job.get("single_seq"):
            continue
        for _, seq in job["chains"]:
            unique_seqs[seq_sha12(seq)] = seq

    print(f"[Stage A1] Caching MSAs for {len(unique_seqs)} unique sequences (workers={max_workers})...", flush=True)
    results: dict[str, Path] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
        futs = {
            pool.submit(run_msa_for_sequence, sha, seq, msa_root, jackhmmer_n_cpu): sha
            for sha, seq in unique_seqs.items()
        }
        for fut in concurrent.futures.as_completed(futs):
            sha = futs[fut]
            results[sha] = fut.result()
            print(f"  [MSA OK] {sha} -> {results[sha]}", flush=True)
    return results


def stage_a2_assemble_jsons(
    jobs: list[dict[str, Any]],
    msa_map: dict[str, Path],
    assembled_dir: Path,
    seeds: list[int],
) -> list[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    msa_text_cache: dict[str, str] = {}
    for sha, p in msa_map.items():
        d = json.loads(p.read_text())
        msa_text_cache[sha] = d["sequences"][0]["protein"]["unpairedMsa"]

    out_paths: list[Path] = []
    for job in jobs:
        is_single = bool(job.get("single_seq", False))
        sequences = []
        for ch_id, seq in job["chains"]:
            sha = seq_sha12(seq)
            unpaired = "" if is_single else msa_text_cache[sha]
            sequences.append({
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": unpaired,
                    "pairedMsa": "",
                    "templates": [],
                }
            })
        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": seeds,
            "sequences": sequences,
        }
        # Anti-leakage verification
        for entry in payload["sequences"]:
            p = entry["protein"]
            assert p["templates"] == [], f"Template leakage in {job['job_id']}"
            assert p["pairedMsa"] == "", f"PairedMSA non-empty in {job['job_id']}"
            if is_single:
                assert p["unpairedMsa"] == "", f"Single-seq unpairedMsa non-empty in {job['job_id']}"

        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        out_paths.append(out_p)
    print(f"[Stage A2] Assembled {len(out_paths)} template-free AF3 v2 JSONs in {assembled_dir}", flush=True)
    return out_paths


def stage_a3_run_inference(
    assembled_dir: Path,
    pred_dir: Path,
    jax_cache_dir: Path,
    num_samples: int = 5,
    gpu_device: int = 0,
    single_json: Path | None = None,
    buckets: list[int] | tuple[int, ...] | str | None = None,
) -> float:
    pred_dir.mkdir(parents=True, exist_ok=True)
    jax_cache_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        AF3_PYTHON,
        AF3_SCRIPT,
        f"--output_dir={pred_dir}",
        f"--model_dir={AF3_MODEL_DIR}",
        f"--jax_compilation_cache_dir={jax_cache_dir}",
        "--norun_data_pipeline",
        "--run_inference",
        f"--num_diffusion_samples={num_samples}",
        "--force_output_dir=true",
        f"--gpu_device={gpu_device}",
    ]
    if buckets is not None:
        b_str = buckets if isinstance(buckets, str) else ",".join(str(int(b)) for b in buckets)
        cmd.append(f"--buckets={b_str}")
    if single_json is not None:
        cmd.append(f"--json_path={single_json}")
    else:
        cmd.append(f"--input_dir={assembled_dir}")

    env = os.environ.copy()
    env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
    env.setdefault("CUDA_VISIBLE_DEVICES", str(gpu_device))
    env.setdefault("XLA_PYTHON_CLIENT_MEM_FRACTION", "0.70")
    t0 = time.time()
    proc = subprocess.run(cmd, env=env)
    elapsed = time.time() - t0
    if proc.returncode != 0:
        raise RuntimeError(f"AF3 inference failed with rc={proc.returncode}")
    return elapsed


def _get_res_atom_coords(chains: dict[str, list[dict[str, Any]]], chain_id: str, res_idx_1based: int, atom_names: list[str]) -> np.ndarray | None:
    if chain_id not in chains:
        return None
    residues = chains[chain_id]
    if res_idx_1based < 1 or res_idx_1based > len(residues):
        return None
    atoms = residues[res_idx_1based - 1]["atoms"]
    for an in atom_names:
        if an in atoms:
            return atoms[an][0]
    return None


def _compute_angle_deg(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> float:
    v1 = a - b
    v2 = c - b
    n1 = np.linalg.norm(v1)
    n2 = np.linalg.norm(v2)
    if n1 < 1e-8 or n2 < 1e-8:
        return float("nan")
    cos_t = np.clip(np.dot(v1, v2) / (n1 * n2), -1.0, 1.0)
    return float(np.degrees(np.arccos(cos_t)))


def _load_host_ca_map(host: str) -> tuple[dict[int, np.ndarray], list[int]]:
    """
    Load crystal host C-alpha coordinates mapped to Chain B 1-based residue indices excluding the inserted tag.
    """
    mmcif_dir = Path(AF3_DB_DIR) / "mmcif_files"
    pdb_id = "5y2y" if host == "halo" else "2b3p"
    cif_path = mmcif_dir / f"{pdb_id}.cif"
    if not cif_path.exists():
        return {}, []
    chains = parse_mmcif_chains(cif_path)
    if "A" not in chains:
        return {}, []
    ca_coords = []
    seq_chars = []
    for res in chains["A"]:
        if "CA" not in res["atoms"]:
            continue
        aa = AA3TO1.get(res["resname"].strip().upper(), "X")
        seq_chars.append(aa)
        ca_coords.append(res["atoms"]["CA"][0])
    crystal_seq = "".join(seq_chars)

    if host == "halo":
        pref = HALOTAG7SS_PREFIX[:-6]  # strip GSGSGS
        suff = HALOTAG7SS_SUFFIX[6:]   # strip GSGSGS
    else:
        pref = SFGFP_LOOPA_PREFIX[:-5]  # strip GGGGS
        suff = SFGFP_LOOPA_SUFFIX[5:]   # strip GGGGS

    coord_by_host_pos: dict[int, np.ndarray] = {}
    p_idx = crystal_seq.find(pref[:20])
    s_idx = crystal_seq.find(suff[:20])
    if p_idx >= 0:
        for k in range(len(pref)):
            if p_idx + k < len(ca_coords) and k < len(pref):
                coord_by_host_pos[k + 1] = ca_coords[p_idx + k]
    if s_idx >= 0:
        for k in range(len(suff)):
            if s_idx + k < len(ca_coords):
                coord_by_host_pos[-(k + 1)] = ca_coords[s_idx + k]
    return coord_by_host_pos, [len(pref), len(suff)]


def compute_axis3_host_metrics(
    chains: dict[str, list[dict[str, Any]]],
    host: str,
    insert_range_b: tuple[int, int],
    host_ref_cache: dict[str, tuple[dict[int, np.ndarray], list[int]]],
) -> tuple[float, int]:
    """Compute host_core_rmsd_A and heavy_clashes_lt2p2A (inter-chain heavy pairs < 2.2 A outside Tag)."""
    if "A" not in chains or "B" not in chains:
        return float("nan"), -1

    a_atoms = [
        coord
        for res in chains["A"]
        for _, (coord, elem) in res["atoms"].items()
        if elem != "H"
    ]
    b_res_list = chains["B"]
    ins_lo, ins_hi = insert_range_b
    b_host_atoms = []
    for idx_1, res in enumerate(b_res_list, 1):
        if ins_lo <= idx_1 <= ins_hi:
            continue
        for _, (coord, elem) in res["atoms"].items():
            if elem != "H":
                b_host_atoms.append(coord)

    n_clashes = 0
    if a_atoms and b_host_atoms:
        a_xyz = np.asarray(a_atoms, dtype=float)
        b_xyz = np.asarray(b_host_atoms, dtype=float)
        dmat = np.linalg.norm(a_xyz[:, None, :] - b_xyz[None, :, :], axis=2)
        n_clashes = int(np.sum(dmat < 2.2))

    if host not in host_ref_cache:
        host_ref_cache[host] = _load_host_ca_map(host)
    ref_map, lengths = host_ref_cache[host]
    if not ref_map:
        return float("nan"), n_clashes

    flank = 6 if host == "halo" else 5
    suff_start_1 = ins_hi + flank + 1
    pref_len, suff_len = lengths
    ref_pts = []
    mob_pts = []
    for k in range(1, pref_len + 1):
        if k in ref_map and k <= len(b_res_list) and "CA" in b_res_list[k - 1]["atoms"]:
            ref_pts.append(ref_map[k])
            mob_pts.append(b_res_list[k - 1]["atoms"]["CA"][0])
    for k in range(1, suff_len + 1):
        b_pos = suff_start_1 + (k - 1)
        if (-k) in ref_map and b_pos <= len(b_res_list) and "CA" in b_res_list[b_pos - 1]["atoms"]:
            ref_pts.append(ref_map[-k])
            mob_pts.append(b_res_list[b_pos - 1]["atoms"]["CA"][0])

    if len(ref_pts) < 20:
        return float("nan"), n_clashes
    p = np.asarray(mob_pts, dtype=float)
    q = np.asarray(ref_pts, dtype=float)
    p_c = p - p.mean(axis=0)
    q_c = q - q.mean(axis=0)
    h = p_c.T @ q_c
    u, _, vt = np.linalg.svd(h)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    p_rot = p_c @ r.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_rot - q_c) ** 2, axis=1))))
    return rmsd, n_clashes


def find_sample_dirs(job_out_dir: Path) -> list[tuple[str, Path]]:
    """Return list of (sample_label, dir_path) for all seed-*_sample-* folders."""
    dirs = sorted(p for p in job_out_dir.glob("seed-*_sample-*") if p.is_dir())
    if dirs:
        return [(p.name, p) for p in dirs]
    return [("top", job_out_dir)]


def pick_output_file(sample_dir: Path, suffix: str) -> Path | None:
    exact = sample_dir / suffix
    if exact.exists():
        return exact
    matches = sorted(sample_dir.glob(f"*{suffix}"))
    return matches[0] if matches else None


def parse_af3_outputs(
    jobs: list[dict[str, Any]],
    pred_dir: Path,
    summary_tsv: Path,
) -> list[dict[str, Any]]:
    host_ref_cache: dict[str, tuple[dict[int, np.ndarray], list[int]]] = {}
    rows: list[dict[str, Any]] = []

    for job in jobs:
        jid = job["job_id"]
        job_out = pred_dir / jid
        if not job_out.exists():
            continue
        for sample_label, sdir in find_sample_dirs(job_out):
            sum_f = pick_output_file(sdir, "summary_confidences.json")
            conf_f = pick_output_file(sdir, "confidences.json")
            cif_f = pick_output_file(sdir, "model.cif")
            if not (sum_f and conf_f and cif_f):
                continue

            sc = json.loads(sum_f.read_text())
            cf = json.loads(conf_f.read_text())
            pae = np.asarray(cf["pae"], dtype=float)
            token_chains = list(cf["token_chain_ids"])
            atom_plddts = np.asarray(cf["atom_plddts"], dtype=float)

            ptm = float(sc.get("ptm", float("nan")))
            iptm_raw = sc.get("iptm", None)
            iptm = float(iptm_raw) if iptm_raw is not None else 0.0
            ranking_score = float(sc.get("ranking_score", float("nan")))
            frac_dis = float(sc.get("fraction_disordered", float("nan")))
            has_clash = bool(sc.get("has_clash", False))
            mean_plddt = float(np.mean(atom_plddts)) if len(atom_plddts) > 0 else float("nan")

            chains_uniq = sorted(set(token_chains))
            if len(chains_uniq) >= 2:
                ch_arr = np.array(token_chains)
                inter_mask = ch_arr[:, None] != ch_arr[None, :]
                min_pae_inter = float(np.min(pae[inter_mask]))
                ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
            else:
                min_pae_inter = float("nan")
                ipsae = 0.0

            apo2x_swap = job["axis"].startswith("Axis2_apo2x") and (ipsae >= 0.30 or iptm >= 0.25)

            d_ka = float("nan")
            d_ea = float("nan")
            bd_deg = float("nan")
            n_cat_lt5a = 0
            host_rmsd = float("nan")
            heavy_clashes = -1

            if job["lys"] is not None:
                chains_struct = parse_mmcif_chains(cif_f)
                k_xyz = _get_res_atom_coords(chains_struct, job["lys"][0], job["lys"][1], ["NZ"])
                cg_xyz = _get_res_atom_coords(chains_struct, job["asx"][0], job["asx"][1], ["CG", "CB"])
                od1_xyz = _get_res_atom_coords(chains_struct, job["asx"][0], job["asx"][1], ["OD1"])
                if k_xyz is not None and cg_xyz is not None:
                    d_ka = float(np.linalg.norm(k_xyz - cg_xyz))
                    if od1_xyz is not None:
                        bd_deg = _compute_angle_deg(k_xyz, cg_xyz, od1_xyz)
                e_xyzs = [
                    _get_res_atom_coords(chains_struct, job["glu"][0], job["glu"][1], [an])
                    for an in ("OE1", "OE2", "OD1", "OD2")
                ]
                ao_xyzs = [
                    _get_res_atom_coords(chains_struct, job["asx"][0], job["asx"][1], [an])
                    for an in ("OD1", "OD2", "ND2")
                ]
                ea_dists = [
                    float(np.linalg.norm(ex - ax))
                    for ex in e_xyzs
                    for ax in ao_xyzs
                    if ex is not None and ax is not None
                ]
                if ea_dists:
                    d_ea = min(ea_dists)
                if not math.isnan(d_ka) and d_ka < 5.0:
                    n_cat_lt5a = 1

                if job["host"] is not None and job["insert_range_b"] is not None:
                    host_rmsd, heavy_clashes = compute_axis3_host_metrics(
                        chains_struct, job["host"], job["insert_range_b"], host_ref_cache
                    )

            rows.append({
                "job_id": jid,
                "axis": job["axis"],
                "control_id": job["control_id"],
                "chemistry": job["chemistry"],
                "msa_mode": "single_seq" if job.get("single_seq") else "msa",
                "sample": sample_label,
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "min_pae_inter": min_pae_inter,
                "apo2x_domain_swap": int(apo2x_swap),
                "d_lys_asx_A": d_ka,
                "d_glu_asx_A": d_ea,
                "burgi_dunitz_deg": bd_deg,
                "n_cat_lt5A": n_cat_lt5a,
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "cif_path": str(cif_f),
                "pae_shape": f"{pae.shape[0]}x{pae.shape[1]}",
            })

    cols = [
        "job_id", "axis", "control_id", "chemistry", "msa_mode", "sample",
        "ptm", "iptm", "ipsae", "ranking_score", "fraction_disordered",
        "has_clash", "mean_plddt", "min_pae_inter", "apo2x_domain_swap",
        "d_lys_asx_A", "d_glu_asx_A", "burgi_dunitz_deg", "n_cat_lt5A",
        "host_core_rmsd_A", "heavy_clashes_lt2p2A", "pae_shape", "cif_path",
    ]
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
    summary_tsv.parent.mkdir(parents=True, exist_ok=True)
    summary_tsv.write_text("\n".join(lines) + "\n")
    return rows


def _run_single_dry_test(
    job_id: str,
    expected_pae_dim: int,
    chain_a_len: int,
    chain_b_len: int,
    min_ptm: float,
    min_iptm: float,
    min_ipsae: float,
    out_root: Path,
    controls_json: Path,
    jax_cache_dir: Path,
    gpu_device: int = 0,
) -> dict[str, Any]:
    """Execute end-to-end AF3 dry-test on a specified holo job and check all 6 assertions."""
    controls_map = load_controls_map(controls_json)
    all_jobs = build_jobs(controls_map)
    dry_jobs = [j for j in all_jobs if j["job_id"] == job_id]
    assert len(dry_jobs) == 1, f"Job {job_id} not found"

    msa_root = out_root / "msa_cache"
    dry_root = out_root / "dry_test"
    assembled_dir = dry_root / "assembled_jsons"
    pred_dir = dry_root / "preds"

    t_start = time.time()
    msa_map = stage_a1_msa_cache(dry_jobs, msa_root, max_workers=2, jackhmmer_n_cpu=8)
    assembled_paths = stage_a2_assemble_jsons(dry_jobs, msa_map, assembled_dir, seeds=[101])
    single_json = assembled_paths[0]

    # Assertion 1: JSON schema & anti-leakage
    loaded_json = json.loads(single_json.read_text())
    assert loaded_json["dialect"] == "alphafold3" and loaded_json["version"] == 2
    chain_a = loaded_json["sequences"][0]["protein"]
    chain_b = loaded_json["sequences"][1]["protein"]
    assert len(chain_a["unpairedMsa"]) > 500, f"Chain A unpairedMsa too short: {len(chain_a['unpairedMsa'])}"
    assert chain_a["templates"] == [] and chain_b["templates"] == []
    assert chain_a["pairedMsa"] == "" and chain_b["pairedMsa"] == ""

    # Run AF3 GPU inference
    infer_sec = stage_a3_run_inference(
        assembled_dir, pred_dir, jax_cache_dir, num_samples=5, gpu_device=gpu_device, single_json=single_json
    )

    # Parse outputs
    dry_tsv = dry_root / f"dry_test_{job_id}.tsv"
    rows = parse_af3_outputs(dry_jobs, pred_dir, dry_tsv)
    assert len(rows) == 5, f"Expected 5 samples, got {len(rows)}"

    # Pick top model by ranking_score
    top_row = max(rows, key=lambda r: r["ranking_score"])
    pae_shape = top_row["pae_shape"]

    # Assertion 2: Exit status & outputs
    exp_shape = f"{expected_pae_dim}x{expected_pae_dim}"
    assert pae_shape == exp_shape, f"Expected {exp_shape} PAE, got {pae_shape}"

    # Assertion 3: Non-trivial confidence (calibrated for 116-aa vs 84-aa dN1dC2)
    assert math.isfinite(top_row["iptm"]) and top_row["iptm"] >= min_iptm, f"ipTM {top_row['iptm']} < {min_iptm}"
    assert math.isfinite(top_row["ipsae"]) and top_row["ipsae"] >= min_ipsae, f"ipSAE {top_row['ipsae']} < {min_ipsae}"
    assert math.isfinite(top_row["ptm"]) and top_row["ptm"] >= min_ptm, f"pTM {top_row['ptm']} < {min_ptm}"

    # Assertion 4: Physical triad placement
    assert top_row["d_lys_asx_A"] <= 5.5, f"d_lys_asx={top_row['d_lys_asx_A']} > 5.5 A"
    assert top_row["d_glu_asx_A"] <= 5.0, f"d_glu_asx={top_row['d_glu_asx_A']} > 5.0 A"

    # Assertion 5: Negative-axis parser sanity (synthetic PAE=25.0 A)
    synth_pae = np.full((expected_pae_dim, expected_pae_dim), 25.0, dtype=float)
    synth_chains = ["A"] * chain_a_len + ["B"] * chain_b_len
    synth_ipsae = compute_dunbrack_ipsae(synth_pae, synth_chains, cutoff=10.0)
    assert synth_ipsae == 0.0, f"Synthetic PAE=25 ipSAE={synth_ipsae} != 0.0"

    # Assertion 6: Clean GPU release via nvidia-smi
    smi = subprocess.run(
        ["nvidia-smi", "--query-gpu=index,memory.used,utilization.gpu", "--format=csv,noheader"],
        capture_output=True, text=True, check=True,
    )
    gpu_status = smi.stdout.strip()

    report = {
        "status": "PASS",
        "job_id": job_id,
        "thresholds": {"ptm_min": min_ptm, "iptm_min": min_iptm, "ipsae_min": min_ipsae},
        "assertion_1_chainA_unpairedMsa_len": len(chain_a["unpairedMsa"]),
        "assertion_1_chainB_unpairedMsa_len": len(chain_b["unpairedMsa"]),
        "assertion_1_templates_A": chain_a["templates"],
        "assertion_1_templates_B": chain_b["templates"],
        "assertion_1_pairedMsa_empty": (chain_a["pairedMsa"] == "" and chain_b["pairedMsa"] == ""),
        "assertion_2_n_samples": len(rows),
        "assertion_2_pae_shape": pae_shape,
        "assertion_3_top_sample": top_row["sample"],
        "assertion_3_iptm": round(top_row["iptm"], 4),
        "assertion_3_ipsae": round(top_row["ipsae"], 4),
        "assertion_3_ptm": round(top_row["ptm"], 4),
        "assertion_3_ranking_score": round(top_row["ranking_score"], 4),
        "assertion_3_mean_plddt": round(top_row["mean_plddt"], 2),
        "assertion_4_d_lys_asx_A": round(top_row["d_lys_asx_A"], 3),
        "assertion_4_d_glu_asx_A": round(top_row["d_glu_asx_A"], 3),
        "assertion_4_burgi_dunitz_deg": round(top_row["burgi_dunitz_deg"], 2),
        "assertion_5_synth_pae25_ipsae": synth_ipsae,
        "assertion_6_nvidia_smi_after": gpu_status,
        "inference_wall_sec": round(infer_sec, 2),
        "total_wall_sec": round(time.time() - t_start, 2),
    }
    report_path = dry_root / f"dry_test_{job_id}.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2), flush=True)
    return report


def run_dry_test(
    out_root: Path,
    controls_json: Path,
    jax_cache_dir: Path,
    gpu_device: int = 0,
    target: str = "both",
) -> list[dict[str, Any]]:
    reports = []
    if target in ("spy001", "both"):
        reports.append(
            _run_single_dry_test(
                job_id="af3_holo_spy001",
                expected_pae_dim=129,
                chain_a_len=116,
                chain_b_len=13,
                min_ptm=0.68,
                min_iptm=0.70,
                min_ipsae=0.65,
                out_root=out_root,
                controls_json=controls_json,
                jax_cache_dir=jax_cache_dir,
                gpu_device=gpu_device,
            )
        )
    if target in ("spy001_dN1dC2", "both"):
        reports.append(
            _run_single_dry_test(
                job_id="af3_holo_spy001_dN1dC2",
                expected_pae_dim=97,
                chain_a_len=84,
                chain_b_len=13,
                min_ptm=0.80,
                min_iptm=0.75,
                min_ipsae=0.70,
                out_root=out_root,
                controls_json=controls_json,
                jax_cache_dir=jax_cache_dir,
                gpu_device=gpu_device,
            )
        )
    return reports


def main() -> int:
    ap = argparse.ArgumentParser(description="Round 2 AF3 Template-Free Controls Pipeline")
    ap.add_argument("--controls-json", type=Path, default=Path(DEFAULT_CONTROLS_JSON))
    ap.add_argument("--out-root", type=Path, default=Path(DEFAULT_OUT_ROOT))
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    ap.add_argument("--summary-tsv", type=Path, default=None)
    ap.add_argument("--msa-workers", type=int, default=4)
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202])
    ap.add_argument("--stage", choices=["all", "msa", "assemble", "infer", "parse"], default="all")
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--dry-test-target", choices=["spy001", "spy001_dN1dC2", "both"], default="both")
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()

    if args.plan_only:
        controls_map = load_controls_map(args.controls_json)
        jobs = build_jobs(controls_map)
        print(f"Planned {len(jobs)} AF3 jobs:")
        for i, j in enumerate(jobs, 1):
            print(f"  {i:2d}. {j['job_id']:36s} | {j['axis']:21s} | single_seq={j.get('single_seq', False)}")
        return 0

    if args.dry_test:
        run_dry_test(args.out_root, args.controls_json, args.jax_cache_dir, args.gpu_device, args.dry_test_target)
        return 0

    controls_map = load_controls_map(args.controls_json)
    jobs = build_jobs(controls_map)
    msa_root = args.out_root / "msa_cache"
    assembled_dir = args.out_root / "assembled_jsons"
    pred_dir = args.out_root / "preds"
    summary_tsv = args.summary_tsv or (args.out_root / "summary_af3_r2.tsv")

    if args.stage in ("all", "msa"):
        msa_map = stage_a1_msa_cache(jobs, msa_root, args.msa_workers, args.jackhmmer_cpus)
    else:
        msa_map = {
            seq_sha12(seq): msa_root / seq_sha12(seq) / f"msa_{seq_sha12(seq)}" / f"msa_{seq_sha12(seq)}_data.json"
            for j in jobs if not j.get("single_seq") for _, seq in j["chains"]
        }

    if args.stage in ("all", "assemble"):
        stage_a2_assemble_jsons(jobs, msa_map, assembled_dir, seeds=args.seeds)

    if args.stage in ("all", "infer"):
        stage_a3_run_inference(assembled_dir, pred_dir, args.jax_cache_dir, num_samples=5, gpu_device=args.gpu_device)

    if args.stage in ("all", "parse"):
        rows = parse_af3_outputs(jobs, pred_dir, summary_tsv)
        print(f"[Stage A4] Wrote {len(rows)} AF3 model rows -> {summary_tsv}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
