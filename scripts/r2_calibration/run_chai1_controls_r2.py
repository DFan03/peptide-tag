#!/usr/bin/env python3
"""
Workstream A (Round 2): Chai-1 Template-Free Single-Sequence Control Bake-Off Pipeline.
Runs strict single-sequence, template-free Chai-1 (use_msa_server=False, use_templates_server=False,
use_esm_embeddings=True) on the MASTER_SPEC_v2.1_LOCKED core control matrix (~30 controls covering
holo, apo, apo2x, 84-aa Spy001 dN1dC2, Dog, R2, Snoop, SnoopCatcher_apo, Lemon, Sdy_dC6, Sdy_long,
3kptN, dnIPB-1/2, HaloTag7SS & sfGFP LoopA).

Outputs:
  - <out_root>/preds/<job_id>/pred.model_idx_*.cif + scores.model_idx_*.npz + pae_all.npy
  - <out_root>/summary_chai1_r2.tsv
  - <out_root>/.done_chai1_r2
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from run_af3_controls_r2 import (
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    _compute_angle_deg,
    _get_res_atom_coords,
    compute_dunbrack_ipsae,
    load_controls_map,
    parse_mmcif_chains,
)


DEFAULT_CONTROLS_JSON = "<DATA_ROOT>/peptide_tag/scripts/controls_v2/controls_v2_verified.json"
DEFAULT_OUT_ROOT = "<DATA_ROOT>/peptide_tag/r2_chai1"
DEFAULT_PDB_CACHE = "<DATA_ROOT>/peptide_tag/r2_md/pdb_cache"

# Exact Li et al. JMB 2014 (4MLI/4MLS) 84-aa SpyCatcher001 dN1dC2 (residues 21-104 of 116-aa SpyCatcher001)
SPY001_DN1DC2_SEQ = (
    "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
)
# Exact SnoopCatcher_apo: 2WW8 residues 749-860 (minus N-strand 734-748) with Veggiani 2016 G842T/D848G
SNOOPCATCHER_APO_SEQ = (
    "KPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKNLSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQDIPATYEFTNGKHYITNEPIPPK"
)

# 30-job core v2.1 control set (verbatim-verified; excludes unverified E77D)
HOLO_SPECS = [
    ("chai_holo_spy001_dN1dC2", "ctl_spy001_dN1dC2"),
    ("chai_holo_spy001", "ctl_spy001"),
    ("chai_holo_spy003", "ctl_spy003"),
    ("chai_holo_lemon", "ctl_lemon"),
    ("chai_holo_lemon_dead", "ctl_lemon_dead"),
    ("chai_holo_sdy_dC6", "ctl_sdy_dang_short"),
    ("chai_holo_sdy_long", "ctl_sdy_dang_long"),
    ("chai_holo_dog", "ctl_dog"),
    ("chai_holo_r2", "ctl_r2"),
    ("chai_holo_snoop", "ctl_snoop"),
    ("chai_holo_snoopjr_dogc_bad", "ctl_snoopjr_dogc_nonreactive"),
    ("chai_holo_dnipb1", "ctl_dnipb1_split"),
    ("chai_holo_dnipb2", "ctl_dnipb2_split"),
]

APO_SPECS = [
    ("spy001_dN1dC2", "ctl_spy001_dN1dC2"),
    ("spy003", "ctl_spy003"),
    ("lemon", "ctl_lemon"),
    ("dog", "ctl_dog"),
    ("r2", "ctl_r2"),
    ("snoop_apo", "ctl_snoop_apo"),
    ("sdy_dC6", "ctl_sdy_dang_short"),
    ("sdy_long", "ctl_sdy_dang_long"),
    ("3kptN", "ctl_3kptN"),
]

APO2X_SPECS = [
    ("spy001_dN1dC2", "ctl_spy001_dN1dC2"),
    ("spy001", "ctl_spy001"),
    ("dog", "ctl_dog"),
    ("r2", "ctl_r2"),
    ("lemon", "ctl_lemon"),
    ("dnipb1", "ctl_dnipb1_split"),
    ("dnipb2", "ctl_dnipb2_split"),
]

LOOP_SPECS = [
    ("chai_loop_halo_spy003", "ctl_spy003", "halo"),
    ("chai_loop_halo_dog", "ctl_dog", "halo"),
    ("chai_loop_gfp_spy003", "ctl_spy003", "gfp"),
    ("chai_loop_gfp_dog", "ctl_dog", "gfp"),
]


def extend_controls_map(controls_map: dict[str, dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Inject verbatim-verified derived entries (84-aa Spy001 dN1dC2, SnoopCatcher_apo)."""
    out = dict(controls_map)
    spy001 = out["ctl_spy001"]
    assert spy001["catcher_seq"][23:-9] == SPY001_DN1DC2_SEQ
    assert len(SPY001_DN1DC2_SEQ) == 84
    out["ctl_spy001_dN1dC2"] = {
        **spy001,
        "control_id": "ctl_spy001_dN1dC2",
        "catcher_name": "SpyCatcher001_dN1dC2",
        "catcher_seq": SPY001_DN1DC2_SEQ,
        "catcher_len": 84,
        "lys_idx": 11,   # 34 - 23
        "glu_idx": 57,   # 80 - 23
        "triad": "catcher:K11-tag:D7-catcher:E57",
    }
    snoop = out["ctl_snoop"]
    assert snoop["catcher_seq"][1:] == SNOOPCATCHER_APO_SEQ
    assert len(SNOOPCATCHER_APO_SEQ) == 112
    out["ctl_snoop_apo"] = {
        **snoop,
        "control_id": "ctl_snoop_apo",
        "catcher_name": "SnoopCatcher_apo_2WW8_749_860",
        "catcher_seq": SNOOPCATCHER_APO_SEQ,
        "catcher_len": 112,
        "glu_idx": 58,   # 59 - 1 (Glu803)
        "asx_idx": 106,  # 107 - 1 (Asn854)
    }
    return out


def build_chai1_jobs(controls_map: dict[str, dict[str, Any]]) -> list[dict[str, Any]]:
    cmap = extend_controls_map(controls_map)
    jobs: list[dict[str, Any]] = []

    for job_id, cid in HOLO_SPECS:
        c = cmap[cid]
        k_ch = "A" if c["lys_chain"] == "catcher" else "B"
        e_ch = "A" if c["glu_chain"] == "catcher" else "B"
        a_ch = "A" if c["asx_chain"] == "catcher" else "B"
        jobs.append({
            "job_id": job_id,
            "axis": "Axis1_holo",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "chains": [("A", c["catcher_seq"]), ("B", c["tag_seq"])],
            "lys": (k_ch, int(c["lys_idx"])),
            "glu": (e_ch, int(c["glu_idx"])),
            "asx": (a_ch, int(c["asx_idx"])),
            "host": None,
            "insert_range_b": None,
        })

    for short_id, cid in APO_SPECS:
        c = cmap[cid]
        jobs.append({
            "job_id": f"chai_apo_{short_id}",
            "axis": "Axis2_apo",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "chains": [("A", c["catcher_seq"])],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })

    for short_id, cid in APO2X_SPECS:
        c = cmap[cid]
        c_seq = c["catcher_seq"]
        jobs.append({
            "job_id": f"chai_apo2x_{short_id}",
            "axis": "Axis2_apo2x",
            "control_id": cid,
            "chemistry": c["chemistry"],
            "chains": [("A", c_seq), ("B", c_seq)],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        })

    for job_id, cid, host in LOOP_SPECS:
        c = cmap[cid]
        t_seq = c["tag_seq"]
        if host == "halo":
            prefix, suffix = HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX
            host_seq = c.get("halo_loop_seq") or (prefix + t_seq + suffix)
        else:
            prefix, suffix = SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX
            host_seq = c.get("sfgfp_loopA_seq") or (prefix + t_seq + suffix)
        assert host_seq == prefix + t_seq + suffix, f"Host seq mismatch for {job_id}"
        tag_start = len(prefix)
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
            "chains": [("A", c["catcher_seq"]), ("B", host_seq)],
            "lys": (k_ch, k_idx),
            "glu": (e_ch, e_idx),
            "asx": (a_ch, a_idx),
            "host": host,
            "insert_range_b": (tag_start + 1, tag_end),
        })

    return jobs


def _compute_chain_rg_ca(chains_struct: dict[str, list[dict[str, Any]]], chain_id: str) -> float:
    if chain_id not in chains_struct:
        return float("nan")
    pts = [r["atoms"]["CA"][0] for r in chains_struct[chain_id] if "CA" in r["atoms"]]
    if len(pts) < 5:
        return float("nan")
    arr = np.asarray(pts, dtype=float)
    cen = arr.mean(axis=0)
    return float(np.sqrt(np.mean(np.sum((arr - cen) ** 2, axis=1))))


def _load_host_ca_from_cache(host: str, pdb_cache: Path) -> tuple[dict[int, np.ndarray], list[int]]:
    pdb_id = "5Y2Y" if host == "halo" else "2B3P"
    cif_path = pdb_cache / f"{pdb_id}.cif"
    if not cif_path.exists():
        try:
            pdb_cache.mkdir(parents=True, exist_ok=True)
            data = urllib.request.urlopen(f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=30).read().decode("utf-8")
            cif_path.write_text(data)
        except Exception:
            return {}, []
    chains = parse_mmcif_chains(cif_path)
    if "A" not in chains:
        return {}, []
    aa3to1 = {
        "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
        "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
        "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
        "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M",
    }
    ca_coords = []
    seq_chars = []
    for res in chains["A"]:
        if "CA" not in res["atoms"]:
            continue
        seq_chars.append(aa3to1.get(res["resname"].strip().upper(), "X"))
        ca_coords.append(res["atoms"]["CA"][0])
    crystal_seq = "".join(seq_chars)
    if host == "halo":
        pref = HALOTAG7SS_PREFIX[:-6]
        suff = HALOTAG7SS_SUFFIX[6:]
    else:
        pref = SFGFP_LOOPA_PREFIX[:-5]
        suff = SFGFP_LOOPA_SUFFIX[5:]
    coord_map: dict[int, np.ndarray] = {}
    p_idx = crystal_seq.find(pref[:20])
    s_idx = crystal_seq.find(suff[:20])
    if p_idx >= 0:
        for k in range(len(pref)):
            if p_idx + k < len(ca_coords):
                coord_map[k + 1] = ca_coords[p_idx + k]
    if s_idx >= 0:
        for k in range(len(suff)):
            if s_idx + k < len(ca_coords):
                coord_map[-(k + 1)] = ca_coords[s_idx + k]
    return coord_map, [len(pref), len(suff)]


def _compute_host_metrics(
    chains_struct: dict[str, list[dict[str, Any]]],
    host: str,
    insert_range_b: tuple[int, int],
    pdb_cache: Path,
    ref_cache: dict[str, tuple[dict[int, np.ndarray], list[int]]],
) -> tuple[float, int]:
    if "A" not in chains_struct or "B" not in chains_struct:
        return float("nan"), -1
    a_atoms = [c for res in chains_struct["A"] for _, (c, el) in res["atoms"].items() if el != "H"]
    b_res = chains_struct["B"]
    ins_lo, ins_hi = insert_range_b
    b_host = [
        c
        for idx_1, res in enumerate(b_res, 1)
        if not (ins_lo <= idx_1 <= ins_hi)
        for _, (c, el) in res["atoms"].items()
        if el != "H"
    ]
    n_clashes = 0
    if a_atoms and b_host:
        dmat = np.linalg.norm(np.asarray(a_atoms)[:, None, :] - np.asarray(b_host)[None, :, :], axis=2)
        n_clashes = int(np.sum(dmat < 2.2))

    if host not in ref_cache:
        ref_cache[host] = _load_host_ca_from_cache(host, pdb_cache)
    ref_map, lengths = ref_cache[host]
    if not ref_map:
        return float("nan"), n_clashes

    flank = 6 if host == "halo" else 5
    suff_start_1 = ins_hi + flank + 1
    pref_len, suff_len = lengths
    ref_pts, mob_pts = [], []
    for k in range(1, pref_len + 1):
        if k in ref_map and k <= len(b_res) and "CA" in b_res[k - 1]["atoms"]:
            ref_pts.append(ref_map[k])
            mob_pts.append(b_res[k - 1]["atoms"]["CA"][0])
    for k in range(1, suff_len + 1):
        bp = suff_start_1 + (k - 1)
        if (-k) in ref_map and bp <= len(b_res) and "CA" in b_res[bp - 1]["atoms"]:
            ref_pts.append(ref_map[-k])
            mob_pts.append(b_res[bp - 1]["atoms"]["CA"][0])
    if len(ref_pts) < 20:
        return float("nan"), n_clashes
    p = np.asarray(mob_pts, dtype=float)
    q = np.asarray(ref_pts, dtype=float)
    p_c = p - p.mean(axis=0)
    q_c = q - q.mean(axis=0)
    u, _, vt = np.linalg.svd(p_c.T @ q_c)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    rmsd = float(np.sqrt(np.mean(np.sum((p_c @ r.T - q_c) ** 2, axis=1))))
    return rmsd, n_clashes


def run_chai1_job(
    job: dict[str, Any],
    out_root: Path,
    pdb_cache: Path,
    ref_cache: dict[str, tuple[dict[int, np.ndarray], list[int]]],
    num_samples: int = 5,
    seed: int = 101,
    device: str = "cuda:0",
) -> list[dict[str, Any]]:
    from chai_lab.chai1 import run_inference

    jid = job["job_id"]
    fasta_dir = out_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    fasta_path = fasta_dir / f"{jid}.fasta"
    fasta_lines = []
    for ch_id, seq in job["chains"]:
        fasta_lines.append(f">protein|name={jid}_chain{ch_id}")
        fasta_lines.append(seq)
    fasta_path.write_text("\n".join(fasta_lines) + "\n")

    job_dir = out_root / "preds" / jid
    done_marker = job_dir / f".done_{jid}"
    parsed_json = job_dir / "parsed_rows.json"
    if done_marker.exists() and parsed_json.exists():
        print(f"[SKIP] {jid}: already done", flush=True)
        return json.loads(parsed_json.read_text())

    if job_dir.exists():
        shutil.rmtree(job_dir)
    job_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    candidates = run_inference(
        fasta_file=fasta_path,
        output_dir=job_dir,
        use_esm_embeddings=True,
        use_msa_server=False,
        msa_directory=None,
        use_templates_server=False,
        template_hits_path=None,
        num_trunk_recycles=3,
        num_diffn_timesteps=200,
        num_diffn_samples=num_samples,
        num_trunk_samples=1,
        seed=seed,
        device=device,
        low_memory=True,
    )
    elapsed = time.time() - t0

    pae_tensor = candidates.pae.detach().cpu().numpy()  # (S, N_tok, N_tok)
    np.save(job_dir / "pae_all.npy", pae_tensor)

    token_chains: list[str] = []
    for ch_id, seq in job["chains"]:
        token_chains.extend([ch_id] * len(seq))
    ch_arr = np.array(token_chains)

    rows: list[dict[str, Any]] = []
    for idx in range(len(candidates.cif_paths)):
        cif_f = Path(candidates.cif_paths[idx])
        npz_f = job_dir / f"scores.model_idx_{idx}.npz"
        sc = np.load(npz_f)

        ptm = float(np.asarray(sc["ptm"]).item())
        iptm = float(np.asarray(sc["iptm"]).item()) if len(job["chains"]) >= 2 else 0.0
        agg_score = float(np.asarray(sc["aggregate_score"]).item())
        has_clash = bool(np.asarray(sc["has_inter_chain_clashes"]).any())

        pae = pae_tensor[idx]
        if pae.shape[0] != len(token_chains):
            raise AssertionError(f"PAE shape {pae.shape} != token_chains {len(token_chains)} for {jid}")

        if len(job["chains"]) >= 2:
            inter_mask = ch_arr[:, None] != ch_arr[None, :]
            min_pae_inter = float(np.min(pae[inter_mask]))
            ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
        else:
            min_pae_inter = float("nan")
            ipsae = 0.0

        chains_struct = parse_mmcif_chains(cif_f)
        rg_a = _compute_chain_rg_ca(chains_struct, "A")
        apo2x_swap = (job["axis"] == "Axis2_apo2x") and (ipsae >= 0.30 or iptm >= 0.25)

        d_ka = float("nan")
        d_ea = float("nan")
        bd_deg = float("nan")
        n_cat_lt5a = 0
        host_rmsd = float("nan")
        heavy_clashes = -1

        if job["lys"] is not None:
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
                host_rmsd, heavy_clashes = _compute_host_metrics(
                    chains_struct, job["host"], job["insert_range_b"], pdb_cache, ref_cache
                )

        rows.append({
            "job_id": jid,
            "axis": job["axis"],
            "control_id": job["control_id"],
            "chemistry": job["chemistry"],
            "sample": f"model_idx_{idx}",
            "ptm": ptm,
            "iptm": iptm,
            "ipsae": ipsae,
            "aggregate_score": agg_score,
            "has_clash": int(has_clash),
            "min_pae_inter": min_pae_inter,
            "rg_A": rg_a,
            "apo2x_domain_swap": int(apo2x_swap),
            "d_lys_asx_A": d_ka,
            "d_glu_asx_A": d_ea,
            "burgi_dunitz_deg": bd_deg,
            "n_cat_lt5A": n_cat_lt5a,
            "host_core_rmsd_A": host_rmsd,
            "heavy_clashes_lt2p2A": heavy_clashes,
            "pae_shape": f"{pae.shape[0]}x{pae.shape[1]}",
            "wall_sec": elapsed,
            "cif_path": str(cif_f),
        })

    parsed_json.write_text(json.dumps(rows, indent=2) + "\n")
    done_marker.write_text(f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} wall={elapsed:.2f}s\n")
    top = max(rows, key=lambda r: r["aggregate_score"])
    print(
        f"[CHAI1] {jid} ({elapsed:.1f}s) | ptm={top['ptm']:.3f} iptm={top['iptm']:.3f} "
        f"ipsae={top['ipsae']:.3f} d_lys_asx={top['d_lys_asx_A']:.2f}",
        flush=True,
    )
    return rows


def write_summary_tsv(rows: list[dict[str, Any]], out_tsv: Path) -> None:
    cols = [
        "job_id", "axis", "control_id", "chemistry", "sample",
        "ptm", "iptm", "ipsae", "aggregate_score", "has_clash",
        "min_pae_inter", "rg_A", "apo2x_domain_swap",
        "d_lys_asx_A", "d_glu_asx_A", "burgi_dunitz_deg", "n_cat_lt5A",
        "host_core_rmsd_A", "heavy_clashes_lt2p2A", "pae_shape", "wall_sec", "cif_path",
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
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    out_tsv.write_text("\n".join(lines) + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description="Round 2 Chai-1 Template-Free Controls Pipeline")
    ap.add_argument("--controls-json", type=Path, default=Path(DEFAULT_CONTROLS_JSON))
    ap.add_argument("--out-root", type=Path, default=Path(DEFAULT_OUT_ROOT))
    ap.add_argument("--pdb-cache", type=Path, default=Path(DEFAULT_PDB_CACHE))
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--seed", type=int, default=101)
    ap.add_argument("--device", type=str, default="cuda:0")
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    os.environ.setdefault("CHAI_DOWNLOADS_DIR", "/data/weights/chai1")
    os.environ.setdefault("DISABLE_PANDERA_IMPORT_WARNING", "True")

    controls_map = load_controls_map(args.controls_json)
    all_jobs = build_chai1_jobs(controls_map)
    ref_cache: dict[str, tuple[dict[int, np.ndarray], list[int]]] = {}

    if args.dry_test:
        dry_jobs = [j for j in all_jobs if j["job_id"] == "chai_holo_spy001_dN1dC2"]
        assert len(dry_jobs) == 1
        dry_root = args.out_root / "dry_test"
        rows = run_chai1_job(
            dry_jobs[0], dry_root, args.pdb_cache, ref_cache,
            num_samples=args.num_samples, seed=args.seed, device=args.device,
        )
        top = max(rows, key=lambda r: r["aggregate_score"])
        assert top["iptm"] > 0.0 and top["ptm"] > 0.0, f"Invalid Chai-1 scores: {top}"
        assert not math.isnan(top["d_lys_asx_A"]), f"d_lys_asx_A is NaN: {top}"
        dry_tsv = dry_root / "dry_test_chai1_spy001_dN1dC2.tsv"
        write_summary_tsv(rows, dry_tsv)
        report = {
            "status": "PASS",
            "job_id": top["job_id"],
            "pae_shape": top["pae_shape"],
            "n_samples": len(rows),
            "top_sample": top["sample"],
            "ptm": round(top["ptm"], 4),
            "iptm": round(top["iptm"], 4),
            "ipsae": round(top["ipsae"], 4),
            "aggregate_score": round(top["aggregate_score"], 4),
            "d_lys_asp_A": round(top["d_lys_asx_A"], 3),
            "d_glu_asp_A": round(top["d_glu_asx_A"], 3),
            "burgi_dunitz_deg": round(top["burgi_dunitz_deg"], 2),
            "wall_sec": round(top["wall_sec"], 2),
        }
        (dry_root / "dry_test_chai1_spy001_dN1dC2.json").write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, indent=2), flush=True)
        return 0

    all_rows: list[dict[str, Any]] = []
    t0 = time.time()
    for idx, job in enumerate(all_jobs, 1):
        print(f"[{idx}/{len(all_jobs)}] Running {job['job_id']}...", flush=True)
        rows = run_chai1_job(
            job, args.out_root, args.pdb_cache, ref_cache,
            num_samples=args.num_samples, seed=args.seed, device=args.device,
        )
        all_rows.extend(rows)

    summary_tsv = args.out_root / "summary_chai1_r2.tsv"
    write_summary_tsv(all_rows, summary_tsv)
    done_all = args.out_root / ".done_chai1_r2"
    done_all.write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(all_jobs)} rows={len(all_rows)} wall={time.time()-t0:.1f}s\n"
    )
    print(f"[DONE] Wrote {len(all_rows)} rows -> {summary_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
