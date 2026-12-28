#!/usr/bin/env python3
"""
Pilot-40 Top De Novo Bake-Off v2.1 Validation Pipeline (AF3 v2.2 1seq + Chimeric-MSA).

Runs 5 AF3 v2 modes per design across the 40 balanced top designs in
results/denovo_bakeoff_v21/pilot1280_top_for_af3.tsv (200 jobs total,
1 seed [101] x 5 diffusion samples = 1,000 models):
  1. holo      : Catcher + Tag (pure 1seq: unpairedMsa="", pairedMsa="", templates=[])
  2. apo1x     : Catcher alone (pure 1seq)
  3. apo2x     : 2x Catcher homodimer (pure 1seq)
  4. loop_halo : HaloTag7SS D139-E140 + Tag Chimeric-MSA (Chain A) + Catcher 1seq (Chain B)
  5. loop_gfp  : sfGFP LoopA + Tag Chimeric-MSA (Chain A) + Catcher 1seq (Chain B)

Reuses the exact v2.2 parsers from scripts/r2_calibration/run_af3_stageAB_reanchor.py
(strict LYS-NZ/ASP|ASN-CG/GLU-OE triad parser, NW flank-aligned host_core_rmsd_A,
chimeric A3M generator, two-chain BSA_total, core-only Rg_ratio_core) plus
design-vs-AF3 Catcher backbone C-alpha Kabsch RMSD (catcher_ca_rmsd_A).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for p in (str(R2_CAL_DIR), str(Path(__file__).resolve().parent)):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_af3_controls_r2 import (  # noqa: E402
    AA3TO1,
    DEFAULT_JAX_CACHE,
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    compute_dunbrack_ipsae,
    find_sample_dirs,
    parse_mmcif_chains,
    pick_output_file,
    seq_sha12,
    stage_a3_run_inference,
)
from run_af3_stageAB_reanchor import (  # noqa: E402
    DEFAULT_MSA_CACHE,
    build_chimeric_a3m,
    compute_core_rg_and_plddt,
    compute_flank_aligned_host_metrics,
    compute_strict_triad_metrics,
    compute_two_chain_bsa,
    parse_cif_atom_plddt_by_residue,
    prepare_wt_host_msas,
)


DEFAULT_TOP_TSV = REPO_ROOT / "results" / "denovo_bakeoff_v21" / "pilot1280_top_for_af3.tsv"
DEFAULT_SPECS_DIR = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot1280/specs")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/bakeoff_v21_pilot40_af3")

THREE_TO_ONE = {
    **AA3TO1,
    "ASH": "D",
    "GLH": "E",
    "LYN": "K",
    "HID": "H",
    "HIE": "H",
}


def load_meta_map(specs_dir: Path) -> dict[str, dict[str, Any]]:
    meta_map: dict[str, dict[str, Any]] = {}
    for mp in sorted(specs_dir.glob("*/yamls/*_meta.json")):
        key = mp.stem.removesuffix("_meta")
        meta_map[key] = json.loads(mp.read_text())
    if not meta_map:
        raise FileNotFoundError(f"No *_meta.json files found under {specs_dir}")
    return meta_map


def parse_design_pdb(pdb_path: Path) -> dict[str, Any]:
    """Extract Catcher/Tag sequences, 1-based residue lists, CA coords, and atom lookup."""
    chains_res: dict[str, dict[int, dict[str, Any]]] = {}
    for line in pdb_path.read_text().splitlines():
        if not line.startswith("ATOM  "):
            continue
        aname = line[12:16].strip()
        rname = line[17:20].strip()
        if rname not in THREE_TO_ONE:
            continue
        ch = line[21:22].strip() or "A"
        resi = int(line[22:26].strip())
        xyz = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])], dtype=float)
        r_entry = chains_res.setdefault(ch, {}).setdefault(
            resi, {"resname": rname, "aa": THREE_TO_ONE[rname], "atoms": {}}
        )
        if aname not in r_entry["atoms"]:
            r_entry["atoms"][aname] = xyz

    if len(chains_res) < 2:
        raise ValueError(f"Expected >= 2 protein chains in {pdb_path}, got {list(chains_res)}")

    ordered = sorted(chains_res.items(), key=lambda kv: len(kv[1]), reverse=True)
    catcher_ch, tag_ch = ordered[0][0], ordered[1][0]

    def _chain_seq_ca(ch_id: str) -> tuple[str, np.ndarray, dict[int, int]]:
        resnums = sorted(chains_res[ch_id].keys())
        seq = "".join(chains_res[ch_id][r]["aa"] for r in resnums)
        ca = np.asarray([chains_res[ch_id][r]["atoms"]["CA"] for r in resnums], dtype=float)
        idx_map = {r: idx_1 for idx_1, r in enumerate(resnums, 1)}
        return seq, ca, idx_map

    c_seq, c_ca, c_idx_map = _chain_seq_ca(catcher_ch)
    t_seq, t_ca, t_idx_map = _chain_seq_ca(tag_ch)
    return {
        "catcher_chain": catcher_ch,
        "tag_chain": tag_ch,
        "catcher_seq": c_seq,
        "tag_seq": t_seq,
        "catcher_ca": c_ca,
        "tag_ca": t_ca,
        "catcher_res_to_1based": c_idx_map,
        "tag_res_to_1based": t_idx_map,
        "chains_res": chains_res,
    }


def kabsch_ca_rmsd(mob_ca: np.ndarray, ref_ca: np.ndarray) -> float:
    if len(mob_ca) == 0 or len(mob_ca) != len(ref_ca):
        return float("nan")
    p = mob_ca - mob_ca.mean(axis=0)
    q = ref_ca - ref_ca.mean(axis=0)
    u, _, vt = np.linalg.svd(p.T @ q)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1.0
        r = vt.T @ u.T
    return float(np.sqrt(np.mean(np.sum((p @ r.T - q) ** 2, axis=1))))


def load_pilot40_designs(
    top_tsv: Path,
    specs_dir: Path,
    design_limit: int | None = None,
) -> list[dict[str, Any]]:
    with open(top_tsv, newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if design_limit is not None:
        rows = rows[:design_limit]
    meta_map = load_meta_map(specs_dir)

    designs: list[dict[str, Any]] = []
    for idx, row in enumerate(rows, 1):
        design_id = row["design_id"].strip()
        track = row["track"].strip()
        arm = row["arm"].strip()
        pdb_path = Path(row["file"].strip())
        if not pdb_path.exists():
            raise FileNotFoundError(f"Design PDB missing: {pdb_path}")

        parts = design_id.split("__")
        if len(parts) < 2 or parts[1] not in meta_map:
            raise KeyError(f"Cannot resolve meta.json for design_id={design_id}")
        meta = meta_map[parts[1]]
        triad_res = [int(x) for x in meta["triad_res"]]

        parsed = parse_design_pdb(pdb_path)
        c_ch = parsed["catcher_chain"]
        t_ch = parsed["tag_chain"]
        c_map = parsed["catcher_res_to_1based"]
        t_map = parsed["tag_res_to_1based"]
        chains_res = parsed["chains_res"]

        if "track2" in track:
            asx_raw = (c_ch, triad_res[0])
            glu_raw = (c_ch, triad_res[1])
            lys_raw = (t_ch, 5)
            lys_pos = ("tag", t_map[lys_raw[1]])
            asx_pos = ("catcher", c_map[asx_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])
        else:
            lys_raw = (c_ch, triad_res[0])
            glu_raw = (c_ch, triad_res[1])
            asx_raw = (t_ch, 6)
            lys_pos = ("catcher", c_map[lys_raw[1]])
            asx_pos = ("tag", t_map[asx_raw[1]])
            glu_pos = ("catcher", c_map[glu_raw[1]])

        k_res = chains_res[lys_raw[0]][lys_raw[1]]
        a_res = chains_res[asx_raw[0]][asx_raw[1]]
        e_res = chains_res[glu_raw[0]][glu_raw[1]]
        assert k_res["resname"] == "LYS", f"{design_id}: lys {lys_raw} is {k_res['resname']}"
        assert a_res["resname"] in ("ASP", "ASN"), f"{design_id}: asx {asx_raw} is {a_res['resname']}"
        assert e_res["resname"] == "GLU", f"{design_id}: glu {glu_raw} is {e_res['resname']}"

        chemistry = "Lys-Asn" if a_res["resname"] == "ASN" else "Lys-Asp"
        designs.append({
            "design_idx": idx,
            "design_id": design_id,
            "arm": arm,
            "mode": row["mode"].strip(),
            "track": track,
            "selection_tier": row.get("selection_tier", "").strip(),
            "chemistry": chemistry,
            "pdb_path": str(pdb_path),
            "catcher_seq": parsed["catcher_seq"],
            "tag_seq": parsed["tag_seq"],
            "catcher_ca": parsed["catcher_ca"],
            "lys_pos": lys_pos,   # ("catcher"|"tag", 1-based idx)
            "asx_pos": asx_pos,
            "glu_pos": glu_pos,
            "design_d_nz_cg_A": float(row["d_NZ_CG_A"]),
        })
    return designs


def _map_triad_for_mode(
    pos: tuple[str, int],
    catcher_chain: str,
    tag_chain: str | None,
    tag_offset: int = 0,
) -> tuple[str, int]:
    role, idx = pos
    if role == "catcher":
        return (catcher_chain, idx)
    if tag_chain is None:
        raise ValueError("Cannot map tag triad position without tag_chain")
    return (tag_chain, tag_offset + idx)


def build_pilot40_jobs(designs: list[dict[str, Any]]) -> list[dict[str, Any]]:
    jobs: list[dict[str, Any]] = []
    for d in designs:
        did = d["design_id"]
        c_seq = d["catcher_seq"]
        t_seq = d["tag_seq"]
        chem = d["chemistry"]
        base_meta = {
            "design_idx": d["design_idx"],
            "design_id": did,
            "arm": d["arm"],
            "track": d["track"],
            "selection_tier": d["selection_tier"],
            "chemistry": chem,
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "design_ca": d["catcher_ca"],
            "design_d_nz_cg_A": d["design_d_nz_cg_A"],
        }

        # 1. holo (pure 1seq)
        jobs.append({
            **base_meta,
            "job_id": f"{did}__holo",
            "eval_mode": "holo",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", t_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": _map_triad_for_mode(d["lys_pos"], "A", "B", 0),
            "asx": _map_triad_for_mode(d["asx_pos"], "A", "B", 0),
            "glu": _map_triad_for_mode(d["glu_pos"], "A", "B", 0),
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })

        # 2. apo1x (pure 1seq)
        jobs.append({
            **base_meta,
            "job_id": f"{did}__apo1x",
            "eval_mode": "apo1x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq)],
            "chain_msa_modes": ["single_seq"],
            "lys": None,
            "asx": None,
            "glu": None,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })

        # 3. apo2x (pure 1seq homodimer)
        jobs.append({
            **base_meta,
            "job_id": f"{did}__apo2x",
            "eval_mode": "apo2x",
            "msa_mode": "single_seq",
            "chains": [("A", c_seq), ("B", c_seq)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": None,
            "asx": None,
            "glu": None,
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "insert_range": None,
        })

        # 4. loop_halo & 5. loop_gfp (Chimeric-MSA on Host+Tag Chain A; 1seq Catcher Chain B)
        for host, pref, suff in (
            ("halo", HALOTAG7SS_PREFIX, HALOTAG7SS_SUFFIX),
            ("gfp", SFGFP_LOOPA_PREFIX, SFGFP_LOOPA_SUFFIX),
        ):
            host_seq = pref + t_seq + suff
            tag_start = len(pref)
            tag_end = tag_start + len(t_seq)
            jobs.append({
                **base_meta,
                "job_id": f"{did}__loop_{host}",
                "eval_mode": f"loop_{host}",
                "msa_mode": "chimeric_msa",
                "chains": [("A", host_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": pref + suff,
                "prefix_len": tag_start,
                "tag_len": len(t_seq),
                "lys": _map_triad_for_mode(d["lys_pos"], "B", "A", tag_start),
                "asx": _map_triad_for_mode(d["asx_pos"], "B", "A", tag_start),
                "glu": _map_triad_for_mode(d["glu_pos"], "B", "A", tag_start),
                "host": host,
                "host_chain": "A",
                "catcher_chain": "B",
                "insert_range": (tag_start + 1, tag_end),
            })

    return jobs


def assemble_pilot40_jsons(
    jobs: list[dict[str, Any]],
    wt_msas: dict[str, str],
    assembled_dir: Path,
    seeds: list[int],
) -> list[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    out_paths: list[Path] = []
    for job in jobs:
        sequences = []
        for (ch_id, seq), mode in zip(job["chains"], job["chain_msa_modes"]):
            if mode == "chimeric":
                wt_sha = seq_sha12(job["wt_host_seq"])
                ins_gap_len = int(job.get("msa_insert_len", job["tag_len"]))
                unpaired = build_chimeric_a3m(
                    wt_msas[wt_sha], job["prefix_len"], ins_gap_len, seq
                )
            elif mode == "single_seq":
                unpaired = ""
            else:
                raise ValueError(f"Unknown chain_msa_mode: {mode}")

            sequences.append({
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": unpaired,
                    "pairedMsa": "",
                    "templates": [],
                }
            })

        # Strict v2.2 anti-leakage + chimeric-A3M invariants
        for entry, mode in zip(sequences, job["chain_msa_modes"]):
            p = entry["protein"]
            assert p["templates"] == [], f"Template leakage in {job['job_id']}"
            assert p["pairedMsa"] == "", f"PairedMSA non-empty in {job['job_id']}"
            if mode == "single_seq":
                assert p["unpairedMsa"] == "", f"single_seq non-empty in {job['job_id']}"
            elif mode == "chimeric":
                lines = p["unpairedMsa"].splitlines()
                assert len(lines) >= 2 and lines[1] == p["sequence"], (
                    f"Row 0 chimeric A3M mismatch in {job['job_id']}"
                )

        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": seeds,
            "sequences": sequences,
        }
        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        out_paths.append(out_p)
    print(f"[Pilot-40 Assemble] Wrote {len(out_paths)} JSONs -> {assembled_dir}", flush=True)
    return out_paths


def is_job_complete(pred_dir: Path, job_id: str, expected_samples: int) -> bool:
    job_out = pred_dir / job_id
    if not job_out.exists():
        return False
    sdirs = find_sample_dirs(job_out)
    if len(sdirs) < expected_samples:
        return False
    for _, sdir in sdirs[:expected_samples]:
        if not (
            pick_output_file(sdir, "summary_confidences.json")
            and pick_output_file(sdir, "confidences.json")
            and pick_output_file(sdir, "model.cif")
        ):
            return False
    return True


def run_pending_inference(
    jobs: list[dict[str, Any]],
    assembled_dir: Path,
    pending_dir: Path,
    pred_dir: Path,
    jax_cache_dir: Path,
    seeds: list[int],
    num_samples: int,
    gpu_device: int,
    skip_existing: bool = True,
    buckets: list[int] | tuple[int, ...] | str | None = None,
) -> tuple[int, int, float]:
    expected_samples = len(seeds) * num_samples
    if pending_dir.exists():
        shutil.rmtree(pending_dir)
    pending_dir.mkdir(parents=True, exist_ok=True)

    skipped = 0
    pending = 0
    for job in jobs:
        jid = job["job_id"]
        if skip_existing and is_job_complete(pred_dir, jid, expected_samples):
            skipped += 1
            continue
        src = assembled_dir / f"{jid}.json"
        dst = pending_dir / f"{jid}.json"
        shutil.copy2(src, dst)
        pending += 1

    print(
        f"[Pilot-40 Infer] total={len(jobs)} pending={pending} skipped_done={skipped}",
        flush=True,
    )
    elapsed = 0.0
    if pending > 0:
        elapsed = stage_a3_run_inference(
            pending_dir,
            pred_dir,
            jax_cache_dir,
            num_samples=num_samples,
            gpu_device=gpu_device,
            buckets=buckets,
        )
    return pending, skipped, elapsed


def _extract_chain_ca(chains_struct: dict[str, list[dict[str, Any]]], chain_id: str) -> np.ndarray:
    if chain_id not in chains_struct:
        return np.zeros((0, 3), dtype=float)
    return np.asarray(
        [res["atoms"]["CA"][0] for res in chains_struct[chain_id] if "CA" in res["atoms"]],
        dtype=float,
    )


def parse_pilot40_outputs(
    jobs: list[dict[str, Any]],
    pred_dir: Path,
    summary_tsv: Path,
) -> list[dict[str, Any]]:
    host_ref_cache: dict[str, tuple[str, np.ndarray]] = {}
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

            chains_struct = parse_mmcif_chains(cif_f)
            res_plddt_map = parse_cif_atom_plddt_by_residue(cif_f, cf)
            rg_map, ch_plddt_map = compute_core_rg_and_plddt(
                chains_struct, res_plddt_map, plddt_thresh=70.0
            )
            catcher_ch = job["catcher_chain"]
            catcher_plddt = ch_plddt_map.get(catcher_ch, float("nan"))
            rg_core_a = rg_map.get("A", float("nan"))
            rg_core_b = rg_map.get("B", float("nan"))

            af3_catcher_ca = _extract_chain_ca(chains_struct, catcher_ch)
            catcher_ca_rmsd = kabsch_ca_rmsd(af3_catcher_ca, job["design_ca"])

            bsa_total, hyd_bsa = (
                compute_two_chain_bsa(chains_struct)
                if len(chains_uniq) >= 2
                else (float("nan"), float("nan"))
            )

            triad = (
                compute_strict_triad_metrics(chains_struct, job["lys"], job["asx"], job["glu"])
                if job["lys"] is not None
                else {
                    "triad_valid": False,
                    "d_lys_asx_A": float("nan"),
                    "d_glu_lys_A": float("nan"),
                    "d_glu_asx_A": float("nan"),
                    "glu_reach_min_A": float("nan"),
                    "glu_reach_max_A": float("nan"),
                    "burgi_dunitz_deg": float("nan"),
                    "n_cat_lt5A": 0,
                }
            )

            host_rmsd = float("nan")
            heavy_clashes = -1
            if job["host"] is not None and job["insert_range"] is not None:
                host_rmsd, heavy_clashes = compute_flank_aligned_host_metrics(
                    chains_struct,
                    job["host"],
                    job["host_chain"],
                    catcher_ch,
                    job["insert_range"],
                    host_ref_cache,
                )

            rows.append({
                "design_idx": job["design_idx"],
                "design_id": job["design_id"],
                "arm": job["arm"],
                "track": job["track"],
                "selection_tier": job["selection_tier"],
                "chemistry": job["chemistry"],
                "eval_mode": job["eval_mode"],
                "msa_mode": job["msa_mode"],
                "job_id": jid,
                "sample": sample_label,
                "catcher_len": job["catcher_len"],
                "tag_len": job["tag_len"],
                "design_d_nz_cg_A": job["design_d_nz_cg_A"],
                "ptm": ptm,
                "iptm": iptm,
                "ipsae": ipsae,
                "ranking_score": ranking_score,
                "fraction_disordered": frac_dis,
                "has_clash": int(has_clash),
                "mean_plddt": mean_plddt,
                "catcher_plddt": catcher_plddt,
                "catcher_ca_rmsd_A": catcher_ca_rmsd,
                "min_pae_inter": min_pae_inter,
                "triad_valid": int(triad["triad_valid"]),
                "d_lys_asx_A": triad["d_lys_asx_A"],
                "d_glu_lys_A": triad["d_glu_lys_A"],
                "d_glu_asx_A": triad["d_glu_asx_A"],
                "glu_reach_min_A": triad["glu_reach_min_A"],
                "glu_reach_max_A": triad["glu_reach_max_A"],
                "burgi_dunitz_deg": triad["burgi_dunitz_deg"],
                "n_cat_lt5A": triad["n_cat_lt5A"],
                "host_core_rmsd_A": host_rmsd,
                "heavy_clashes_lt2p2A": heavy_clashes,
                "bsa_total_A2": bsa_total,
                "interchain_hyd_bsa_A2": hyd_bsa,
                "rg_core_A": rg_core_a,
                "rg_core_B": rg_core_b,
                "rg_ratio_core": float("nan"),
                "cif_path": str(cif_f),
            })

    # Per-design pure 1seq/1seq Rg_ratio_core for apo2x
    apo1x_rg: dict[str, tuple[float, float]] = {}
    for r in rows:
        if r["eval_mode"] == "apo1x":
            did = r["design_id"]
            if did not in apo1x_rg or r["ranking_score"] > apo1x_rg[did][1]:
                apo1x_rg[did] = (r["rg_core_A"], r["ranking_score"])

    for r in rows:
        if r["eval_mode"] == "apo2x":
            denom_pair = apo1x_rg.get(r["design_id"])
            denom = denom_pair[0] if denom_pair is not None else float("nan")
            num = max(r["rg_core_A"], r["rg_core_B"])
            if math.isfinite(denom) and denom > 0 and math.isfinite(num):
                r["rg_ratio_core"] = num / denom

    if rows:
        cols = list(rows[0].keys())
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


def verify_dry_test_rows(rows: list[dict[str, Any]], assembled_dir: Path, jobs: list[dict[str, Any]]) -> dict[str, Any]:
    assert len(rows) == 25, f"Expected 25 dry-test rows (5 modes x 5 samples), got {len(rows)}"
    for job in jobs:
        j_path = assembled_dir / f"{job['job_id']}.json"
        payload = json.loads(j_path.read_text())
        for seq_entry, mode in zip(payload["sequences"], job["chain_msa_modes"]):
            p = seq_entry["protein"]
            assert p["templates"] == [], f"templates != [] in {job['job_id']}"
            assert p["pairedMsa"] == "", f"pairedMsa != '' in {job['job_id']}"
            if mode == "chimeric":
                lines = p["unpairedMsa"].splitlines()
                assert lines[1] == p["sequence"], f"Chimeric row 0 mismatch in {job['job_id']}"

    finite_always = ("ptm", "ranking_score", "mean_plddt", "catcher_plddt", "catcher_ca_rmsd_A", "rg_core_A")
    for r in rows:
        for col in finite_always:
            assert math.isfinite(r[col]), f"NaN in {col} for {r['job_id']} {r['sample']}"
        if r["eval_mode"] in ("holo", "loop_halo", "loop_gfp"):
            assert r["triad_valid"] == 1, f"triad_valid != 1 for {r['job_id']} {r['sample']}"
            for col in ("d_lys_asx_A", "d_glu_lys_A", "d_glu_asx_A", "bsa_total_A2"):
                assert math.isfinite(r[col]), f"NaN in {col} for {r['job_id']} {r['sample']}"
        if r["eval_mode"] in ("loop_halo", "loop_gfp"):
            assert math.isfinite(r["host_core_rmsd_A"]), f"NaN host_core_rmsd_A for {r['job_id']}"
            assert r["host_core_rmsd_A"] < 2.0, (
                f"host_core_rmsd_A >= 2.0 A ({r['host_core_rmsd_A']}) for {r['job_id']} {r['sample']}"
            )
        if r["eval_mode"] == "apo2x":
            assert math.isfinite(r["rg_ratio_core"]), f"NaN rg_ratio_core for {r['job_id']} {r['sample']}"

    by_mode: dict[str, dict[str, Any]] = {}
    for mode in ("holo", "apo1x", "apo2x", "loop_halo", "loop_gfp"):
        m_rows = [r for r in rows if r["eval_mode"] == mode]
        best = max(m_rows, key=lambda r: r["ranking_score"])
        by_mode[mode] = {
            "n_samples": len(m_rows),
            "n_triad_valid": sum(r["triad_valid"] for r in m_rows),
            "best_sample": best["sample"],
            "ptm": round(best["ptm"], 4),
            "iptm": round(best["iptm"], 4),
            "ipsae": round(best["ipsae"], 4),
            "ranking_score": round(best["ranking_score"], 4),
            "catcher_plddt": round(best["catcher_plddt"], 2),
            "catcher_ca_rmsd_A": round(best["catcher_ca_rmsd_A"], 3),
            "d_lys_asx_A": round(best["d_lys_asx_A"], 3) if math.isfinite(best["d_lys_asx_A"]) else None,
            "glu_reach_min_A": round(best["glu_reach_min_A"], 3) if math.isfinite(best["glu_reach_min_A"]) else None,
            "host_core_rmsd_A": round(best["host_core_rmsd_A"], 3) if math.isfinite(best["host_core_rmsd_A"]) else None,
            "heavy_clashes_lt2p2A": best["heavy_clashes_lt2p2A"],
            "bsa_total_A2": round(best["bsa_total_A2"], 1) if math.isfinite(best["bsa_total_A2"]) else None,
            "rg_ratio_core": round(best["rg_ratio_core"], 4) if math.isfinite(best["rg_ratio_core"]) else None,
        }
    return {"status": "PASS", "design_id": rows[0]["design_id"], "modes": by_mode}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--top-tsv", type=Path, default=DEFAULT_TOP_TSV)
    ap.add_argument("--specs-dir", type=Path, default=DEFAULT_SPECS_DIR)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--msa-root", type=Path, default=DEFAULT_MSA_CACHE)
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    ap.add_argument("--summary-tsv", type=Path, default=None)
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--seeds", type=int, nargs="+", default=[101])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--stage", choices=["all", "msa", "assemble", "infer", "parse"], default="all")
    ap.add_argument("--design-limit", type=int, default=None)
    ap.add_argument("--no-skip-existing", action="store_true")
    ap.add_argument("--dry-test", action="store_true", help="Run Design #1 (5 jobs) on GPU and assert all checks.")
    ap.add_argument("--plan-only", action="store_true")
    args = ap.parse_args()

    limit = 1 if args.dry_test else args.design_limit
    designs = load_pilot40_designs(args.top_tsv, args.specs_dir, design_limit=limit)
    jobs = build_pilot40_jobs(designs)

    if args.plan_only:
        print(f"Planned {len(jobs)} Pilot-40 AF3 jobs ({len(designs)} designs x 5 modes):")
        for i, j in enumerate(jobs[:15], 1):
            lens = "+".join(str(len(s)) for _, s in j["chains"])
            print(f"  {i:3d}. {j['job_id']} | {j['eval_mode']} | {j['msa_mode']} | len={lens}")
        if len(jobs) > 15:
            print(f"  ... ({len(jobs) - 15} more)")
        return 0

    args.out_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = args.out_root / "assembled_jsons"
    pending_dir = args.out_root / "pending_jsons"
    pred_dir = args.out_root / "preds"
    summary_tsv = args.summary_tsv or (
        args.out_root / ("summary_drytest_pilot40_af3.tsv" if args.dry_test else "summary_pilot40_af3.tsv")
    )

    if args.stage in ("all", "msa", "assemble"):
        wt_msas = prepare_wt_host_msas(jobs, args.msa_root, jackhmmer_cpus=args.jackhmmer_cpus)
    else:
        wt_msas = {}

    if args.stage in ("all", "assemble"):
        assemble_pilot40_jsons(jobs, wt_msas, assembled_dir, seeds=args.seeds)

    if args.stage in ("all", "infer"):
        run_pending_inference(
            jobs,
            assembled_dir,
            pending_dir,
            pred_dir,
            args.jax_cache_dir,
            seeds=args.seeds,
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=not args.no_skip_existing,
        )

    if args.stage in ("all", "parse"):
        rows = parse_pilot40_outputs(jobs, pred_dir, summary_tsv)
        expected = len(jobs) * len(args.seeds) * args.num_samples
        print(f"[Pilot-40] Parsed {len(rows)}/{expected} rows -> {summary_tsv}", flush=True)
        if args.dry_test:
            report = verify_dry_test_rows(rows, assembled_dir, jobs)
            dry_json = args.out_root / "drytest_pilot40_af3.json"
            dry_json.write_text(json.dumps(report, indent=2) + "\n")
            print(json.dumps(report, indent=2), flush=True)
            return 0
        if len(rows) >= expected:
            done_m = args.out_root / ".done_pilot40_af3"
            done_m.write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} rows={len(rows)} jobs={len(jobs)}\n"
            )
            print(f"[Pilot-40] Wrote {done_m}", flush=True)
        else:
            raise RuntimeError(f"Incomplete Pilot-40 rows: {len(rows)} < {expected}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
