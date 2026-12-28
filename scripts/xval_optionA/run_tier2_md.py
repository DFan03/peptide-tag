#!/usr/bin/env python3
"""
Tier 2 Unified N=22 Replicate MD Runner (Track 2A TI/Untethered + Track 2B Apo 310K/350K).

Wraps `run_cloud_md_r2.run_system` with:
  - Controls manifest (`controls_v3_unified.json`) & exact AF3 best-model selector (ipSAE + min d_nz_cg tie-break)
  - All 5 Neon bug fixes (`ctl_spy003_e77q` GLN, `ctl_spy001_e77d` ASH, `NO_ELECTROPHILE`, `d_nz_cg_t0 > 6.5 A`, deterministic vel_seed + _rep{r})
  - Disjoint multi-GPU shard manifest generator (`cloud:0`, `cloud:1`, `work:0`, `colab1`) reusing completed R2 runs
"""

from __future__ import annotations

import argparse
import csv
import inspect
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

DEFAULT_CONTROLS_JSON = REPO_ROOT / "scripts" / "controls_v3" / "controls_v3_unified.json"

AF3_DIR_MAP: dict[str, tuple[str, str]] = {
    "ctl_lemon": ("af3_holo_lemon", "af3_apo_lemon"),
    "ctl_spy003": ("af3_holo_spy003", "af3_apo_spy003"),
    "ctl_spy002": ("af3_holo_spy002", "af3_apo_spy002"),
    "ctl_spy001": ("af3_holo_spy001", "af3_apo_spy001"),
    "ctl_spy001_dN1dC2": ("af3_holo_spy001_dN1dC2", "af3_apo_spy001_dN1dC2"),
    "ctl_dog": ("af3_holo_dog", "af3_apo_dog"),
    "ctl_snoop": ("af3_holo_snoop", "af3_apo_snoop"),
    "ctl_snoopjr_snoopc": ("af3_holo_snoopjr_snoopc", "af3_apo_snoop"),
    "ctl_sdy_dang_short": ("af3_holo_sdy_dC6", "af3_apo_sdy_dC6"),
    "ctl_dog_r2c": ("af3_holo_dog_r2c", "af3_apo_r2"),
    "ctl_sdy_wt_short": ("af3_holo_sdy_wt_short", "af3_apo_sdy_wt_short"),
    "ctl_sdy_dang_long": ("af3_holo_sdy_long", "af3_apo_sdy_long"),
    "ctl_spy001_sdytag": ("af3_holo_spy001_sdytag", "af3_apo_spy001"),
    "ctl_spy001_e77d": ("af3_holo_spy001_e77d", "af3_apo_spy001_e77d"),
    "ctl_spy003_e77q": ("af3_holo_spy003_e77q", "af3_apo_spy003_e77q"),
    "ctl_spy001_f75v_f92a_i3y": ("af3_holo_spy001_f75v_f92a_i3y", "af3_apo_spy001_f75v_f92a"),
    "ctl_dnipb2_split": ("af3_holo_dnipb2", "af3_apo_dnipb2"),
    "ctl_dnipb1_split": ("af3_holo_dnipb1", "af3_apo_dnipb1"),
    "ctl_lemon_dead": ("af3_holo_lemon_dead", "af3_apo_lemon"),
    "ctl_r2": ("af3_holo_r2", "af3_apo_r2"),
    "ctl_3kptN": ("af3_holo_3kptN", "af3_apo_3kptN"),
    "ctl_snoopjr_dogc_nonreactive": ("af3_holo_snoopjr_dogc_bad", "af3_apo_dog"),
    "ctl_3phs": ("af3_holo_3phs", "af3_apo_3phs"),
}

# Reused completed R2 trajectories on cloud (never duplicate these!)
REUSED_CAT_RUNS = {
    ("ctl_spy001", 1): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_4mli_4h_rep1",
    ("ctl_spy001", 2): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_4mli_4h_rep2",
    ("ctl_dog", 1): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_dog_5h_rep1",
    ("ctl_dog", 2): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_dog_5h_rep2",
    ("ctl_snoop", 1): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_snoop_5h_rep1",
    ("ctl_snoop", 2): "<DATA_ROOT>/peptide_tag/r2_md/gpu1_mc_ti/ti_snoop_5h_rep2",
}

REUSED_APO_MAP = {
    "ctl_spy001_dN1dC2": "spy001_dN1dC2_apo",
    "ctl_dog": "dog_apo",
    "ctl_r2": "r2_apo",
    "ctl_snoop": "snoop_apo",
    "ctl_sdy_dang_short": "sdy_dC6_apo",
    "ctl_sdy_dang_long": "sdy_long_apo",
    "ctl_3kptN": "3kptN_apo",
}


def load_controls(controls_json: Path = DEFAULT_CONTROLS_JSON) -> dict[str, dict[str, Any]]:
    raw = json.loads(controls_json.read_text(encoding="utf-8"))
    return {x["control_id"]: x for x in raw}


def _d0_dunbrack(n_res: int) -> float:
    return 1.24 * (max(27, n_res) - 15) ** (1.0 / 3.0) - 1.8


def _compute_ipsae_from_conf(conf_path: Path, pae_cutoff: float = 10.0) -> float:
    if not conf_path.exists():
        return 0.0
    data = json.loads(conf_path.read_text(encoding="utf-8"))
    pae = np.asarray(data.get("pae", []), dtype=np.float64)
    cids = data.get("token_chain_ids", [])
    if pae.size == 0 or not cids:
        return 0.0
    c_arr = np.asarray(cids)
    a_mask = c_arr == "A"
    b_mask = c_arr == "B"
    if not np.any(a_mask) or not np.any(b_mask):
        return 0.0

    def _dir_ipsae(src_m: np.ndarray, dst_m: np.ndarray) -> float:
        sub = pae[np.ix_(src_m, dst_m)]
        valid = sub < pae_cutoff
        n_eff = np.sum(valid, axis=1)
        best = 0.0
        for i in range(sub.shape[0]):
            if n_eff[i] <= 0:
                continue
            d0 = max(1.0, _d0_dunbrack(int(n_eff[i])))
            p_ij = 1.0 / (1.0 + (sub[i, valid[i]] / d0) ** 2)
            best = max(best, float(np.mean(p_ij)))
        return best

    return max(_dir_ipsae(a_mask, b_mask), _dir_ipsae(b_mask, a_mask))


def _measure_d_nz_cg_cif(cif_path: Path, entry: dict[str, Any]) -> float:
    """Fast dependency-free mmCIF parser for (Lys:NZ, Asx:CG) distance."""
    lys_ch = "A" if entry["lys_chain"] == "catcher" else "B"
    asx_ch = "A" if entry["asx_chain"] == "catcher" else "B"
    lys_seq = str(entry["lys_idx"])
    asx_seq = str(entry["asx_idx"])
    p_nz = None
    p_cg = None
    col_map: dict[str, int] = {}
    in_atom = False
    for raw in cif_path.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if s == "loop_":
            col_map = {}
            in_atom = False
            continue
        if s.startswith("_atom_site."):
            col_map[s] = len(col_map)
            in_atom = True
            continue
        if in_atom and (not s or s.startswith("#") or s.startswith("_")):
            if p_nz is not None and p_cg is not None:
                break
            in_atom = False
            continue
        if in_atom and (s.startswith("ATOM") or s.startswith("HETATM")):
            parts = s.split()
            ch = parts[col_map.get("_atom_site.auth_asym_id", col_map.get("_atom_site.label_asym_id", 6))]
            seq = parts[col_map.get("_atom_site.auth_seq_id", col_map.get("_atom_site.label_seq_id", 8))]
            aname = parts[col_map.get("_atom_site.label_atom_id", 3)].strip('"')
            if ch == lys_ch and seq == lys_seq and aname == "NZ":
                p_nz = np.array([
                    float(parts[col_map["_atom_site.Cartn_x"]]),
                    float(parts[col_map["_atom_site.Cartn_y"]]),
                    float(parts[col_map["_atom_site.Cartn_z"]]),
                ], dtype=np.float64)
            elif ch == asx_ch and seq == asx_seq and aname == "CG":
                p_cg = np.array([
                    float(parts[col_map["_atom_site.Cartn_x"]]),
                    float(parts[col_map["_atom_site.Cartn_y"]]),
                    float(parts[col_map["_atom_site.Cartn_z"]]),
                ], dtype=np.float64)
    if p_nz is None or p_cg is None:
        return 99.0
    return float(np.linalg.norm(p_nz - p_cg))


def select_best_cif(
    control_id: str,
    kind: str,
    entry: dict[str, Any],
    af3_roots: list[Path],
    inputs_dir: Path | None = None,
) -> Path:
    holo_dir_name, apo_dir_name = AF3_DIR_MAP[control_id]
    target_name = holo_dir_name if kind == "holo" else apo_dir_name

    # 1. Check pre-staged flat CIF in inputs_dir first only after checking live AF3 dirs
    cifs_found: list[Path] = []
    for root in af3_roots:
        pred_dir = root / target_name
        if not pred_dir.exists():
            continue
        seed_cifs = sorted(pred_dir.glob("seed-*/*_model.cif"))
        if seed_cifs:
            cifs_found.extend(seed_cifs)
            break
        top_cif = pred_dir / f"{target_name}_model.cif"
        if top_cif.exists():
            cifs_found.append(top_cif)
            break

    if not cifs_found and inputs_dir is not None:
        flat = inputs_dir / f"{target_name}_best.cif"
        if flat.exists():
            return flat
        flat2 = inputs_dir / f"{control_id}_{kind}_best.cif"
        if flat2.exists():
            return flat2

    if not cifs_found:
        raise FileNotFoundError(
            f"No AF3 CIF found for {control_id} ({kind}, dir={target_name}) in {af3_roots} or {inputs_dir}"
        )

    if kind == "apo":
        best_score = (-1.0, -1.0)
        best_cif = cifs_found[0]
        for c in cifs_found:
            sc_p = c.with_name(c.name.replace("_model.cif", "_summary_confidences.json"))
            sc = json.loads(sc_p.read_text()) if sc_p.exists() else {}
            score = (float(sc.get("ptm", 0.0)), float(sc.get("ranking_score", 0.0)))
            if score > best_score:
                best_score = score
                best_cif = c
        return best_cif

    # Holo: highest ipSAE (with ipTM/ranking_score fallback) and minimum d_nz_cg tie-break
    best_key = (-1.0, -1.0, -99.0)
    best_cif = cifs_found[0]
    for c in cifs_found:
        conf_p = c.with_name(c.name.replace("_model.cif", "_confidences.json"))
        sc_p = c.with_name(c.name.replace("_model.cif", "_summary_confidences.json"))
        ipsae = _compute_ipsae_from_conf(conf_p)
        sc = json.loads(sc_p.read_text()) if sc_p.exists() else {}
        iptm = float(sc.get("iptm", sc.get("ranking_score", 0.0)))
        d_nz_cg = _measure_d_nz_cg_cif(c, entry)
        key = (round(ipsae, 4), round(iptm, 4), -d_nz_cg)
        if key > best_key:
            best_key = key
            best_cif = c
    return best_cif


def build_tier2_spec(
    control_id: str,
    kind: str,
    entry: dict[str, Any],
    cif_path: Path | None,
    *,
    source_override: str | None = None,
    mutations_by_chain: dict[str, list[str]] | None = None,
) -> tuple[str, dict[str, Any]]:
    lys_loc = ("A" if entry["lys_chain"] == "catcher" else "B", str(entry["lys_idx"]))
    glu_loc = ("A" if entry["glu_chain"] == "catcher" else "B", str(entry["glu_idx"]))
    asx_loc = ("A" if entry["asx_chain"] == "catcher" else "B", str(entry["asx_idx"]))

    src = source_override if source_override is not None else f"CIF_{cif_path}"
    if kind == "cat":
        sys_name = f"t2_{control_id}_cat"
        ti_chem = entry["ti_chem"]
        if ti_chem == "NO_ELECTROPHILE":
            spec = {
                "mode": "b1_holo",
                "chemistry": "NO_ELECTROPHILE",
                "no_electrophile": True,
                "variant": "HOLO_NO_ELECTROPHILE",
                "source": src,
                "default_ns": 5.0,
                "default_temp_K": 300.0,
                "lys": lys_loc,
                "asx": None,
                "glu": glu_loc,
                "glu_var": None,
                "always_rep_tag": True,
            }
        else:
            var = "TI_ASN" if ti_chem == "TI_ASN_5H" else "TI_ASP_4H"
            chem = "Lys-Asn" if ti_chem == "TI_ASN_5H" else "Lys-Asp"
            spec = {
                "mode": "b2_ti",
                "chemistry": chem,
                "variant": var,
                "source": src,
                "default_ns": 5.0,
                "default_temp_K": 300.0,
                "lys": lys_loc,
                "asx": asx_loc,
                "glu": glu_loc,
                "glu_var": entry["glu_var"],
                "docking_fail_thresh_A": 6.5,
                "always_rep_tag": True,
            }
    elif kind == "apo":
        sys_name = f"t2_{control_id}_apo"
        spec = {
            "mode": "b1_apo",
            "chemistry": "apo_Lys-Asn" if entry["lys_chain"] == "tag" else "apo",
            "variant": "APO_SNOOP" if entry["lys_chain"] == "tag" else "APO",
            "source": src,
            "default_ns": 5.0,
            "default_temp_K": 310.0,
            "lys": lys_loc if entry["lys_chain"] == "catcher" else None,
            "asx": asx_loc if entry["asx_chain"] == "catcher" else None,
            "glu": glu_loc if entry["glu_chain"] == "catcher" else None,
            "glu_var": None,
            "always_rep_tag": True,
        }
    else:
        raise ValueError(f"Unknown kind={kind}")

    if mutations_by_chain:
        spec["mutations_by_chain"] = mutations_by_chain
    return sys_name, spec


def run_single_tier2_task(
    *,
    control_id: str,
    kind: str,
    replicate: int,
    temp_k: float,
    outdir: Path,
    pdb_cache: Path,
    params_dir: Path,
    controls_json: Path,
    af3_roots: list[Path],
    inputs_dir: Path | None,
    input_cif: Path | None = None,
    gpu_index: int = 0,
    duration_ns: float = 5.0,
    dt_fs: float | None = None,
    eq_dt_fs: float | None = None,
    dry_test: bool = False,
    dry_steps: int | None = None,
    platform_name: str = "CUDA",
    cpu_threads: int = 2,
    box_shape: str = "cube",
    hmr_amu: float | None = None,
    eq_preset: str = "standard",
    direct_step: bool = False,
) -> dict[str, Any]:
    from run_cloud_md_r2 import run_system

    controls = load_controls(controls_json)
    entry = controls[control_id]
    if input_cif is not None:
        cif_path = input_cif
    else:
        cif_kind = "holo" if kind == "cat" else "apo"
        cif_path = select_best_cif(control_id, cif_kind, entry, af3_roots, inputs_dir)

    sys_name, spec = build_tier2_spec(control_id, kind, entry, cif_path)
    call_kwargs: dict[str, Any] = dict(
        sys_name=sys_name,
        outdir=outdir,
        pdb_cache=pdb_cache,
        model_roots=[],
        params_dir=params_dir,
        gpu_index=gpu_index,
        replicate=replicate,
        duration_ns=duration_ns,
        temp_k=temp_k,
        dt_fs=dt_fs,
        eq_dt_fs=eq_dt_fs,
        dry_test=dry_test,
        dry_steps=dry_steps,
        platform_name=platform_name,
        cpu_threads=cpu_threads,
        force_rep_tag=True,
        spec_override=spec,
    )
    accepted = inspect.signature(run_system).parameters
    for opt_k, opt_v in (
        ("box_shape", box_shape),
        ("hmr_amu", hmr_amu),
        ("eq_preset", eq_preset),
        ("direct_step", direct_step),
    ):
        if opt_k in accepted:
            call_kwargs[opt_k] = opt_v
    return run_system(**call_kwargs)


def build_disjoint_shards(controls_json: Path, out_dir: Path) -> dict[str, Path]:
    """Generate the 4 strictly disjoint Tier 2 GPU shard manifests matching Spec §3.3 + Tail."""
    controls = load_controls(controls_json)
    assert len(controls) == 22

    def _cat(cid: str, rep: int, phase: str = "core") -> dict[str, Any]:
        return {"control_id": cid, "kind": "cat", "replicate": rep, "temp_k": 300.0, "duration_ns": 5.0, "phase": phase}

    def _apo(cid: str, temp_k: float, rep: int, phase: str = "core") -> dict[str, Any]:
        return {"control_id": cid, "kind": "apo", "replicate": rep, "temp_k": float(temp_k), "duration_ns": 5.0, "phase": phase}

    # Shard B: cloud:1 (starts immediately using existing r2_af3 CIFs)
    shard_cloud1 = [
        _cat("ctl_spy001_dN1dC2", 1), _cat("ctl_spy001_dN1dC2", 2), _cat("ctl_spy001_dN1dC2", 3),
        _cat("ctl_spy001_f75v_f92a_i3y", 1), _cat("ctl_spy001_f75v_f92a_i3y", 2), _cat("ctl_spy001_f75v_f92a_i3y", 3),
        _cat("ctl_spy001_sdytag", 1), _cat("ctl_spy001_sdytag", 2), _cat("ctl_spy001_sdytag", 3),
        _cat("ctl_sdy_dang_short", 1), _cat("ctl_sdy_dang_short", 2), _cat("ctl_sdy_dang_short", 3),
        _cat("ctl_dog", 3),
        _cat("ctl_snoop", 3),
        _cat("ctl_lemon_dead", 1), _cat("ctl_lemon_dead", 2), _cat("ctl_lemon_dead", 3),
        _cat("ctl_snoopjr_dogc_nonreactive", 1), _cat("ctl_snoopjr_dogc_nonreactive", 2), _cat("ctl_snoopjr_dogc_nonreactive", 3),
        # Tail Apo on cloud:1 (22 trajs)
        *[_apo(cid, tk, r, "tail") for cid in ("ctl_spy001_dN1dC2", "ctl_dog", "ctl_sdy_dang_short", "ctl_sdy_dang_long") for tk in (310.0, 350.0) for r in (2, 3)],
        *[_apo("ctl_spy001", tk, r, "tail") for tk in (310.0, 350.0) for r in (1, 2, 3)],
    ]

    # Shard A: cloud:0 (runs immediately after Tier 1 Chai-1 finishes; puts ctl_spy003_e77q after initial core so Tier 1 AF3 has synced)
    shard_cloud0 = [
        _cat("ctl_spy003", 1), _cat("ctl_spy003", 2), _cat("ctl_spy003", 3),
        _cat("ctl_spy001_e77d", 1), _cat("ctl_spy001_e77d", 2), _cat("ctl_spy001_e77d", 3),
        _cat("ctl_lemon", 1), _cat("ctl_lemon", 2), _cat("ctl_lemon", 3),
        *[_apo("ctl_spy003", tk, r) for tk in (310.0, 350.0) for r in (1, 2, 3)],
        *[_apo("ctl_lemon", 310.0, r) for r in (1, 2, 3)],
        # Late core (needs Tier 1 AF3 af3_holo_spy003_e77q)
        _cat("ctl_spy003_e77q", 1, "late_tier1"), _cat("ctl_spy003_e77q", 2, "late_tier1"), _cat("ctl_spy003_e77q", 3, "late_tier1"),
        # Tail Apo on cloud:0 (20 trajs)
        *[_apo(cid, tk, r, "tail") for cid in ("ctl_r2", "ctl_snoop", "ctl_3kptN") for tk in (310.0, 350.0) for r in (2, 3)],
        *[_apo("ctl_lemon", 350.0, r, "tail") for r in (1, 2, 3)],
        *[_apo("ctl_spy001_e77d", 310.0, r, "tail_tier1") for r in (1, 2, 3)],
        _apo("ctl_spy001_f75v_f92a_i3y", 310.0, 1, "tail_tier1"),
        _apo("ctl_spy001_f75v_f92a_i3y", 310.0, 2, "tail_tier1"),
    ]

    # Shard C: work:0 (runs immediately after Tier 1 AF3 finishes)
    shard_work0 = [
        _cat("ctl_3phs", 1), _cat("ctl_3phs", 2), _cat("ctl_3phs", 3),
        _cat("ctl_3kptN", 1), _cat("ctl_3kptN", 2), _cat("ctl_3kptN", 3),
        _cat("ctl_sdy_wt_short", 1), _cat("ctl_sdy_wt_short", 2), _cat("ctl_sdy_wt_short", 3),
        _cat("ctl_spy001", 3),
        *[_apo("ctl_3phs", tk, r) for tk in (310.0, 350.0) for r in (1, 2, 3)],
        *[_apo("ctl_sdy_wt_short", 310.0, r) for r in (1, 2, 3)],
        # Tail Apo on work:0 (19 trajs)
        *[_apo("ctl_dnipb1_split", tk, r, "tail") for tk in (310.0, 350.0) for r in (1, 2, 3)],
        *[_apo("ctl_dnipb2_split", tk, r, "tail") for tk in (310.0, 350.0) for r in (1, 2, 3)],
        *[_apo("ctl_sdy_wt_short", 350.0, r, "tail") for r in (1, 2, 3)],
        _apo("ctl_spy001_f75v_f92a_i3y", 310.0, 3, "tail"),
        *[_apo("ctl_spy003_e77q", 310.0, r, "tail") for r in (1, 2, 3)],
    ]

    # Shard D: Colab [pt-md-1] (18 TI trajs)
    shard_colab1 = [
        _cat("ctl_sdy_dang_long", 1), _cat("ctl_sdy_dang_long", 2), _cat("ctl_sdy_dang_long", 3),
        _cat("ctl_snoopjr_snoopc", 1), _cat("ctl_snoopjr_snoopc", 2), _cat("ctl_snoopjr_snoopc", 3),
        _cat("ctl_dog_r2c", 1), _cat("ctl_dog_r2c", 2), _cat("ctl_dog_r2c", 3),
        _cat("ctl_r2", 1), _cat("ctl_r2", 2), _cat("ctl_r2", 3),
        _cat("ctl_dnipb1_split", 1), _cat("ctl_dnipb1_split", 2), _cat("ctl_dnipb1_split", 3),
        _cat("ctl_dnipb2_split", 1), _cat("ctl_dnipb2_split", 2), _cat("ctl_dnipb2_split", 3),
    ]

    shards = {
        "shard_cloud1": shard_cloud1,
        "shard_cloud0": shard_cloud0,
        "shard_work0": shard_work0,
        "shard_colab1": shard_colab1,
    }

    # Global disjointness & completeness check
    seen: dict[tuple[str, str, float, int], str] = {}
    for sname, tasks in shards.items():
        for t in tasks:
            key = (t["control_id"], t["kind"], float(t["temp_k"]), int(t["replicate"]))
            assert key not in seen, f"Duplicate task {key} in {sname} and {seen[key]}"
            if t["kind"] == "cat":
                assert (t["control_id"], int(t["replicate"])) not in REUSED_CAT_RUNS, f"Overlaps reused cat: {key}"
            else:
                if t["control_id"] in REUSED_APO_MAP and int(t["replicate"]) == 1:
                    raise AssertionError(f"Overlaps reused apo rep1: {key}")
            seen[key] = sname

    cat_keys = {k for k in seen if k[1] == "cat"}
    assert len(cat_keys) == 60, f"Expected 60 new cat tasks, got {len(cat_keys)}"
    apo_keys = {k for k in seen if k[1] == "apo"}
    assert len(apo_keys) == 79, f"Expected 79 new apo tasks, got {len(apo_keys)}"

    out_dir.mkdir(parents=True, exist_ok=True)
    written: dict[str, Path] = {}
    for sname, tasks in shards.items():
        p = out_dir / f"{sname}.json"
        p.write_text(json.dumps({"shard": sname, "n_tasks": len(tasks), "tasks": tasks}, indent=2) + "\n", encoding="utf-8")
        written[sname] = p
    return written


def _is_nan_crash(exc: Exception) -> bool:
    """Return True if an OpenMM integration error reflects a NaN/Inf coordinate blowup."""
    msg = str(exc)
    return ("Particle coordinate is NaN" in msg) or ("NaN/Inf" in msg)


def _cleanup_partial_run(outdir: Path, cid: str, kind: str, tk: float, rep: int) -> None:
    """Remove an incomplete task directory (without .done_*) before a dt=1.0 fs retry."""
    for run_dir in (
        outdir / f"t2_{cid}_{kind}_rep{rep}",
        outdir / f"t2_{cid}_{kind}_{int(round(tk))}K_rep{rep}",
    ):
        if run_dir.exists() and not any(run_dir.glob(".done_*")):
            shutil.rmtree(run_dir)


def _log_failed_task(
    outdir: Path,
    shard_name: str,
    cid: str,
    kind: str,
    tk: float,
    rep: int,
    dt_fs: float | None,
    eq_dt_fs: float | None,
    exc: Exception,
) -> Path:
    """Append a failed shard task row to <outdir>/failed_tasks.tsv and return the TSV path."""
    outdir.mkdir(parents=True, exist_ok=True)
    tsv_path = outdir / "failed_tasks.tsv"
    write_header = not tsv_path.exists() or tsv_path.stat().st_size == 0
    msg_clean = " ".join(str(exc).split())[:400]
    row = [
        time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        shard_name,
        cid,
        kind,
        f"{tk:.1f}",
        str(rep),
        "default" if dt_fs is None else str(dt_fs),
        "default" if eq_dt_fs is None else str(eq_dt_fs),
        type(exc).__name__,
        msg_clean,
    ]
    with open(tsv_path, "a", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        if write_header:
            writer.writerow([
                "timestamp_utc", "shard", "control_id", "kind", "temp_k",
                "replicate", "dt_fs", "eq_dt_fs", "error_type", "error_msg",
            ])
        writer.writerow(row)
    return tsv_path


def validate_shard_protocol(
    shard_name: str,
    tasks: list[dict[str, Any]],
    cli_dt_fs: float | None,
    cli_box_shape: str,
    *,
    allow_nonstandard_apo: bool = False,
) -> None:
    """Refuse non-standard apo timesteps/boxes or mixed cat+apo shards under <4.0 fs / non-cube."""
    if allow_nonstandard_apo:
        return
    kinds = {str(t.get("kind", "")) for t in tasks}
    if "cat" in kinds and "apo" in kinds:
        if (cli_dt_fs is not None and float(cli_dt_fs) < 4.0) or cli_box_shape != "cube":
            raise ValueError(
                f"PROTOCOL_ERROR: shard {shard_name} mixes 'cat' and 'apo' tasks with "
                f"cli dt_fs={cli_dt_fs} box_shape={cli_box_shape}; split cat and apo into separate shards."
            )
    for idx, t in enumerate(tasks, 1):
        if t.get("kind") != "apo":
            continue
        eff_dt = (
            float(t["dt_fs"])
            if t.get("dt_fs") is not None
            else (float(cli_dt_fs) if cli_dt_fs is not None else 4.0)
        )
        eff_box = str(t.get("box_shape") or cli_box_shape)
        if eff_dt < 4.0 or eff_box != "cube":
            raise ValueError(
                f"PROTOCOL_ERROR: shard {shard_name} task {idx} ({t.get('control_id')} apo) has non-standard "
                f"dt_fs={eff_dt} box_shape={eff_box} (expected dt_fs>=4.0, box_shape='cube')."
            )


def main() -> int:
    ap = argparse.ArgumentParser(description="Tier 2 Replicate MD Runner")
    ap.add_argument("--controls-json", type=Path, default=DEFAULT_CONTROLS_JSON)
    ap.add_argument("--build-shards", action="store_true")
    ap.add_argument("--shards-dir", type=Path, default=SCRIPT_DIR / "shards")
    ap.add_argument("--run-shard", type=Path, default=None)
    ap.add_argument("--control-id", type=str, default=None)
    ap.add_argument("--kind", choices=["cat", "apo"], default="cat")
    ap.add_argument("--replicate", type=int, default=1)
    ap.add_argument("--temp-k", type=float, default=None)
    ap.add_argument("--duration-ns", type=float, default=5.0)
    ap.add_argument("--dt-fs", type=float, default=None)
    ap.add_argument("--eq-dt-fs", type=float, default=None)
    ap.add_argument("--outdir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier2/runs"))
    ap.add_argument("--pdb-cache", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_md/pdb_cache"))
    ap.add_argument("--params-dir", type=Path, default=R2_CAL_DIR)
    ap.add_argument("--af3-roots", type=Path, nargs="*", default=[
        Path("<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds"),
        Path("<DATA_ROOT>/peptide_tag/r2_af3/preds"),
    ])
    ap.add_argument("--inputs-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier2/inputs"))
    ap.add_argument("--input-cif", type=Path, default=None)
    ap.add_argument("--gpu-index", type=int, default=0)
    ap.add_argument("--platform", type=str, default="CUDA", choices=["CUDA", "CPU"])
    ap.add_argument("--cpu-threads", type=int, default=2)
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--dry-steps", type=int, default=None)
    ap.add_argument("--skip-missing-tier1", action="store_true")
    ap.add_argument("--fail-fast", action="store_true", help="Abort shard on unrecovered task error (default: continue_on_error=True)")
    ap.add_argument("--box-shape", type=str, default="cube", choices=["cube", "dodecahedron"])
    ap.add_argument("--hmr", type=float, default=None, help="Hydrogen mass repartitioning in amu (e.g. 3.0)")
    ap.add_argument("--eq-preset", type=str, default="standard", choices=["standard", "fast233k"])
    ap.add_argument("--direct-step", action="store_true", help="Use direct integrator.step() and remove k_bb=0 restraint before production")
    ap.add_argument("--allow-nonstandard-apo", action="store_true", help="Override protocol guard for apo dt_fs < 4.0 or box_shape != cube")
    args = ap.parse_args()

    if args.platform == "CUDA" and args.gpu_index not in (0, 1):
        raise ValueError("HARD RULE: ONLY gpu_index 0 or 1 allowed (NEVER touch cloud:2 or cloud:3)!")

    if args.build_shards:
        res = build_disjoint_shards(args.controls_json, args.shards_dir)
        print(json.dumps({k: str(v) for k, v in res.items()}, indent=2))
        return 0

    if args.run_shard is not None:
        shard_data = json.loads(args.run_shard.read_text(encoding="utf-8"))
        shard_name = str(shard_data["shard"])
        continue_on_error = not args.fail_fast
        tasks = shard_data["tasks"]
        validate_shard_protocol(
            shard_name,
            tasks,
            args.dt_fs,
            args.box_shape,
            allow_nonstandard_apo=args.allow_nonstandard_apo,
        )
        for idx, t in enumerate(tasks, 1):
            cid = t["control_id"]
            kind = t["kind"]
            rep = int(t["replicate"])
            tk = float(t["temp_k"])
            dur = float(t.get("duration_ns", args.duration_ns))
            task_dt_fs = float(t["dt_fs"]) if t.get("dt_fs") is not None else args.dt_fs
            task_eq_dt_fs = float(t["eq_dt_fs"]) if t.get("eq_dt_fs") is not None else args.eq_dt_fs
            dt_tag = f" dt={task_dt_fs}fs" if task_dt_fs is not None else ""
            print(f"[SHARD {shard_name} {idx}/{len(tasks)}] {cid} {kind} {tk}K rep{rep}{dt_tag}", flush=True)
            task_kwargs = dict(
                control_id=cid,
                kind=kind,
                replicate=rep,
                temp_k=tk,
                outdir=args.outdir,
                pdb_cache=args.pdb_cache,
                params_dir=args.params_dir,
                controls_json=args.controls_json,
                af3_roots=args.af3_roots,
                inputs_dir=args.inputs_dir,
                gpu_index=args.gpu_index,
                duration_ns=dur,
                dry_test=args.dry_test,
                dry_steps=args.dry_steps,
                platform_name=args.platform,
                cpu_threads=args.cpu_threads,
                box_shape=args.box_shape,
                hmr_amu=args.hmr,
                eq_preset=args.eq_preset,
                direct_step=args.direct_step,
            )
            try:
                run_single_tier2_task(**task_kwargs, dt_fs=task_dt_fs, eq_dt_fs=task_eq_dt_fs)
            except FileNotFoundError as exc:
                if args.skip_missing_tier1:
                    print(f"[SKIP_MISSING_TIER1] {cid} {kind} rep{rep}: {exc}", flush=True)
                    continue
                if continue_on_error:
                    tsv_p = _log_failed_task(args.outdir, shard_name, cid, kind, tk, rep, task_dt_fs, task_eq_dt_fs, exc)
                    print(f"[TASK_FAILED_SKIP] {cid} {kind} {tk}K rep{rep} logged to {tsv_p}: {exc}", flush=True)
                    continue
                raise
            except Exception as exc:
                can_retry_smaller_dt = _is_nan_crash(exc) and (
                    task_dt_fs is None or float(task_dt_fs) > 1.0 or task_eq_dt_fs is None or float(task_eq_dt_fs) > 0.5
                )
                if can_retry_smaller_dt:
                    print(
                        f"[NAN_RETRY dt=1.0fs eq=0.5fs] {cid} {kind} {tk}K rep{rep}: {exc} "
                        "— cleaning partial output and retrying once at dt=1.0 fs (eq=0.5 fs)",
                        flush=True,
                    )
                    _cleanup_partial_run(args.outdir, cid, kind, tk, rep)
                    try:
                        run_single_tier2_task(**task_kwargs, dt_fs=1.0, eq_dt_fs=0.5)
                    except Exception as retry_exc:
                        if continue_on_error:
                            tsv_p = _log_failed_task(args.outdir, shard_name, cid, kind, tk, rep, 1.0, 0.5, retry_exc)
                            print(
                                f"[TASK_FAILED_SKIP] {cid} {kind} {tk}K rep{rep} failed after NaN retry "
                                f"— logged to {tsv_p}: {retry_exc}",
                                flush=True,
                            )
                            continue
                        raise
                elif continue_on_error:
                    tsv_p = _log_failed_task(args.outdir, shard_name, cid, kind, tk, rep, task_dt_fs, task_eq_dt_fs, exc)
                    print(
                        f"[TASK_FAILED_SKIP] {cid} {kind} {tk}K rep{rep} logged to {tsv_p}: {exc}",
                        flush=True,
                    )
                    continue
                else:
                    raise
        return 0

    if not args.control_id:
        raise ValueError("Provide --build-shards, --run-shard, or --control-id")

    if args.kind == "apo" and not args.allow_nonstandard_apo:
        if (args.dt_fs is not None and float(args.dt_fs) < 4.0) or args.box_shape != "cube":
            raise ValueError(
                f"PROTOCOL_ERROR: single-task apo ({args.control_id}) refuses non-standard "
                f"dt_fs={args.dt_fs} box_shape={args.box_shape} (expected dt_fs>=4.0, box_shape='cube')."
            )

    tk = args.temp_k if args.temp_k is not None else (300.0 if args.kind == "cat" else 310.0)
    run_single_tier2_task(
        control_id=args.control_id,
        kind=args.kind,
        replicate=args.replicate,
        temp_k=float(tk),
        outdir=args.outdir,
        pdb_cache=args.pdb_cache,
        params_dir=args.params_dir,
        controls_json=args.controls_json,
        af3_roots=args.af3_roots,
        inputs_dir=args.inputs_dir,
        input_cif=args.input_cif,
        gpu_index=args.gpu_index,
        duration_ns=args.duration_ns,
        dt_fs=args.dt_fs,
        eq_dt_fs=args.eq_dt_fs,
        dry_test=args.dry_test,
        dry_steps=args.dry_steps,
        platform_name=args.platform,
        cpu_threads=args.cpu_threads,
        box_shape=args.box_shape,
        hmr_amu=args.hmr,
        eq_preset=args.eq_preset,
        direct_step=args.direct_step,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
