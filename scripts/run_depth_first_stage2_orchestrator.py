#!/usr/bin/env python3
"""Event-driven depth-first Stage-2 orchestrator for peptide_tag v3.1.1 (Bug 6D fix).

State machine per tracked candidate in --manifest:
  1. If b1_rep1 DONE:
     Evaluate eval_stage2a_b1_holo_neut_v3() (v3.1.1):
       - PASS: auto-enqueue all 5 remaining legs (ti_2ns_rep1,2,3 + apo_pH74_310K + apo_pH74_350K),
         skipping any leg already DONE or RUNNING/PENDING (unless --ignore-existing-legs in --dry-run),
         using 00_fin_ prefix and priority_score (default 920; configurable per candidate/CLI).
       - Zone-2 (0.65 <= p_dnz < 0.80, fitcore <= 4.0, triad/wat4 OK): auto-enqueue b1_rep2,3 at priority 890.
       - Else: mark REJECTED_B1_1REP (0 ti/apo jobs emitted).
  2. If any b1_apo leg is DONE with freesasa_status != "OK" and canonical *_solvated.pdb + *.dcd exist on work:
     Auto-run compute_apo_freesasa_telemetry() (enforcing *_solvated.pdb guard) and atomically patch *_summary.json.
  3. When all 6 legs are DONE and both apo legs have freesasa_status == "OK":
     Auto-run score_stage2() (v3.1.1), stamp gates_version + gates_sha256,
     write finalists/{cid}_stage2_verdict.json, and promote order_lock_recommended == True
     into order_ready_candidates_v311.json.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import statistics
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
for _p in (str(SCRIPT_DIR), str(SCRIPT_DIR / "r2_calibration")):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from finalist_aa_dedup import annotate_aa_duplicates, extract_aa_pair
from score_v31_candidate import score_stage2
from v3_gates import (
    chem_key,
    eval_stage2a_b1_holo_neut_v3,
    eval_stage2b_ti_v3,
    eval_stage2c_apo_v3,
    get_gates_metadata,
    load_gates_v3,
    stamp_gates_metadata,
)

DEFAULT_QUEUE_ROOT = REPO_ROOT / "runs" / "colab_md_queue"
DEFAULT_WORK_INPUTS_SUB = "runs/colab_md_queue/inputs"


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{path.name}.", suffix=".tmp", dir=str(path.parent))
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as fh:
            json.dump(payload, fh, indent=2)
            fh.write("\n")
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(tmp_name, path)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)


def _finite_float(val: Any) -> float | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        fv = float(val)
    except (TypeError, ValueError):
        return None
    return fv if math.isfinite(fv) else None


def _pick_alias_num(sources: list[Mapping[str, Any]], keys: tuple[str, ...]) -> float | None:
    for src in sources:
        for k in keys:
            if k in src:
                fv = _finite_float(src.get(k))
                if fv is not None:
                    return fv
    return None


def _pick_alias_any(sources: list[Mapping[str, Any]], keys: tuple[str, ...]) -> Any:
    for src in sources:
        for k in keys:
            val = src.get(k)
            if val is not None and val != "":
                return val
    return None


def normalize_s1a_metrics(cand: Mapping[str, Any], *, chemistry: str = "KD") -> dict[str, Any]:
    """Normalize Stage-1A metric keys from manifest entries to canonical v3.1.1 names.

    Guards KD against low-root pKa_acid leakage by preferring explicit high-root keys.
    Does not overwrite a finite canonical value with an alias.
    """
    ck = chem_key(chemistry)
    primary = cand.get("stage1a_metrics")
    if not isinstance(primary, Mapping) or not primary:
        primary = cand.get("s1a_metrics") if isinstance(cand.get("s1a_metrics"), Mapping) else {}
    alt = cand.get("s1a_metrics") if isinstance(cand.get("s1a_metrics"), Mapping) else {}
    nested_vm = primary.get("verified_metrics_with_farep") if isinstance(primary, Mapping) else None
    sources: list[Mapping[str, Any]] = [primary]
    if isinstance(nested_vm, Mapping):
        sources.append(nested_vm)
    if alt and alt is not primary:
        sources.append(alt)

    out: dict[str, Any] = dict(primary)

    pka_keys = (
        ("pka_acid", "pk_acid", "pKa_dyad_high_med", "pKa_dyad_high", "pka_dyad_high_med", "pka_dyad_high")
        if ck == "KD"
        else ("pka_acid", "pk_acid", "pKa_acid_med", "pka_acid_med", "pKa_dyad_high_med", "pKa_dyad_high")
    )
    numeric_aliases: dict[str, tuple[str, ...]] = {
        "pI": ("pI", "pI_C", "pi"),
        "CamSol_min7": ("CamSol_min7", "camsol_min7"),
        "apo1x_ptm_mean": ("apo1x_ptm_mean", "apo1x_ptm_med", "s2_p0b_ptm_med", "p0b_ptm_med"),
        "holo_ipsae_mean": ("holo_ipsae_mean", "holo_ipsae"),
        "frac_cat_comp_15": ("frac_cat_comp_15",),
        "apo2x_ipsae_1s": ("apo2x_ipsae_1s", "apo2x_ipsae_best"),
        "apo2x_ipsae_3s_mean": ("apo2x_ipsae_3s_mean",),
        "apo2x_iptm_3s_mean": ("apo2x_iptm_3s_mean",),
        "ros_dG": ("ros_dG",),
        "ros_sc": ("ros_sc",),
        "pka_acid": pka_keys,
        "dpka": ("dpka", "dpka_deghost", "protoA_dpka_deghost", "dpka_deghost_med", "dpka_med"),
        "n_charged4_af3": ("n_charged4_af3",),
        "n_pol4_af3": ("n_pol4_af3",),
        "scr_ipsae_mean": ("scr_ipsae_mean", "scr_mean"),
        "max_shell1_farep": ("max_shell1_farep", "max_shell1_farep_mean", "max_shell1_farep_med"),
        "d_E_D_postrelax": ("d_E_D_postrelax", "d_E_D_postrelax_mean"),
        "p0b_pass_frac_v31": ("p0b_pass_frac_v31", "p0b_v31_frac", "p0b_pass_frac"),
        "protoA_dpka_deghost": ("protoA_dpka_deghost", "dpka_deghost", "dpka_deghost_med"),
        "protoA_W_EA_tot": ("protoA_W_EA_tot", "protoA_W_EA_tot_med", "W_EA_tot_med"),
        "exit_cone_deg": ("exit_cone_deg",),
    }
    for canon, aliases in numeric_aliases.items():
        if _finite_float(out.get(canon)) is None:
            fv = _pick_alias_num(sources, aliases)
            if fv is not None:
                out[canon] = fv

    if out.get("fto_ok") is None:
        fto_val = _pick_alias_any(sources, ("fto_ok",))
        if fto_val is not None:
            out["fto_ok"] = bool(fto_val)
    return out


def _read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def _leg_dirs(work_sync_dir: Path, name: str) -> dict[str, Path]:
    return {
        "b1_rep1": work_sync_dir / f"b1_holo_neut_{name}_rep1",
        "b1_rep2": work_sync_dir / f"b1_holo_neut_{name}_rep2",
        "b1_rep3": work_sync_dir / f"b1_holo_neut_{name}_rep3",
        "ti_rep1": work_sync_dir / f"{name}__ti_2ns_rep1",
        "ti_rep2": work_sync_dir / f"{name}__ti_2ns_rep2",
        "ti_rep3": work_sync_dir / f"{name}__ti_2ns_rep3",
        "apo_310": work_sync_dir / f"{name}_apo_pH74_310K",
        "apo_350": work_sync_dir / f"{name}_apo_pH74_350K",
    }


def _find_summary(leg_dir: Path) -> Path | None:
    if not leg_dir.is_dir():
        return None
    direct = leg_dir / f"{leg_dir.name}_summary.json"
    if direct.is_file() and direct.stat().st_size > 0:
        return direct
    matches = sorted(leg_dir.glob("*_summary.json"))
    for m in matches:
        if m.stat().st_size > 0:
            return m
    return None


_SOLVENT_ION_RES = frozenset({
    "HOH", "WAT", "TIP3", "TIP4", "OPC",
    "NA", "CL", "K", "MG", "CA", "ZN",
    "SOD", "CLA", "NA+", "CL-",
})


def count_protein_chains_in_pdb(pdb_path: Path) -> list[str]:
    """Return sorted unique non-solvent/ion chain IDs present in a PDB file."""
    chains: set[str] = set()
    with open(pdb_path, "r", encoding="utf-8", errors="ignore") as fh:
        for ln in fh:
            if not ln.startswith(("ATOM  ", "HETATM")):
                continue
            resname = ln[17:20].strip().upper()
            if resname in _SOLVENT_ION_RES:
                continue
            ch = ln[21].strip() or "?"
            chains.add(ch)
    return sorted(chains)


def validate_apo_monomer_dir(
    apo_dir: Path,
    *,
    summary: Mapping[str, Any] | None = None,
) -> tuple[bool, str, dict[str, Any]]:
    """Validate that a b1_apo run directory simulated strictly 1 protein chain (Chain A monomer).

    Checks stamped summary flags (`apo_monomer_verified`, `n_protein_chains_simulated`) when present
    and always verifies the underlying canonical `*_solvated.pdb` (or `*_clean.pdb` fallback) so
    valid legacy 1-chain runs remain backward-compatible while 2-chain holo-in-apo runs fail closed.
    """
    if not apo_dir.is_dir():
        return False, "APO_DIR_MISSING", {"apo_dir": str(apo_dir)}

    sum_p = _find_summary(apo_dir)
    if summary is None and sum_p is not None:
        try:
            summary = _read_json(sum_p)
        except Exception as exc:
            return False, "APO_SUMMARY_UNREADABLE", {"apo_dir": str(apo_dir), "error": str(exc)}

    if summary is not None:
        if summary.get("apo_monomer_verified") is False:
            return False, "INVALID_APO_HOLO_CONTAMINATED", {
                "apo_dir": str(apo_dir),
                "reason": "summary apo_monomer_verified is False",
            }
        n_sim = summary.get("n_protein_chains_simulated")
        if n_sim is not None:
            try:
                if int(n_sim) != 1:
                    return False, "INVALID_APO_HOLO_CONTAMINATED", {
                        "apo_dir": str(apo_dir),
                        "n_protein_chains_simulated": n_sim,
                        "reason": f"summary n_protein_chains_simulated={n_sim} != 1",
                    }
            except (TypeError, ValueError):
                return False, "INVALID_APO_HOLO_CONTAMINATED", {
                    "apo_dir": str(apo_dir),
                    "n_protein_chains_simulated": n_sim,
                    "reason": "non-integer n_protein_chains_simulated",
                }

    solvs = sorted(apo_dir.glob("*_solvated.pdb"))
    cleans = sorted(apo_dir.glob("*_clean.pdb"))
    pdb_path = solvs[0] if solvs else (cleans[0] if cleans else None)
    if pdb_path is None:
        return False, "APO_PDB_MISSING", {"apo_dir": str(apo_dir)}

    chains = count_protein_chains_in_pdb(pdb_path)
    details = {
        "apo_dir": str(apo_dir),
        "pdb_path": str(pdb_path),
        "protein_chains": chains,
        "n_protein_chains": len(chains),
    }
    if len(chains) == 0:
        return False, "APO_NO_PROTEIN_CHAINS", details
    if len(chains) >= 2:
        return False, "INVALID_APO_HOLO_CONTAMINATED", details
    if chains != ["A"]:
        return False, "INVALID_APO_HOLO_CONTAMINATED", {
            **details,
            "reason": f"expected single Chain A, found {chains}",
        }
    return True, "OK", details


def _is_leg_done(leg_dir: Path, *, is_apo: bool = False) -> bool:
    if _find_summary(leg_dir) is None:
        return False
    if is_apo or ("_apo_pH" in leg_dir.name):
        ok, _status, _det = validate_apo_monomer_dir(leg_dir)
        if not ok:
            return False
    return any(leg_dir.glob(".done_*")) or True


def _existing_queue_job_ids(queue_root: Path) -> set[str]:
    seen: set[str] = set()
    for sub in ("pending", "running", "done"):
        d = queue_root / sub
        if not d.is_dir():
            continue
        for jp in d.glob("*.json"):
            seen.add(jp.stem)
            try:
                rec = _read_json(jp)
                if rec.get("job_id"):
                    seen.add(str(rec["job_id"]))
            except Exception:
                pass
    return seen


def _make_job_spec(
    *,
    cand: Mapping[str, Any],
    leg_key: str,
    prefix: str,
    priority_score: int,
    queue_root: Path,
) -> dict[str, Any]:
    name = str(cand["name"])
    chem_raw = str(cand.get("chemistry", "Lys-Asp"))
    ck = chem_key(chem_raw)
    chemistry = "Lys-Asn" if ck == "KN" else "Lys-Asp"
    work_cif = str(cand["work_input_cif"])
    work_sync_dir = str(cand["work_sync_dir"])
    input_cif = str(cand.get("queue_input_cif") or (queue_root / "inputs" / name / Path(work_cif).name))
    lys = list(cand["lys"])
    glu = list(cand["glu"])
    asx = list(cand["asx"])
    stage_dir = queue_root / "stage"

    if leg_key.startswith("b1_rep"):
        rep = int(leg_key.replace("b1_rep", ""))
        variant = "HOLO_NEUT_ASN_5H" if ck == "KN" else "HOLO_NEUT_ASP_4H"
        jid = f"{prefix}{name}__b1_holo_neut_10ns_rep{rep}"
        return {
            "job_id": jid,
            "block": "depth_first_v311",
            "candidate": name,
            "job_type": "stage2_3_md",
            "md_mode": "b1_holo_neut",
            "priority": "high",
            "priority_score": int(priority_score),
            "sys_name": f"b1_holo_neut_{name}",
            "work_input_cif": work_cif,
            "input_cif": input_cif,
            "output_dir": str(stage_dir / f"{jid}_out"),
            "gpu_waterfall": ["G4", "A100", "L4"],
            "spec_override": {
                "mode": "b1_holo_neut",
                "chemistry": chemistry,
                "variant": variant,
                "default_ns": 10.0,
                "default_temp_K": 310.0,
                "lys": lys,
                "asx": asx,
                "glu": glu,
                "oxyanion_donor": None,
                "glu_var": "GLH",
                "max_t0_d_nz_cg_A": 4.5,
            },
            "replicate": rep,
            "temp_k": 310.0,
            "duration_ns": 10.0,
            "dt_fs": 2.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": None,
            "box_shape": "dodecahedron",
            "eq_preset": "standard",
            "direct_step": True,
            "ho_sigma_nm": 0.04,
            "max_retries": 3,
            "max_infra_attempts": 10,
            "work_sync_dir": work_sync_dir,
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": work_sync_dir,
            "claim_run_tag": f"b1_holo_neut_{name}_rep{rep}",
        }

    if leg_key.startswith("ti_rep"):
        rep = int(leg_key.replace("ti_rep", ""))
        variant = "TI_ASN" if ck == "KN" else "TI_ASP_4H"
        jid = f"{prefix}{name}__ti_2ns_rep{rep}"
        return {
            "job_id": jid,
            "block": "depth_first_v311",
            "candidate": name,
            "job_type": "stage2_3_md",
            "md_mode": "b2_ti",
            "priority": "high",
            "priority_score": int(priority_score),
            "sys_name": f"{name}__ti_2ns",
            "work_input_cif": work_cif,
            "input_cif": input_cif,
            "output_dir": str(stage_dir / f"{jid}_out"),
            "gpu_waterfall": ["G4", "A100", "L4"],
            "spec_override": {
                "mode": "b2_ti",
                "chemistry": chemistry,
                "variant": variant,
                "default_ns": 2.0,
                "default_temp_K": 300.0,
                "lys": lys,
                "asx": asx,
                "glu": glu,
                "oxyanion_donor": None,
                "glu_var": "GLH",
                "max_t0_d_nz_cg_A": 4.5,
            },
            "replicate": rep,
            "temp_k": 300.0,
            "duration_ns": 2.0,
            "dt_fs": 1.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": None,
            "box_shape": "dodecahedron",
            "eq_preset": "standard",
            "direct_step": True,
            "ho_sigma_nm": 0.04,
            "max_retries": 3,
            "max_infra_attempts": 10,
            "work_sync_dir": work_sync_dir,
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": work_sync_dir,
            "claim_run_tag": f"{name}__ti_2ns_rep{rep}",
        }

    if leg_key in ("apo_310", "apo_350"):
        tk = 310.0 if leg_key == "apo_310" else 350.0
        tk_i = int(tk)
        jid = f"{prefix}{name}_apo_pH74_{tk_i}K_rep1"
        return {
            "job_id": jid,
            "block": "depth_first_v311",
            "candidate": name,
            "job_type": "stage2_3_md",
            "md_mode": "b1_apo",
            "priority": "high",
            "priority_score": int(priority_score),
            "sys_name": f"{name}_apo_pH74",
            "work_input_cif": work_cif,
            "input_cif": input_cif,
            "output_dir": str(stage_dir / f"{jid}_out"),
            "gpu_waterfall": ["G4", "A100", "L4"],
            "spec_override": {
                "mode": "b1_apo",
                "chemistry": "apo",
                "variant": "APO",
                "default_ns": 5.0,
                "default_temp_K": tk,
                "lys": lys,
                "asx": None,
                "glu": glu,
                "glu_var": None,
                "ph": 7.4,
                "apo_variants": None,
            },
            "replicate": 1,
            "temp_k": tk,
            "duration_ns": 5.0,
            "dt_fs": 2.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": 0.0,
            "box_shape": "dodecahedron",
            "eq_preset": "standard",
            "direct_step": True,
            "max_retries": 3,
            "max_infra_attempts": 10,
            "work_sync_dir": work_sync_dir,
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": work_sync_dir,
            "claim_run_tag": f"{name}_apo_pH74_{tk_i}K",
        }

    raise ValueError(f"Unsupported leg_key: {leg_key}")


def _extract_b1_p_dnz(summary: Mapping[str, Any]) -> float | None:
    """Extract b1_p_dnz_lt4p5 with fail-closed fallback (never masks explicit null/NaN)."""
    for key in ("b1_p_dnz_lt4p5", "p_dnz_lt4p5"):
        if key in summary:
            return _finite_float(summary.get(key))
    return _finite_float(summary.get("p_tag_retained_lt4A"))


def evaluate_b1_summary_v311(
    summary: Mapping[str, Any],
    *,
    chemistry: str = "KD",
    b1_p_dnz_reps: list[float] | None = None,
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Evaluate a b1_holo_neut summary JSON under v3.1.1 (supports Zone-2 triage)."""
    g_all = gates or load_gates_v3()
    s2a = g_all["stage2a_b1_holo_neut_10ns"]
    com = s2a["common"]
    tri = s2a["sequential_triage"]
    ck = chem_key(chemistry)

    glu_ok = str(summary.get("glu_res_name") or "").upper() in ("GLU", "GLH", "ASP", "ASH")
    min_img_ok = bool(summary.get("min_img_gate_pass", True))
    use_asp_flip = bool(summary.get("b1_asp_flip_sym_applied", False)) and ck == "KD"
    p_ret = summary.get("p_tag_retained_lt4A")
    p_dnz = summary.get("b1_p_dnz_lt4p5")
    if p_dnz is None:
        p_dnz = summary.get("p_dnz_lt4p5")
    fc_rmsd = summary.get("b1_fitcore_b_rmsd_A")
    if fc_rmsd is None:
        fc_rmsd = summary.get("fitcore_b_rmsd_A")
    tag_int = summary.get("b1_tag_int_mean")
    if tag_int is None:
        tag_int = summary.get("mean_tag_internal_rmsd_A")

    d_nz = summary.get("d_nz_cg_mean_A")
    w4 = summary.get("mean_waters_4A_nz")
    dl = summary.get("mean_d_glu_asp_o_min_A") if use_asp_flip else summary.get("mean_d_glu_leave_A")
    hbt = summary.get("mean_n_hb_asp_triad") if use_asp_flip else summary.get("mean_n_hb_od1_triad")
    hbp = summary.get("mean_n_hb_asp_prot") if use_asp_flip else summary.get("mean_n_hb_od1_prot")
    dir_f = summary.get("frac_dir_he2_asp_o") if use_asp_flip else summary.get("frac_dir_he2_od2")
    dgl = summary.get("mean_d_glu_lys_A")

    ev = eval_stage2a_b1_holo_neut_v3(
        chemistry=ck,
        glu_ok=glu_ok,
        min_img_gate_pass=min_img_ok,
        p_tag_retained_lt4A=p_ret,
        mean_tag_aligned_rmsd_A=summary.get("mean_tag_aligned_rmsd_A"),
        b1_tag_int_mean=tag_int,
        d_nz_cg_mean_A=d_nz,
        wat4=w4,
        d_glu_leave=dl,
        hb_tri=hbt,
        hb_prot=hbp,
        dir_he2_od2=dir_f,
        d_glu_lys=dgl,
        b1_p_dnz_lt4p5=p_dnz,
        b1_fitcore_b_rmsd_A=fc_rmsd,
        b1_p_dnz_lt4p5_reps=b1_p_dnz_reps,
        gates=g_all,
    )

    ret_val = float(p_dnz) if p_dnz is not None else (float(p_ret) if p_ret is not None else None)
    z2_lo = float(tri.get("zone2_p_dnz_lo", 0.65))
    z2_hi = float(tri.get("zone2_p_dnz_hi", com.get("b1_p_dnz_lt4p5_min", 0.80)))
    fc_max = float(com.get("b1_fitcore_b_rmsd_A_max", 4.0))
    fc_ok = (fc_rmsd is None) or (float(fc_rmsd) <= fc_max)
    triad_wat_ok = bool(
        (ev["primary_ok"] or ev["bridge_ok"])
        and ev["tag_geom_ok"]
        and (w4 is not None and float(w4) <= float(com["wat4_max"][ck]))
    )
    rep3_meta: dict[str, Any] = {}
    if b1_p_dnz_reps:
        rvals = [float(x) for x in b1_p_dnz_reps if _finite_float(x) is not None]
        if len(rvals) >= 3:
            rep_floor = float(tri.get("zone2_rep3_rep_floor", 0.75))
            rep3_meta = {
                "b1_p_dnz_lt4p5_reps": rvals,
                "b1_p_dnz_lt4p5_mean3": round(sum(rvals) / len(rvals), 6),
                "b1_p_dnz_reps_ge075": sum(1 for x in rvals if x >= rep_floor),
            }

    is_zone2 = (
        (not ev["pass"])
        and (not rep3_meta)
        and (ret_val is not None and z2_lo <= ret_val < z2_hi)
        and fc_ok
        and triad_wat_ok
    )
    return {
        **ev,
        **rep3_meta,
        "status": "PASS" if ev["pass"] else ("ZONE2" if is_zone2 else "REJECTED_B1_1REP"),
        "ret_metric": ret_val,
        "b1_tag_int_mean": tag_int,
        "b1_fitcore_b_rmsd_A": fc_rmsd,
    }


def backfill_apo_freesasa_on_work(
    apo_dir: Path,
    *,
    dry_run: bool = False,
    patch_summary: bool = True,
) -> dict[str, Any]:
    """Backfill canonical *_solvated.pdb FreeSASA telemetry for a completed apo directory."""
    sum_p = _find_summary(apo_dir)
    if sum_p is None:
        raise FileNotFoundError(f"No *_summary.json found in {apo_dir}")
    summary = _read_json(sum_p)
    apo_ok, apo_status, apo_det = validate_apo_monomer_dir(apo_dir, summary=summary)
    if not apo_ok:
        raise RuntimeError(
            f"{apo_status}: refusing FreeSASA backfill for non-monomeric apo dir {apo_dir}: {apo_det}"
        )
    if summary.get("freesasa_status") == "OK":
        return {"status": "ALREADY_OK", "summary_path": str(sum_p)}

    stem = sum_p.name[: -len("_summary.json")]
    solv_pdb = apo_dir / f"{stem}_solvated.pdb"
    if not solv_pdb.is_file():
        cands = sorted(p for p in apo_dir.glob("*_solvated.pdb"))
        if not cands:
            raise FileNotFoundError(f"Missing canonical *_solvated.pdb in {apo_dir}")
        solv_pdb = cands[0]
    dcd_p = apo_dir / f"{stem}.dcd"
    if not dcd_p.is_file():
        dcds = sorted(apo_dir.glob("*.dcd"))
        if not dcds:
            raise FileNotFoundError(f"Missing *.dcd in {apo_dir}")
        dcd_p = dcds[0]

    if dry_run:
        return {
            "status": "DRY_RUN_WOULD_BACKFILL",
            "summary_path": str(sum_p),
            "solvated_pdb": str(solv_pdb),
            "dcd_path": str(dcd_p),
        }

    from run_cloud_md_r2 import compute_apo_freesasa_telemetry  # noqa: PLC0415

    fs_tel = compute_apo_freesasa_telemetry(solv_pdb, dcd_p)
    if fs_tel.get("freesasa_status") != "OK":
        raise RuntimeError(
            f"FreeSASA backfill failed for {apo_dir}: {fs_tel.get('freesasa_status')} {fs_tel.get('freesasa_warning')}"
        )
    if patch_summary:
        summary.update({
            "dyn_hyd_sasa_per_res_A2": fs_tel.get("dyn_hyd_sasa_per_res_A2"),
            "dyn_max_hyd_patch_A2": fs_tel.get("dyn_max_hyd_patch_A2"),
            "last_half_hyd_sasa_per_res_A2": fs_tel.get("last_half_hyd_sasa_per_res_A2"),
            "last_half_max_hyd_patch_A2": fs_tel.get("last_half_max_hyd_patch_A2"),
            "last_half_hyd_patch_A2": fs_tel.get("last_half_hyd_patch_A2"),
            "freesasa_pdb_source": fs_tel.get("freesasa_pdb_source"),
            "freesasa_n_frames_total": fs_tel.get("n_frames_total"),
            "freesasa_n_frames_eval": fs_tel.get("n_frames_eval"),
            "freesasa_status": fs_tel.get("freesasa_status"),
            "freesasa_warning": fs_tel.get("freesasa_warning"),
        })
        atomic_write_json(sum_p, summary)
        fs_json = apo_dir / f"{stem}_freesasa.json"
        atomic_write_json(fs_json, fs_tel)
    return {"status": "BACKFILLED_OK", "summary_path": str(sum_p), "freesasa": fs_tel}


def process_candidate(
    cand: Mapping[str, Any],
    *,
    queue_root: Path,
    finalists_dir: Path,
    dry_run: bool = False,
    ignore_existing_legs: bool = False,
    default_priority_score: int = 920,
    prefix: str = "00_fin_",
    existing_jids: set[str] | None = None,
) -> dict[str, Any]:
    name = str(cand["name"])
    cid = str(cand.get("catcher_id") or name)
    work_sync_dir = Path(cand["work_sync_dir"])
    chemistry = str(cand.get("chemistry", "Lys-Asp"))
    ck = chem_key(chemistry)
    prio = int(cand.get("priority_score", default_priority_score))
    job_prefix = str(cand.get("job_prefix", prefix))
    work_cif = Path(cand["work_input_cif"])

    dirs = _leg_dirs(work_sync_dir, name)
    seen_jids = existing_jids if existing_jids is not None else _existing_queue_job_ids(queue_root)
    emitted_jobs: list[dict[str, Any]] = []
    backfilled: list[dict[str, Any]] = []

    b1_r1_sum_p = _find_summary(dirs["b1_rep1"])
    if b1_r1_sum_p is None:
        return {"candidate": name, "state": "WAITING_B1_REP1", "emitted_jobs": [], "backfilled": []}

    b1_r1_sum = _read_json(b1_r1_sum_p)
    # Check if rep2/rep3 exist for Zone-2 resolution
    b1_reps_vals: list[float] | None = None
    r2_p = _find_summary(dirs["b1_rep2"])
    r3_p = _find_summary(dirs["b1_rep3"])
    if r2_p is not None and r3_p is not None:
        r2_s, r3_s = _read_json(r2_p), _read_json(r3_p)
        vals = [
            _extract_b1_p_dnz(b1_r1_sum),
            _extract_b1_p_dnz(r2_s),
            _extract_b1_p_dnz(r3_s),
        ]
        if all(v is not None for v in vals):
            b1_reps_vals = [float(v) for v in vals if v is not None]

    b1_ev = evaluate_b1_summary_v311(b1_r1_sum, chemistry=ck, b1_p_dnz_reps=b1_reps_vals)
    state = b1_ev["status"]

    def _maybe_enqueue(leg_keys: list[str], p_score: int) -> None:
        for lk in leg_keys:
            if (not ignore_existing_legs) and _is_leg_done(dirs[lk], is_apo=lk in ("apo_310", "apo_350")):
                continue
            spec = _make_job_spec(
                cand=cand,
                leg_key=lk,
                prefix=job_prefix,
                priority_score=p_score,
                queue_root=queue_root,
            )
            if (not ignore_existing_legs) and spec["job_id"] in seen_jids:
                continue
            if not work_cif.is_file():
                raise FileNotFoundError(f"Missing verified input CIF on work for {name}/{lk}: {work_cif}")
            if not dry_run:
                atomic_write_json(queue_root / "pending" / f"{spec['job_id']}.json", spec)
                seen_jids.add(spec["job_id"])
            emitted_jobs.append(spec)

    if state == "PASS":
        _maybe_enqueue(["ti_rep1", "ti_rep2", "ti_rep3", "apo_310", "apo_350"], prio)
    elif state == "ZONE2":
        _maybe_enqueue(["b1_rep2", "b1_rep3"], 890)
        return {
            "candidate": name,
            "state": state,
            "b1_eval": b1_ev,
            "emitted_jobs": emitted_jobs,
            "backfilled": backfilled,
        }
    else:
        return {
            "candidate": name,
            "state": "REJECTED_B1_1REP",
            "b1_eval": b1_ev,
            "emitted_jobs": [],
            "backfilled": [],
        }

    # Check apo monomer integrity + FreeSASA backfill
    apo_monomer_checks: dict[str, dict[str, Any]] = {}
    apo_contaminated = False
    for apo_key in ("apo_310", "apo_350"):
        ap_sum_p = _find_summary(dirs[apo_key])
        if ap_sum_p is not None:
            ap_s = _read_json(ap_sum_p)
            m_ok, m_status, m_det = validate_apo_monomer_dir(dirs[apo_key], summary=ap_s)
            apo_monomer_checks[apo_key] = {"ok": m_ok, "status": m_status, **m_det}
            if not m_ok:
                apo_contaminated = True
                backfilled.append({"leg": apo_key, "status": m_status, "error": f"non-monomeric apo dir: {m_det}"})
                continue
            if ap_s.get("freesasa_status") != "OK":
                try:
                    bf = backfill_apo_freesasa_on_work(dirs[apo_key], dry_run=dry_run, patch_summary=(not dry_run))
                    backfilled.append({"leg": apo_key, **bf})
                except Exception as exc:
                    backfilled.append({"leg": apo_key, "status": "BACKFILL_ERROR", "error": f"{type(exc).__name__}: {exc}"})

    # If any completed apo leg is contaminated (e.g., >=2 protein chains), NEVER allow Stage-2 lock
    if apo_contaminated and not ignore_existing_legs:
        return {
            "candidate": name,
            "state": "INVALID_APO_HOLO_CONTAMINATED",
            "b1_eval": b1_ev,
            "emitted_jobs": emitted_jobs,
            "backfilled": backfilled,
            "apo_monomer_checks": apo_monomer_checks,
            "verdict": None,
        }

    # If all 6 legs DONE (with verified 1-chain apo) and both apo have freesasa_status == "OK", score Stage-2
    req_6 = ("b1_rep1", "ti_rep1", "ti_rep2", "ti_rep3", "apo_310", "apo_350")
    all_done = all(_find_summary(dirs[k]) is not None for k in req_6)
    verdict: dict[str, Any] | None = None
    if all_done and not ignore_existing_legs:
        a310 = _read_json(_find_summary(dirs["apo_310"]))  # type: ignore[arg-type]
        a350 = _read_json(_find_summary(dirs["apo_350"]))  # type: ignore[arg-type]
        ok310, st310, det310 = validate_apo_monomer_dir(dirs["apo_310"], summary=a310)
        ok350, st350, det350 = validate_apo_monomer_dir(dirs["apo_350"], summary=a350)
        if not (ok310 and ok350):
            return {
                "candidate": name,
                "state": "INVALID_APO_HOLO_CONTAMINATED",
                "b1_eval": b1_ev,
                "emitted_jobs": emitted_jobs,
                "backfilled": backfilled,
                "apo_monomer_checks": {
                    "apo_310": {"ok": ok310, "status": st310, **det310},
                    "apo_350": {"ok": ok350, "status": st350, **det350},
                },
                "verdict": None,
            }
        if a310.get("freesasa_status") == "OK" and a350.get("freesasa_status") == "OK":
            tis = [_read_json(_find_summary(dirs[f"ti_rep{i}"])) for i in (1, 2, 3)]  # type: ignore[arg-type]
            ti_ev = eval_stage2b_ti_v3(
                chemistry=ck,
                ti_wat4_med=statistics.median(float(t["mean_waters_4A_nz"]) for t in tis),
                ti_d_leave_med=statistics.median(float(t["mean_d_glu_leave_A"]) for t in tis),
                ti_hb_tot_med=statistics.median(
                    float(t.get("mean_n_hb_od1_triad", 0.0)) + float(t.get("mean_n_hb_od1_prot", 0.0))
                    for t in tis
                ),
            )
            apo_ev = eval_stage2c_apo_v3(
                apo310_core_rmsd=float(a310["mean_core_rmsd_A"]),
                apo350_last_half_core_rmsd=float(a350["last_half_core_rmsd_A"]),
                apo350_last_half_hyd_sasa=float(a350["last_half_hyd_sasa_per_res_A2"]),
                apo350_last_half_max_patch=float(a350["last_half_max_hyd_patch_A2"]),
            )
            s1a_base = normalize_s1a_metrics(cand, chemistry=ck)
            s2_input = {
                **s1a_base,
                "catcher_id": cid,
                "chemistry": ck,
                "apo310_core_rmsd": float(a310["mean_core_rmsd_A"]),
                "apo350_lh_rmsd": float(a350["last_half_core_rmsd_A"]),
                "lh_sasa": float(a350["last_half_hyd_sasa_per_res_A2"]),
                "lh_patch": float(a350["last_half_max_hyd_patch_A2"]),
                "b1_p_dnz_lt4p5": _extract_b1_p_dnz(b1_r1_sum),
                "b1_tag_int_mean": b1_ev.get("b1_tag_int_mean"),
                "b1_fitcore_b_rmsd": b1_ev.get("b1_fitcore_b_rmsd_A"),
                "ti_wat4_mean": statistics.mean(float(t["mean_waters_4A_nz"]) for t in tis),
                "ti_dl_mean": statistics.mean(float(t["mean_d_glu_leave_A"]) for t in tis),
                "ti_p_shuttle": statistics.mean(float(t.get("mean_p_shuttle", 0.0)) for t in tis),
            }
            if b1_reps_vals is not None:
                s2_input["b1_p_dnz_lt4p5_reps"] = b1_reps_vals
                if "b1_p_dnz_lt4p5_mean3" in b1_ev:
                    s2_input["b1_p_dnz_lt4p5_mean3"] = b1_ev["b1_p_dnz_lt4p5_mean3"]
                if "b1_p_dnz_reps_ge075" in b1_ev:
                    s2_input["b1_p_dnz_reps_ge075"] = b1_ev["b1_p_dnz_reps_ge075"]
            s2_res = score_stage2(s2_input, is_denovo=bool(cand.get("is_denovo", True)))
            verdict_path = finalists_dir / f"{cid}_stage2_verdict.json"
            prior_incomplete = False
            if verdict_path.is_file():
                try:
                    prior_v = _read_json(verdict_path)
                    prior_incomplete = bool((prior_v.get("stage2_score") or {}).get("layer_a_incomplete", False))
                except Exception:
                    prior_incomplete = False
            aa_pair = extract_aa_pair(cand, allow_cif_parse=True)
            verdict = dict(stamp_gates_metadata({
                "catcher_id": cid,
                "name": name,
                "chemistry": ck,
                "scored_utc": _utc_now(),
                "catcher_aa": aa_pair[0] if aa_pair else None,
                "tag_aa": aa_pair[1] if aa_pair else None,
                "b1_eval": b1_ev,
                "ti_eval": ti_ev,
                "apo_eval": apo_ev,
                "stage2_score": s2_res,
                "order_lock_recommended": bool(
                    b1_ev["pass"] and ti_ev["pass"] and apo_ev["pass"] and s2_res["order_lock_recommended"]
                ),
            }))
            if prior_incomplete and not s2_res.get("layer_a_incomplete", False):
                verdict["rescored_from_incomplete"] = True
            state = "ORDER_LOCK_RECOMMENDED" if verdict["order_lock_recommended"] else "STAGE2_COMPLETE_NO_LOCK"
            if not dry_run:
                atomic_write_json(verdict_path, verdict)

    return {
        "candidate": name,
        "state": state,
        "b1_eval": b1_ev,
        "emitted_jobs": emitted_jobs,
        "backfilled": backfilled,
        "verdict": verdict,
    }


def run_once(
    manifest_path: Path,
    *,
    queue_root: Path,
    finalists_dir: Path,
    order_ready_path: Path,
    dry_run: bool = False,
    ignore_existing_legs: bool = False,
    default_priority_score: int = 920,
    prefix: str = "00_fin_",
) -> dict[str, Any]:
    raw = _read_json(manifest_path)
    candidates = raw if isinstance(raw, list) else raw.get("candidates", [])
    seen_jids = _existing_queue_job_ids(queue_root)
    results: list[dict[str, Any]] = []
    promoted: list[dict[str, Any]] = []
    for cand in candidates:
        res = process_candidate(
            cand,
            queue_root=queue_root,
            finalists_dir=finalists_dir,
            dry_run=dry_run,
            ignore_existing_legs=ignore_existing_legs,
            default_priority_score=default_priority_score,
            prefix=prefix,
            existing_jids=seen_jids,
        )
        results.append(res)
        v = res.get("verdict")
        if v and v.get("order_lock_recommended"):
            promoted.append(v)

    if (not dry_run) and promoted:
        existing_ord: list[dict[str, Any]] = []
        if order_ready_path.is_file():
            existing_ord = _read_json(order_ready_path).get("candidates", [])
        by_cid = {str(r["catcher_id"]): r for r in existing_ord}
        for v in promoted:
            by_cid[str(v["catcher_id"])] = v
        m_by_cid = {str(c.get("catcher_id")): c for c in candidates if c.get("catcher_id")}
        m_by_name = {str(c.get("name")): c for c in candidates if c.get("name")}
        dedup = annotate_aa_duplicates(
            list(by_cid.values()),
            manifest_by_cid=m_by_cid,
            manifest_by_name=m_by_name,
            allow_cif_parse=True,
        )
        payload = dict(stamp_gates_metadata({
            "updated_utc": _utc_now(),
            "n_order_ready": dedup["n_unique"],
            "n_total_records": dedup["n_total"],
            "n_aa_duplicates": dedup["n_duplicates"],
            "aa_duplicate_map": dedup["duplicate_map"],
            "candidates": dedup["candidates"],
        }))
        atomic_write_json(order_ready_path, payload)

    meta = get_gates_metadata()
    return {
        "updated_utc": _utc_now(),
        "gates_version": meta["gates_version"],
        "gates_sha256": meta["gates_sha256"],
        "dry_run": dry_run,
        "results": results,
        "n_promoted": len(promoted),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--queue-root", type=Path, default=DEFAULT_QUEUE_ROOT)
    ap.add_argument("--finalists-dir", type=Path, default=Path("finalists"))
    ap.add_argument("--order-ready-out", type=Path, default=Path("order_ready_candidates_v311.json"))
    ap.add_argument("--priority-score", type=int, default=920)
    ap.add_argument("--job-prefix", type=str, default="00_fin_")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--ignore-existing-legs", action="store_true", help="In --dry-run, emit all 5 legs even if already DONE.")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--once", action="store_true")
    mode.add_argument("--loop", action="store_true")
    ap.add_argument("--poll-sec", type=float, default=20.0)
    args = ap.parse_args()

    if args.ignore_existing_legs and not args.dry_run:
        ap.error("--ignore-existing-legs is allowed only with --dry-run")

    if args.loop:
        while True:
            out = run_once(
                args.manifest,
                queue_root=args.queue_root,
                finalists_dir=args.finalists_dir,
                order_ready_path=args.order_ready_out,
                dry_run=args.dry_run,
                ignore_existing_legs=False,
                default_priority_score=args.priority_score,
                prefix=args.job_prefix,
            )
            print(json.dumps(out), flush=True)
            time.sleep(max(1.0, float(args.poll_sec)))
    else:
        out = run_once(
            args.manifest,
            queue_root=args.queue_root,
            finalists_dir=args.finalists_dir,
            order_ready_path=args.order_ready_out,
            dry_run=args.dry_run,
            ignore_existing_legs=bool(args.ignore_existing_legs),
            default_priority_score=args.priority_score,
            prefix=args.job_prefix,
        )
        print(json.dumps(out, indent=2), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
