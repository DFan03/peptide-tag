#!/usr/bin/env python3
"""Stage CIFs from `work` and enqueue Priority-1 (Stage-2) + Priority-2 (Stage-3) MD jobs for Colab."""
from __future__ import annotations

import argparse
import csv
import io
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

PT_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PT_REPO_ROOT / "scripts" / "option1"))

import colab_option1_pool as cop  # noqa: E402

WORK_REPO = Path("<DATA_ROOT>/peptide_tag")
LOCAL_INPUTS = PT_REPO_ROOT / "runs" / "colab_md_queue" / "inputs"

TARGETS: list[dict[str, Any]] = [
    # Priority 1: Stage-2 MD (15 runs -> unblocks work:0 & advances Tsteer2)
    {
        "name": "E6MHV8_500",
        "stage": 2,
        "priority": "high",
        "priority_score": 450,
        "cid": "E6MHV8_500",
        "af3_out": WORK_REPO / "runs" / "exh_miner_batch2_af3_2026-12-17" / "af3_preds",
        "holo_suffix": "__holo_paired",
        "apo_mode": "apo2x_chainA",
        "chemistry": "Lys-Asn",
        "ti_variant": "TI_ASN",
        "lys": ("A", "5"),
        "asx": ("B", "10"),
        "glu": ("A", "75"),
        "work_md_root": str(WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage2_micro_md"),
        "claim_ssh_host": "work",
    },
    {
        "name": "w8_L104_48_s5_Y66F",
        "stage": 2,
        "priority": "high",
        "priority_score": 445,
        "cid": "w8_L104_48_s5_Y66F",
        "af3_out": WORK_REPO / "runs" / "w8_rescue_af3_2026-12-17" / "af3_preds",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
        "work_md_root": str(WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage2_micro_md"),
        "claim_ssh_host": "work",
    },
    {
        "name": "w8_L104_310x_48_s5",
        "stage": 2,
        "priority": "high",
        "priority_score": 440,
        "cid": "w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5",
        "af3_out": WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave8" / "pre_af3_funnel" / "af3_out",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
        "work_md_root": str(WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage2_micro_md"),
        "claim_ssh_host": "work",
    },
    {
        "name": "A0A9X2H4H0_402_Tsteer2",
        "stage": 2,
        "priority": "high",
        "priority_score": 430,
        "cid": "A0A9X2H4H0_402_Tsteer2",
        "af3_out": WORK_REPO / "runs" / "exh_miner_batch2_af3_2026-12-17" / "af3_preds",
        "holo_suffix": "__holo_paired",
        "apo_mode": "apo2x_chainA",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "5"),
        "asx": ("B", "10"),
        "glu": ("A", "64"),
        "work_md_root": str(WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage2_micro_md"),
        "claim_ssh_host": "work",
    },
    # Priority 2: Stage-3 MD (5 runs -> w7_L98_310x_1_s4 cleared by Scientist-15 #680)
    {
        "name": "w7_L98_310x_1_s4",
        "stage": 3,
        "priority": "normal",
        "priority_score": 300,
        "cid": "w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4",
        "af3_out": WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "pre_af3_funnel" / "af3_out",
        "holo_suffix": "__holo",
        "apo_mode": "apo1x",
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "48"),
        "asx": ("B", "8"),
        "glu": ("A", "87"),
        "work_md_root": str(WORK_REPO / "r1_final_sprints" / "sprint3" / "track3b_wave7" / "stage3_md"),
        "claim_ssh_host": "work",
    },
]


def _fetch_cifs_and_verify(targets: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    """Query `work` once to resolve CIF paths, extract apo1x from apo2x if needed, verify ASP/ASN, and scp locally."""
    LOCAL_INPUTS.mkdir(parents=True, exist_ok=True)
    remote_py = r"""
import csv, json, pathlib, sys
import gemmi

targets = json.loads(sys.argv[1])
out = {}
for t in targets:
    name = t["name"]
    af3_out = pathlib.Path(t["af3_out"])
    cid = t["cid"]
    holo_dir = af3_out / f"{cid}{t['holo_suffix']}"
    rfile = next(holo_dir.glob("*ranking_scores.csv"), None)
    holo_cifs = {}
    for rep, seed in ((1, 101), (2, 202), (3, 303)):
        best_sample = 0
        if rfile and rfile.exists():
            best_sc = float("-inf")
            with rfile.open(newline="", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    if int(row["seed"]) == seed and float(row["ranking_score"]) > best_sc:
                        best_sc = float(row["ranking_score"])
                        best_sample = int(row["sample"])
        cands = list(holo_dir.glob(f"*seed-{seed}_sample-{best_sample}_model.cif")) or list(holo_dir.glob(f"seed-{seed}_sample-{best_sample}/*model.cif"))
        if not cands:
            raise FileNotFoundError(f"Missing seed-{seed} sample-{best_sample} CIF in {holo_dir}")
        holo_cifs[str(rep)] = str(cands[0])

    # Verify reactive Asx residue name directly from seed-101 CIF
    st = gemmi.read_structure(holo_cifs["1"])
    asx_ch, asx_num = t["asx"][0], int(t["asx"][1])
    asx_resname = None
    for ch in st[0]:
        if ch.name == asx_ch:
            for res in ch:
                if res.seqid.num == asx_num:
                    asx_resname = res.name.strip()
                    break
    expected = "ASP" if t["chemistry"] == "Lys-Asp" else "ASN"
    assert asx_resname == expected, f"{name}: CIF {asx_ch}:{asx_num}={asx_resname} != expected {expected}"

    if t["apo_mode"] == "apo2x_chainA":
        apo2x_cif = next((af3_out / f"{cid}__apo2x").glob("*_model.cif"))
        apo_dst = pathlib.Path(t["work_md_root"]) / "inputs" / f"{name}_apo1x_chainA.cif"
        apo_dst.parent.mkdir(parents=True, exist_ok=True)
        st_a = gemmi.read_structure(str(apo2x_cif))
        for model in st_a:
            for ch_n in [c.name for c in model if c.name != "A"]:
                model.remove_chain(ch_n)
        st_a.make_mmcif_document().write_file(str(apo_dst))
        apo_cif = str(apo_dst)
    else:
        apo_dir = af3_out / f"{cid}__apo1x"
        apo_cands = list(apo_dir.glob("*seed-101_sample-0_model.cif")) or list(apo_dir.glob("seed-101_sample-0/*model.cif")) or list(apo_dir.glob("*_model.cif"))
        apo_cif = str(apo_cands[0])

    out[name] = {"holo_cifs": holo_cifs, "apo_cif": apo_cif, "asx_resname": asx_resname}
print(json.dumps(out))
"""
    import shlex
    proc = subprocess.run(
        ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "work", f"<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python - {shlex.quote(json.dumps(targets, default=str))}"],
        input=remote_py,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"work resolver failed (rc={proc.returncode}): {proc.stderr}")
    resolved = json.loads(proc.stdout.strip().splitlines()[-1])

    for t in targets:
        name = t["name"]
        loc_dir = LOCAL_INPUTS / name
        loc_dir.mkdir(parents=True, exist_ok=True)
        info = resolved[name]
        local_holo: dict[int, Path] = {}
        for rep_s, rpath in info["holo_cifs"].items():
            dst = loc_dir / f"{name}_seed{rep_s}_holo.cif"
            if not dst.exists():
                subprocess.run(["scp", "-q", "-o", "BatchMode=yes", f"work:{rpath}", str(dst)], check=True)
            local_holo[int(rep_s)] = dst
        apo_dst = loc_dir / f"{name}_apo1x.cif"
        if not apo_dst.exists():
            subprocess.run(["scp", "-q", "-o", "BatchMode=yes", f"work:{info['apo_cif']}", str(apo_dst)], check=True)
        info["local_holo"] = local_holo
        info["local_apo"] = apo_dst
    return resolved


def build_jobs(
    targets: list[dict[str, Any]],
    resolved: dict[str, dict[str, Any]],
    *,
    lean_md: bool = True,
    finalist_holo_ns: float = 20.0,
) -> list[dict[str, Any]]:
    jobs: list[dict[str, Any]] = []
    for t in targets:
        name = t["name"]
        info = resolved[name]
        stage = int(t["stage"])
        if stage == 2 or not lean_md:
            ti_ns = 2.0 if stage == 2 else 20.0
            sys_ti = f"{name}__ti_{int(ti_ns)}ns"
            for rep in (1, 2, 3):
                run_tag = f"{sys_ti}_rep{rep}"
                spec_ti = {
                    "mode": "b2_ti",
                    "chemistry": t["chemistry"],
                    "variant": t["ti_variant"],
                    "default_ns": ti_ns,
                    "default_temp_K": 300.0,
                    "lys": list(t["lys"]),
                    "asx": list(t["asx"]),
                    "glu": list(t["glu"]),
                    "oxyanion_donor": None,
                    "glu_var": "GLH",
                    "max_t0_d_nz_cg_A": 4.5,
                }
                j = cop.build_stage2_3_md_job_spec(
                    job_id=f"colab_s{stage}_{run_tag}",
                    sys_name=sys_ti,
                    input_cif=info["local_holo"][rep],
                    spec_override=spec_ti,
                    replicate=rep,
                    temp_k=300.0,
                    duration_ns=ti_ns,
                    dt_fs=1.0,
                    eq_dt_fs=1.0,
                    hmr_amu=None,
                    work_sync_dir=t["work_md_root"],
                    work_sync_host="work",
                    claim_ssh_host=t["claim_ssh_host"],
                    claim_dir=t["work_md_root"],
                    claim_run_tag=run_tag,
                    priority=t["priority"],
                )
                j["priority_score"] = int(t["priority_score"])
                j["_verified_asx"] = info["asx_resname"]
                jobs.append(j)
        else:
            # Lean Finalist Lock: 1x 10/20 ns untethered b1_holo_neut (NO 3x20 ns covalent TI)
            holo_ns = float(finalist_holo_ns)
            sys_neut = f"b1_holo_neut_{name}"
            run_tag = f"{sys_neut}_rep1"
            spec_neut = {
                "mode": "b1_holo_neut",
                "chemistry": t["chemistry"],
                "variant": "HOLO_NEUT_ASP_4H" if t["chemistry"] == "Lys-Asp" else "HOLO_NEUT_ASN_5H",
                "default_ns": holo_ns,
                "default_temp_K": 310.0,
                "lys": list(t["lys"]),
                "asx": list(t["asx"]),
                "glu": list(t["glu"]),
                "glu_var": "GLH",
            }
            j = cop.build_stage2_3_md_job_spec(
                job_id=f"colab_s{stage}_{run_tag}",
                sys_name=sys_neut,
                input_cif=info["local_holo"][1],
                spec_override=spec_neut,
                replicate=1,
                temp_k=310.0,
                duration_ns=holo_ns,
                dt_fs=2.0,
                eq_dt_fs=1.0,
                hmr_amu=None,
                ho_sigma_nm=0.04,
                work_sync_dir=t["work_md_root"],
                work_sync_host="work",
                claim_ssh_host=t["claim_ssh_host"],
                claim_dir=t["work_md_root"],
                claim_run_tag=run_tag,
                priority=t["priority"],
            )
            j["priority_score"] = int(t["priority_score"])
            j["_verified_asx"] = info["asx_resname"]
            jobs.append(j)

        if stage == 2:
            apo_configs = [(310.0, 7.4, "pH74", None, 5.0), (350.0, 7.4, "pH74", None, 5.0)]
        elif lean_md:
            apo_configs = [(310.0, 7.4, "pH74", None, 50.0)]
            if t.get("needs_ph55_apo", False):
                ph55_vars = {f"{t['glu'][0]}:{t['glu'][1]}": "GLH"}
                apo_configs.append((310.0, 5.5, "pH55", ph55_vars, 5.0))
        else:
            ph55_vars = {f"{t['glu'][0]}:{t['glu'][1]}": "GLH"}
            apo_configs = [(310.0, 7.4, "pH74", None, 50.0), (310.0, 5.5, "pH55", ph55_vars, 50.0)]

        for temp_k, ph_val, ph_tag, apo_vars, dur_ns in apo_configs:
            apo_base = f"{name}_apo_{ph_tag}"
            run_tag = f"{apo_base}_{int(temp_k)}K"
            spec_apo = {
                "mode": "b1_apo",
                "chemistry": "apo",
                "variant": "APO",
                "default_ns": dur_ns,
                "default_temp_K": temp_k,
                "lys": list(t["lys"]),
                "asx": None,
                "glu": list(t["glu"]),
                "glu_var": None,
                "ph": ph_val,
                "apo_variants": apo_vars,
            }
            j = cop.build_stage2_3_md_job_spec(
                job_id=f"colab_s{stage}_{run_tag}",
                sys_name=apo_base,
                input_cif=info["local_apo"],
                spec_override=spec_apo,
                replicate=1,
                temp_k=temp_k,
                duration_ns=dur_ns,
                dt_fs=2.0,
                eq_dt_fs=1.0,
                hmr_amu=0.0,
                work_sync_dir=t["work_md_root"],
                work_sync_host="work",
                claim_ssh_host=t["claim_ssh_host"],
                claim_dir=t["work_md_root"],
                claim_run_tag=run_tag,
                priority=t["priority"],
            )
            j["priority_score"] = int(t["priority_score"])
            j["_verified_asx"] = info["asx_resname"]
            jobs.append(j)
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--enqueue", action="store_true")
    ap.add_argument("--queue-dir", type=Path, default=cop.DEFAULT_QUEUE_DIR)
    ap.add_argument("--legacy-stage3-ti", action="store_true", help="Legacy opt-in to 3x20ns TI + 50ns pH5.5 apo instead of Lean Finalist Lock.")
    ap.add_argument("--finalist-holo-ns", type=float, default=20.0, help="Duration (ns) for Lean Finalist Lock b1_holo_neut (10.0 or 20.0, default: 20.0).")
    args = ap.parse_args()

    resolved = _fetch_cifs_and_verify(TARGETS)
    jobs = build_jobs(TARGETS, resolved, lean_md=not args.legacy_stage3_ti, finalist_holo_ns=args.finalist_holo_ns)
    for j in jobs:
        print(
            f"{j['job_id']} | prio={j['priority_score']} | chem={j['spec_override']['chemistry']} "
            f"| var={j['spec_override']['variant']} | cif_asx={j['_verified_asx']} "
            f"| dur={j['duration_ns']}ns | dt={j['dt_fs']}fs | claim={j['claim_dir']}/.claim_{j['claim_run_tag']}"
        )
    print(f"TOTAL_VERIFIED_JOBS={len(jobs)}")
    if args.enqueue and not args.dry_run:
        added = 0
        for j in jobs:
            j_clean = {k: v for k, v in j.items() if not k.startswith("_")}
            try:
                cop.enqueue_job(args.queue_dir, j_clean, overwrite=False)
                added += 1
            except FileExistsError:
                pass
        print(f"ENQUEUED={added} (total_jobs={len(jobs)}) -> {args.queue_dir / 'pending'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
