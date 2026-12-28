#!/usr/bin/env python3
"""Stage 11 AF3 CIFs and build/enqueue 13 Stage-2 MD jobs for Y66F surgical polish."""
from __future__ import annotations

import argparse
import csv
import json
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any

PT_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PT_REPO_ROOT / "scripts" / "option1"))

import colab_option1_pool as cop  # noqa: E402

WORK_AF3_OUT = Path("<DATA_ROOT>/peptide_tag/runs/y66f_surgical_polish_af3_2026-12-17/af3_preds")
WORK_MD_ROOT = "<DATA_ROOT>/peptide_tag/runs/y66f_surgical_polish_stage2_md_2026-12-17"
LOCAL_INPUTS = cop.DEFAULT_QUEUE_DIR / "inputs" / "y66f_polish"

TARGETS: list[dict[str, Any]] = [
    {
        "name": "Y66F_cN13Q",
        "include_apo": True,
        "priority": "normal",
        "priority_score": 305,
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
    },
    {
        "name": "Y66F_tS9A",
        "include_apo": False,
        "priority": "normal",
        "priority_score": 305,
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
    },
    {
        "name": "Y66F_tox5",
        "include_apo": True,
        "priority": "normal",
        "priority_score": 305,
        "chemistry": "Lys-Asp",
        "ti_variant": "TI_ASP_4H",
        "lys": ("A", "53"),
        "asx": ("B", "8"),
        "glu": ("A", "34"),
    },
]


def _fetch_cifs_and_verify(
    targets: list[dict[str, Any]],
    *,
    local_inputs: Path = LOCAL_INPUTS,
    work_af3_out: Path = WORK_AF3_OUT,
) -> dict[str, dict[str, Any]]:
    """Resolve best-per-seed holo/apo1x CIFs on `work`, verify A:53 LYS / A:34 GLU / B:8 ASP, and scp locally."""
    local_inputs.mkdir(parents=True, exist_ok=True)
    remote_py = r"""
import csv, json, pathlib, sys
import gemmi

targets = json.loads(sys.argv[1])
af3_out = pathlib.Path(sys.argv[2])

def _resname(st, ch_name, res_num):
    for ch in st[0]:
        if ch.name == ch_name:
            for res in ch:
                if res.seqid.num == int(res_num):
                    return res.name.strip()
    return None

out = {}
for t in targets:
    name = t["name"]
    holo_dir = af3_out / f"{name}_holo"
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
        cands = (
            list(holo_dir.glob(f"*seed-{seed}_sample-{best_sample}_model.cif"))
            or list(holo_dir.glob(f"seed-{seed}_sample-{best_sample}/*model.cif"))
        )
        if not cands:
            raise FileNotFoundError(f"Missing seed-{seed} sample-{best_sample} CIF in {holo_dir}")
        st = gemmi.read_structure(str(cands[0]))
        lys_res = _resname(st, t["lys"][0], t["lys"][1])
        glu_res = _resname(st, t["glu"][0], t["glu"][1])
        asx_res = _resname(st, t["asx"][0], t["asx"][1])
        assert lys_res == "LYS", f"{name} rep{rep}: {t['lys']}={lys_res} != LYS"
        assert glu_res == "GLU", f"{name} rep{rep}: {t['glu']}={glu_res} != GLU"
        assert asx_res == "ASP", f"{name} rep{rep}: {t['asx']}={asx_res} != ASP"
        holo_cifs[str(rep)] = str(cands[0])

    apo_cif = None
    if t.get("include_apo", False):
        apo_dir = af3_out / f"{name}_apo1x"
        apo_rfile = next(apo_dir.glob("*ranking_scores.csv"), None)
        best_seed, best_sample = 101, 0
        if apo_rfile and apo_rfile.exists():
            best_sc = float("-inf")
            with apo_rfile.open(newline="", encoding="utf-8") as fh:
                for row in csv.DictReader(fh):
                    if float(row["ranking_score"]) > best_sc:
                        best_sc = float(row["ranking_score"])
                        best_seed = int(row["seed"])
                        best_sample = int(row["sample"])
        apo_cands = (
            list(apo_dir.glob(f"*seed-{best_seed}_sample-{best_sample}_model.cif"))
            or list(apo_dir.glob(f"seed-{best_seed}_sample-{best_sample}/*model.cif"))
            or list(apo_dir.glob("*_model.cif"))
        )
        if not apo_cands:
            raise FileNotFoundError(f"Missing apo1x CIF in {apo_dir}")
        st_a = gemmi.read_structure(str(apo_cands[0]))
        lys_a = _resname(st_a, t["lys"][0], t["lys"][1])
        glu_a = _resname(st_a, t["glu"][0], t["glu"][1])
        assert lys_a == "LYS", f"{name} apo1x: {t['lys']}={lys_a} != LYS"
        assert glu_a == "GLU", f"{name} apo1x: {t['glu']}={glu_a} != GLU"
        apo_cif = str(apo_cands[0])

    out[name] = {"holo_cifs": holo_cifs, "apo_cif": apo_cif, "triad": "A:53 LYS / A:34 GLU / B:8 ASP"}
print(json.dumps(out))
"""
    proc = subprocess.run(
        [
            "ssh",
            "-o",
            "BatchMode=yes",
            "-o",
            "ConnectTimeout=15",
            "work",
            f"<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python - {shlex.quote(json.dumps(targets, default=str))} {shlex.quote(str(work_af3_out))}",
        ],
        input=remote_py,
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"work resolver failed (rc={proc.returncode}): {proc.stderr}")
    resolved = json.loads(proc.stdout.strip().splitlines()[-1])

    for t in targets:
        name = t["name"]
        loc_dir = local_inputs / name
        loc_dir.mkdir(parents=True, exist_ok=True)
        info = resolved[name]
        local_holo: dict[int, Path] = {}
        for rep_s, rpath in info["holo_cifs"].items():
            dst = loc_dir / f"{name}_seed{rep_s}_holo.cif"
            if not dst.exists():
                subprocess.run(["scp", "-q", "-o", "BatchMode=yes", f"work:{rpath}", str(dst)], check=True)
            local_holo[int(rep_s)] = dst
        info["local_holo"] = local_holo
        if info["apo_cif"] is not None:
            apo_dst = loc_dir / f"{name}_apo1x.cif"
            if not apo_dst.exists():
                subprocess.run(["scp", "-q", "-o", "BatchMode=yes", f"work:{info['apo_cif']}", str(apo_dst)], check=True)
            info["local_apo"] = apo_dst
        else:
            info["local_apo"] = None
    return resolved


def build_jobs(
    targets: list[dict[str, Any]],
    resolved: dict[str, dict[str, Any]],
    *,
    work_md_root: str = WORK_MD_ROOT,
) -> list[dict[str, Any]]:
    """Build 13 Stage-2 MD jobs (ho_sigma_nm=0.04, no-HMR, priority_score=305)."""
    jobs: list[dict[str, Any]] = []
    for t in targets:
        name = t["name"]
        info = resolved[name]
        sys_ti = f"{name}__ti_2ns"
        for rep in (1, 2, 3):
            run_tag = f"{sys_ti}_rep{rep}"
            spec_ti = {
                "mode": "b2_ti",
                "chemistry": t["chemistry"],
                "variant": t["ti_variant"],
                "default_ns": 2.0,
                "default_temp_K": 300.0,
                "lys": list(t["lys"]),
                "asx": list(t["asx"]),
                "glu": list(t["glu"]),
                "oxyanion_donor": None,
                "glu_var": "GLH",
                "max_t0_d_nz_cg_A": 4.5,
            }
            j = cop.build_stage2_3_md_job_spec(
                job_id=f"colab_s2_{run_tag}",
                sys_name=sys_ti,
                input_cif=info["local_holo"][rep],
                spec_override=spec_ti,
                replicate=rep,
                temp_k=300.0,
                duration_ns=2.0,
                dt_fs=1.0,
                eq_dt_fs=1.0,
                hmr_amu=None,
                ho_sigma_nm=0.04,
                work_sync_dir=work_md_root,
                work_sync_host="work",
                claim_ssh_host="work",
                claim_dir=work_md_root,
                claim_run_tag=run_tag,
                priority=t["priority"],
            )
            j["priority_score"] = int(t["priority_score"])
            j["_verified_triad"] = info["triad"]
            jobs.append(j)

        if t.get("include_apo", False):
            for temp_k in (310.0, 350.0):
                apo_base = f"{name}_apo_pH74"
                run_tag = f"{apo_base}_{int(temp_k)}K"
                spec_apo = {
                    "mode": "b1_apo",
                    "chemistry": "apo",
                    "variant": "APO",
                    "default_ns": 5.0,
                    "default_temp_K": temp_k,
                    "lys": list(t["lys"]),
                    "asx": None,
                    "glu": list(t["glu"]),
                    "glu_var": None,
                    "ph": 7.4,
                    "apo_variants": None,
                }
                j = cop.build_stage2_3_md_job_spec(
                    job_id=f"colab_s2_{run_tag}",
                    sys_name=apo_base,
                    input_cif=info["local_apo"],
                    spec_override=spec_apo,
                    replicate=1,
                    temp_k=temp_k,
                    duration_ns=5.0,
                    dt_fs=2.0,
                    eq_dt_fs=1.0,
                    hmr_amu=None,
                    ho_sigma_nm=0.04,
                    work_sync_dir=work_md_root,
                    work_sync_host="work",
                    claim_ssh_host="work",
                    claim_dir=work_md_root,
                    claim_run_tag=run_tag,
                    priority=t["priority"],
                )
                j["priority_score"] = int(t["priority_score"])
                j["_verified_triad"] = info["triad"]
                jobs.append(j)
    return jobs


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true", help="Stage/verify CIFs and print jobs without enqueuing.")
    ap.add_argument("--enqueue", action="store_true", help="Enqueue jobs atomically into queue-dir/pending/.")
    ap.add_argument("--queue-dir", type=Path, default=cop.DEFAULT_QUEUE_DIR)
    ap.add_argument("--manifest-out", type=Path, default=Path("runs/y66f_polish_stage2_manifest.json"))
    args = ap.parse_args()

    resolved = _fetch_cifs_and_verify(TARGETS)
    jobs = build_jobs(TARGETS, resolved)
    for j in jobs:
        print(
            f"{j['job_id']} | prio={j['priority_score']} | ho={j['ho_sigma_nm']} | hmr={j['hmr_amu']} "
            f"| dur={j['duration_ns']}ns | dt={j['dt_fs']}fs | triad={j['_verified_triad']} "
            f"| claim={j['claim_dir']}/.claim_{j['claim_run_tag']}"
        )
    print(f"TOTAL_VERIFIED_JOBS={len(jobs)}")
    args.manifest_out.parent.mkdir(parents=True, exist_ok=True)
    clean_jobs = [{k: v for k, v in j.items() if not k.startswith("_")} for j in jobs]
    args.manifest_out.write_text(json.dumps(clean_jobs, indent=2) + "\n", encoding="utf-8")

    if args.enqueue and not args.dry_run:
        added = 0
        for j_clean in clean_jobs:
            try:
                cop.enqueue_job(args.queue_dir, j_clean, overwrite=False)
                added += 1
            except FileExistsError:
                pass
        print(f"ENQUEUED={added} (total_jobs={len(clean_jobs)}) -> {args.queue_dir / 'pending'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
