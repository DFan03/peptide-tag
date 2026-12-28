#!/usr/bin/env python3
"""Prepare Gate-1/2 dry-run & enqueue manifests for Compact Parity Sprint (C1, C3, C4)."""
from __future__ import annotations

import argparse
import csv
import json
import random
import shlex
import subprocess
import sys
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_QUEUE_DIR = REPO_ROOT / "runs" / "colab_md_queue"

OUT_DIR = REPO_ROOT / "runs" / "compact_parity_sprint_2026-12-17"
WORK_ROOT = Path("<DATA_ROOT>/peptide_tag")
WORK_C1_MD_ROOT = WORK_ROOT / "runs" / "compact_parity_sprint_2026-12-17" / "c1_ti_md"
LOCAL_INPUTS = REPO_ROOT / "runs" / "colab_md_queue" / "inputs"
DEFAULT_TARGETS_JSON = REPO_ROOT / "scripts" / "r1_final_sprints" / "c4_extracted_targets.json"

ANCHOR_IDS = [
    "ctl_spy003",
    "ctl_spy001_e77d",
    "ctl_dog",
    "ctl_snoop",
    "ctl_sdy_dang_short",
    "ctl_dnipb2_split",
]

ANCHOR_XVAL_DIR = {
    "ctl_spy003": "af3_holo_spy003",
    "ctl_spy001_e77d": "af3_holo_spy001_e77d",
    "ctl_dog": "af3_holo_dog",
    "ctl_snoop": "af3_holo_snoop",
    "ctl_sdy_dang_short": "af3_holo_sdy_dC6",
    "ctl_dnipb2_split": "af3_holo_dnipb2",
}

ASX_POS_MAP = {
    "bb08_res3": 13,
    "bb08_az21": 13,
    "w7_L98": 8,
    "w8_L104": 8,
    "w8_L104_Y66F": 8,
    "A0A9X2H4H0_402": 10,
    "E6MHV8_500": 10,
    "ctl_spy003": 10,
    "ctl_spy001_e77d": 7,
    "ctl_dog": 17,
    "ctl_snoop": 9,
    "ctl_sdy_dang_short": 7,
    "ctl_dnipb2_split": 20,
}

ZERO_MSA_TARGETS = {
    "bb08_res3",
    "bb08_az21",
    "w7_L98",
    "w8_L104",
    "w8_L104_Y66F",
    "ctl_dnipb2_split",
}


def make_asx_preserving_scramble(seq: str, asx_pos_1based: int = 8, seed: int = 101) -> str:
    idx_fix = max(0, min(len(seq) - 1, asx_pos_1based - 1))
    other_idx = [i for i in range(len(seq)) if i != idx_fix]
    other_chars = [seq[i] for i in other_idx]
    best_s, best_id = seq, len(seq)
    for attempt in range(50):
        rng = random.Random(seed + attempt * 31)
        perm = list(other_chars)
        rng.shuffle(perm)
        arr = list(seq)
        for j, pos in enumerate(other_idx):
            arr[pos] = perm[j]
        cand = "".join(arr)
        ident = sum(1 for a, b in zip(cand, seq) if a == b)
        if ident < best_id:
            best_id, best_s = ident, cand
        if ident < 4:
            return cand
    return best_s


def _map_ti_variant(ti_chem: str) -> str:
    if ti_chem in ("TI_ASN_5H", "TI_ASN"):
        return "TI_ASN"
    if ti_chem in ("TI_ASP_4H", "TI_ASP"):
        return "TI_ASP_4H"
    return ti_chem


def _af3_0msa_json(name: str, chains: list[tuple[str, str]]) -> dict[str, Any]:
    return {
        "name": name,
        "modelSeeds": [101, 202, 303],
        "sequences": [
            {
                "protein": {
                    "id": cid,
                    "sequence": seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": [],
                }
            }
            for cid, seq in chains
        ],
        "dialect": "alphafold3",
        "version": 1,
    }


def _fetch_seed_cifs_from_work(c1_specs: list[dict[str, Any]]) -> dict[str, Path]:
    """Fetch per-seed (101, 202, 303) top-ranked holo CIFs from work into LOCAL_INPUTS."""
    LOCAL_INPUTS.mkdir(parents=True, exist_ok=True)
    # Query work once for all unique (holo_af3_dir, seed) pairs
    queries = sorted({(j["holo_af3_dir"], j["seed"]) for j in c1_specs})
    py_script = """
import csv, json, sys
from pathlib import Path
queries = json.loads(sys.argv[1])
res = {}
for hdir_s, seed in queries:
    hdir = Path(hdir_s)
    rfile = next(hdir.glob("*ranking_scores.csv"), None)
    best_sample, best_score = 0, -1e9
    if rfile and rfile.exists():
        with open(rfile, newline="", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                if int(row["seed"]) == int(seed) and float(row["ranking_score"]) > best_score:
                    best_score = float(row["ranking_score"])
                    best_sample = int(row["sample"])
    cand = hdir / f"seed-{seed}_sample-{best_sample}" / f"{hdir.name}_seed-{seed}_sample-{best_sample}_model.cif"
    if not cand.exists():
        cand = sorted(hdir.glob(f"seed-{seed}_sample-*/*_model.cif"))[0]
    res[f"{hdir_s}::{seed}"] = str(cand)
print(json.dumps(res))
"""
    proc = subprocess.run(
        [
            "ssh",
            "-o",
            "BatchMode=yes",
            "work",
            f"<DATA_ROOT>/miniforge3/envs/mtgase_cuda/bin/python - {shlex.quote(json.dumps(queries))}",
        ],
        input=py_script,
        text=True,
        capture_output=True,
        check=True,
    )
    remote_map = json.loads(proc.stdout)
    local_map: dict[str, Path] = {}
    for j in c1_specs:
        key = f"{j['holo_af3_dir']}::{j['seed']}"
        rem_p = remote_map[key]
        loc_p = LOCAL_INPUTS / f"{j['job_id']}.cif"
        if not loc_p.exists() or loc_p.stat().st_size < 1000:
            subprocess.run(["scp", "-q", f"work:{rem_p}", str(loc_p)], check=True)
        local_map[j["job_id"]] = loc_p
    return local_map


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-run", action="store_true", help="Generate manifests only (no Colab enqueue)")
    ap.add_argument("--enqueue", action="store_true", help="Fetch per-seed CIFs and enqueue C1 to Colab L4 queue")
    ap.add_argument("--ho-sigma-nm", type=float, default=0.04, help="HO guard sigma (nm) for C1 TI parity runs (default 0.04)")
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    c3_dir = OUT_DIR / "c3_af3_0msa_inputs"
    c3_dir.mkdir(parents=True, exist_ok=True)

    controls = {
        c["control_id"]: c
        for c in json.loads((REPO_ROOT / "scripts" / "controls_v3" / "controls_v3_unified.json").read_text())
    }
    c4_raw = json.loads(DEFAULT_TARGETS_JSON.read_text())

    # 1. C1: 24 runs (6 anchors + bb08_res3 + bb08_az21) x 3 reps
    c1_specs: list[dict[str, Any]] = []
    for cid in ANCHOR_IDS:
        c = controls[cid]
        ch_map = {"catcher": "A", "tag": "B"}
        lys = [ch_map[c["lys_chain"]], str(c["lys_idx"])]
        asx = [ch_map[c["asx_chain"]], str(c["asx_idx"])]
        glu = [ch_map[c["glu_chain"]], str(c["glu_idx"])]
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            c1_specs.append({
                "job_id": f"c1_parity_{cid}__ti_2ns_rep{rep}",
                "sys_name": f"c1_parity_{cid}__ti_2ns",
                "target": cid,
                "replicate": rep,
                "seed": seed,
                "chemistry": c["chemistry"],
                "variant": _map_ti_variant(c["ti_chem"]),
                "glu_var": c.get("glu_var") or "GLH",
                "lys": lys,
                "asx": asx,
                "glu": glu,
                "holo_af3_dir": str(WORK_ROOT / "xval_tier1" / "af3_preds" / ANCHOR_XVAL_DIR[cid]),
            })

    for cid, dir_nm in (
        ("bb08_res3", "res3_D41S_K43E_0cys__T2_WT__holo"),
        ("bb08_az21", "az21_dc3_E78Q_0cys__T2_WT__holo"),
    ):
        for rep, seed in ((1, 101), (2, 202), (3, 303)):
            c1_specs.append({
                "job_id": f"c1_parity_{cid}__ti_2ns_rep{rep}",
                "sys_name": f"c1_parity_{cid}__ti_2ns",
                "target": cid,
                "replicate": rep,
                "seed": seed,
                "chemistry": "Lys-Asp",
                "variant": "TI_ASP_4H",
                "glu_var": "GLH",
                "lys": ["A", "95"],
                "asx": ["B", "13"],
                "glu": ["A", "87"],
                "holo_af3_dir": str(WORK_ROOT / "r1_final_sprints" / "sprint1" / "stage1a_af3" / "preds" / dir_nm),
            })

    # Always write full stage2_3_md-compatible schema in manifest
    c1_manifest_out: list[dict[str, Any]] = []
    for s in c1_specs:
        spec_ti = {
            "mode": "b2_ti",
            "chemistry": s["chemistry"],
            "variant": s["variant"],
            "default_ns": 2.0,
            "default_temp_K": 300.0,
            "lys": s["lys"],
            "asx": s["asx"],
            "glu": s["glu"],
            "oxyanion_donor": None,
            "glu_var": s["glu_var"],
            "max_t0_d_nz_cg_A": 4.5,
        }
        c1_manifest_out.append({
            **s,
            "job_type": "stage2_3_md",
            "priority": "normal",
            "priority_score": 350,
            "duration_ns": 2.0,
            "temp_k": 300.0,
            "dt_fs": 1.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": None,
            "ho_sigma_nm": float(args.ho_sigma_nm),
            "box_shape": "dodecahedron",
            "direct_step": True,
            "work_sync_dir": str(WORK_C1_MD_ROOT),
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": str(WORK_C1_MD_ROOT),
            "claim_run_tag": f"{s['sys_name']}_rep{s['replicate']}",
            "spec_override": spec_ti,
        })
    (OUT_DIR / "c1_colab_ti_manifest.json").write_text(json.dumps(c1_manifest_out, indent=2) + "\n")

    # 2. C3: 26 0-MSA AF3 JSONs (pin exact scr_seq shared with C4)
    c3_manifest: list[dict[str, Any]] = []
    scr_map: dict[str, str] = {}
    for cid, info in c4_raw.items():
        scr_map[cid] = make_asx_preserving_scramble(info["tseq"], asx_pos_1based=ASX_POS_MAP[cid], seed=101)

    for cid in ANCHOR_IDS:
        c = controls[cid]
        cseq, tseq = c["catcher_seq"], c["tag_seq"]
        scr = scr_map[cid]
        modes = [
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
            ("sel_tag_scr_v2", [("A", cseq), ("B", scr)]),
        ]
        for mode, chs in modes:
            jname = f"{cid}__{mode}_0msa"
            jp = c3_dir / f"{jname}.json"
            jp.write_text(json.dumps(_af3_0msa_json(jname, chs), indent=2) + "\n")
            c3_manifest.append({"name": jname, "target": cid, "mode": mode, "json": str(jp)})

    for cid in ("ctl_3phs", "ctl_3kptN"):
        c = controls[cid]
        jname = f"{cid}__apo1x_0msa"
        jp = c3_dir / f"{jname}.json"
        jp.write_text(json.dumps(_af3_0msa_json(jname, [("A", c["catcher_seq"])]), indent=2) + "\n")
        c3_manifest.append({"name": jname, "target": cid, "mode": "apo1x", "json": str(jp)})

    (OUT_DIR / "c3_af3_0msa_manifest.json").write_text(json.dumps(c3_manifest, indent=2) + "\n")

    # 3. C4: 13 Boltz-2 targets with pinned scr_seq matching C3
    c4_manifest: list[dict[str, Any]] = []
    for cid, info in c4_raw.items():
        c4_manifest.append({
            "catcher_id": cid,
            "cseq": info["cseq"],
            "tseq": info["tseq"],
            "scr_seq": scr_map[cid],
            "zero_msa": cid in ZERO_MSA_TARGETS,
            "asx_pos": ASX_POS_MAP[cid],
            "af3_holo_cif": info["af3_holo_cif"],
        })
    (OUT_DIR / "c4_boltz2_manifest.json").write_text(json.dumps(c4_manifest, indent=2) + "\n")

    print(f"C1={len(c1_manifest_out)} TI runs | C3={len(c3_manifest)} 0-MSA AF3 JSONs | C4={len(c4_manifest)} Boltz-2 targets -> {OUT_DIR}")

    if args.enqueue and not args.dry_run:
        sys.path.insert(0, str(REPO_ROOT / "scripts" / "option1"))
        import colab_option1_pool as cop  # noqa: E402

        local_cifs = _fetch_seed_cifs_from_work(c1_specs)
        added = 0
        for item in c1_manifest_out:
            j = cop.build_stage2_3_md_job_spec(
                job_id=item["job_id"],
                sys_name=item["sys_name"],
                input_cif=local_cifs[item["job_id"]],
                spec_override=item["spec_override"],
                replicate=item["replicate"],
                temp_k=item["temp_k"],
                duration_ns=item["duration_ns"],
                dt_fs=item["dt_fs"],
                eq_dt_fs=item["eq_dt_fs"],
                hmr_amu=item["hmr_amu"],
                work_sync_dir=item["work_sync_dir"],
                work_sync_host="work",
                claim_ssh_host="work",
                claim_dir=item["claim_dir"],
                claim_run_tag=item["claim_run_tag"],
                priority="normal",
            )
            j["priority_score"] = 350
            j["ho_sigma_nm"] = float(args.ho_sigma_nm)
            try:
                cop.enqueue_job(args.queue_dir, j, overwrite=False)
                added += 1
            except FileExistsError:
                pass
        print(f"ENQUEUED={added}/{len(c1_manifest_out)} C1 jobs -> {args.queue_dir / 'pending'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
