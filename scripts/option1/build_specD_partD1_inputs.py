#!/usr/bin/env python3
"""
Spec D Part D1 Input Builder & AF3 Runner:
  - D1.1: Calibrated Peptide Selectivity Matrix (6 Catchers x 7 peptides = 42 jobs x 2 seeds [101, 202])
  - D1.2: Properly Chimeric-MSA-Enabled Tag-Stem Clearance Re-Test (12 host jobs x 1 seed [101])

Includes hard pre-AF3 MSA & anti-leakage guards (n_msa >= 400 on chimeric hosts & natural Catchers,
zero single_seq leakage on Catchers/peptides, zero external GGGGS/GSGSGS linkers, and strict sentinel isolation).
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(WAVE4C_DIR), str(WAVE5C_DIR), str(R2_CAL_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_opt1a_antizip_inputs import PARENT_RES3_SEQ, TAG_T2_SEQ  # noqa: E402
from build_opt1a_v2_inputs import OPT1A_V2_VARIANTS  # noqa: E402
from build_opt1a_v3_inputs import (  # noqa: E402
    OPT1A_V3_VARIANTS,
    TAG_T2_GP20_SEQ,
    TAG_T2_LOOP22_SEQ,
    TAG_T2_SCR_V2_SEQ,
    TAG_T2_STEM20_SEQ,
)
from common_wave4b import WT_SFGFP_238  # noqa: E402
from common_wave4c import DEFAULT_JAX_CACHE  # noqa: E402
from common_wave5c import WT_1HZH_FC_217  # noqa: E402
from run_af3_controls_r2 import seq_sha12  # noqa: E402
from run_af3_pilot40_validation import assemble_pilot40_jsons, run_pending_inference  # noqa: E402
from run_af3_stageAB_reanchor import build_chimeric_a3m  # noqa: E402

DEFAULT_D1_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/specD_partD1")

# Cached WT MSAs on work (0s jackhmmer)
MSA_CACHE_PATHS: Dict[str, Path] = {
    "SpyCatcher003": Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/6a27c2223635/msa_6a27c2223635/msa_6a27c2223635_data.json"),
    "DogCatcher": Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/5abcd9835921/msa_5abcd9835921/msa_5abcd9835921_data.json"),
    "WT_SFGFP_238": Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache/0731bc3a3850/msa_0731bc3a3850/msa_0731bc3a3850_data.json"),
    "WT_1HZH_FC_217": Path("<DATA_ROOT>/peptide_tag/wave5c_v52/msa_cache/daa5d68ca6cf/msa_daa5d68ca6cf/msa_daa5d68ca6cf_data.json"),
}

SPYTAG003_SEQ = "RGVPHIVMVDAYKRYK"
SPYTAG003_SCR_SEQ = "YKVDRKAVHPMVIGRY"
DOGTAG_SEQ = "DIPATYEFTDGKHYITNEPIPPK"
DOGTAG_SCR_SEQ = "KPYTPEHIYPTDNIGKDFTAEPI"
FLAG_2X_SEQ = "DYKDDDDKDYKDDDDK"
HA_16_SEQ = "YPYDVPDYAYPYDVPD"
MYC_16_SEQ = "EQKLISEEDLEQKLIS"
GS_LINKER16_SEQ = "GGGGSGGGGSGGGGSG"

SELECTIVITY_CATCHERS: List[Dict[str, Any]] = [
    {
        "catcher_id": "SpyCatcher003",
        "msa_mode": "cached_wt_msa",
        "msa_cache_path": str(MSA_CACHE_PATHS["SpyCatcher003"]),
        "lys": ("A", 34),
        "glu": ("A", 80),
        "edge_b3_res": [3, 11],
        "edge_b4_res": [29, 39],
        "catcher_seq": "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT",
    },
    {
        "catcher_id": "DogCatcher",
        "msa_mode": "cached_wt_msa",
        "msa_cache_path": str(MSA_CACHE_PATHS["DogCatcher"]),
        "lys": ("A", 12),
        "glu": ("A", 73),
        "edge_b3_res": [8, 18],
        "edge_b4_res": [76, 87],
        "catcher_seq": "GAMKLGEIEFIKVDKTDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQDVRTGEDGKLTFTNLSDGKYRLIENSEPPGYKPVQNKPIVSFRIVDGEVRDVTSIVPQ",
    },
    {
        "catcher_id": "res3",
        "msa_mode": "single_seq",
        "msa_cache_path": "",
        "lys": ("A", 95),
        "glu": ("A", 87),
        "edge_b3_res": [49, 59],
        "edge_b4_res": [75, 88],
        "catcher_seq": PARENT_RES3_SEQ,
    },
    {
        "catcher_id": "az18",
        "msa_mode": "single_seq",
        "msa_cache_path": "",
        "lys": ("A", 95),
        "glu": ("A", 87),
        "edge_b3_res": [49, 59],
        "edge_b4_res": [75, 88],
        "catcher_seq": next(v["catcher_seq"] for v in OPT1A_V2_VARIANTS if v["design_id"].startswith("az18_")),
    },
    {
        "catcher_id": "az21",
        "msa_mode": "single_seq",
        "msa_cache_path": "",
        "lys": ("A", 95),
        "glu": ("A", 87),
        "edge_b3_res": [49, 59],
        "edge_b4_res": [75, 88],
        "catcher_seq": next(v["catcher_seq"] for v in OPT1A_V3_VARIANTS if v["design_id"].startswith("az21_")),
    },
    {
        "catcher_id": "az31",
        "msa_mode": "single_seq",
        "msa_cache_path": "",
        "lys": ("A", 95),
        "glu": ("A", 87),
        "edge_b3_res": [49, 59],
        "edge_b4_res": [75, 88],
        "catcher_seq": next(v["catcher_seq"] for v in OPT1A_V3_VARIANTS if v["design_id"].startswith("az31_")),
    },
]

PEPTIDE_SLOTS_ORDER = ("cognate", "own_scr", "cross_tag", "FLAG_2x", "HA_16", "Myc_16", "GS_linker16")


def _peptides_for_catcher(catcher_id: str) -> List[Tuple[str, str, str]]:
    if catcher_id == "SpyCatcher003":
        cognate = ("SpyTag003", SPYTAG003_SEQ)
        own_scr = ("SpyTag003_scr", SPYTAG003_SCR_SEQ)
        cross_tag = ("T2", TAG_T2_SEQ)
    elif catcher_id == "DogCatcher":
        cognate = ("DogTag", DOGTAG_SEQ)
        own_scr = ("DogTag_scr", DOGTAG_SCR_SEQ)
        cross_tag = ("SpyTag003", SPYTAG003_SEQ)
    else:
        cognate = ("T2", TAG_T2_SEQ)
        own_scr = ("tag_scr_v2", TAG_T2_SCR_V2_SEQ)
        cross_tag = ("SpyTag003", SPYTAG003_SEQ)
    return [
        ("cognate", cognate[0], cognate[1]),
        ("own_scr", own_scr[0], own_scr[1]),
        ("cross_tag", cross_tag[0], cross_tag[1]),
        ("FLAG_2x", "FLAG_2x", FLAG_2X_SEQ),
        ("HA_16", "HA_16", HA_16_SEQ),
        ("Myc_16", "Myc_16", MYC_16_SEQ),
        ("GS_linker16", "GS_linker16", GS_LINKER16_SEQ),
    ]


def count_a3m_seqs(a3m_text: str) -> int:
    if not a3m_text:
        return 0
    return sum(1 for ln in a3m_text.splitlines() if ln.startswith(">"))


def _load_cached_unpaired_msa(cache_json_path: Path, expected_seq: str) -> str:
    if not cache_json_path.exists():
        raise FileNotFoundError(f"Missing cached MSA JSON: {cache_json_path}")
    data = json.loads(cache_json_path.read_text())
    prot = data["sequences"][0]["protein"]
    if prot["sequence"] != expected_seq:
        raise ValueError(
            f"Cached MSA sequence mismatch in {cache_json_path}: "
            f"got len={len(prot['sequence'])} vs expected len={len(expected_seq)}"
        )
    msa = prot["unpairedMsa"]
    n_seqs = count_a3m_seqs(msa)
    if n_seqs < 400:
        raise ValueError(f"Cached MSA {cache_json_path} depth too shallow: {n_seqs} < 400")
    return msa


def build_selectivity_jobs() -> List[Dict[str, Any]]:
    jobs: List[Dict[str, Any]] = []
    for c in SELECTIVITY_CATCHERS:
        cid = c["catcher_id"]
        cseq = c["catcher_seq"]
        for slot, pep_id, pseq in _peptides_for_catcher(cid):
            jobs.append({
                "job_id": f"{cid}__{slot}",
                "catcher_id": cid,
                "slot": slot,
                "peptide_id": pep_id,
                "peptide_seq": pseq,
                "msa_mode": c["msa_mode"],
                "msa_cache_path": c["msa_cache_path"],
                "chains": [("A", cseq), ("B", pseq)],
                "chain_msa_modes": [c["msa_mode"], "single_seq"],
                "lys": list(c["lys"]),
                "glu": list(c["glu"]),
                "edge_b3_res": c["edge_b3_res"],
                "edge_b4_res": c["edge_b4_res"],
                "seeds": [101, 202],
            })
    assert len(jobs) == 42, f"Expected 42 selectivity jobs, got {len(jobs)}"
    return jobs


def assemble_selectivity_jsons(
    jobs: Sequence[Dict[str, Any]],
    assembled_dir: Path,
    seeds: Sequence[int] = (101, 202),
) -> List[Path]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    cached_msa_by_cid: Dict[str, str] = {}
    out_paths: List[Path] = []

    for job in jobs:
        cid = job["catcher_id"]
        cseq = job["chains"][0][1]
        pseq = job["chains"][1][1]
        if job["msa_mode"] == "cached_wt_msa":
            if cid not in cached_msa_by_cid:
                cached_msa_by_cid[cid] = _load_cached_unpaired_msa(Path(job["msa_cache_path"]), cseq)
            a_msa = cached_msa_by_cid[cid]
        elif job["msa_mode"] == "single_seq":
            a_msa = ""
        else:
            raise ValueError(f"Unknown msa_mode {job['msa_mode']}")

        payload = {
            "name": job["job_id"],
            "dialect": "alphafold3",
            "version": 2,
            "modelSeeds": list(seeds),
            "sequences": [
                {
                    "protein": {
                        "id": "A",
                        "sequence": cseq,
                        "unpairedMsa": a_msa,
                        "pairedMsa": "",
                        "templates": [],
                    }
                },
                {
                    "protein": {
                        "id": "B",
                        "sequence": pseq,
                        "unpairedMsa": "",
                        "pairedMsa": "",
                        "templates": [],
                    }
                },
            ],
        }
        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        validate_selectivity_json(out_p, job)
        out_paths.append(out_p)
    return out_paths


def validate_selectivity_json(json_path: Path, job: Dict[str, Any]) -> Dict[str, Any]:
    payload = json.loads(json_path.read_text())
    assert list(payload["modelSeeds"]) == [101, 202], f"{json_path.name}: seeds={payload['modelSeeds']}"
    seqs = payload["sequences"]
    assert len(seqs) == 2
    p_a = seqs[0]["protein"]
    p_b = seqs[1]["protein"]
    assert p_a["templates"] == [] and p_b["templates"] == [], f"{json_path.name}: templates non-empty"
    assert p_a["pairedMsa"] == "" and p_b["pairedMsa"] == "", f"{json_path.name}: pairedMsa non-empty"
    assert p_b["unpairedMsa"] == "", f"{json_path.name}: Chain B unpairedMsa must be empty"
    n_msa_a = count_a3m_seqs(p_a["unpairedMsa"])
    if job["msa_mode"] == "cached_wt_msa":
        assert n_msa_a >= 4000, f"{json_path.name}: natural Catcher MSA depth {n_msa_a} < 4000"
        first_row = p_a["unpairedMsa"].splitlines()[1].strip()
        assert first_row == p_a["sequence"], f"{json_path.name}: MSA row 0 != sequence"
    else:
        assert p_a["unpairedMsa"] == "", f"{json_path.name}: single_seq Catcher MSA non-empty"
    return {"job_id": job["job_id"], "n_msa_A": n_msa_a, "n_msa_B": 0}


def build_tag_stem_jobs() -> List[Dict[str, Any]]:
    az21_v = next(v for v in OPT1A_V3_VARIANTS if v["design_id"].startswith("az21_"))
    az31_v = next(v for v in OPT1A_V3_VARIANTS if v["design_id"].startswith("az31_"))

    az21_specs = [
        ("sfGFP_Nterm_bare16", "gfp", WT_SFGFP_238, 0, TAG_T2_SEQ + WT_SFGFP_238, (1, 16), 13, 0.75),
        ("sfGFP_Nterm_stem20", "gfp", WT_SFGFP_238, 0, TAG_T2_STEM20_SEQ + WT_SFGFP_238, (1, 20), 15, 0.75),
        ("sfGFP_Cterm_bare16", "gfp", WT_SFGFP_238, 238, WT_SFGFP_238 + TAG_T2_SEQ, (239, 254), 251, 0.75),
        ("sfGFP_Cterm_stem20", "gfp", WT_SFGFP_238, 238, WT_SFGFP_238 + TAG_T2_STEM20_SEQ, (239, 258), 253, 0.75),
        ("1HZH_HC_C_bare16", "igg_fc", WT_1HZH_FC_217, 217, WT_1HZH_FC_217 + TAG_T2_SEQ, (218, 233), 230, 0.65),
        ("1HZH_HC_C_stem20", "igg_fc", WT_1HZH_FC_217, 217, WT_1HZH_FC_217 + TAG_T2_STEM20_SEQ, (218, 237), 232, 0.65),
        ("sfGFP_172_stem20", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_STEM20_SEQ + WT_SFGFP_238[172:], (173, 192), 187, 0.75),
        ("sfGFP_172_loop22", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_LOOP22_SEQ + WT_SFGFP_238[172:], (173, 194), 188, 0.75),
        ("sfGFP_172_GP20", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_GP20_SEQ + WT_SFGFP_238[172:], (173, 192), 187, 0.75),
        ("1HZH_CH3_S428_loop22", "igg_fc", WT_1HZH_FC_217, 170, WT_1HZH_FC_217[:170] + TAG_T2_LOOP22_SEQ + WT_1HZH_FC_217[170:], (171, 192), 186, 0.65),
    ]
    az31_specs = [
        ("sfGFP_Nterm_stem20", "gfp", WT_SFGFP_238, 0, TAG_T2_STEM20_SEQ + WT_SFGFP_238, (1, 20), 15, 0.75),
        ("sfGFP_Cterm_stem20", "gfp", WT_SFGFP_238, 238, WT_SFGFP_238 + TAG_T2_STEM20_SEQ, (239, 258), 253, 0.75),
    ]

    jobs: List[Dict[str, Any]] = []
    for v_obj, specs in ((az21_v, az21_specs), (az31_v, az31_specs)):
        did = str(v_obj["design_id"])
        c_seq = str(v_obj["catcher_seq"])
        for sname, htype, wt_seq, pref_len, host_seq, ins_rng, cat_asx, floor in specs:
            assert "GGGGS" not in host_seq and "GSGSGS" not in host_seq, f"{did}__{sname}: unexpected external linker"
            assert host_seq[cat_asx - 1] == "D", f"{did}__{sname}: expected catalytic D at {cat_asx}"
            jobs.append({
                "job_id": f"{did}__{sname}",
                "design_id": did,
                "sidecar_group": "tag_stem",
                "eval_mode": sname,
                "msa_mode": "chimeric_msa",
                "chains": [("A", host_seq), ("B", c_seq)],
                "chain_msa_modes": ["chimeric", "single_seq"],
                "wt_host_seq": wt_seq,
                "prefix_len": pref_len,
                "msa_insert_len": len(host_seq) - len(wt_seq),
                "lys": ("B", 95),
                "asx": ("A", cat_asx),
                "glu": ("B", 87),
                "host": htype,
                "host_chain": "A",
                "catcher_chain": "B",
                "catcher_len": len(c_seq),
                "tag_len": ins_rng[1] - ins_rng[0] + 1,
                "insert_range": list(ins_rng),
                "linker_pad": [0, 0],
                "ipsae_floor": floor,
                "seeds": [101],
            })
    assert len(jobs) == 12, f"Expected 12 tag-stem jobs, got {len(jobs)}"
    return jobs


def validate_tag_stem_json(json_path: Path, job: Dict[str, Any], check_rows: int = 20) -> Dict[str, Any]:
    """Hard Pre-AF3 Guard: abort before GPU if MSA depth, chimeric column alignment, or anti-leakage fails."""
    payload = json.loads(json_path.read_text())
    seqs = payload["sequences"]
    assert len(seqs) == 2
    p_a = seqs[0]["protein"]
    p_b = seqs[1]["protein"]
    host_seq = p_a["sequence"]
    assert "GGGGS" not in host_seq and "GSGSGS" not in host_seq, f"{json_path.name}: external linker detected"
    assert p_a["templates"] == [] and p_b["templates"] == [], f"{json_path.name}: templates non-empty"
    assert p_a["pairedMsa"] == "" and p_b["pairedMsa"] == "", f"{json_path.name}: pairedMsa non-empty"
    assert p_b["unpairedMsa"] == "", f"{json_path.name}: Chain B unpairedMsa must be empty (single_seq)"

    a3m_lines = p_a["unpairedMsa"].splitlines()
    row_seqs: List[str] = []
    i = 0
    while i < len(a3m_lines):
        if a3m_lines[i].startswith(">") and i + 1 < len(a3m_lines):
            row_seqs.append(a3m_lines[i + 1].strip())
            i += 2
        else:
            i += 1

    n_msa_a = len(row_seqs)
    assert n_msa_a >= 400, f"{json_path.name}: n_msa_seqs(A)={n_msa_a} < 400"
    assert row_seqs[0] == host_seq, f"{json_path.name}: MSA row 0 != host_seq"

    pref_len = int(job["prefix_len"])
    ins_len = int(job["msa_insert_len"])
    expected_gap = "-" * ins_len

    sample_indices = list(range(1, min(check_rows, n_msa_a)))
    if n_msa_a > check_rows:
        sample_indices.append(n_msa_a - 1)
    for r_idx in sample_indices:
        r_seq = row_seqs[r_idx]
        aligned = "".join(ch for ch in r_seq if not ch.islower())
        assert len(aligned) == len(host_seq), (
            f"{json_path.name} row {r_idx}: aligned len {len(aligned)} != {len(host_seq)}"
        )
        assert aligned[pref_len : pref_len + ins_len] == expected_gap, (
            f"{json_path.name} row {r_idx}: expected '{expected_gap}' at {pref_len}:{pref_len+ins_len}, "
            f"got '{aligned[pref_len : pref_len + ins_len]}'"
        )
    return {"job_id": job["job_id"], "n_msa_A": n_msa_a, "host_len": len(host_seq), "checked_rows": len(sample_indices)}


def assemble_tag_stem_jsons(
    jobs: Sequence[Dict[str, Any]],
    assembled_dir: Path,
    seeds: Sequence[int] = (101,),
) -> List[Path]:
    wt_msas = {
        seq_sha12(WT_SFGFP_238): _load_cached_unpaired_msa(MSA_CACHE_PATHS["WT_SFGFP_238"], WT_SFGFP_238),
        seq_sha12(WT_1HZH_FC_217): _load_cached_unpaired_msa(MSA_CACHE_PATHS["WT_1HZH_FC_217"], WT_1HZH_FC_217),
    }
    paths = assemble_pilot40_jsons(list(jobs), wt_msas, assembled_dir, seeds=list(seeds))
    for jp, job in zip(paths, jobs):
        validate_tag_stem_json(jp, job, check_rows=20)
    return paths


def stage_build(out_root: Path, write_sentinels: bool = True) -> Dict[str, Any]:
    out_root.mkdir(parents=True, exist_ok=True)
    sel_root = out_root / "selectivity_af3"
    stem_root = out_root / "tag_stem_af3"
    sel_root.mkdir(parents=True, exist_ok=True)
    stem_root.mkdir(parents=True, exist_ok=True)

    sel_jobs = build_selectivity_jobs()
    sel_paths = assemble_selectivity_jsons(sel_jobs, sel_root / "assembled_jsons", seeds=(101, 202))
    (sel_root / "selectivity_jobs_meta.json").write_text(json.dumps(sel_jobs, indent=2) + "\n")

    stem_jobs = build_tag_stem_jobs()
    stem_paths = assemble_tag_stem_jsons(stem_jobs, stem_root / "assembled_jsons", seeds=(101,))
    (stem_root / "tag_stem_jobs_meta.json").write_text(json.dumps(stem_jobs, indent=2) + "\n")

    if write_sentinels:
        (out_root / ".done_specD_partD1_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} sel={len(sel_paths)} stem={len(stem_paths)}\n"
        )
    return {"sel_jobs": sel_jobs, "sel_paths": sel_paths, "stem_jobs": stem_jobs, "stem_paths": stem_paths}


def stage_af3(out_root: Path, gpu_device: int = 0, num_samples: int = 5, only_group: str = "all") -> None:
    sel_root = out_root / "selectivity_af3"
    stem_root = out_root / "tag_stem_af3"

    if only_group in ("all", "selectivity"):
        sel_jobs = json.loads((sel_root / "selectivity_jobs_meta.json").read_text())
        for j in sel_jobs:
            validate_selectivity_json(sel_root / "assembled_jsons" / f"{j['job_id']}.json", j)
        run_pending_inference(
            sel_jobs,
            assembled_dir=sel_root / "assembled_jsons",
            pending_dir=sel_root / "pending_jsons",
            pred_dir=sel_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101, 202],
            num_samples=num_samples,
            gpu_device=gpu_device,
            skip_existing=True,
        )
        (out_root / ".done_specD_partD1_sel_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(sel_jobs)}\n"
        )

    if only_group in ("all", "tag_stem"):
        stem_jobs = json.loads((stem_root / "tag_stem_jobs_meta.json").read_text())
        for j in stem_jobs:
            validate_tag_stem_json(stem_root / "assembled_jsons" / f"{j['job_id']}.json", j, check_rows=20)
        run_pending_inference(
            stem_jobs,
            assembled_dir=stem_root / "assembled_jsons",
            pending_dir=stem_root / "pending_jsons",
            pred_dir=stem_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101],
            num_samples=num_samples,
            gpu_device=gpu_device,
            skip_existing=True,
        )
        (out_root / ".done_specD_partD1_stem_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(stem_jobs)}\n"
        )

    if only_group == "all":
        (out_root / ".done_specD_partD1_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n"
        )


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_D1_OUT_ROOT)
    ap.add_argument("--stage", choices=["build", "af3"], default="build")
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--only-group", choices=["all", "selectivity", "tag_stem"], default="all")
    ap.add_argument("--dry-test", action="store_true", help="Assemble into isolated tmp dir with ZERO sentinels")
    args = ap.parse_args()

    if args.dry_test:
        dry_root = args.out_root
        if dry_root.resolve() == DEFAULT_D1_OUT_ROOT.resolve():
            dry_root = DEFAULT_D1_OUT_ROOT.parent / "specD_dry_test_tmp"
        res = stage_build(dry_root, write_sentinels=False)
        print(
            json.dumps(
                {
                    "status": "DRY_BUILD_OK",
                    "out_root": str(dry_root),
                    "n_selectivity_jsons": len(res["sel_paths"]),
                    "n_tag_stem_jsons": len(res["stem_paths"]),
                },
                indent=2,
            ),
            flush=True,
        )
        return 0

    if args.stage == "build":
        res = stage_build(args.out_root, write_sentinels=True)
        print(
            f"[SpecD D1 Build] selectivity={len(res['sel_paths'])} tag_stem={len(res['stem_paths'])} -> {args.out_root}",
            flush=True,
        )
        return 0

    if args.stage == "af3":
        stage_af3(args.out_root, gpu_device=args.gpu_device, num_samples=args.num_samples, only_group=args.only_group)
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
