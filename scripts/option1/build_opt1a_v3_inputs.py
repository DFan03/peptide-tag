#!/usr/bin/env python3
"""
Option 1A-v3 (Spec A) Input Builder, Neon Dry Tests & AF3/Chai-1 Runner:
  - 12 Plain-PBS Charge-Balanced & Structured-Open Anti-Zip Variants (`az21..az32` on `res3`)
  - A.3 Sidecar: Tag-Stem Clearance (`10` 1-seed host jobs), `tag_scr_v2` (`3` 3-seed jobs),
    and Single-Cys Dye-Handle (`E61C` + `D37C`, `12` 3-seed jobs)
  - Neon Dry Tests A.4 #1 (Sequence/Invariants/q7.4) and #3 (`tag_scr_v2` & Stem-Tag Assembly).
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(WAVE5C_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_opt1a_antizip_inputs import (  # noqa: E402
    PARENT_AB_PDBS,
    PARENT_RES3_SEQ,
    TAG_T2_SEQ,
    _ensure_af3_deps,
    _panel_to_af3_jobs,
    _write_mutated_ab_pdb,
    verify_variant_invariants,
)

DEFAULT_V3_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/partA_v3")

TAG_T2_STEM20_SEQ = "GSRVSYRVSEGTYSDQVQGS"       # 20 aa, cat D15
TAG_T2_LOOP22_SEQ = "GSGRVSYRVSEGTYSDQVQGSG"     # 22 aa, cat D16
TAG_T2_GP20_SEQ = "GPRVSYRVSEGTYSDQVQPG"         # 20 aa, cat D15
TAG_T2_SCR_V2_SEQ = "GDQSEVVRYQSRTVSY"           # 16 aa, turn-breaking negative control
T5_R8_STEM19_SEQ = "GSGPELLKTVSPEPTRGSG"         # 19 aa, linear backup

QBAL6_MUTS: Dict[int, str] = {6: "K", 15: "Q", 19: "Q", 22: "K"}
QBAL8_MUTS: Dict[int, str] = {**QBAL6_MUTS, 33: "K"}
QBAL12_MUTS: Dict[int, str] = {**QBAL8_MUTS, 2: "Q", 5: "Q", 34: "Q", 105: "Q"}
QBAL14_MUTS: Dict[int, str] = {**QBAL12_MUTS, 9: "Q", 26: "Q"}

# Exact 12 Spec A.1 variants (az21..az32 on res3 parent, 106 aa)
OPT1A_V3_VARIANTS: List[Dict[str, Any]] = [
    {
        "design_id": "az21_az18_qbal14",
        "parent": "res3",
        "group": "A1_PBS",
        "muts": {**QBAL14_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 81: "D", 82: "E", 84: "E"},
        "q74_target": -8.21,
        "pI_target": 4.41,
        "catcher_seq": "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az22_az18_qbal12",
        "parent": "res3",
        "group": "A1_PBS",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 81: "D", 82: "E", 84: "E"},
        "q74_target": -10.21,
        "pI_target": 4.31,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az23_az13_qbal12",
        "parent": "res3",
        "group": "A1_PBS",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "E"},
        "q74_target": -7.21,
        "pI_target": 4.49,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az24_az01_qbal12",
        "parent": "res3",
        "group": "A1_PBS",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 79: "K", 82: "E", 84: "E"},
        "q74_target": -7.21,
        "pI_target": 4.49,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az25_az18_IKEK_qbal12",
        "parent": "res3",
        "group": "A2_STRUCT",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 79: "K", 81: "D", 82: "E", 84: "E"},
        "q74_target": -9.21,
        "pI_target": 4.38,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEKGDEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az26_az18_VKEK_qbal12",
        "parent": "res3",
        "group": "A2_STRUCT",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "V", 77: "K", 78: "E", 79: "K", 81: "D", 82: "E", 84: "E"},
        "q74_target": -9.21,
        "pI_target": 4.38,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEVKEKGDEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az27_az18_S84wt_qbal12",
        "parent": "res3",
        "group": "A2_MILD",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 81: "D", 82: "E"},
        "q74_target": -9.21,
        "pI_target": 4.36,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVSAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az28_az18_S84Q_qbal12",
        "parent": "res3",
        "group": "A2_MILD",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 79: "K", 81: "D", 82: "E", 84: "Q"},
        "q74_target": -8.21,
        "pI_target": 4.43,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEKGDEVQAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az29_res3_mild_qbal8",
        "parent": "res3",
        "group": "A2_MIN",
        "muts": {**QBAL8_MUTS, 53: "E", 55: "E", 76: "I", 79: "K", 81: "D", 82: "E"},
        "q74_target": -11.21,
        "pI_target": 4.30,
        "catcher_seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGDEVSAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az30_az13_N81D_qbal12",
        "parent": "res3",
        "group": "A2_STRUCT",
        "muts": {**QBAL12_MUTS, 53: "E", 55: "E", 76: "I", 79: "K", 81: "D", 82: "E", 84: "E"},
        "q74_target": -8.21,
        "pI_target": 4.43,
        "catcher_seq": "DQKLQKILEKLENAQTIEQYYKAFQELAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGDEVEAEESKEQFIEKIKKFVEILKQS",
    },
    {
        "design_id": "az31_az18_qbal6",
        "parent": "res3",
        "group": "A3_CTRL",
        "muts": {**QBAL6_MUTS, 53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 81: "D", 82: "E", 84: "E"},
        "q74_target": -16.21,
        "pI_target": 4.09,
        "catcher_seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az32_res3_qbal8_ctrl",
        "parent": "res3",
        "group": "A3_CTRL",
        "muts": {**QBAL8_MUTS, 76: "I", 81: "D"},
        "q74_target": -9.21,
        "pI_target": 4.36,
        "catcher_seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLKEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFEITKQGDTVSAEESKEQFIEKIKKFVEILKES",
    },
]


def verify_v3_variant_invariants(v: Dict[str, Any]) -> None:
    """Verify Spec A.1 invariants on res3 parent + QBAL/cleft mutations + E61/M70/E86/Q91/K95 + q7.4."""
    from score_bakeoff_filters import compute_charge_and_pi

    assert v["parent"] == "res3", f"{v['design_id']}: expected res3 parent"
    verify_variant_invariants(v)
    seq = v["catcher_seq"]
    assert seq[60] == "E", f"{v['design_id']}: E61 mutated to {seq[60]}"
    assert seq[69] == "M", f"{v['design_id']}: M70 mutated to {seq[69]}"
    assert seq[85] == "E", f"{v['design_id']}: E86 mutated to {seq[85]}"
    assert "DDD" not in seq, f"{v['design_id']}: DDD homopolymer run"
    assert "IKQK" not in seq, f"{v['design_id']}: IKQK misfold motif"
    q74, _ = compute_charge_and_pi(seq)
    assert abs(q74 - float(v["q74_target"])) <= 0.05, f"{v['design_id']}: q74={q74:.2f} vs {v['q74_target']}"


def build_v3_panel_and_inputs(out_root: Path) -> List[Dict[str, Any]]:
    """Build mutated _ab.pdb, _meta.json, and opt1a_manifest.json for az21..az32."""
    from build_opt1a_antizip_inputs import H2_TEMPLATE_META, compute_charge_and_pi, parse_design_pdb

    inputs_dir = out_root / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    panel: List[Dict[str, Any]] = []
    for idx, v in enumerate(OPT1A_V3_VARIANTS, 1):
        verify_v3_variant_invariants(v)
        did = v["design_id"]
        c_seq = v["catcher_seq"]
        q74, pI = compute_charge_and_pi(c_seq)

        vdir = inputs_dir / did
        vdir.mkdir(parents=True, exist_ok=True)
        ab_pdb = vdir / f"{did}_ab.pdb"
        meta_json = vdir / f"{did}_meta.json"

        par_pdb = PARENT_AB_PDBS["res3"]
        if par_pdb.exists():
            _write_mutated_ab_pdb(par_pdb, ab_pdb, v["muts"], c_seq)
            parsed = parse_design_pdb(ab_pdb)
            design_ca = parsed["catcher_ca"]
        else:
            import numpy as np
            design_ca = np.zeros((0, 3), dtype=float)

        meta_obj = {
            "design_id": did,
            "parent": "res3",
            "group": v["group"],
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "tag_seq": TAG_T2_SEQ,
            "muts": {str(k): val for k, val in v["muts"].items()},
        }
        meta_json.write_text(json.dumps(meta_obj, indent=2) + "\n")

        panel.append({
            "design_idx": idx,
            "design_id": did,
            "parent": "res3",
            "group": v["group"],
            "arm": "opt1a_v3",
            "branch": v["group"],
            "generator": "rational_antizip_pbs_v3",
            "subtrack": "res3",
            "scaffold_id": "bb08_s1_res3",
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "L_c": len(c_seq),
            "catcher_seq": c_seq,
            "tag_seq": TAG_T2_SEQ,
            "pI": round(pI, 2),
            "q74": round(q74, 2),
            "muts": {str(k): val for k, val in v["muts"].items()},
            "ab_pdb": str(ab_pdb),
            "meta_json": str(meta_json),
            "tag_template_meta": H2_TEMPLATE_META,
            "design_ca_ready": bool(len(design_ca) == 106),
        })

    (out_root / "opt1a_manifest.json").write_text(json.dumps(panel, indent=2) + "\n")
    return panel


def build_v3_chai1_apo1x_jobs(panel: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Build 12 Chai-1 apo1x jobs (per Spec A.2)."""
    return [
        {
            "job_id": f"{row['design_id']}__apo1x",
            "design_id": str(row["design_id"]),
            "eval_mode": "apo1x",
            "axis": "Axis2_apo",
            "control_id": str(row["design_id"]),
            "chemistry": "MC_4H_std",
            "chains": [("A", str(row["catcher_seq"]))],
            "lys": None,
            "glu": None,
            "asx": None,
            "host": None,
            "insert_range_b": None,
        }
        for row in panel
    ]


def stage_v3_tier1_build(out_root: Path, seeds: Sequence[int]) -> Dict[str, Any]:
    """Assemble 36 AF3 JSONs (3-seed apo1x/holo/apo2x) and 12 Chai-1 apo1x FASTAs for az21..az32."""
    from build_opt1a_antizip_inputs import assemble_pilot40_jsons

    panel = build_v3_panel_and_inputs(out_root)
    af3_root = out_root / "tier1_af3"
    af3_root.mkdir(parents=True, exist_ok=True)
    jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
    assert len(jobs) == 36, f"Expected 36 Option 1A-v3 Tier-1 AF3 jobs, got {len(jobs)}"
    assembled_dir = af3_root / "assembled_jsons"
    json_paths = assemble_pilot40_jsons(jobs, {}, assembled_dir, seeds=list(seeds))

    chai_root = out_root / "tier1_chai1"
    chai_root.mkdir(parents=True, exist_ok=True)
    chai_jobs = build_v3_chai1_apo1x_jobs(panel)
    assert len(chai_jobs) == 12, f"Expected 12 Option 1A-v3 Tier-1 Chai-1 jobs, got {len(chai_jobs)}"
    fasta_dir = chai_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    for cj in chai_jobs:
        lines = []
        for ch_id, seq in cj["chains"]:
            lines.append(f">protein|name={cj['job_id']}_chain{ch_id}")
            lines.append(seq)
        (fasta_dir / f"{cj['job_id']}.fasta").write_text("\n".join(lines) + "\n")
    (chai_root / "tier1_chai1_jobs.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")

    (out_root / ".done_opt1a_build").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} af3_jobs={len(json_paths)} chai_jobs={len(chai_jobs)}\n"
    )
    return {"panel": panel, "af3_jsons": json_paths, "chai_jobs": chai_jobs}


def _select_pbs_winner(out_root: Path) -> Dict[str, Any]:
    """Pick #1 PBS-balanced Tier-1 winner from tier1_winners.json (or top A1/A2 PBS variant from tier1_summary.tsv)."""
    win_p = out_root / "tier1_winners.json"
    if win_p.exists():
        winners = json.loads(win_p.read_text())
        pbs_wins = [w for w in winners if -14.0 <= float(w.get("q74", 0.0)) <= -7.0]
        if pbs_wins:
            return pbs_wins[0]
        if winners:
            return winners[0]
    manifest = json.loads((out_root / "opt1a_manifest.json").read_text())
    return manifest[0]


def _load_az18_and_az01_rows(
    v2_root: Path = Path("<DATA_ROOT>/peptide_tag/option1/partA_v2"),
    parta_root: Path = Path("<DATA_ROOT>/peptide_tag/option1/partA_antizip"),
) -> tuple[Dict[str, Any], Dict[str, Any]]:
    """Load az18 and az01 manifest rows, falling back to hardcoded verified sequences for dry-test portability."""
    az18_row: Optional[Dict[str, Any]] = None
    az01_row: Optional[Dict[str, Any]] = None
    v2_man = v2_root / "opt1a_manifest.json"
    if v2_man.exists():
        for r in json.loads(v2_man.read_text()):
            if r["design_id"].startswith("az18_"):
                az18_row = r
                break
    pa_man = parta_root / "opt1a_manifest.json"
    if pa_man.exists():
        for r in json.loads(pa_man.read_text()):
            if r["design_id"].startswith("az01_"):
                az01_row = r
                break
    if az18_row is None:
        from build_opt1a_v2_inputs import OPT1A_V2_VARIANTS
        v = next(x for x in OPT1A_V2_VARIANTS if x["design_id"].startswith("az18_"))
        az18_row = {
            "design_idx": 6,
            "design_id": v["design_id"],
            "catcher_seq": v["catcher_seq"],
            "tag_seq": TAG_T2_SEQ,
            "q74": -22.21,
        }
    if az01_row is None:
        from build_opt1a_antizip_inputs import OPT1A_VARIANTS
        v = next(x for x in OPT1A_VARIANTS if x["design_id"].startswith("az01_"))
        az01_row = {
            "design_idx": 1,
            "design_id": v["design_id"],
            "catcher_seq": v["catcher_seq"],
            "tag_seq": TAG_T2_SEQ,
            "q74": -19.21,
        }
    return az18_row, az01_row


def build_a3_sidecar_jobs(
    pbs_winner: Dict[str, Any],
    az18_row: Dict[str, Any],
    az01_row: Dict[str, Any],
) -> Dict[str, List[Dict[str, Any]]]:
    """Build Spec A.3 sidecar AF3 jobs: 10 Tag-stem host clearance (1-seed), 3 tag_scr_v2 (3-seed), 12 E61C/D37C (3-seed)."""
    from common_wave4b import WT_SFGFP_238
    from common_wave5c import WT_1HZH_FC_217

    did_win = str(pbs_winner["design_id"])
    c_win = str(pbs_winner["catcher_seq"])

    stem_specs = [
        ("sfGFP_Nterm_bare16", "gfp", WT_SFGFP_238, 0, TAG_T2_SEQ + WT_SFGFP_238, (1, 16), 13, 0.75),
        ("sfGFP_Nterm_stem20", "gfp", WT_SFGFP_238, 0, TAG_T2_STEM20_SEQ + WT_SFGFP_238, (1, 20), 15, 0.75),
        ("sfGFP_Cterm_bare16", "gfp", WT_SFGFP_238, 238, WT_SFGFP_238 + TAG_T2_SEQ, (239, 254), 251, 0.75),
        ("sfGFP_Cterm_stem20", "gfp", WT_SFGFP_238, 238, WT_SFGFP_238 + TAG_T2_STEM20_SEQ, (239, 258), 253, 0.75),
        ("1HZH_HC_C_bare16", "igg_fc", WT_1HZH_FC_217, 217, WT_1HZH_FC_217 + TAG_T2_SEQ, (218, 233), 230, 0.65),
        ("1HZH_HC_C_stem20", "igg_fc", WT_1HZH_FC_217, 217, WT_1HZH_FC_217 + TAG_T2_STEM20_SEQ, (218, 237), 232, 0.65),
        ("sfGFP_172_stem20", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_STEM20_SEQ + WT_SFGFP_238[172:], (173, 192), 187, 0.75),
        ("sfGFP_172_loop22", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_LOOP22_SEQ + WT_SFGFP_238[172:], (173, 194), 188, 0.75),
        ("sfGFP_172_GP20", "gfp", WT_SFGFP_238, 172, WT_SFGFP_238[:172] + TAG_T2_GP20_SEQ + WT_SFGFP_238[172:], (173, 192), 187, 0.75),
        ("1HZH_CH3_S428_loop22", "igg_fc", WT_1HZH_FC_217, 170, WT_1HZH_FC_217[:170] + TAG_T2_LOOP22_SEQ + WT_1HZH_FC_217[170:], (171, 192), 186, 0.75),
    ]

    stem_jobs: List[Dict[str, Any]] = []
    for sname, htype, wt_seq, pref_len, host_seq, ins_rng, cat_asx, floor in stem_specs:
        assert "GGGGS" not in host_seq and "GSGSGS" not in host_seq, f"{sname}: unexpected external linker in linker-free construct"
        assert host_seq[cat_asx - 1] == "D", f"{sname}: expected catalytic D at {cat_asx}, got {host_seq[cat_asx - 1]}"
        stem_jobs.append({
            "job_id": f"{did_win}__{sname}",
            "design_id": did_win,
            "sidecar_group": "tag_stem",
            "eval_mode": sname,
            "msa_mode": "chimeric_msa",
            "chains": [("A", host_seq), ("B", c_win)],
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
            "catcher_len": len(c_win),
            "tag_len": ins_rng[1] - ins_rng[0] + 1,
            "insert_range": list(ins_rng),
            "linker_pad": [0, 0],
            "ipsae_floor": floor,
            "seeds": [101],
        })

    scr_jobs: List[Dict[str, Any]] = []
    for base_row in (az01_row, az18_row, pbs_winner):
        bdid = str(base_row["design_id"])
        bseq = str(base_row["catcher_seq"])
        scr_jobs.append({
            "job_id": f"{bdid}__tag_scr_v2",
            "design_id": bdid,
            "sidecar_group": "tag_scr_v2",
            "eval_mode": "tag_scr_v2",
            "msa_mode": "single_seq",
            "chains": [("A", bseq), ("B", TAG_T2_SCR_V2_SEQ)],
            "chain_msa_modes": ["single_seq", "single_seq"],
            "lys": ("A", 95),
            "asx": ("B", 2),
            "glu": ("A", 87),
            "host": None,
            "host_chain": None,
            "catcher_chain": "A",
            "catcher_len": len(bseq),
            "tag_len": len(TAG_T2_SCR_V2_SEQ),
            "insert_range": None,
            "seeds": [101, 202, 303],
        })

    cys_jobs: List[Dict[str, Any]] = []
    seen_base: set[str] = set()
    for base_row in (az18_row, pbs_winner):
        bdid = str(base_row["design_id"])
        if bdid in seen_base:
            continue
        seen_base.add(bdid)
        bseq = str(base_row["catcher_seq"])
        for mut_lbl, pos1, expected_wt in (("E61C", 61, "E"), ("D37C", 37, "D")):
            assert bseq[pos1 - 1] == expected_wt, f"{bdid}: pos {pos1} expected {expected_wt}, got {bseq[pos1 - 1]}"
            c_mut = bseq[: pos1 - 1] + "C" + bseq[pos1:]
            assert c_mut.count("C") == 1 and len(c_mut) == 106
            mut_id = f"{bdid}__{mut_lbl}"
            for mode, chains, mmodes, lys, asx, glu in (
                ("holo", [("A", c_mut), ("B", TAG_T2_SEQ)], ["single_seq", "single_seq"], ("A", 95), ("B", 13), ("A", 87)),
                ("apo1x", [("A", c_mut)], ["single_seq"], None, None, None),
                ("apo2x", [("A", c_mut), ("B", c_mut)], ["single_seq", "single_seq"], None, None, None),
            ):
                cys_jobs.append({
                    "job_id": f"{mut_id}__{mode}",
                    "design_id": mut_id,
                    "wt_design_id": bdid,
                    "mut_label": mut_lbl,
                    "cys_pos1": pos1,
                    "sidecar_group": "single_cys",
                    "eval_mode": mode,
                    "msa_mode": "single_seq",
                    "chains": chains,
                    "chain_msa_modes": mmodes,
                    "lys": lys,
                    "asx": asx,
                    "glu": glu,
                    "host": None,
                    "host_chain": None,
                    "catcher_chain": "A",
                    "catcher_len": len(c_mut),
                    "tag_len": len(TAG_T2_SEQ),
                    "insert_range": None,
                    "seeds": [101, 202, 303],
                })

    return {"stem_jobs": stem_jobs, "scr_cys_jobs": scr_jobs + cys_jobs}


def stage_v3_sidecar_build(
    out_root: Path,
    v2_root: Path = Path("<DATA_ROOT>/peptide_tag/option1/partA_v2"),
    parta_root: Path = Path("<DATA_ROOT>/peptide_tag/option1/partA_antizip"),
    build_msas: bool = True,
) -> Dict[str, Any]:
    """Assemble AF3 JSONs for Spec A.3 sidecar (Tag-stem clearance, tag_scr_v2, E61C + D37C)."""
    from build_opt1a_antizip_inputs import (
        DEFAULT_MSA_CACHE,
        WAVE5C_MSA_CACHE,
        assemble_pilot40_jsons,
        prepare_wt_host_msas_v5c,
    )

    pbs_winner = _select_pbs_winner(out_root)
    az18_row, az01_row = _load_az18_and_az01_rows(v2_root=v2_root, parta_root=parta_root)
    bundle = build_a3_sidecar_jobs(pbs_winner, az18_row, az01_row)
    stem_jobs = bundle["stem_jobs"]
    scr_cys_jobs = bundle["scr_cys_jobs"]

    sc_root = out_root / "sidecar_af3"
    sc_root.mkdir(parents=True, exist_ok=True)
    assembled_dir = sc_root / "assembled_jsons"
    wt_msas = (
        prepare_wt_host_msas_v5c(
            stem_jobs, msa_roots=[DEFAULT_MSA_CACHE, WAVE5C_MSA_CACHE], write_cache_dir=WAVE5C_MSA_CACHE, jackhmmer_cpus=8
        )
        if build_msas
        else {
            __import__("hashlib").sha256(j["wt_host_seq"].encode()).hexdigest()[:12]: f">query\n{j['wt_host_seq']}\n"
            for j in stem_jobs
        }
    )
    stem_paths = assemble_pilot40_jsons(stem_jobs, wt_msas, assembled_dir, seeds=[101])
    sc_paths = assemble_pilot40_jsons(scr_cys_jobs, {}, assembled_dir, seeds=[101, 202, 303])

    meta = {
        "pbs_winner_id": pbs_winner["design_id"],
        "az18_id": az18_row["design_id"],
        "az01_id": az01_row["design_id"],
        "stem_jobs": stem_jobs,
        "scr_cys_jobs": scr_cys_jobs,
    }
    (sc_root / "sidecar_jobs_meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    (out_root / ".done_opt1a_sidecar_build").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} stem={len(stem_paths)} scr_cys={len(sc_paths)}\n"
    )
    return meta


def run_v3_dry_tests_a1_a3(out_root: Path) -> Dict[str, Any]:
    """Neon Dry Tests A.4 #1 (az21..az32 sequences, invariants, q7.4) and #3 (tag_scr_v2 & stem-tag assembly)."""
    from score_bakeoff_filters import compute_charge_and_pi

    res = stage_v3_tier1_build(out_root, seeds=[101, 202, 303])
    expected_map = {v["design_id"]: v for v in OPT1A_V3_VARIANTS}
    assembled_dir = out_root / "tier1_af3" / "assembled_jsons"
    checked_jsons = 0
    checked_designs: List[Dict[str, Any]] = []

    for jp in sorted(assembled_dir.glob("*.json")):
        payload = json.loads(jp.read_text())
        seqs = payload["sequences"]
        seq_a = seqs[0]["protein"]["sequence"]
        did = jp.stem.rsplit("__", 1)[0]
        assert did in expected_map, f"Unexpected JSON design_id {did}"
        spec_v = expected_map[did]
        assert seq_a == spec_v["catcher_seq"], f"{jp.name}: sequence mismatch vs Table A.1"
        assert len(seq_a) == 106, f"{jp.name}: len={len(seq_a)}"
        assert "C" not in seq_a, f"{jp.name}: Cys found"
        assert "P" not in seq_a[81:87], f"{jp.name}: Pro in C_beta4"
        assert not re.search(r"N[^P][ST]", seq_a), f"{jp.name}: N-glycan sequon"
        for bad in ("KKK", "EEE", "DDD"):
            assert bad not in seq_a, f"{jp.name}: homopolymer {bad}"
        for pos1, aa in ((37, "D"), (61, "E"), (66, "Y"), (70, "M"), (85, "A"), (86, "E"), (87, "E"), (91, "Q"), (95, "K")):
            assert seq_a[pos1 - 1] == aa, f"{jp.name}: pos {pos1} expected {aa}, got {seq_a[pos1 - 1]}"
        for entry in seqs:
            pr = entry["protein"]
            assert pr["templates"] == [], f"{jp.name}: templates non-empty"
            assert pr["pairedMsa"] == "", f"{jp.name}: pairedMsa non-empty"
            assert pr["unpairedMsa"] == "", f"{jp.name}: unpairedMsa non-empty"
        if jp.name.endswith("__holo.json"):
            seq_b = seqs[1]["protein"]["sequence"]
            assert len(seq_b) == 16 and seq_b == TAG_T2_SEQ, f"{jp.name}: bad Tag {seq_b}"
            q74, pI = compute_charge_and_pi(seq_a)
            assert abs(q74 - spec_v["q74_target"]) <= 0.05, f"{did}: q74={q74} vs {spec_v['q74_target']}"
            checked_designs.append({
                "design_id": did,
                "len_A": len(seq_a),
                "q74": round(q74, 2),
                "q74_target": spec_v["q74_target"],
                "pI": round(pI, 2),
                "motif_75_88": seq_a[74:88],
                "cys": seq_a.count("C"),
                "nglyc": len(re.findall(r"N[^P][ST]", seq_a)),
                "pro_82_87": seq_a[81:87].count("P"),
            })
        checked_jsons += 1

    assert checked_jsons == 36 and len(checked_designs) == 12, f"Got {checked_jsons}/{len(checked_designs)}"

    # Dry Test A.4 #3: tag_scr_v2 & Stem-Tag Assembly Verification
    assert sorted(TAG_T2_SCR_V2_SEQ) == sorted(TAG_T2_SEQ), "tag_scr_v2 composition mismatch"
    mid_window = TAG_T2_SCR_V2_SEQ[5:12]  # positions 6..12 (0-based 5..11 inclusive -> slice 5:12)
    for di in ("EG", "GE", "DG", "GD", "GN"):
        assert di not in mid_window, f"Found turn dipeptide {di} in tag_scr_v2[5:12]={mid_window}"
    pos_ident = sum(1 for a, b in zip(TAG_T2_SCR_V2_SEQ, TAG_T2_SEQ) if a == b)
    assert pos_ident == 1, f"Expected 1/16 positional identity, got {pos_ident}/16"
    assert len(TAG_T2_STEM20_SEQ) == 20 and TAG_T2_STEM20_SEQ[2:-2] == TAG_T2_SEQ
    assert len(TAG_T2_LOOP22_SEQ) == 22 and TAG_T2_LOOP22_SEQ[3:-3] == TAG_T2_SEQ
    assert len(TAG_T2_GP20_SEQ) == 20 and TAG_T2_GP20_SEQ[2:-2] == TAG_T2_SEQ
    assert len(T5_R8_STEM19_SEQ) == 19

    # Verify sidecar assembly offline (no jackhmmer required)
    az18_row, az01_row = _load_az18_and_az01_rows()
    sc_meta = stage_v3_sidecar_build(out_root, build_msas=False)
    for j in sc_meta["stem_jobs"]:
        hseq = j["chains"][0][1]
        assert "GGGGS" not in hseq and "GSGSGS" not in hseq, f"External linker leaked into {j['job_id']}"

    rep = {
        "dry_tests": ["SpecA_A4_1_Sequence_Invariants", "SpecA_A4_3_TagScrV2_And_StemTag_Assembly"],
        "status": "PASS",
        "n_variants": len(checked_designs),
        "n_af3_jsons": checked_jsons,
        "n_chai1_apo1x_fastas": len(res["chai_jobs"]),
        "tag_scr_v2": TAG_T2_SCR_V2_SEQ,
        "tag_scr_v2_pos_identity": pos_ident,
        "tag_scr_v2_mid_6_12": mid_window,
        "len_T2_stem20": len(TAG_T2_STEM20_SEQ),
        "len_T2_loop22": len(TAG_T2_LOOP22_SEQ),
        "sidecar_stem_jobs": len(sc_meta["stem_jobs"]),
        "sidecar_scr_cys_jobs": len(sc_meta["scr_cys_jobs"]),
        "variants_verified": checked_designs,
    }
    (out_root / "dry_test_v3_a1_a3.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_V3_OUT_ROOT)
    ap.add_argument(
        "--stage",
        choices=["tier1_build", "tier1_af3", "tier1_chai1", "sidecar_build", "sidecar_af3"],
        default="tier1_build",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202, 303])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--device", type=str, default="cuda:0")
    ap.add_argument("--only-job", type=str, default=None)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    args.out_root.mkdir(parents=True, exist_ok=True)
    if args.stage == "tier1_chai1" and not args.dry_test:
        from build_opt1a_antizip_inputs import run_chai1_tier1
        return run_chai1_tier1(
            args.out_root, device=args.device, num_samples=args.num_samples, seed=args.seeds[0], only_job=args.only_job
        )

    _ensure_af3_deps()
    from build_opt1a_antizip_inputs import DEFAULT_JAX_CACHE, assemble_pilot40_jsons, run_pending_inference  # noqa: E402

    if args.dry_test:
        rep = run_v3_dry_tests_a1_a3(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0

    if args.stage == "tier1_build":
        res = stage_v3_tier1_build(args.out_root, seeds=args.seeds)
        print(f"[Opt1A-v3 Build] Built {len(res['af3_jsons'])} AF3 JSONs + {len(res['chai_jobs'])} Chai-1 apo1x jobs", flush=True)
        return 0

    if args.stage == "tier1_af3":
        panel = json.loads((args.out_root / "opt1a_manifest.json").read_text())
        jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
        if args.only_job:
            jobs = [j for j in jobs if j["job_id"] == args.only_job]
        af3_root = args.out_root / "tier1_af3"
        run_pending_inference(
            jobs,
            assembled_dir=af3_root / "assembled_jsons",
            pending_dir=af3_root / "pending_jsons",
            pred_dir=af3_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=list(args.seeds),
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        if not args.only_job:
            (args.out_root / ".done_opt1a_tier1_af3").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
            )
        return 0

    if args.stage == "sidecar_build":
        meta = stage_v3_sidecar_build(args.out_root, build_msas=True)
        print(
            f"[Opt1A-v3 Sidecar Build] winner={meta['pbs_winner_id']} stem={len(meta['stem_jobs'])} scr_cys={len(meta['scr_cys_jobs'])}",
            flush=True,
        )
        return 0

    if args.stage == "sidecar_af3":
        sc_root = args.out_root / "sidecar_af3"
        meta = json.loads((sc_root / "sidecar_jobs_meta.json").read_text())
        stem_jobs = meta["stem_jobs"]
        scr_cys_jobs = meta["scr_cys_jobs"]
        if args.only_job:
            stem_jobs = [j for j in stem_jobs if j["job_id"] == args.only_job]
            scr_cys_jobs = [j for j in scr_cys_jobs if j["job_id"] == args.only_job]
        if stem_jobs:
            run_pending_inference(
                stem_jobs,
                assembled_dir=sc_root / "assembled_jsons",
                pending_dir=sc_root / "pending_jsons",
                pred_dir=sc_root / "preds",
                jax_cache_dir=Path(DEFAULT_JAX_CACHE),
                seeds=[101],
                num_samples=args.num_samples,
                gpu_device=args.gpu_device,
                skip_existing=True,
            )
        if scr_cys_jobs:
            run_pending_inference(
                scr_cys_jobs,
                assembled_dir=sc_root / "assembled_jsons",
                pending_dir=sc_root / "pending_jsons",
                pred_dir=sc_root / "preds",
                jax_cache_dir=Path(DEFAULT_JAX_CACHE),
                seeds=[101, 202, 303],
                num_samples=args.num_samples,
                gpu_device=args.gpu_device,
                skip_existing=True,
            )
        if not args.only_job:
            (args.out_root / ".done_opt1a_sidecar_af3").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())}\n"
            )
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
