#!/usr/bin/env python3
"""
Tier 1 Unified Real Catcher/Tag Cross-Validation (N = 22) Builder & AF3 Runner.

Builds:
  - 97 AF3 Tier 1 jobs (323 new seed-runs + 48 reused r2_af3 dirs with seed-101/202 symlinks):
      * 22 holo (18 existing -> +3 seeds; 4 missing -> 5 seeds)
      * 17 apo1x (11 existing -> +3 seeds; 6 missing -> 5 seeds)
      * 17 apo2x (11 existing -> +3 seeds; 6 missing -> 5 seeds)
      *  8 existing loop top-up (HaloTag7SS & sfGFP_LoopA x spy003, dog, snoop, snoopjr -> +3 seeds)
      * 33 new chimeric host-context jobs (3 seeds [101, 202, 303]):
           - 6 anchors (spy003, dog, lemon, snoop, spy001, r2) x 4 contexts (sfGFP_N, sfGFP_C, MBP_N, sfGFP_172) = 24
           - lemon on HaloTag7SS + sfGFP_LoopA = 2
           - 1HZH_Fc_dimer_CH3_S428 (spy003, dog, lemon, snoop) = 4
           - 1HZH_Fc_dimer_HC_C (spy003, dog, lemon) = 3
  - 60 Chai-1 Tier 1 jobs metadata (reusing 32 exact-seq seed-101 jobs from r2_chai1 + 28 new/standardized = 268 seed-runs)

Enforces strict Hard Pre-AF3 Guards:
  - n_msa >= 400 on 100% of chimeric host chains and natural Catchers
  - Explicit de novo whitelist: ctl_dnipb1_split == 292, ctl_dnipb2_split == 390
  - templates == [], pairedMsa == "", query row0 == sequence, chimeric A3M column integrity
  - Zero duplicate runs for existing seed-101/202 directories
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
from pathlib import Path
from typing import Any


SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE5C_DIR = REPO_ROOT / "scripts" / "wave5c_v52"

for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR), str(WAVE4B_DIR), str(WAVE5C_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_af3_controls_r2 import (  # noqa: E402
    AF3_BIN_DIR,
    AF3_DB_DIR,
    AF3_MODEL_DIR,
    AF3_PYTHON,
    AF3_SCRIPT,
    DEFAULT_JAX_CACHE,
    HALOTAG7SS_PREFIX,
    HALOTAG7SS_SUFFIX,
    SFGFP_LOOPA_PREFIX,
    SFGFP_LOOPA_SUFFIX,
    run_msa_for_sequence,
    seq_sha12,
)
from run_af3_stageAB_reanchor import build_chimeric_a3m  # noqa: E402

DEFAULT_PANEL_JSON = SCRIPT_DIR / "xval_panel_n22.json"
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/xval_tier1")
DEFAULT_R2_AF3_PREDS = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds")
DEFAULT_R2_CHAI1_PREDS = Path("<DATA_ROOT>/peptide_tag/r2_chai1/preds")
DEFAULT_MSA_SEARCH_ROOTS = [
    Path("<DATA_ROOT>/peptide_tag/r2_af3/msa_cache"),
    Path("<DATA_ROOT>/peptide_tag/wave5c_v52/msa_cache"),
]
DEFAULT_REF_DIR = Path("<DATA_ROOT>/peptide_tag/reference/structures")

WT_SFGFP_238 = SFGFP_LOOPA_PREFIX[:-5] + SFGFP_LOOPA_SUFFIX[5:]
WT_HALO_295 = HALOTAG7SS_PREFIX[:-6] + HALOTAG7SS_SUFFIX[6:]
WT_1HZH_FC_217 = (
    "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK"
)
WT_1HZH_FC_214 = WT_1HZH_FC_217[:214]
WT_MBP_370 = (
    "KIEEGKLVIWINGDKGYNGLAEVGKKFEKDTGIKVTVEHPDKLEEKFPQVAATGDGPDIIFWAHDRFGGYAQSGLLAEITPDKAFQDKLYPFTWDAVRYNGKLIAYPIAVEALSLIYNKDLLPNPPKTWEEIPALDKELKAKGKSALMFNLQEPYFTWPLIAADGGYAFKYENGKYDIKDVGVDNAGAKAGLTFLVDLIKNKHMNADTDYSIAEAAFNKGETAMTINGPWAWSNIDTSKVNYGVTVLPTFKGQPSKPFVGVLSAGINAASPNKELAKEFLENYLLTDEGLEAVNKDKPLGAVALKSYEEELAKDPRIAATMENAQKGEIMPNIPQMSAFWYAVRTAVINAASGRQTVDEALKDAQTRITK"
)

assert len(WT_SFGFP_238) == 238 and seq_sha12(WT_SFGFP_238) == "0731bc3a3850"
assert len(WT_HALO_295) == 295 and seq_sha12(WT_HALO_295) == "009ba7367e11"
assert len(WT_1HZH_FC_217) == 217 and seq_sha12(WT_1HZH_FC_217) == "daa5d68ca6cf"
assert len(WT_1HZH_FC_214) == 214
assert len(WT_MBP_370) == 370 and seq_sha12(WT_MBP_370) == "feb621d3b9bc"

ALL_5_SEEDS = [101, 202, 303, 404, 505]
HOST_3_SEEDS = [101, 202, 303]

# Exact r2_af3 directory map (48 reused directories -> pending [303, 404, 505])
EXISTING_R2_AF3_HOLO = {
    "ctl_lemon": "af3_holo_lemon",
    "ctl_spy003": "af3_holo_spy003",
    "ctl_spy001": "af3_holo_spy001",
    "ctl_spy001_dN1dC2": "af3_holo_spy001_dN1dC2",
    "ctl_dog": "af3_holo_dog",
    "ctl_snoop": "af3_holo_snoop",
    "ctl_snoopjr_snoopc": "af3_holo_snoopjr_snoopc",
    "ctl_sdy_dang_short": "af3_holo_sdy_dC6",
    "ctl_dog_r2c": "af3_holo_dog_r2c",
    "ctl_sdy_dang_long": "af3_holo_sdy_long",
    "ctl_spy001_sdytag": "af3_holo_spy001_sdytag",
    "ctl_spy001_e77d": "af3_holo_spy001_e77d",
    "ctl_spy001_f75v_f92a_i3y": "af3_holo_spy001_f75v_f92a_i3y",
    "ctl_dnipb2_split": "af3_holo_dnipb2",
    "ctl_dnipb1_split": "af3_holo_dnipb1",
    "ctl_lemon_dead": "af3_holo_lemon_dead",
    "ctl_r2": "af3_holo_r2",
    "ctl_snoopjr_dogc_nonreactive": "af3_holo_snoopjr_dogc_bad",
}

EXISTING_R2_AF3_APO_SHORTS = {
    "spy003", "spy001_dN1dC2", "lemon", "dog", "r2",
    "snoop", "sdy_dC6", "sdy_long", "3kptN", "dnipb1", "dnipb2",
}

EXISTING_R2_AF3_LOOPS = [
    ("af3_loop_halo_spy003", "ctl_spy003", "HaloTag7SS"),
    ("af3_loop_halo_dog", "ctl_dog", "HaloTag7SS"),
    ("af3_loop_halo_snoop", "ctl_snoop", "HaloTag7SS"),
    ("af3_loop_halo_snoopjr", "ctl_snoopjr_snoopc", "HaloTag7SS"),
    ("af3_loop_gfp_spy003", "ctl_spy003", "sfGFP_LoopA"),
    ("af3_loop_gfp_dog", "ctl_dog", "sfGFP_LoopA"),
    ("af3_loop_gfp_snoop", "ctl_snoop", "sfGFP_LoopA"),
    ("af3_loop_gfp_snoopjr", "ctl_snoopjr_snoopc", "sfGFP_LoopA"),
]

# Existing r2_chai1 exact-sequence directories (32 reused + 28 fresh including 113-aa chai_apo_snoop)
EXISTING_R2_CHAI1_HOLO = {
    "ctl_spy001_dN1dC2": "chai_holo_spy001_dN1dC2",
    "ctl_spy001": "chai_holo_spy001",
    "ctl_spy003": "chai_holo_spy003",
    "ctl_lemon": "chai_holo_lemon",
    "ctl_lemon_dead": "chai_holo_lemon_dead",
    "ctl_sdy_dang_short": "chai_holo_sdy_dC6",
    "ctl_sdy_dang_long": "chai_holo_sdy_long",
    "ctl_dog": "chai_holo_dog",
    "ctl_r2": "chai_holo_r2",
    "ctl_snoop": "chai_holo_snoop",
    "ctl_snoopjr_dogc_nonreactive": "chai_holo_snoopjr_dogc_bad",
    "ctl_dnipb1_split": "chai_holo_dnipb1",
    "ctl_dnipb2_split": "chai_holo_dnipb2",
}

EXISTING_R2_CHAI1_APO1X_SHORTS = {
    "spy001_dN1dC2", "spy003", "lemon", "dog", "r2", "sdy_dC6", "sdy_long", "3kptN",
}

EXISTING_R2_CHAI1_APO2X_SHORTS = {
    "spy001_dN1dC2", "spy001", "dog", "r2", "lemon", "dnipb1", "dnipb2",
}

EXISTING_R2_CHAI1_LOOPS = [
    ("chai_loop_halo_spy003", "ctl_spy003", "HaloTag7SS"),
    ("chai_loop_halo_dog", "ctl_dog", "HaloTag7SS"),
    ("chai_loop_gfp_spy003", "ctl_spy003", "sfGFP_LoopA"),
    ("chai_loop_gfp_dog", "ctl_dog", "sfGFP_LoopA"),
]

HOST_ANCHORS_6 = [
    ("spy003", "ctl_spy003"),
    ("dog", "ctl_dog"),
    ("lemon", "ctl_lemon"),
    ("snoop", "ctl_snoop"),
    ("spy001", "ctl_spy001"),
    ("r2", "ctl_r2"),
]

DENOVO_MSA_WHITELIST = {
    "652bc5644c70": ("ctl_dnipb1_split", 200, 292),
    "5692b32c307e": ("ctl_dnipb2_split", 300, 390),
}


def count_a3m_seqs(a3m_text: str) -> int:
    if not a3m_text:
        return 0
    return sum(1 for ln in a3m_text.splitlines() if ln.startswith(">"))


def slice_a3m_prefix(wt_unpaired_msa: str, keep_len: int, target_seq: str) -> str:
    """Slice WT A3M columns 0..keep_len (skipping lowercase insertions past keep_len) in 0s."""
    lines = wt_unpaired_msa.splitlines()
    if len(lines) < 2:
        raise ValueError("Empty WT A3M for slicing")
    out_lines: list[str] = []
    seq_idx = 0
    i = 0
    while i < len(lines):
        hdr = lines[i]
        if not hdr.startswith(">"):
            i += 1
            continue
        if i + 1 >= len(lines):
            break
        row_seq = lines[i + 1].strip()
        if seq_idx == 0:
            out_lines.append(hdr)
            out_lines.append(target_seq)
        else:
            col = 0
            pieces: list[str] = []
            for ch in row_seq:
                if col >= keep_len:
                    break
                pieces.append(ch)
                if not ch.islower():
                    col += 1
            new_row = "".join(pieces)
            n_cols = sum(1 for c in new_row if not c.islower())
            if n_cols != len(target_seq):
                raise ValueError(f"Sliced A3M row {seq_idx} len {n_cols} != {len(target_seq)}")
            out_lines.append(hdr)
            out_lines.append(new_row)
        seq_idx += 1
        i += 2
    return "\n".join(out_lines) + "\n"


def _map_triad_on_host_b(c: dict[str, Any], tag_start_0: int) -> dict[str, tuple[str, int]]:
    out: dict[str, tuple[str, int]] = {}
    for role in ("lys", "asx", "glu"):
        if c[f"{role}_chain"] == "catcher":
            out[role] = ("A", int(c[f"{role}_idx"]))
        else:
            out[role] = ("B", tag_start_0 + int(c[f"{role}_idx"]))
    return out


def _make_host_construct(host_ctx: str, c: dict[str, Any]) -> dict[str, Any]:
    t_seq = c["tag_seq"]
    c_seq = c["catcher_seq"]

    if host_ctx == "sfGFP_N":
        b_seq = t_seq + "GGGGS" + WT_SFGFP_238
        tag_start = 0
        tag_end = len(t_seq)
        lpad = (0, 5)
        wt_host = WT_SFGFP_238
        wt_pref_len = 0
        msa_ins_len = len(t_seq) + 5
        extra_chains = []
        ref_pdb = "2B3P"
    elif host_ctx == "sfGFP_C":
        b_seq = WT_SFGFP_238 + "GGGGS" + t_seq
        tag_start = len(WT_SFGFP_238) + 5
        tag_end = tag_start + len(t_seq)
        lpad = (5, 0)
        wt_host = WT_SFGFP_238
        wt_pref_len = len(WT_SFGFP_238)
        msa_ins_len = 5 + len(t_seq)
        extra_chains = []
        ref_pdb = "2B3P"
    elif host_ctx == "MBP_N":
        b_seq = t_seq + "GGGGS" + WT_MBP_370
        tag_start = 0
        tag_end = len(t_seq)
        lpad = (0, 5)
        wt_host = WT_MBP_370
        wt_pref_len = 0
        msa_ins_len = len(t_seq) + 5
        extra_chains = []
        ref_pdb = "1ANF"
    elif host_ctx == "sfGFP_172":
        b_seq = WT_SFGFP_238[:172] + "GGGGS" + t_seq + "GGGGS" + WT_SFGFP_238[172:]
        tag_start = 172 + 5
        tag_end = tag_start + len(t_seq)
        lpad = (5, 5)
        wt_host = WT_SFGFP_238
        wt_pref_len = 172
        msa_ins_len = 5 + len(t_seq) + 5
        extra_chains = []
        ref_pdb = "2B3P"
    elif host_ctx == "sfGFP_LoopA":
        b_seq = SFGFP_LOOPA_PREFIX + t_seq + SFGFP_LOOPA_SUFFIX
        tag_start = len(SFGFP_LOOPA_PREFIX)
        tag_end = tag_start + len(t_seq)
        lpad = (5, 5)
        wt_host = WT_SFGFP_238
        wt_pref_len = len(SFGFP_LOOPA_PREFIX) - 5
        msa_ins_len = 5 + len(t_seq) + 5
        extra_chains = []
        ref_pdb = "2B3P"
    elif host_ctx == "HaloTag7SS":
        b_seq = HALOTAG7SS_PREFIX + t_seq + HALOTAG7SS_SUFFIX
        tag_start = len(HALOTAG7SS_PREFIX)
        tag_end = tag_start + len(t_seq)
        lpad = (6, 6)
        wt_host = WT_HALO_295
        wt_pref_len = len(HALOTAG7SS_PREFIX) - 6
        msa_ins_len = 6 + len(t_seq) + 6
        extra_chains = []
        ref_pdb = "5Y2Y"
    elif host_ctx == "1HZH_Fc_dimer_CH3_S428":
        b_seq = WT_1HZH_FC_217[:170] + "GGGGS" + t_seq + "GGGGS" + WT_1HZH_FC_217[170:]
        tag_start = 170 + 5
        tag_end = tag_start + len(t_seq)
        lpad = (5, 5)
        wt_host = WT_1HZH_FC_217
        wt_pref_len = 170
        msa_ins_len = 5 + len(t_seq) + 5
        extra_chains = [("C", WT_1HZH_FC_214, "fc_partner_214")]
        ref_pdb = "1HZH"
    elif host_ctx == "1HZH_Fc_dimer_HC_C":
        b_seq = WT_1HZH_FC_217 + "GGGGS" + t_seq
        tag_start = len(WT_1HZH_FC_217) + 5
        tag_end = tag_start + len(t_seq)
        lpad = (5, 0)
        wt_host = WT_1HZH_FC_217
        wt_pref_len = len(WT_1HZH_FC_217)
        msa_ins_len = 5 + len(t_seq)
        extra_chains = [("C", WT_1HZH_FC_214, "fc_partner_214")]
        ref_pdb = "1HZH"
    else:
        raise ValueError(f"Unknown host_ctx: {host_ctx}")

    tri = _map_triad_on_host_b(c, tag_start)
    chains = [
        {"id": "A", "seq": c_seq, "msa_mode": "catcher", "role": "catcher"},
        {
            "id": "B",
            "seq": b_seq,
            "msa_mode": "chimeric",
            "role": "host_fusion",
            "wt_host_seq": wt_host,
            "wt_prefix_len": wt_pref_len,
            "msa_insert_len": msa_ins_len,
        },
    ]
    for cid, cseq, crole in extra_chains:
        chains.append({"id": cid, "seq": cseq, "msa_mode": crole, "role": "fc_partner"})

    return {
        "host_context": host_ctx,
        "ref_pdb": ref_pdb,
        "chains": chains,
        "lys": list(tri["lys"]),
        "asx": list(tri["asx"]),
        "glu": list(tri["glu"]),
        "tag_range_b": [tag_start + 1, tag_end],
        "linker_pad": list(lpad),
        "cassette_range_b": [tag_start + 1 - lpad[0], tag_end + lpad[1]],
        "is_terminal": host_ctx in ("sfGFP_N", "sfGFP_C", "MBP_N", "1HZH_Fc_dimer_HC_C"),
        "is_fc_dimer": host_ctx.startswith("1HZH_Fc_dimer_"),
    }


def load_panel(panel_json: Path = DEFAULT_PANEL_JSON) -> list[dict[str, Any]]:
    panel = json.loads(panel_json.read_text())
    assert len(panel) == 22, f"Expected 22 panel entries, got {len(panel)}"
    assert all(r["control_id"] != "ctl_9n2x_proxy" for r in panel)
    return panel


def build_af3_tier1_jobs(panel: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_cid = {r["control_id"]: r for r in panel}
    jobs: list[dict[str, Any]] = []

    # 1. Holo (22 pairs: 18 reused -> +3 seeds; 4 new -> 5 seeds)
    for r in panel:
        cid = r["control_id"]
        reused = cid in EXISTING_R2_AF3_HOLO
        jid = EXISTING_R2_AF3_HOLO[cid] if reused else f"af3_holo_{r['short_id']}"
        k_ch = "A" if r["lys_chain"] == "catcher" else "B"
        e_ch = "A" if r["glu_chain"] == "catcher" else "B"
        a_ch = "A" if r["asx_chain"] == "catcher" else "B"
        jobs.append({
            "job_id": jid,
            "category": "holo",
            "control_id": cid,
            "short_id": r["short_id"],
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid if reused else None,
            "reused_seeds": [101, 202] if reused else [],
            "pending_seeds": [303, 404, 505] if reused else list(ALL_5_SEEDS),
            "all_seeds": list(ALL_5_SEEDS),
            "chains": [
                {"id": "A", "seq": r["catcher_seq"], "msa_mode": "catcher", "role": "catcher"},
                {"id": "B", "seq": r["tag_seq"], "msa_mode": "empty", "role": "tag"},
            ],
            "lys": [k_ch, int(r["lys_idx"])],
            "asx": [a_ch, int(r["asx_idx"])],
            "glu": [e_ch, int(r["glu_idx"])],
            "host_context": None,
        })

    # 2 & 3. Unique Catcher apo1x (17) + apo2x (17)
    seen_apo: set[str] = set()
    for r in panel:
        apo_short = r["apo_short_id"]
        if apo_short in seen_apo:
            continue
        seen_apo.add(apo_short)
        reused = apo_short in EXISTING_R2_AF3_APO_SHORTS
        c_seq = r["catcher_seq"]

        for state, n_ch in (("apo1x", 1), ("apo2x", 2)):
            prefix = "af3_apo" if state == "apo1x" else "af3_apo2x"
            jid = f"{prefix}_{apo_short}"
            chains = [{"id": "A", "seq": c_seq, "msa_mode": "catcher", "role": "catcher"}]
            if n_ch == 2:
                chains.append({"id": "B", "seq": c_seq, "msa_mode": "catcher", "role": "catcher"})
            jobs.append({
                "job_id": jid,
                "category": state,
                "control_id": r["control_id"],
                "short_id": apo_short,
                "apo_short_id": apo_short,
                "chemistry": r["chemistry"],
                "reused_r2_dir": jid if reused else None,
                "reused_seeds": [101, 202] if reused else [],
                "pending_seeds": [303, 404, 505] if reused else list(ALL_5_SEEDS),
                "all_seeds": list(ALL_5_SEEDS),
                "chains": chains,
                "lys": None,
                "asx": None,
                "glu": None,
                "host_context": None,
            })

    # 4. Existing host loop top-up (8 jobs -> +3 seeds [303, 404, 505])
    for jid, cid, host_ctx in EXISTING_R2_AF3_LOOPS:
        r = by_cid[cid]
        hc = _make_host_construct(host_ctx, r)
        jobs.append({
            "job_id": jid,
            "category": "host_loop_topup",
            "control_id": cid,
            "short_id": r["short_id"],
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid,
            "reused_seeds": [101, 202],
            "pending_seeds": [303, 404, 505],
            "all_seeds": list(ALL_5_SEEDS),
            **hc,
        })

    # 5. New chimeric host-context jobs (33 jobs, 3 seeds [101, 202, 303])
    # 5a. 6 anchors x 4 contexts (sfGFP_N, sfGFP_C, MBP_N, sfGFP_172) = 24
    for anchor_short, cid in HOST_ANCHORS_6:
        r = by_cid[cid]
        for host_ctx in ("sfGFP_N", "sfGFP_C", "MBP_N", "sfGFP_172"):
            hc = _make_host_construct(host_ctx, r)
            jobs.append({
                "job_id": f"af3_host_{host_ctx}_{anchor_short}",
                "category": "host_new_chimeric",
                "control_id": cid,
                "short_id": anchor_short,
                "apo_short_id": r["apo_short_id"],
                "chemistry": r["chemistry"],
                "reused_r2_dir": None,
                "reused_seeds": [],
                "pending_seeds": list(HOST_3_SEEDS),
                "all_seeds": list(HOST_3_SEEDS),
                **hc,
            })

    # 5b. Lemon on HaloTag7SS + sfGFP_LoopA = 2
    for host_ctx, tag_nm in (("HaloTag7SS", "af3_host_HaloTag7SS_lemon"), ("sfGFP_LoopA", "af3_host_sfGFP_LoopA_lemon")):
        r = by_cid["ctl_lemon"]
        hc = _make_host_construct(host_ctx, r)
        jobs.append({
            "job_id": tag_nm,
            "category": "host_new_chimeric",
            "control_id": "ctl_lemon",
            "short_id": "lemon",
            "apo_short_id": "lemon",
            "chemistry": r["chemistry"],
            "reused_r2_dir": None,
            "reused_seeds": [],
            "pending_seeds": list(HOST_3_SEEDS),
            "all_seeds": list(HOST_3_SEEDS),
            **hc,
        })

    # 5c. 2-chain dimeric 1HZH Fc (H+K) at CH3_S428 (4 jobs: spy003, dog, lemon, snoop)
    for anchor_short, cid in [("spy003", "ctl_spy003"), ("dog", "ctl_dog"), ("lemon", "ctl_lemon"), ("snoop", "ctl_snoop")]:
        r = by_cid[cid]
        hc = _make_host_construct("1HZH_Fc_dimer_CH3_S428", r)
        jobs.append({
            "job_id": f"af3_host_1HZH_CH3_S428_{anchor_short}",
            "category": "host_new_chimeric",
            "control_id": cid,
            "short_id": anchor_short,
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": None,
            "reused_seeds": [],
            "pending_seeds": list(HOST_3_SEEDS),
            "all_seeds": list(HOST_3_SEEDS),
            **hc,
        })

    # 5d. 2-chain dimeric 1HZH Fc (H+K) at HC_C (3 jobs: spy003, dog, lemon)
    for anchor_short, cid in [("spy003", "ctl_spy003"), ("dog", "ctl_dog"), ("lemon", "ctl_lemon")]:
        r = by_cid[cid]
        hc = _make_host_construct("1HZH_Fc_dimer_HC_C", r)
        jobs.append({
            "job_id": f"af3_host_1HZH_HC_C_{anchor_short}",
            "category": "host_new_chimeric",
            "control_id": cid,
            "short_id": anchor_short,
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": None,
            "reused_seeds": [],
            "pending_seeds": list(HOST_3_SEEDS),
            "all_seeds": list(HOST_3_SEEDS),
            **hc,
        })

    jids = [j["job_id"] for j in jobs]
    assert len(jids) == len(set(jids)), "Duplicate job_id in AF3 Tier 1"
    n_new_seeds = sum(len(j["pending_seeds"]) for j in jobs)
    n_reused = sum(1 for j in jobs if j["reused_r2_dir"] is not None)
    assert len(jobs) == 97, f"Expected 97 AF3 jobs, got {len(jobs)}"
    assert n_reused == 48, f"Expected 48 reused r2_af3 dirs, got {n_reused}"
    assert n_new_seeds == 323, f"Expected 323 new AF3 seed-runs, got {n_new_seeds}"
    return jobs


def build_chai1_tier1_jobs(panel: list[dict[str, Any]]) -> list[dict[str, Any]]:
    by_cid = {r["control_id"]: r for r in panel}
    jobs: list[dict[str, Any]] = []

    for r in panel:
        cid = r["control_id"]
        reused = cid in EXISTING_R2_CHAI1_HOLO
        jid = EXISTING_R2_CHAI1_HOLO[cid] if reused else f"chai_holo_{r['short_id']}"
        k_ch = "A" if r["lys_chain"] == "catcher" else "B"
        e_ch = "A" if r["glu_chain"] == "catcher" else "B"
        a_ch = "A" if r["asx_chain"] == "catcher" else "B"
        jobs.append({
            "job_id": jid,
            "category": "holo",
            "control_id": cid,
            "short_id": r["short_id"],
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid if reused else None,
            "reused_seeds": [101] if reused else [],
            "pending_seeds": [202, 303, 404, 505] if reused else list(ALL_5_SEEDS),
            "all_seeds": list(ALL_5_SEEDS),
            "chains": [{"id": "A", "seq": r["catcher_seq"]}, {"id": "B", "seq": r["tag_seq"]}],
            "lys": [k_ch, int(r["lys_idx"])],
            "asx": [a_ch, int(r["asx_idx"])],
            "glu": [e_ch, int(r["glu_idx"])],
            "host_context": None,
        })

    seen_apo: set[str] = set()
    for r in panel:
        apo_short = r["apo_short_id"]
        if apo_short in seen_apo:
            continue
        seen_apo.add(apo_short)
        c_seq = r["catcher_seq"]

        reused1 = apo_short in EXISTING_R2_CHAI1_APO1X_SHORTS
        jid1 = f"chai_apo_{apo_short}"
        jobs.append({
            "job_id": jid1,
            "category": "apo1x",
            "control_id": r["control_id"],
            "short_id": apo_short,
            "apo_short_id": apo_short,
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid1 if reused1 else None,
            "reused_seeds": [101] if reused1 else [],
            "pending_seeds": [202, 303, 404, 505] if reused1 else list(ALL_5_SEEDS),
            "all_seeds": list(ALL_5_SEEDS),
            "chains": [{"id": "A", "seq": c_seq}],
            "lys": None,
            "asx": None,
            "glu": None,
            "host_context": None,
        })

        reused2 = apo_short in EXISTING_R2_CHAI1_APO2X_SHORTS
        jid2 = f"chai_apo2x_{apo_short}"
        jobs.append({
            "job_id": jid2,
            "category": "apo2x",
            "control_id": r["control_id"],
            "short_id": apo_short,
            "apo_short_id": apo_short,
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid2 if reused2 else None,
            "reused_seeds": [101] if reused2 else [],
            "pending_seeds": [202, 303, 404, 505] if reused2 else list(ALL_5_SEEDS),
            "all_seeds": list(ALL_5_SEEDS),
            "chains": [{"id": "A", "seq": c_seq}, {"id": "B", "seq": c_seq}],
            "lys": None,
            "asx": None,
            "glu": None,
            "host_context": None,
        })

    for jid, cid, host_ctx in EXISTING_R2_CHAI1_LOOPS:
        r = by_cid[cid]
        hc = _make_host_construct(host_ctx, r)
        jobs.append({
            "job_id": jid,
            "category": "host_loop",
            "control_id": cid,
            "short_id": r["short_id"],
            "apo_short_id": r["apo_short_id"],
            "chemistry": r["chemistry"],
            "reused_r2_dir": jid,
            "reused_seeds": [101],
            "pending_seeds": [202, 303, 404, 505],
            "all_seeds": list(ALL_5_SEEDS),
            "chains": [{"id": c["id"], "seq": c["seq"]} for c in hc["chains"]],
            "lys": hc["lys"],
            "asx": hc["asx"],
            "glu": hc["glu"],
            "host_context": host_ctx,
            "ref_pdb": hc["ref_pdb"],
            "tag_range_b": hc["tag_range_b"],
            "linker_pad": hc["linker_pad"],
            "cassette_range_b": hc["cassette_range_b"],
            "is_terminal": hc["is_terminal"],
            "is_fc_dimer": hc["is_fc_dimer"],
        })

    assert len(jobs) == 60, f"Expected 60 Chai-1 jobs, got {len(jobs)}"
    return jobs


def ensure_1anf_pdb(ref_dir: Path = DEFAULT_REF_DIR) -> Path:
    ref_dir.mkdir(parents=True, exist_ok=True)
    pdb_path = ref_dir / "1ANF.pdb"
    if pdb_path.exists() and pdb_path.stat().st_size > 10000:
        return pdb_path
    try:
        data = urllib.request.urlopen("https://files.rcsb.org/download/1ANF.pdb", timeout=30).read().decode("utf-8")
        if "ATOM" in data:
            pdb_path.write_text(data)
            return pdb_path
    except Exception:
        pass
    cif_path = Path(AF3_DB_DIR) / "mmcif_files" / "1anf.cif"
    if cif_path.exists():
        from Bio.PDB import MMCIFParser, PDBIO
        s = MMCIFParser(QUIET=True).get_structure("1ANF", str(cif_path))
        io = PDBIO()
        io.set_structure(s)
        io.save(str(pdb_path))
        return pdb_path
    raise FileNotFoundError("Could not obtain 1ANF.pdb from RCSB or mmcif_files")


def _find_cached_msa(sha: str, seq: str, search_roots: list[Path]) -> str | None:
    for root in search_roots:
        cand = root / sha / f"msa_{sha}" / f"msa_{sha}_data.json"
        if cand.exists():
            d = json.loads(cand.read_text())
            prot = d["sequences"][0]["protein"]
            if prot["sequence"].strip().upper() == seq.strip().upper():
                return prot["unpairedMsa"]
    return None


def prepare_tier1_msas(
    af3_jobs: list[dict[str, Any]],
    out_msa_dir: Path,
    search_roots: list[Path],
    run_missing: bool = True,
    jackhmmer_cpus: int = 8,
) -> dict[str, str]:
    """Load all cached MSAs and build ONLY the 4 missing jackhmmer MSAs (plus 0s WT_1HZH_FC_214 slice)."""
    all_roots = list(search_roots) + [out_msa_dir]
    needed: dict[str, str] = {}
    for job in af3_jobs:
        for ch in job["chains"]:
            mode = ch["msa_mode"]
            if mode == "catcher":
                needed[seq_sha12(ch["seq"])] = ch["seq"]
            elif mode == "chimeric":
                wseq = ch["wt_host_seq"]
                needed[seq_sha12(wseq)] = wseq
            elif mode == "fc_partner_214":
                needed[seq_sha12(WT_1HZH_FC_217)] = WT_1HZH_FC_217

    msa_by_sha: dict[str, str] = {}
    missing: list[tuple[str, str]] = []
    for sha, seq in sorted(needed.items()):
        cached = _find_cached_msa(sha, seq, all_roots)
        if cached is not None:
            msa_by_sha[sha] = cached
        else:
            missing.append((sha, seq))

    if missing:
        if not run_missing:
            raise FileNotFoundError(f"Missing {len(missing)} MSAs in cache: {[s for s, _ in missing]}")
        print(f"[Tier1 MSA] Running jackhmmer for {len(missing)} missing sequences...", flush=True)
        out_msa_dir.mkdir(parents=True, exist_ok=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=min(4, len(missing))) as pool:
            futs = {
                pool.submit(run_msa_for_sequence, sha, seq, out_msa_dir, jackhmmer_cpus): (sha, seq)
                for sha, seq in missing
            }
            for fut in concurrent.futures.as_completed(futs):
                sha, seq = futs[fut]
                p = fut.result()
                d = json.loads(p.read_text())
                msa_by_sha[sha] = d["sequences"][0]["protein"]["unpairedMsa"]
                print(f"  [MSA OK] {sha} (len={len(seq)}, n_msa={count_a3m_seqs(msa_by_sha[sha])})", flush=True)

    # 0s slice for WT_1HZH_FC_214
    fc214_sha = seq_sha12(WT_1HZH_FC_214)
    if fc214_sha not in msa_by_sha:
        fc217_msa = msa_by_sha[seq_sha12(WT_1HZH_FC_217)]
        msa_by_sha[fc214_sha] = slice_a3m_prefix(fc217_msa, 214, WT_1HZH_FC_214)

    return msa_by_sha


def validate_af3_json_payload(payload: dict[str, Any], job: dict[str, Any], check_rows: int = 20) -> dict[str, Any]:
    """Hard Pre-AF3 Guard: n_msa >= 400 on chimeric hosts & natural Catchers, explicit de novo whitelist, zero template/paired leakage."""
    jid = job["job_id"]
    assert payload["name"] == jid
    assert payload["dialect"] == "alphafold3" and payload["version"] == 2
    reused = set(job.get("reused_seeds", []))
    seeds = list(payload["modelSeeds"])
    assert len(seeds) > 0 and not (reused & set(seeds)), f"{jid}: duplicate reused seeds {reused & set(seeds)}"

    chain_depths: dict[str, int] = {}
    for ch_meta, seq_obj in zip(job["chains"], payload["sequences"]):
        p = seq_obj["protein"]
        cid = p["id"]
        seq = p["sequence"]
        mode = ch_meta["msa_mode"]
        assert p["templates"] == [], f"{jid} chain {cid}: templates non-empty"
        assert p["pairedMsa"] == "", f"{jid} chain {cid}: pairedMsa non-empty"

        unpaired = p["unpairedMsa"]
        n_msa = count_a3m_seqs(unpaired)
        chain_depths[cid] = n_msa

        if mode == "empty":
            assert unpaired == "", f"{jid} chain {cid}: tag unpairedMsa must be empty"
            continue

        lines = unpaired.splitlines()
        assert len(lines) >= 2 and lines[0].startswith(">"), f"{jid} chain {cid}: malformed A3M"
        assert lines[1].strip() == seq, f"{jid} chain {cid}: A3M row 0 != query sequence"

        if mode == "catcher":
            sha = seq_sha12(seq)
            if sha in DENOVO_MSA_WHITELIST:
                wl_cid, min_d, exact_d = DENOVO_MSA_WHITELIST[sha]
                assert n_msa >= min_d and n_msa == exact_d, (
                    f"{jid} ({wl_cid}): expected exact whitelist n_msa={exact_d}, got {n_msa}"
                )
            else:
                assert n_msa >= 400, f"{jid} chain {cid} (sha={sha}): n_msa={n_msa} < 400"
        elif mode == "chimeric":
            assert n_msa >= 400, f"{jid} chain {cid} chimeric host: n_msa={n_msa} < 400"
            pref_len = int(ch_meta["wt_prefix_len"])
            ins_len = int(ch_meta["msa_insert_len"])
            expected_gap = "-" * ins_len
            row_seqs = [lines[i + 1].strip() for i in range(0, len(lines) - 1, 2) if lines[i].startswith(">")]
            idxs = list(range(1, min(check_rows, len(row_seqs))))
            if len(row_seqs) > check_rows:
                idxs.append(len(row_seqs) - 1)
            for ri in idxs:
                aligned = "".join(c for c in row_seqs[ri] if not c.islower())
                assert len(aligned) == len(seq), f"{jid} row {ri}: aligned len {len(aligned)} != {len(seq)}"
                assert aligned[pref_len : pref_len + ins_len] == expected_gap, (
                    f"{jid} row {ri}: missing gap block at {pref_len}:{pref_len+ins_len}"
                )
        elif mode == "fc_partner_214":
            assert n_msa >= 400, f"{jid} chain {cid} fc_partner_214: n_msa={n_msa} < 400"
        else:
            raise ValueError(f"Unknown msa_mode {mode}")

    return {"job_id": jid, "seeds": seeds, "chain_depths": chain_depths}


def assemble_tier1_af3_jsons(
    af3_jobs: list[dict[str, Any]],
    msa_by_sha: dict[str, str],
    assembled_dir: Path,
) -> tuple[list[Path], list[dict[str, Any]]]:
    assembled_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    reports: list[dict[str, Any]] = []

    for job in af3_jobs:
        sequences = []
        for ch in job["chains"]:
            mode = ch["msa_mode"]
            seq = ch["seq"]
            if mode == "empty":
                unpaired = ""
            elif mode == "catcher":
                unpaired = msa_by_sha[seq_sha12(seq)]
            elif mode == "chimeric":
                wt_msa = msa_by_sha[seq_sha12(ch["wt_host_seq"])]
                unpaired = build_chimeric_a3m(wt_msa, int(ch["wt_prefix_len"]), int(ch["msa_insert_len"]), seq)
            elif mode == "fc_partner_214":
                unpaired = msa_by_sha[seq_sha12(WT_1HZH_FC_214)]
            else:
                raise ValueError(f"Unknown msa_mode: {mode}")

            sequences.append({
                "protein": {
                    "id": ch["id"],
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
            "modelSeeds": list(job["pending_seeds"]),
            "sequences": sequences,
        }
        rep = validate_af3_json_payload(payload, job, check_rows=20)
        out_p = assembled_dir / f"{job['job_id']}.json"
        out_p.write_text(json.dumps(payload) + "\n")
        paths.append(out_p)
        reports.append(rep)

    return paths, reports


def link_reused_af3_preds(
    af3_jobs: list[dict[str, Any]],
    pred_dir: Path,
    r2_preds_dir: Path = DEFAULT_R2_AF3_PREDS,
) -> int:
    """Create read-through symlinks in pred_dir/<jid>/seed-101_sample-* & seed-202_sample-* without mutating r2_af3."""
    pred_dir.mkdir(parents=True, exist_ok=True)
    n_links = 0
    for job in af3_jobs:
        r2_name = job.get("reused_r2_dir")
        if not r2_name:
            continue
        src_dir = r2_preds_dir / r2_name
        assert src_dir.is_dir(), f"Missing reused r2_af3 dir: {src_dir}"
        dst_dir = pred_dir / job["job_id"]
        dst_dir.mkdir(parents=True, exist_ok=True)
        for seed in job["reused_seeds"]:
            for sample_idx in range(5):
                sub_name = f"seed-{seed}_sample-{sample_idx}"
                src_sub = src_dir / sub_name
                dst_sub = dst_dir / sub_name
                assert src_sub.is_dir(), f"Missing reused sample dir: {src_sub}"
                if not dst_sub.exists() and not dst_sub.is_symlink():
                    dst_sub.symlink_to(src_sub)
                n_links += 1
    return n_links


def is_seed_complete(job_pred_dir: Path, seed: int, num_samples: int = 5) -> bool:
    for s_idx in range(num_samples):
        sdir = job_pred_dir / f"seed-{seed}_sample-{s_idx}"
        if not sdir.is_dir():
            return False
        has_sum = any(sdir.glob("*summary_confidences.json"))
        has_conf = any(sdir.glob("*confidences.json"))
        has_cif = any(sdir.glob("*model.cif"))
        if not (has_sum and has_conf and has_cif):
            return False
    return True


def run_tier1_af3_inference(
    af3_jobs: list[dict[str, Any]],
    assembled_dir: Path,
    pending_dir: Path,
    pred_dir: Path,
    jax_cache_dir: Path,
    num_samples: int = 5,
    gpu_device: int = 0,
) -> dict[str, Any]:
    if pending_dir.exists():
        shutil.rmtree(pending_dir)
    pending_dir.mkdir(parents=True, exist_ok=True)
    pred_dir.mkdir(parents=True, exist_ok=True)
    jax_cache_dir.mkdir(parents=True, exist_ok=True)

    n_pending_jobs = 0
    n_pending_seeds = 0
    n_skipped_seeds = 0

    for job in af3_jobs:
        jid = job["job_id"]
        job_pred = pred_dir / jid
        missing_seeds = [
            s for s in job["pending_seeds"] if not is_seed_complete(job_pred, int(s), num_samples=num_samples)
        ]
        n_skipped_seeds += len(job["pending_seeds"]) - len(missing_seeds)
        if not missing_seeds:
            continue
        payload = json.loads((assembled_dir / f"{jid}.json").read_text())
        payload["modelSeeds"] = missing_seeds
        validate_af3_json_payload(payload, job, check_rows=10)
        (pending_dir / f"{jid}.json").write_text(json.dumps(payload) + "\n")
        n_pending_jobs += 1
        n_pending_seeds += len(missing_seeds)

    print(
        f"[Tier1 AF3 Infer] pending_jobs={n_pending_jobs}/{len(af3_jobs)} "
        f"pending_seeds={n_pending_seeds} skipped_seeds={n_skipped_seeds}",
        flush=True,
    )
    elapsed = 0.0
    if n_pending_jobs > 0:
        cmd = [
            AF3_PYTHON,
            AF3_SCRIPT,
            f"--input_dir={pending_dir}",
            f"--output_dir={pred_dir}",
            f"--model_dir={AF3_MODEL_DIR}",
            f"--jax_compilation_cache_dir={jax_cache_dir}",
            "--norun_data_pipeline",
            "--run_inference",
            f"--num_diffusion_samples={num_samples}",
            "--force_output_dir=true",
            f"--gpu_device={gpu_device}",
        ]
        env = os.environ.copy()
        env["PATH"] = f"{AF3_BIN_DIR}:{env.get('PATH', '')}"
        env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
        env.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
        env.setdefault("XLA_PYTHON_CLIENT_MEM_FRACTION", "0.65")
        t0 = time.time()
        proc = subprocess.run(cmd, env=env)
        elapsed = time.time() - t0
        if proc.returncode != 0:
            raise RuntimeError(f"Tier1 AF3 inference failed rc={proc.returncode}")

    return {"pending_jobs": n_pending_jobs, "pending_seeds": n_pending_seeds, "skipped_seeds": n_skipped_seeds, "wall_sec": elapsed}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-json", type=Path, default=DEFAULT_PANEL_JSON)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--jax-cache-dir", type=Path, default=Path(DEFAULT_JAX_CACHE))
    ap.add_argument("--r2-af3-preds", type=Path, default=DEFAULT_R2_AF3_PREDS)
    ap.add_argument("--stage", choices=["msa", "assemble", "infer", "all"], default="assemble")
    ap.add_argument("--dry-assemble-only", action="store_true", help="Assemble into isolated out-root with ZERO sentinels or symlinks")
    ap.add_argument("--jackhmmer-cpus", type=int, default=8)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--num-samples", type=int, default=5)
    args = ap.parse_args()

    panel = load_panel(args.panel_json)
    af3_jobs = build_af3_tier1_jobs(panel)
    chai_jobs = build_chai1_tier1_jobs(panel)

    out_root = args.out_root
    if args.dry_assemble_only:
        out_root.mkdir(parents=True, exist_ok=True)
        msa_by_sha = prepare_tier1_msas(
            af3_jobs,
            out_msa_dir=DEFAULT_OUT_ROOT / "msa_cache",
            search_roots=DEFAULT_MSA_SEARCH_ROOTS,
            run_missing=False,
        )
        paths, reports = assemble_tier1_af3_jsons(af3_jobs, msa_by_sha, out_root / "assembled_jsons")
        (out_root / "af3_jobs_meta.json").write_text(json.dumps(af3_jobs, indent=2) + "\n")
        (out_root / "chai1_jobs_meta.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")
        total_new_seeds = sum(len(r["seeds"]) for r in reports)
        print(json.dumps({
            "status": "DRY_ASSEMBLE_PASS",
            "out_root": str(out_root),
            "n_af3_jobs": len(paths),
            "n_new_af3_seeds": total_new_seeds,
            "n_chai1_jobs": len(chai_jobs),
            "n_new_chai1_seeds": sum(len(j["pending_seeds"]) for j in chai_jobs),
            "host_depths": {
                "WT_SFGFP_238": count_a3m_seqs(msa_by_sha[seq_sha12(WT_SFGFP_238)]),
                "WT_HALO_295": count_a3m_seqs(msa_by_sha[seq_sha12(WT_HALO_295)]),
                "WT_1HZH_FC_217": count_a3m_seqs(msa_by_sha[seq_sha12(WT_1HZH_FC_217)]),
                "WT_1HZH_FC_214": count_a3m_seqs(msa_by_sha[seq_sha12(WT_1HZH_FC_214)]),
                "WT_MBP_370": count_a3m_seqs(msa_by_sha[seq_sha12(WT_MBP_370)]),
                "dnIPB-1": count_a3m_seqs(msa_by_sha["652bc5644c70"]),
                "dnIPB-2": count_a3m_seqs(msa_by_sha["5692b32c307e"]),
            },
        }, indent=2), flush=True)
        return 0

    out_root.mkdir(parents=True, exist_ok=True)
    msa_cache_dir = out_root / "msa_cache"
    assembled_dir = out_root / "assembled_jsons"
    pending_dir = out_root / "pending_jsons"
    pred_dir = out_root / "af3_preds"

    if args.stage in ("msa", "all"):
        anf_pdb = ensure_1anf_pdb(DEFAULT_REF_DIR)
        print(f"[Tier1 Ref] 1ANF.pdb -> {anf_pdb}", flush=True)
        msa_by_sha = prepare_tier1_msas(
            af3_jobs,
            out_msa_dir=msa_cache_dir,
            search_roots=DEFAULT_MSA_SEARCH_ROOTS,
            run_missing=True,
            jackhmmer_cpus=args.jackhmmer_cpus,
        )
        (out_root / ".done_xval_tier1_msa").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} msas={len(msa_by_sha)}\n"
        )
        if args.stage == "msa":
            return 0
    else:
        msa_by_sha = prepare_tier1_msas(
            af3_jobs,
            out_msa_dir=msa_cache_dir,
            search_roots=DEFAULT_MSA_SEARCH_ROOTS,
            run_missing=False,
        )

    if args.stage in ("assemble", "all"):
        paths, reports = assemble_tier1_af3_jsons(af3_jobs, msa_by_sha, assembled_dir)
        n_links = link_reused_af3_preds(af3_jobs, pred_dir, args.r2_af3_preds)
        (out_root / "af3_jobs_meta.json").write_text(json.dumps(af3_jobs, indent=2) + "\n")
        (out_root / "chai1_jobs_meta.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")
        (out_root / ".done_xval_tier1_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jsons={len(paths)} symlinks={n_links}\n"
        )
        print(f"[Tier1 Assemble] jsons={len(paths)} new_seeds={sum(len(r['seeds']) for r in reports)} symlinks={n_links}", flush=True)
        if args.stage == "assemble":
            return 0

    if args.stage in ("infer", "all"):
        link_reused_af3_preds(af3_jobs, pred_dir, args.r2_af3_preds)
        res = run_tier1_af3_inference(
            af3_jobs,
            assembled_dir=assembled_dir,
            pending_dir=pending_dir,
            pred_dir=pred_dir,
            jax_cache_dir=args.jax_cache_dir,
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
        )
        (out_root / ".done_xval_tier1_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {json.dumps(res)}\n"
        )
        print(f"[Tier1 AF3 DONE] {json.dumps(res)}", flush=True)

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
