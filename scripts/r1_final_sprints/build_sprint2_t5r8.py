#!/usr/bin/env python3
"""
Sprint 2 `Spy003`-Shot Shortlist Builder & Stage 0 CPU Scorer (Decision 3).

Tightened per Decision 3:
  - Locks ONLY the top 6 `0 cis-Pro, 0 N-X-S/T, 0 Cys` PF01345 orthologs
    (A0A0P9DRC7, A0A0C1DEH7, A0A0A2ML10, A0A0P6XL18, A0A0H4PQZ3, A0A0F0LAC4)
  - Locks ONLY the 4 `0 Cys` t5_r8 Catchers (`N88D`, `N88D_rimA`, `rimA`, `swapR15E_rimA`)
    x 3 `0 N-X-S/T` Tags (`t5_E10K`, `t5_P1A_E10K`, `t5_E2K_E10K`)
  - Enforces HARD `0 N-X-S/T`, `0 furin`, and mandatory `GSG-HHHHHH` across host-agnostic junctions (`sfGFP`, `MBP`)
  - Builds cleaved-precursor `pairedMsa` (>=75% coverage pruning) + mandatory query-only AF3 guard for engineered mutants
  - Saves `results/r1_final_sprints/sprint2_v2_shortlist.tsv` (+ optional GPU panel JSON).
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import tempfile
from pathlib import Path
from typing import Any

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from sprint2_utils import (  # noqa: E402
    GATE_CUTOFFS,
    MTGASE_PREP_PY,
    REPO_ROOT,
    _run_json_subprocess,
    compute_fto_identities,
    has_nglyc_sequon,
    run_mpnn_pykv_prody_batch,
    run_p3_and_propka_batch,
    run_thermompnn_d_zonec_batch,
)

DEFAULT_T5R8_APO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_apo/seed-101_sample-0/t5_r8_A0A016QLI0_478_apo_seed-101_sample-0_model.cif"
)
DEFAULT_T5R8_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/seed-101_sample-0/t5_r8_A0A016QLI0_478_holo_seed-101_sample-0_model.cif"
)
DEFAULT_OUT_TSV = REPO_ROOT / "results" / "r1_final_sprints" / "sprint2_v2_shortlist.tsv"
DEFAULT_PF01345_TSV = REPO_ROOT / "results" / "r1_final_sprints" / "sprint2_pf01345_zerocis_stage0.tsv"
FURIN_CANON_RE = re.compile(r"R.[KR]R")
FURIN_MIN_RE = re.compile(r"R..R")

XVAL_OPTA_DIR = REPO_ROOT / "scripts" / "xval_optionA"
if str(XVAL_OPTA_DIR) not in sys.path:
    sys.path.insert(0, str(XVAL_OPTA_DIR))
from build_xval_tier1_inputs import WT_MBP_370, WT_SFGFP_238  # noqa: E402

# Exact top 6 locked PF01345 orthologs from Decision 3 §3.2 (0 cis-Pro, 0 N-X-S/T, 0 Cys)
LOCKED_PF01345_ORTHOLOGS: tuple[tuple[str, int], ...] = (
    ("A0A0P9DRC7", 77),
    ("A0A0C1DEH7", 107),
    ("A0A0A2ML10", 422),
    ("A0A0P6XL18", 125),
    ("A0A0H4PQZ3", 774),
    ("A0A0F0LAC4", 562),
)

T5_R8_WT_CATCHER = (
    "PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISTELPTPLPSNEV"
)
T5_R8_WT_TAG = "PELLKTVSPEPTR"

T5_R8_TAGS: list[dict[str, str]] = [
    {"tag_id": "t5_E10K", "muts": "E10K", "seq": "PELLKTVSPKPTR", "role": "+2 Tag for N88D, N88D_rimA, rimA"},
    {"tag_id": "t5_P1A_E10K", "muts": "P1A/E10K", "seq": "AELLKTVSPKPTR", "role": "+2 0-Pro Tag for N88D, N88D_rimA, rimA"},
    {"tag_id": "t5_E2K_E10K", "muts": "E2K/E10K", "seq": "PKLLKTVSPKPTR", "role": "+4 COUPLED ONLY with swapR15E_rimA_0cys"},
]

T5_R8_CATCHER_SPECS: list[dict[str, Any]] = [
    {"catcher_id": "t5_r8_N88D_0cys", "muts": ["NA88D"], "role": "Lys-Asp TI_ASP_4H chemistry transplant (0 Cys; N88-T89-F90 is NOT an N-glycan sequon)"},
    {"catcher_id": "t5_r8_N88D_rimA_0cys", "muts": ["SA19D", "RA20E", "NA88D", "TA95E"], "role": "Flagship Spy003-shot: Lys-Asp + k_on rim steering (0 Cys)"},
    {"catcher_id": "t5_r8_rimA_0cys", "muts": ["SA19D", "RA20E", "TA95E"], "role": "Native Lys-Asn k_on rim steering control (0 Cys)"},
    {"catcher_id": "t5_r8_swapR15E_rimA_0cys", "muts": ["RA15E", "RA20E", "TA95E"], "role": "Coupled charge-swap (R15E + Tag E2K/E10K, 0 Cys)"},
]

# Exact 0-Cys sequences from Decision 3 §3.3 for strict verification
EXPECTED_CATCHER_SEQS = {
    "t5_r8_N88D_0cys": "PVAQGETLTYTLKVRNPYSRPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKDTFNLISTELPTPLPSNEV",
    "t5_r8_N88D_rimA_0cys": "PVAQGETLTYTLKVRNPYDEPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKDTFNLISEELPTPLPSNEV",
    "t5_r8_rimA_0cys": "PVAQGETLTYTLKVRNPYDEPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISEELPTPLPSNEV",
    "t5_r8_swapR15E_rimA_0cys": "PVAQGETLTYTLKVENPYSEPLTGVTVQDPLPAHVDFVTASGGGIAGGQSGAQVVTWTLEALAPGETRTFTVTAKVSERAVDGESLKNTFNLISEELPTPLPSNEV",
}


def apply_muts_to_seq(wt_seq: str, muts: list[str]) -> str:
    arr = list(wt_seq)
    for m in muts:
        wt, _, pos, mt = m[0], m[1], int(m[2:-1]), m[-1]
        assert arr[pos - 1] == wt, f"Mutation {m} mismatch: expected {wt}, got {arr[pos - 1]}"
        arr[pos - 1] = mt
    return "".join(arr)


def validate_host_junction_hygiene(tag_id: str, tag_seq: str) -> dict[str, str]:
    """Enforce HARD 0 N-X-S/T, 0 furin, and mandatory GSG-HHHHHH across sfGFP_N/C/C_his6 and MBP_N/C."""
    constructs = {
        "sfGFP_N": (f"{tag_seq}GSG{WT_SFGFP_238}", 0, len(tag_seq)),
        "sfGFP_C": (f"{WT_SFGFP_238}GSG{tag_seq}", len(WT_SFGFP_238) + 3, len(WT_SFGFP_238) + 3 + len(tag_seq)),
        "sfGFP_C_his6": (f"{WT_SFGFP_238}GSG{tag_seq}GSGHHHHHH", len(WT_SFGFP_238) + 3, len(WT_SFGFP_238) + 3 + len(tag_seq)),
        "MBP_N": (f"{tag_seq}GSG{WT_MBP_370}", 0, len(tag_seq)),
        "MBP_C": (f"{WT_MBP_370}GSG{tag_seq}", len(WT_MBP_370) + 3, len(WT_MBP_370) + 3 + len(tag_seq)),
    }
    for ctx, (full_seq, ts, te) in constructs.items():
        if has_nglyc_sequon(full_seq):
            raise ValueError(f"NGLYC_GUARD: {tag_id} ({ctx}): cryptic N-X-S/T in host junction")
        if FURIN_CANON_RE.search(full_seq):
            raise ValueError(f"FURIN_JUNCTION_GUARD: {tag_id} ({ctx}): canonical furin R.[KR]R motif")
        win = full_seq[max(0, ts - 6) : min(len(full_seq), te + 6)]
        if FURIN_MIN_RE.search(win):
            raise ValueError(f"FURIN_JUNCTION_GUARD: {tag_id} ({ctx}): R..R furin motif in junction window {win!r}")
        if "HHHHHH" in full_seq and "GSGHHHHHH" not in full_seq:
            raise ValueError(f"HIS6_SPACER_GUARD: {tag_id} ({ctx}): HHHHHH missing GSG spacer")
    return {k: v[0] for k, v in constructs.items()}


def validate_t5r8_tag(tag_id: str, tag_seq: str) -> None:
    if len(tag_seq) != 13:
        raise ValueError(f"{tag_id}: expected len 13, got {len(tag_seq)}")
    if tag_seq.count("C") != 0:
        raise ValueError(f"{tag_id}: Tag must have 0 Cys, got {tag_seq.count('C')}")
    if tag_seq[4] != "K":
        raise ValueError(f"{tag_id}: Tag K5 (idx 4) is IMMUTABLE, got {tag_seq[4]}")
    if tag_seq[10] != "P":
        raise ValueError(f"{tag_id}: Tag P11 (idx 10) is IMMUTABLE, got {tag_seq[10]}")
    if has_nglyc_sequon(tag_seq):
        raise ValueError(f"{tag_id}: N-glycan sequon detected in Tag")
    validate_host_junction_hygiene(tag_id, tag_seq)


def validate_t5r8_catcher(catcher_id: str, catcher_seq: str) -> None:
    if len(catcher_seq) != 106:
        raise ValueError(f"{catcher_id}: expected len 106, got {len(catcher_seq)}")
    if catcher_seq.count("C") != 0:
        raise ValueError(f"{catcher_id}: expected 0 Cys (C3-GS-Catcher default), got {catcher_seq.count('C')}")
    if catcher_seq[28] != "D":
        raise ValueError(f"{catcher_id}: Catcher D29 (idx 28) is IMMUTABLE, got {catcher_seq[28]}")
    if has_nglyc_sequon(catcher_seq):
        raise ValueError(f"{catcher_id}: N-glycan sequon detected in Catcher")


def validate_t5r8_pairing(catcher_id: str, catcher_seq: str, tag_id: str, tag_seq: str) -> None:
    """Enforce atomic protection rules: K5/P11 immutable and NO uncoupled Tag E2K/R + Catcher R15 WT."""
    validate_t5r8_catcher(catcher_id, catcher_seq)
    validate_t5r8_tag(tag_id, tag_seq)
    tag_e2 = tag_seq[1]
    cat_r15 = catcher_seq[14]
    if tag_e2 in ("K", "R") and cat_r15 == "R":
        raise ValueError(
            f"UNCOUPLED_CLASH_GUARD: {tag_id} (E2{tag_e2}) CANNOT pair with {catcher_id} (R15 WT); "
            f"must pair strictly with Catcher R15E!"
        )
    if tag_e2 == "E" and cat_r15 == "E":
        raise ValueError(
            f"CHARGE_REPULSION_GUARD: {tag_id} (E2 WT) should not pair with {catcher_id} (R15E)"
        )


def compute_t5r8_cleft_and_zonec(holo_cif: Path) -> tuple[list[int], set[int]]:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    m = parser.get_structure("t5h", str(holo_cif))[0]
    b_pts = np.asarray(
        [a.get_coord() for r in m["B"] for a in r if (a.element or a.get_name()[0]).strip().upper() != "H"],
        dtype=np.float64,
    )
    cleft_5a: list[int] = []
    for r in m["A"]:
        pts = np.asarray([a.get_coord() for a in r if (a.element or a.get_name()[0]).strip().upper() != "H"], dtype=np.float64)
        if float(np.min(np.linalg.norm(pts[:, None, :] - b_pts[None, :, :], axis=2))) <= 5.0:
            cleft_5a.append(int(r.id[1]))
    zone_c = set(cleft_5a) | {15, 29, 88}
    return cleft_5a, zone_c


def _prepare_threaded_t5r8_pdbs(
    apo_cif: Path,
    variants: list[dict[str, Any]],
    out_dir: Path,
) -> tuple[str, list[dict[str, Any]]]:
    """Convert `apo_cif` to WT PDB and thread each variant via PDBFixer.applyMutations in `mtgase_prep`."""
    helper = r"""
import json, sys
from pathlib import Path
from pdbfixer import PDBFixer
import openmm.app as app

ONE_TO_THREE = {
    "A": "ALA", "R": "ARG", "N": "ASN", "D": "ASP", "C": "CYS",
    "Q": "GLN", "E": "GLU", "G": "GLY", "H": "HIS", "I": "ILE",
    "L": "LEU", "K": "LYS", "M": "MET", "F": "PHE", "P": "PRO",
    "S": "SER", "T": "THR", "W": "TRP", "Y": "TYR", "V": "VAL",
}

payload = json.loads(sys.stdin.read())
apo_cif = payload["apo_cif"]
variants = payload["variants"]
out_dir = Path(payload["out_dir"])
out_dir.mkdir(parents=True, exist_ok=True)

wt_pdb = out_dir / "t5_r8_WT_apo.pdb"
f0 = PDBFixer(filename=apo_cif)
with open(wt_pdb, "w") as pf:
    app.PDBFile.writeFile(f0.topology, f0.positions, pf, keepIds=True)

out = {}
for v in variants:
    vid = v["catcher_id"]
    mut_strs = []
    for m in v["muts"]:
        wt, _, pos, mt = m[0], m[1], int(m[2:-1]), m[-1]
        mut_strs.append(f"{ONE_TO_THREE[wt]}-{pos}-{ONE_TO_THREE[mt]}")
    fx = PDBFixer(filename=str(wt_pdb))
    if mut_strs:
        fx.applyMutations(mut_strs, "A")
    fx.findMissingResidues()
    fx.missingResidues = {}
    fx.findNonstandardResidues()
    fx.replaceNonstandardResidues()
    fx.removeHeterogens(keepWater=False)
    fx.findMissingAtoms()
    fx.addMissingAtoms()
    vpdb = out_dir / f"{vid}_apo.pdb"
    with open(vpdb, "w") as pf:
        app.PDBFile.writeFile(fx.topology, fx.positions, pf, keepIds=True)
    out[vid] = str(vpdb)

print("JSON_RESULT:" + json.dumps({"wt_pdb": str(wt_pdb), "variant_pdbs": out}))
"""
    raw = _run_json_subprocess(
        [MTGASE_PREP_PY, "-c", helper],
        {"apo_cif": str(apo_cif), "variants": variants, "out_dir": str(out_dir)},
    )
    return raw["wt_pdb"], [
        {**v, "apo_pdb": raw["variant_pdbs"][v["catcher_id"]]} for v in variants
    ]


def build_and_score_t5r8(
    *,
    apo_cif: Path = DEFAULT_T5R8_APO_CIF,
    holo_cif: Path = DEFAULT_T5R8_HOLO_CIF,
    out_tsv: Path = DEFAULT_OUT_TSV,
    workers: int = 8,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    variants: list[dict[str, Any]] = []
    for spec in T5_R8_CATCHER_SPECS:
        seq = apply_muts_to_seq(T5_R8_WT_CATCHER, spec["muts"])
        cid = spec["catcher_id"]
        assert seq == EXPECTED_CATCHER_SEQS[cid], f"Sequence mismatch for {cid}"
        validate_t5r8_catcher(cid, seq)
        variants.append({**spec, "catcher_seq": seq})

    for t in T5_R8_TAGS:
        validate_t5r8_tag(t["tag_id"], t["seq"])

    # Verify pairing matrix (valid pairs pass; uncoupled E2K+R15 raises ValueError)
    valid_pairs: list[dict[str, Any]] = []
    for v in variants:
        for t in T5_R8_TAGS:
            try:
                validate_t5r8_pairing(v["catcher_id"], v["catcher_seq"], t["tag_id"], t["seq"])
                valid_pairs.append({
                    "catcher_id": v["catcher_id"],
                    "tag_id": t["tag_id"],
                    "catcher_seq": v["catcher_seq"],
                    "tag_seq": t["seq"],
                })
            except ValueError:
                continue

    cleft_5a, zone_c = compute_t5r8_cleft_and_zonec(holo_cif)

    with tempfile.TemporaryDirectory(prefix="t5r8_s0_", dir="<DATA_ROOT>/tmp") as td_s:
        td = Path(td_s)
        wt_pdb, v_with_pdbs = _prepare_threaded_t5r8_pdbs(apo_cif, variants, td)
        tmpnn_res = run_thermompnn_d_zonec_batch(
            wt_pdb,
            [{"id": v["catcher_id"], "muts": v["muts"]} for v in variants],
            zone_c,
        )
        p3_tasks = [
            {"uid": v["catcher_id"], "apo_pdb": v["apo_pdb"], "cleft_res": cleft_5a}
            for v in v_with_pdbs
        ]
        p3_res = run_p3_and_propka_batch(p3_tasks, workers=min(workers, len(p3_tasks)))
        prody_res = run_mpnn_pykv_prody_batch(p3_tasks, run_mpnn=False, run_pykv=False)

    rows: list[dict[str, Any]] = []
    for v in variants:
        cid = v["catcher_id"]
        tm = tmpnn_res[cid]
        p3 = p3_res[cid]
        pd_m = prody_res[cid]
        max_cat_id, _ = compute_fto_identities(v["catcher_seq"], T5_R8_WT_TAG)
        fails: list[str] = []
        if tm["thermompnn_d_epi_ddg"] > GATE_CUTOFFS["thermompnn_d_epi_max"]:
            fails.append("THERMOMPNN_D_EPI")
        if tm["thermompnn_add_ddg"] > GATE_CUTOFFS["thermompnn_add_max"]:
            fails.append("THERMOMPNN_ADD")
        if p3["camsol_min7"] < GATE_CUTOFFS["camsol_min7_min"]:
            fails.append("CAMSOL_MIN7")
        if p3["camsol_intrinsic"] < GATE_CUTOFFS["camsol_intrinsic_min"]:
            fails.append("CAMSOL_INTR")
        if p3["pI"] > GATE_CUTOFFS["pi_max"]:
            fails.append("PI")
        if not (GATE_CUTOFFS["q74_min"] <= p3["q74"] <= GATE_CUTOFFS["q74_max"]):
            fails.append("Q74_WINDOW")
        if p3["dh_max_neg_patch_A2"] > GATE_CUTOFFS["dh_max_neg_patch_max"]:
            fails.append("DH_MAX_NEG")
        if pd_m["gnm_cleft_core_ratio"] > GATE_CUTOFFS["gnm_cleft_core_ratio_max"]:
            fails.append("GNM_RATIO")

        rows.append({
            "catcher_id": cid,
            "muts": ",".join(v["muts"]),
            "len_aa": len(v["catcher_seq"]),
            "cys_count": v["catcher_seq"].count("C"),
            "max_blacklist_catcher_id": round(max_cat_id, 4),
            "thermompnn_d_epi_ddg": round(tm["thermompnn_d_epi_ddg"], 4),
            "thermompnn_add_ddg": round(tm["thermompnn_add_ddg"], 4),
            "n_muts_eval": tm["n_muts_eval"],
            "n_muts_zonec_masked": tm["n_muts_zonec_masked"],
            "camsol_intrinsic": round(p3["camsol_intrinsic"], 4),
            "camsol_min7": round(p3["camsol_min7"], 4),
            "camsol_struct_sp": round(p3["camsol_struct_sp"], 4),
            "q74": round(p3["q74"], 3),
            "pI": round(p3["pI"], 3),
            "dh_max_neg_patch_A2": round(p3["dh_max_neg_patch_A2"], 2),
            "dh_tot_neg_patch_A2": round(p3["dh_tot_neg_patch_A2"], 2),
            "gnm_cleft_core_ratio": round(pd_m["gnm_cleft_core_ratio"], 4),
            "stage0_pass": int(len(fails) == 0),
            "stage0_fail_reasons": ";".join(fails) if fails else "PASS",
            "role": v["role"],
            "catcher_seq": v["catcher_seq"],
        })

    out_tsv.parent.mkdir(parents=True, exist_ok=True)

    # Load and lock ONLY the top 6 PF01345 orthologs (0 cis-Pro, 0 N-X-S/T, 0 Cys)
    pf_rows_all: dict[tuple[str, int], dict[str, str]] = {}
    if DEFAULT_PF01345_TSV.exists():
        with DEFAULT_PF01345_TSV.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pf_rows_all[(r["uniprot"], int(r["dom_start"]))] = r

    locked_pf_rows: list[dict[str, Any]] = []
    for acc, ds in LOCKED_PF01345_ORTHOLOGS:
        pr = pf_rows_all.get((acc, ds))
        if pr is None:
            raise FileNotFoundError(f"Missing locked PF01345 hit ({acc}, {ds}) in {DEFAULT_PF01345_TSV}")
        tseq = pr["tag_seq"]
        cseq = pr["catcher_seq"]
        assert cseq.count("C") == 0 and tseq.count("C") == 0, f"{acc}_{ds}: expected 0 Cys"
        assert not has_nglyc_sequon(tseq), f"{acc}_{ds}: N-X-S/T in Tag"
        hygiene_fail = ""
        try:
            validate_host_junction_hygiene(f"{acc}_{ds}", tseq)
        except ValueError as exc:
            hygiene_fail = str(exc)
        fail_reasons = pr["stage0_fail_reasons"]
        s0_pass = int(pr["stage0_pass"])
        if hygiene_fail:
            s0_pass = 0
            fail_reasons = f"{fail_reasons};HOST_HYGIENE" if fail_reasons != "PASS" else "HOST_HYGIENE"
        locked_pf_rows.append({
            "family": "PF01345_ortholog",
            "catcher_id": f"{acc}_{ds}",
            "muts": "WT",
            "len_aa": int(pr["catcher_len"]),
            "cys_count": 0,
            "nglyc_host_hygiene": 1 if hygiene_fail else 0,
            "max_blacklist_catcher_id": float(pr["max_blacklist_catcher_id"]),
            "thermompnn_d_epi_ddg": 0.0,
            "thermompnn_add_ddg": 0.0,
            "n_muts_eval": 0,
            "n_muts_zonec_masked": 0,
            "camsol_intrinsic": float(pr["camsol_intrinsic"]),
            "camsol_min7": float(pr["camsol_min7"]),
            "camsol_struct_sp": float(pr["camsol_struct_sp"]),
            "q74": float(pr["q74"]),
            "pI": float(pr["pI"]),
            "dh_max_neg_patch_A2": float(pr["dh_max_neg_patch_A2"]),
            "dh_tot_neg_patch_A2": float(pr["dh_tot_neg_patch_A2"]),
            "gnm_cleft_core_ratio": float(pr["gnm_cleft_core_ratio"]),
            "stage0_pass": s0_pass,
            "stage0_fail_reasons": fail_reasons,
            "role": f"Locked PF01345 0-cisPro 0-Nglyc ortholog (tag={tseq})",
            "tag_seq": tseq,
            "catcher_seq": cseq,
        })

    t5_rows = [{**r, "family": "t5_r8_0cys", "nglyc_host_hygiene": 0, "tag_seq": ""} for r in rows]
    combined_rows = t5_rows + locked_pf_rows

    cols = list(combined_rows[0].keys())
    with out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(combined_rows)

    pairs_tsv = out_tsv.with_name("sprint2_v2_valid_pairs.tsv")
    with pairs_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["catcher_id", "tag_id", "catcher_seq", "tag_seq"], delimiter="\t")
        w.writeheader()
        w.writerows(valid_pairs)

    return combined_rows, valid_pairs


def build_cleaved_paired_and_query_guard_jsons(
    precursor_a3m: str,
    catcher_seq: str,
    tag_seq: str,
    catcher_cols_0based: tuple[int, int],
    tag_cols_0based: tuple[int, int],
    job_id: str,
    out_dir: Path,
    seeds: tuple[int, ...] = (101, 202, 303),
    min_cov: float = 0.75,
) -> tuple[Path, Path]:
    """
    Build Track A (cleaved_paired_msa with >=75% combined Tag+Catcher coverage pruning, templates=[])
    and Track B (query_only_guard with unpairedMsa='', pairedMsa='', templates=[]).
    """
    lines = [ln.strip() for ln in precursor_a3m.splitlines() if ln.strip()]
    records: list[tuple[str, str]] = []
    i = 0
    while i < len(lines):
        if lines[i].startswith(">") and i + 1 < len(lines):
            records.append((lines[i], lines[i + 1]))
            i += 2
        else:
            i += 1
    assert records, "Empty precursor A3M"

    c0, c1 = catcher_cols_0based
    t0, t1 = tag_cols_0based
    c_len = c1 - c0
    t_len = t1 - t0
    assert len(catcher_seq) == c_len, f"Catcher len {len(catcher_seq)} != {c_len}"
    assert len(tag_seq) == t_len, f"Tag len {len(tag_seq)} != {t_len}"

    # Extract uppercase/gap columns aligned to query (row 0)
    a_rows: list[str] = [f">{job_id}_A", catcher_seq]
    b_rows: list[str] = [f">{job_id}_B", tag_seq]
    for idx, (hdr, seq_raw) in enumerate(records):
        aligned = "".join(ch for ch in seq_raw if not ch.islower())
        if idx == 0:
            continue
        if len(aligned) < max(c1, t1):
            continue
        c_sub = aligned[c0:c1]
        t_sub = aligned[t0:t1]
        c_cov = sum(1 for ch in c_sub if ch != "-") / float(c_len)
        t_cov = sum(1 for ch in t_sub if ch != "-") / float(t_len)
        if c_cov < min_cov or t_cov < min_cov:
            continue
        a_rows.extend([hdr, c_sub])
        b_rows.extend([hdr, t_sub])

    paired_a = "\n".join(a_rows) + "\n"
    paired_b = "\n".join(b_rows) + "\n"

    out_dir.mkdir(parents=True, exist_ok=True)
    track_a_path = out_dir / f"{job_id}__cleaved_paired_msa.json"
    track_b_path = out_dir / f"{job_id}__query_only_guard.json"

    track_a = {
        "name": f"{job_id}__cleaved_paired_msa",
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": list(seeds),
        "sequences": [
            {"protein": {"id": "A", "sequence": catcher_seq, "unpairedMsa": paired_a, "pairedMsa": paired_a, "templates": []}},
            {"protein": {"id": "B", "sequence": tag_seq, "unpairedMsa": paired_b, "pairedMsa": paired_b, "templates": []}},
        ],
    }
    track_b = {
        "name": f"{job_id}__query_only_guard",
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": list(seeds),
        "sequences": [
            {"protein": {"id": "A", "sequence": catcher_seq, "unpairedMsa": "", "pairedMsa": "", "templates": []}},
            {"protein": {"id": "B", "sequence": tag_seq, "unpairedMsa": "", "pairedMsa": "", "templates": []}},
        ],
    }
    track_a_path.write_text(json.dumps(track_a) + "\n")
    track_b_path.write_text(json.dumps(track_b) + "\n")
    return track_a_path, track_b_path


def write_sprint2_gpu_manifests(
    rows: list[dict[str, Any]],
    valid_pairs: list[dict[str, Any]],
    panel_json: Path,
    manifest_json: Path,
) -> None:
    """Write tightened Sprint 2 GPU runner manifests (hygiene-clean PF01345 orthologs + 4 t5_r8_0cys x 3 Tags + dual-track AF3 guard)."""
    panel_entries: list[dict[str, Any]] = []
    excluded_hygiene: list[str] = []
    for r in rows:
        if r["family"] == "PF01345_ortholog":
            if int(r.get("nglyc_host_hygiene", 0)) != 0 or int(r.get("stage0_pass", 1)) == 0:
                excluded_hygiene.append(r["catcher_id"])
                continue
            panel_entries.append({
                "control_id": r["catcher_id"],
                "family": "PF01345_ortholog",
                "catcher_id": r["catcher_id"],
                "tag_id": f"{r['catcher_id']}_tag",
                "catcher_seq": r["catcher_seq"],
                "tag_seq": r["tag_seq"],
                "triad": {"lys": ["B", 5], "asx": ["A", 83], "glu": ["A", 26]},
                "cys_count": 0,
                "host_hygiene_pass": True,
                "dual_track_required": False,
            })
    for vp in valid_pairs:
        validate_host_junction_hygiene(vp["tag_id"], vp["tag_seq"])
        panel_entries.append({
            "control_id": f"{vp['catcher_id']}__{vp['tag_id']}",
            "family": "t5_r8_0cys",
            "catcher_id": vp["catcher_id"],
            "tag_id": vp["tag_id"],
            "catcher_seq": vp["catcher_seq"],
            "tag_seq": vp["tag_seq"],
            "triad": {"lys": ["B", 5], "asx": ["A", 88], "glu": ["A", 29]},
            "cys_count": 0,
            "host_hygiene_pass": True,
            "dual_track_required": True,
        })
    panel_json.parent.mkdir(parents=True, exist_ok=True)
    panel_json.write_text(json.dumps({"n_entries": len(panel_entries), "entries": panel_entries}, indent=2) + "\n")
    manifest_json.parent.mkdir(parents=True, exist_ok=True)
    manifest_json.write_text(json.dumps({
        "locked_pf01345": [list(x) for x in LOCKED_PF01345_ORTHOLOGS],
        "excluded_hygiene_or_stage0": excluded_hygiene,
        "n_t5r8_valid_pairs": len(valid_pairs),
        "dual_track_af3_guard_mutants": ["N88D", "rimA", "swapR15E"],
        "panel_json": str(panel_json),
    }, indent=2) + "\n")


def assemble_sprint2_dual_track_jsons(
    valid_pairs: list[dict[str, Any]],
    out_dir: Path,
    seeds: tuple[int, ...] = (101, 202, 303),
) -> list[Path]:
    """Build Track A (cleaved_paired_msa >=75% pruning) + Track B (query_only_guard) AF3 JSONs for all t5_r8_0cys pairs."""
    import sys as _sys
    r2_cal = str(REPO_ROOT / "scripts" / "r2_calibration")
    if r2_cal not in _sys.path:
        _sys.path.insert(0, r2_cal)
    from run_af3_controls_r2 import run_msa_for_sequence

    msa_cache_dir = REPO_ROOT / "r1_final_sprints" / "sprint2_msa_cache"
    if not msa_cache_dir.exists():
        msa_cache_dir = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint2_msa_cache")
    precursor_seq = T5_R8_WT_TAG + T5_R8_WT_CATCHER
    msa_json_p = msa_cache_dir / "t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor_data.json"
    if not msa_json_p.exists():
        msa_json_p = run_msa_for_sequence("t5_r8_ntag_precursor", precursor_seq, msa_cache_dir / "t5_r8_ntag_precursor", jackhmmer_n_cpu=8)
    raw_a3m = json.loads(msa_json_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]
    paths: list[Path] = []
    for vp in valid_pairs:
        c_seq = vp["catcher_seq"]
        t_seq = vp["tag_seq"]
        ta, tb = build_cleaved_paired_and_query_guard_jsons(
            raw_a3m,
            catcher_seq=c_seq,
            tag_seq=t_seq,
            catcher_cols_0based=(len(t_seq), len(t_seq) + len(c_seq)),
            tag_cols_0based=(0, len(t_seq)),
            job_id=f"{vp['catcher_id']}__{vp['tag_id']}",
            out_dir=out_dir,
            seeds=seeds,
            min_cov=0.75,
        )
        paths.extend([ta, tb])
    return paths


def _slice_a3m_columns(raw_a3m: str, start_0: int, end_0: int, query_seq: str) -> str:
    """Slice unpaired A3M columns [start_0, end_0) for a single-chain apo MSA."""
    lines = raw_a3m.splitlines()
    out_lines: list[str] = []
    q_written = False
    for idx in range(0, len(lines), 2):
        if idx + 1 >= len(lines):
            break
        hdr, seq = lines[idx], lines[idx + 1]
        if not hdr.startswith(">"):
            continue
        aln = [ch for ch in seq if not ch.islower()]
        if len(aln) < end_0:
            continue
        sub = "".join(aln[start_0:end_0])
        if not q_written:
            sub = query_seq
            q_written = True
        elif sum(1 for c in sub if c != "-") < int(0.75 * len(query_seq)):
            continue
        out_lines.extend([hdr, sub])
    return "\n".join(out_lines) + "\n"


def _make_sprint2_host_construct(host_ctx: str, tag_seq: str, wt_sfgfp: str, wt_mbp: str) -> dict[str, Any]:
    """Build single-GSG terminal host fusion for Sprint 2 13-aa tags (0 Cys, 0 furin, 0 N-X-S/T)."""
    if host_ctx == "sfGFP_N":
        b_seq = tag_seq + "GSG" + wt_sfgfp
        tag_start, tag_end, lpad, wt_host, wt_pref, ref_pdb = 0, len(tag_seq), (0, 3), wt_sfgfp, 0, "2B3P"
    elif host_ctx == "sfGFP_C":
        b_seq = wt_sfgfp + "GSG" + tag_seq
        tag_start, tag_end, lpad, wt_host, wt_pref, ref_pdb = len(wt_sfgfp) + 3, len(b_seq), (3, 0), wt_sfgfp, len(wt_sfgfp), "2B3P"
    elif host_ctx == "sfGFP_C_his6":
        b_seq = wt_sfgfp + "GSG" + tag_seq + "GSGHHHHHH"
        tag_start, tag_end, lpad, wt_host, wt_pref, ref_pdb = len(wt_sfgfp) + 3, len(wt_sfgfp) + 3 + len(tag_seq), (3, 9), wt_sfgfp, len(wt_sfgfp), "2B3P"
    elif host_ctx == "MBP_N":
        b_seq = tag_seq + "GSG" + wt_mbp
        tag_start, tag_end, lpad, wt_host, wt_pref, ref_pdb = 0, len(tag_seq), (0, 3), wt_mbp, 0, "1ANF"
    elif host_ctx == "MBP_C":
        b_seq = wt_mbp + "GSG" + tag_seq
        tag_start, tag_end, lpad, wt_host, wt_pref, ref_pdb = len(wt_mbp) + 3, len(b_seq), (3, 0), wt_mbp, len(wt_mbp), "1ANF"
    else:
        raise ValueError(f"Unsupported Sprint 2 host_ctx: {host_ctx}")
    validate_host_junction_hygiene(host_ctx, b_seq)
    return {
        "host_context": host_ctx,
        "host_seq": b_seq,
        "wt_host_seq": wt_host,
        "wt_prefix_len": wt_pref,
        "msa_insert_len": len(b_seq) - len(wt_host),
        "tag_range_b": [tag_start + 1, tag_end],
        "linker_pad": list(lpad),
        "tag_k_b_idx": tag_start + 5,
        "ref_pdb": ref_pdb,
        "is_terminal": True,
        "is_fc_dimer": False,
    }


def build_sprint2_stage1_inputs(
    panel_json: Path,
    out_root: Path,
    seeds: tuple[int, ...] = (101, 202, 303),
) -> dict[str, Any]:
    """Build self-contained Sprint 2 Stage 1 inputs: Chai-1 + AF3 (holo/apo1x/apo2x/dual-track) + AF3 termini."""
    import sys as _sys
    s1_dir = str(REPO_ROOT / "scripts" / "r1_final_sprints")
    r2_cal = str(REPO_ROOT / "scripts" / "r2_calibration")
    for p in (s1_dir, r2_cal):
        if p not in _sys.path:
            _sys.path.insert(0, p)
    from build_sprint1_denovo import (
        MSA_CACHE_PATHS,
        WT_MBP_370,
        WT_SFGFP_238,
        _load_cached_unpaired_msa,
        validate_chimeric_host_json,
    )
    from run_af3_controls_r2 import run_msa_for_sequence
    from run_af3_stageAB_reanchor import build_chimeric_a3m

    panel = json.loads(panel_json.read_text())
    entries = panel["entries"]

    # 1. Chai-1 inputs under out_root/stage1_chai1/ (compatible with build_sprint1_denovo.run_stage1_chai1)
    chai_root = out_root / "stage1_chai1"
    fasta_dir = chai_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    chai_jobs: list[dict[str, Any]] = []
    for ent in entries:
        jid = ent["control_id"]
        c_seq = ent["catcher_seq"]
        t_seq = ent["tag_seq"]
        (fasta_dir / f"{jid}.fasta").write_text(f">protein|name=A\n{c_seq}\n>protein|name=B\n{t_seq}\n")
        chai_jobs.append({
            "job_id": jid,
            "catcher_id": ent["catcher_id"],
            "tag_id": ent["tag_id"],
            "eval_mode": "holo",
            "chains": [["A", c_seq], ["B", t_seq]],
        })
    (chai_root / "chai1_jobs.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")

    # 2. Load/compute precursor MSAs for t5_r8 and any PF01345 orthologs
    msa_cache_dir = REPO_ROOT / "r1_final_sprints" / "sprint2_msa_cache"
    if not msa_cache_dir.exists():
        msa_cache_dir = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint2_msa_cache")
    t5_msa_p = msa_cache_dir / "t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor_data.json"
    if not t5_msa_p.exists():
        t5_msa_p = run_msa_for_sequence("t5_r8_ntag_precursor", T5_R8_WT_TAG + T5_R8_WT_CATCHER, msa_cache_dir / "t5_r8_ntag_precursor", jackhmmer_n_cpu=8)
    t5_raw_a3m = json.loads(t5_msa_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]

    # 3. Stage 1A AF3 (holo, query_only_guard, apo1x, apo2x)
    af3_dir = out_root / "af3"
    af3_jsons_dir = af3_dir / "assembled_jsons"
    af3_jsons_dir.mkdir(parents=True, exist_ok=True)
    af3_jobs: list[dict[str, Any]] = []
    seen_apo: set[str] = set()
    cat_a3m_by_cid: dict[str, str] = {}
    for ent in entries:
        cid = ent["catcher_id"]
        tid = ent["tag_id"]
        c_seq = ent["catcher_seq"]
        t_seq = ent["tag_seq"]
        jid = ent["control_id"]
        if ent["family"] == "PF01345_ortholog":
            pf_msa_p = msa_cache_dir / f"{cid}_ntag_precursor" / f"msa_{cid}_ntag_precursor" / f"msa_{cid}_ntag_precursor_data.json"
            if not pf_msa_p.exists():
                pf_msa_p = run_msa_for_sequence(f"{cid}_ntag_precursor", t_seq + c_seq, msa_cache_dir / f"{cid}_ntag_precursor", jackhmmer_n_cpu=8)
            raw_a3m = json.loads(pf_msa_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]
            ta, _ = build_cleaved_paired_and_query_guard_jsons(
                raw_a3m,
                catcher_seq=c_seq,
                tag_seq=t_seq,
                catcher_cols_0based=(len(t_seq), len(t_seq) + len(c_seq)),
                tag_cols_0based=(0, len(t_seq)),
                job_id=jid,
                out_dir=af3_jsons_dir,
                seeds=seeds,
                min_cov=0.75,
            )
            (af3_jsons_dir / f"{jid}__query_only_guard.json").unlink(missing_ok=True)
            af3_jobs.append({
                "job_id": ta.stem,
                "control_id": jid,
                "catcher_id": cid,
                "tag_id": tid,
                "eval_mode": "holo",
                "triad": ent["triad"],
            })
        else:
            raw_a3m = t5_raw_a3m
            ta, tb = build_cleaved_paired_and_query_guard_jsons(
                raw_a3m,
                catcher_seq=c_seq,
                tag_seq=t_seq,
                catcher_cols_0based=(len(t_seq), len(t_seq) + len(c_seq)),
                tag_cols_0based=(0, len(t_seq)),
                job_id=jid,
                out_dir=af3_jsons_dir,
                seeds=seeds,
                min_cov=0.75,
            )
            af3_jobs.append({
                "job_id": ta.stem,
                "control_id": jid,
                "catcher_id": cid,
                "tag_id": tid,
                "eval_mode": "holo",
                "triad": ent["triad"],
            })
            af3_jobs.append({
                "job_id": tb.stem,
                "control_id": jid,
                "catcher_id": cid,
                "tag_id": tid,
                "eval_mode": "holo_query_guard",
                "triad": ent["triad"],
            })

        if cid not in seen_apo:
            seen_apo.add(cid)
            cat_a3m = _slice_a3m_columns(raw_a3m, len(t_seq), len(t_seq) + len(c_seq), c_seq)
            cat_a3m_by_cid[cid] = cat_a3m
            for apo_mode, n_chains in (("apo1x", 1), ("apo2x", 2)):
                apo_jid = f"{cid}__{apo_mode}"
                seqs = [
                    {"protein": {"id": chr(65 + k), "sequence": c_seq, "unpairedMsa": cat_a3m, "pairedMsa": "", "templates": []}}
                    for k in range(n_chains)
                ]
                (af3_jsons_dir / f"{apo_jid}.json").write_text(json.dumps({
                    "name": apo_jid, "dialect": "alphafold3", "version": 2,
                    "modelSeeds": list(seeds), "sequences": seqs,
                }) + "\n")
                af3_jobs.append({"job_id": apo_jid, "control_id": cid, "catcher_id": cid, "tag_id": "", "eval_mode": apo_mode})
    (af3_dir / "stage1a_af3_jobs.json").write_text(json.dumps(af3_jobs, indent=2) + "\n")

    # 4. Stage 1B AF3 Multi-Host Termini (sfGFP_N/C/C_his6, MBP_N/C)
    s1b_dir = out_root / "af3_termini"
    s1b_jsons_dir = s1b_dir / "assembled_jsons"
    s1b_jsons_dir.mkdir(parents=True, exist_ok=True)
    wt_msas = {
        WT_SFGFP_238: _load_cached_unpaired_msa(MSA_CACHE_PATHS["WT_SFGFP_238"], WT_SFGFP_238),
        WT_MBP_370: _load_cached_unpaired_msa(MSA_CACHE_PATHS["WT_MBP_370"], WT_MBP_370),
    }
    s1b_jobs: list[dict[str, Any]] = []
    for ent in entries:
        cid = ent["catcher_id"]
        tid = ent["tag_id"]
        c_seq = ent["catcher_seq"]
        t_seq = ent["tag_seq"]
        for host_ctx in ("sfGFP_N", "sfGFP_C", "sfGFP_C_his6", "MBP_N", "MBP_C"):
            hinfo = _make_sprint2_host_construct(host_ctx, t_seq, WT_SFGFP_238, WT_MBP_370)
            b_seq = hinfo["host_seq"]
            chim_a3m = build_chimeric_a3m(wt_msas[hinfo["wt_host_seq"]], int(hinfo["wt_prefix_len"]), int(hinfo["msa_insert_len"]), b_seq)
            jid = f"{ent['control_id']}__{host_ctx}"
            job = {
                "job_id": jid,
                "catcher_id": cid,
                "tag_id": tid,
                "eval_mode": host_ctx,
                "chains": [["A", c_seq], ["B", b_seq]],
                "lys": ["B", int(hinfo["tag_k_b_idx"])],
                "asx": ent["triad"]["asx"],
                "glu": ent["triad"]["glu"],
                **hinfo,
            }
            p = s1b_jsons_dir / f"{jid}.json"
            p.write_text(json.dumps({
                "name": jid,
                "dialect": "alphafold3",
                "version": 2,
                "modelSeeds": list(seeds),
                "sequences": [
                    {"protein": {"id": "A", "sequence": c_seq, "unpairedMsa": cat_a3m_by_cid[cid], "pairedMsa": "", "templates": []}},
                    {"protein": {"id": "B", "sequence": b_seq, "unpairedMsa": chim_a3m, "pairedMsa": "", "templates": []}},
                ],
            }) + "\n")
            validate_chimeric_host_json(p, job, check_rows=20, allow_catcher_msa=True)
            s1b_jobs.append(job)
    (s1b_dir / "stage1b_af3_jobs.json").write_text(json.dumps(s1b_jobs, indent=2) + "\n")
    return {"chai1_jobs": len(chai_jobs), "af3_jobs": len(af3_jobs), "af3_termini_jobs": len(s1b_jobs)}


def score_sprint2_stage1(out_root: Path, stage: str, workers: int = 16) -> Path:
    """Score Sprint 2 Stage 1A (holo, 0 BUNS, is_hairpin=False) or Stage 1B (termini) on work CPU."""
    import sys as _sys
    s1_dir = str(REPO_ROOT / "scripts" / "r1_final_sprints")
    if s1_dir not in _sys.path:
        _sys.path.insert(0, s1_dir)
    from build_sprint3_diversity import score_exit_cone
    from score_sprint1_stage1 import (
        _score_stage1b_job_worker,
        evaluate_af3_dir_metrics,
        passes_stage1a_shortlist_gate,
        score_single_holo_cif,
    )

    if stage == "stage1a_score":
        jobs = json.loads((out_root / "af3" / "stage1a_af3_jobs.json").read_text())
        pred_dir = out_root / "af3" / "af3_preds"
        holo_jobs = [j for j in jobs if j["eval_mode"] in ("holo", "holo_query_guard")]
        guard_pairs = {(j["catcher_id"], j["tag_id"]) for j in jobs if j["eval_mode"] == "holo_query_guard"}
        rows: list[dict[str, Any]] = []
        for j in holo_jobs:
            jid = j["job_id"]
            cid = j["catcher_id"]
            af3_holo = evaluate_af3_dir_metrics(pred_dir / jid)
            if af3_holo is None:
                continue
            tr = j["triad"]
            sc = score_single_holo_cif(
                af3_holo["best_cif"], jid,
                lys_pos=tuple(tr["lys"]), asx_pos=tuple(tr["asx"]), glu_pos=tuple(tr["glu"]),
                run_rism=True, run_packstat=True, is_hairpin=False, acid_type="ASP",
            )
            sc["catcher_id"] = cid
            sc["tag_id"] = j["tag_id"]
            sc["eval_mode"] = j["eval_mode"]
            sc["n_models"] = af3_holo["n_models"]
            sc["holo_ipsae_best"] = af3_holo["best_ipsae"]
            sc["holo_ipsae_mean"] = af3_holo["ipsae_mean"]
            sc["holo_ipsae_sd"] = af3_holo["ipsae_sd"]
            sc["holo_ranking_best"] = af3_holo["best_ranking_score"]
            sc["holo_ranking_mean"] = af3_holo["ranking_score_mean"]
            sc["holo_ranking_sd"] = af3_holo["ranking_score_sd"]
            cone = score_exit_cone(af3_holo["best_cif"], catcher_chain="A", tag_chain="B")
            sc["exit_cone_pass"] = int(bool(cone["exit_cone_pass"]))
            sc["catcher_exit_angle_deg"] = cone["catcher_exit_angle_deg"]
            af3_apo1x = evaluate_af3_dir_metrics(pred_dir / f"{cid}__apo1x")
            sc["apo1x_ptm_best"] = af3_apo1x["best_ptm"] if af3_apo1x else float("nan")
            sc["apo1x_ptm_mean"] = af3_apo1x["ptm_mean"] if af3_apo1x else float("nan")
            af3_apo2x = evaluate_af3_dir_metrics(pred_dir / f"{cid}__apo2x")
            sc["apo2x_ipsae_max"] = af3_apo2x["best_ipsae"] if af3_apo2x else float("nan")
            sc["apo2x_iptm_max"] = af3_apo2x["best_iptm"] if af3_apo2x else float("nan")
            rows.append(sc)
        assert rows, f"No Sprint 2 Stage 1A AF3 holo predictions found under {pred_dir}"
        out_tsv = out_root / "sprint2_stage1a_summary.tsv"
        with out_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        by_pair: dict[tuple[str, str], dict[str, dict[str, Any]]] = {}
        for r in rows:
            by_pair.setdefault((r["catcher_id"], r["tag_id"]), {})[r["eval_mode"]] = r
        shortlist: list[dict[str, Any]] = []
        for (cid, tid), modes in by_pair.items():
            ra = modes.get("holo")
            if ra is None:
                continue
            rb = modes.get("holo_query_guard")
            req_guard = (cid, tid) in guard_pairs
            if not passes_stage1a_shortlist_gate(ra, guard_row=rb, require_guard=req_guard):
                continue
            shortlist.append({"catcher_id": cid, "tag_id": tid, "holo_cif": ra["cif_path"]})
        (out_root / "stage2_shortlist.json").write_text(json.dumps(shortlist, indent=2) + "\n")
        return out_tsv

    if stage == "stage1b_score":
        jobs = json.loads((out_root / "af3_termini" / "stage1b_af3_jobs.json").read_text())
        pred_dir = out_root / "af3_termini" / "af3_preds"
        rows = []
        for j in jobs:
            rows.extend(_score_stage1b_job_worker(j, str(pred_dir)))
        assert rows, f"No Sprint 2 Stage 1B AF3 termini predictions found under {pred_dir}"
        out_tsv = out_root / "sprint2_stage1b_summary.tsv"
        with out_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        return out_tsv

    raise ValueError(f"Unsupported stage: {stage}")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--apo-cif", type=Path, default=DEFAULT_T5R8_APO_CIF)
    ap.add_argument("--holo-cif", type=Path, default=DEFAULT_T5R8_HOLO_CIF)
    ap.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT_TSV)
    ap.add_argument("--panel-json", type=Path, default=None)
    ap.add_argument("--manifest-json", type=Path, default=None)
    ap.add_argument("--assemble-dual-track-dir", type=Path, default=None)
    ap.add_argument("--stage1-build-root", type=Path, default=None)
    ap.add_argument("--score-stage", choices=("stage1a_score", "stage1b_score"), default=None)
    ap.add_argument("--out-root", type=Path, default=None)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()

    if args.score_stage:
        assert args.out_root is not None, "--out-root required with --score-stage"
        out_tsv = score_sprint2_stage1(args.out_root, args.score_stage, workers=args.workers)
        print(f"[Sprint2 v2] {args.score_stage} -> {out_tsv}")
        return 0

    rows, valid_pairs = build_and_score_t5r8(
        apo_cif=args.apo_cif,
        holo_cif=args.holo_cif,
        out_tsv=args.out_tsv,
        workers=args.workers,
    )
    if args.panel_json and args.manifest_json:
        write_sprint2_gpu_manifests(rows, valid_pairs, args.panel_json, args.manifest_json)
    if args.assemble_dual_track_dir is not None:
        dt_paths = assemble_sprint2_dual_track_jsons(valid_pairs, args.assemble_dual_track_dir)
        print(f"[Sprint2 v2] Assembled {len(dt_paths)} dual-track AF3 JSONs -> {args.assemble_dual_track_dir}")
    if args.stage1_build_root is not None:
        assert args.panel_json is not None, "--panel-json required with --stage1-build-root"
        counts = build_sprint2_stage1_inputs(args.panel_json, args.stage1_build_root)
        print(f"[Sprint2 v2] Stage 1 build -> {counts}")
    print(f"[Sprint2 v2] Scored {len(rows)} shortlist rows ({len(valid_pairs)} valid t5_r8 pairs) -> {args.out_tsv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
