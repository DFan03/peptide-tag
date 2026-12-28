#!/usr/bin/env python3
"""Build the blinded Round-1 20-gene AA-only wet-lab order package.

Inputs (read-only on `work`):
  - pi_selected_finalists_2026-12-23.json (9 PASS_3REP de novo pairs; excludes #07 & #17)
  - order_ready_candidates_v311.json (char-for-char cross-check of all 18 de novo AAs)
  - morning_finalists_master_2026-12-23.json (Dog control cross-check)
  - controls_v3_unified.json (Dog control cross-check + sha12)
  - fastrelax_control_matrix_2026-12-21/work/ctl_dog__POST__A_clamped_v3__s101/input.pdb

Outputs (in canonical FOR-PI orders dir on `work`):
  Blinded (safe for vendor / wet-lab handoff):
    1. round1_blinded_20genes_AA_2026-12-23.xlsx  (single sheet: Order_AA_Blinded)
    2. round1_blinded_20genes_AA_2026-12-23.tsv
    3. round1_blinded_20genes_AA_2026-12-23.fasta (strict headers: >PT01_Catcher, ...)
  PI-only unblinding keys:
    4. PI_ONLY_unblinding_key_2026-12-23.tsv
    5. PI_ONLY_unblinding_key_2026-12-23.json

Runs strict automated verification on all generated files (including unzipping
every XML member inside the `.xlsx` archive) and fails closed on any discrepancy
or blinding leak.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import random
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

SHUFFLE_SEED = 20261223
DATE_STAMP = "2026-12-23"

DEFAULT_PI_SELECTED = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/pi_selected_finalists_2026-12-23.json"
)
DEFAULT_ORDER_READY = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/order_ready_candidates_v311.json"
)
DEFAULT_MASTER = Path(
    "<DATA_ROOT>/peptide_tag/runs/finalists_v311/morning_finalists_master_2026-12-23.json"
)
DEFAULT_CONTROLS = Path(
    "<DATA_ROOT>/peptide_tag/scripts/controls_v3/controls_v3_unified.json"
)
DEFAULT_DOG_PDB = Path(
    "<DATA_ROOT>/peptide_tag/runs/fastrelax_control_matrix_2026-12-21/work/"
    "ctl_dog__POST__A_clamped_v3__s101/input.pdb"
)
DEFAULT_OUT_DIR = Path(
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/orders"
)

EXPECTED_PASS9_SHORT_NAMES = frozenset(
    {
        "12_L104_51_8",
        "08_L104_283_18",
        "12_L104_231_w12a_3",
        "03_L104_195_12",
        "13_L104_110_w12a_6",
        "06_L104_61_15",
        "07_L108_428_5",
        "11_L108_367_w12a_8",
        "14_L102_13_w12a_1",
    }
)
EXCLUDED_SHORT_NAMES = frozenset({"11_L104_65_w12a_2", "16_L104_196_w12a_8"})

CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

# IUPAC average residue masses (Da), matching Bio.SeqUtils.ProtParam.
AVG_AA_MASS = {
    "A": 71.0788,
    "R": 156.1875,
    "N": 114.1038,
    "D": 115.0886,
    "C": 103.1388,
    "Q": 128.1307,
    "E": 129.1155,
    "G": 57.0519,
    "H": 137.1411,
    "I": 113.1594,
    "L": 113.1594,
    "K": 128.1741,
    "M": 131.1926,
    "F": 147.1766,
    "P": 97.1167,
    "S": 87.0782,
    "T": 101.1051,
    "W": 186.2132,
    "Y": 163.1760,
    "V": 99.1326,
}
WATER_MASS = 18.01528

# Bjellqvist / ExPASy pKa values (matches Bio.SeqUtils.ProtParam.IsoelectricPoint).
PKA_POS = {"K": 10.0, "R": 12.0, "H": 5.98}
PKA_NEG = {"D": 4.05, "E": 4.45, "C": 9.0, "Y": 10.0}
NTERM_PKA_BY_RES = {
    "A": 7.59,
    "M": 7.00,
    "S": 6.93,
    "P": 8.36,
    "T": 6.82,
    "V": 7.44,
    "E": 7.70,
}
CTERM_PKA_BY_RES = {
    "D": 4.55,
    "E": 4.75,
}
DEFAULT_NTERM_PKA = 7.50
DEFAULT_CTERM_PKA = 3.55

AA3_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    # Amber/protonation aliases present in FastRelax/OpenMM PDBs
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
    "GLH": "E",
    "ASH": "D",
    "LYN": "K",
    "CYX": "C",
}

FORBIDDEN_LEAK_TOKENS = (
    "dog",
    "spy",
    "ctrl",
    "control",
    "dll4",
    "c3",
    "his6",
    "hhhhhh",
    "w12",
    "l104",
    "l108",
    "l102",
    "bb_",
    "pka",
    "logit",
    "de_novo",
    "denovo",
    "finalist",
    "clean",
    "cleft",
)

NGLYC_RE = re.compile(r"(?=(N[^P][ST]))")
FURIN_RE = re.compile(r"(?=(R.[RK]R))")

BLINDED_COLUMNS = [
    "Gene_ID",
    "Pair_ID",
    "Component",
    "Length_AA",
    "MW_kDa",
    "pI",
    "AA_Sequence",
]


def sha256_hex(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha12_hex(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()[:12]


def compute_mw_kda(seq: str) -> float:
    s = seq.strip().upper()
    if not s:
        raise ValueError("Empty sequence for MW computation")
    total_da = WATER_MASS + sum(AVG_AA_MASS[aa] for aa in s)
    return round(total_da / 1000.0, 2)


def compute_net_charge(seq: str, ph: float) -> float:
    s = seq.strip().upper()
    nterm_pka = NTERM_PKA_BY_RES.get(s[0], DEFAULT_NTERM_PKA)
    cterm_pka = CTERM_PKA_BY_RES.get(s[-1], DEFAULT_CTERM_PKA)
    q = 1.0 / (1.0 + 10.0 ** (ph - nterm_pka))
    q -= 1.0 / (1.0 + 10.0 ** (cterm_pka - ph))
    for aa in s:
        if aa in PKA_POS:
            q += 1.0 / (1.0 + 10.0 ** (ph - PKA_POS[aa]))
        elif aa in PKA_NEG:
            q -= 1.0 / (1.0 + 10.0 ** (PKA_NEG[aa] - ph))
    return q


def compute_pi(seq: str) -> float:
    lo, hi = 0.0, 14.0
    for _ in range(64):
        mid = 0.5 * (lo + hi)
        if compute_net_charge(seq, mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return round(0.5 * (lo + hi), 2)


def sequence_hygiene(seq: str) -> dict[str, Any]:
    s = seq.strip().upper()
    non_canonical = sorted(set(s) - CANONICAL_AA)
    nglyc_hits = [
        {"pos_1idx": m.start() + 1, "motif": m.group(1)}
        for m in NGLYC_RE.finditer(s)
    ]
    furin_hits = [
        {"pos_1idx": m.start() + 1, "motif": m.group(1)}
        for m in FURIN_RE.finditer(s)
    ]
    return {
        "length": len(s),
        "cys_count": s.count("C"),
        "nglyc_count": len(nglyc_hits),
        "nglyc_hits": nglyc_hits,
        "furin_count": len(furin_hits),
        "furin_hits": furin_hits,
        "non_canonical_count": len(non_canonical),
        "non_canonical": non_canonical,
    }


def extract_pdb_chains(pdb_path: Path) -> dict[str, str]:
    if not pdb_path.is_file():
        raise FileNotFoundError(f"PDB not found: {pdb_path}")
    chains: dict[str, list[str]] = {}
    seen: set[tuple[str, str]] = set()
    for line in pdb_path.read_text(encoding="utf-8").splitlines():
        if not line.startswith("ATOM  "):
            continue
        ch = line[21]
        resseq = line[22:27]
        resn = line[17:20].strip()
        key = (ch, resseq)
        if key in seen:
            continue
        seen.add(key)
        if resn not in AA3_TO_1:
            raise ValueError(f"Unknown residue name {resn!r} in {pdb_path}")
        chains.setdefault(ch, []).append(AA3_TO_1[resn])
    return {ch: "".join(seq) for ch, seq in chains.items()}


def load_and_verify_inputs(
    pi_selected_path: Path,
    order_ready_path: Path,
    master_path: Path,
    controls_path: Path,
    dog_pdb_path: Path,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    for p in (pi_selected_path, order_ready_path, master_path, controls_path, dog_pdb_path):
        if not p.is_file():
            raise FileNotFoundError(f"Required input missing: {p}")

    pi_sel = json.loads(pi_selected_path.read_text(encoding="utf-8"))
    ord_ready = json.loads(order_ready_path.read_text(encoding="utf-8"))
    master = json.loads(master_path.read_text(encoding="utf-8"))
    controls = json.loads(controls_path.read_text(encoding="utf-8"))

    # --- 1. De novo 9 PASS_3REP pairs ---
    ord_by_name = {c["name"]: c for c in ord_ready["candidates"]}
    pass9 = [
        item
        for item in pi_sel["selected_finalists"]
        if item.get("b1_3rep_verdict") == "PASS_3REP"
    ]
    if len(pass9) != 9:
        raise RuntimeError(f"Expected exactly 9 PASS_3REP finalists, found {len(pass9)}")

    got_names = {item["short_name"] for item in pass9}
    if got_names != EXPECTED_PASS9_SHORT_NAMES:
        raise RuntimeError(
            f"PASS_3REP set mismatch.\nExpected: {sorted(EXPECTED_PASS9_SHORT_NAMES)}\n"
            f"Got:      {sorted(got_names)}"
        )
    if got_names & EXCLUDED_SHORT_NAMES:
        raise RuntimeError(f"Excluded candidates leaked into selection: {got_names & EXCLUDED_SHORT_NAMES}")

    pairs: list[dict[str, Any]] = []
    for item in sorted(pass9, key=lambda x: int(x["rank"])):
        cid = item["cid"]
        if cid not in ord_by_name:
            raise RuntimeError(f"cid {cid} missing from order_ready_candidates_v311.json")
        oc = ord_by_name[cid]
        c_aa = item["catcher_aa_bare"].strip().upper()
        t_aa = item["tag_aa_bare"].strip().upper()
        if c_aa != oc["catcher_aa"].strip().upper():
            raise RuntimeError(f"Catcher AA mismatch vs order_ready for {cid}")
        if t_aa != oc["tag_aa"].strip().upper():
            raise RuntimeError(f"Tag AA mismatch vs order_ready for {cid}")
        c_hyg = sequence_hygiene(c_aa)
        t_hyg = sequence_hygiene(t_aa)
        for label, hyg in (("catcher", c_hyg), ("tag", t_hyg)):
            if (
                hyg["cys_count"] != 0
                or hyg["nglyc_count"] != 0
                or hyg["furin_count"] != 0
                or hyg["non_canonical_count"] != 0
            ):
                raise RuntimeError(f"De novo hygiene failure on {item['short_name']} {label}: {hyg}")
        pairs.append(
            {
                "is_control": False,
                "rank": int(item["rank"]),
                "cid": cid,
                "short_name": item["short_name"],
                "bb_cluster": item.get("backbone_group"),
                "fold_class": item.get("fold_class"),
                "chemistry": item.get("chemistry"),
                "stage2_logit": item.get("stage2_logit"),
                "b1_3rep_mean": item.get("b1_p_dnz_mean3"),
                "b1_reps_p_dnz": item.get("b1_reps_p_dnz_3rep"),
                "qc_flags": list(item.get("qc_warnings") or []),
                "catcher_aa": c_aa,
                "tag_aa": t_aa,
                "catcher_hygiene": c_hyg,
                "tag_hygiene": t_hyg,
                "pi_ref_catcher": item.get("pI"),
                "source_parity": {
                    "pi_selected_vs_order_ready_catcher": True,
                    "pi_selected_vs_order_ready_tag": True,
                },
            }
        )

    # --- 2. Canonical DogTag / DogCatcher control pair ---
    dog_master = [c for c in master["commercial_controls"] if c.get("cid") == "ctl_dog"]
    if len(dog_master) != 1:
        raise RuntimeError(f"Expected 1 ctl_dog in master JSON, found {len(dog_master)}")
    dm = dog_master[0]

    dog_ctl = [c for c in controls if c.get("control_id") == "ctl_dog"]
    if len(dog_ctl) != 1:
        raise RuntimeError(f"Expected 1 ctl_dog in controls_v3_unified.json, found {len(dog_ctl)}")
    dc = dog_ctl[0]

    pdb_chains = extract_pdb_chains(dog_pdb_path)
    if set(pdb_chains.keys()) != {"A", "B"}:
        raise RuntimeError(f"Expected chains A,B in {dog_pdb_path}, found {sorted(pdb_chains.keys())}")

    dog_c_sources = {
        "morning_finalists_master": dm["catcher_aa"].strip().upper(),
        "controls_v3_unified": dc["catcher_seq"].strip().upper(),
        "fastrelax_ctl_dog_pdb_A": pdb_chains["A"].strip().upper(),
    }
    dog_t_sources = {
        "morning_finalists_master": dm["tag_aa"].strip().upper(),
        "controls_v3_unified": dc["tag_seq"].strip().upper(),
        "fastrelax_ctl_dog_pdb_B": pdb_chains["B"].strip().upper(),
    }
    if len(set(dog_c_sources.values())) != 1:
        raise RuntimeError(f"DogCatcher mismatch across sources: {dog_c_sources}")
    if len(set(dog_t_sources.values())) != 1:
        raise RuntimeError(f"DogTag mismatch across sources: {dog_t_sources}")

    dog_c_aa = dog_c_sources["controls_v3_unified"]
    dog_t_aa = dog_t_sources["controls_v3_unified"]
    c_sha12 = sha12_hex(dog_c_aa)
    t_sha12 = sha12_hex(dog_t_aa)
    if dc.get("catcher_sha12") and dc["catcher_sha12"] != c_sha12:
        raise RuntimeError(
            f"DogCatcher sha12 mismatch: expected {dc['catcher_sha12']}, got {c_sha12}"
        )
    if dc.get("tag_sha12") and dc["tag_sha12"] != t_sha12:
        raise RuntimeError(
            f"DogTag sha12 mismatch: expected {dc['tag_sha12']}, got {t_sha12}"
        )

    dog_c_hyg = sequence_hygiene(dog_c_aa)
    dog_t_hyg = sequence_hygiene(dog_t_aa)
    if dog_c_hyg["non_canonical_count"] != 0 or dog_t_hyg["non_canonical_count"] != 0:
        raise RuntimeError(f"Non-canonical AA in Dog control: {dog_c_hyg}, {dog_t_hyg}")

    pairs.append(
        {
            "is_control": True,
            "rank": None,
            "cid": "ctl_dog",
            "short_name": "Dog",
            "bb_cluster": dm.get("backbone_group", "CTL_DOG"),
            "fold_class": dm.get("fold_class", "ig_rrga_d4"),
            "chemistry": dm.get("chemistry", "KN"),
            "stage2_logit": dm.get("stage2_logit"),
            "b1_3rep_mean": dm.get("b1_p_dnz_mean"),
            "b1_reps_p_dnz": list(dm.get("b1_reps_p_dnz") or []),
            "qc_flags": list(dm.get("qc_warnings") or []),
            "catcher_aa": dog_c_aa,
            "tag_aa": dog_t_aa,
            "catcher_hygiene": dog_c_hyg,
            "tag_hygiene": dog_t_hyg,
            "pi_ref_catcher": dm.get("pI"),
            "source_parity": {
                "master_vs_controls_vs_pdb_catcher": True,
                "master_vs_controls_vs_pdb_tag": True,
                "catcher_sha12": c_sha12,
                "tag_sha12": t_sha12,
                "catcher_source": dc.get("catcher_source"),
                "tag_source": dc.get("tag_source"),
            },
        }
    )

    if len(pairs) != 10:
        raise RuntimeError(f"Expected 10 total pairs, got {len(pairs)}")

    meta = {
        "gates_version": pi_sel.get("gates_version"),
        "gates_sha256": pi_sel.get("gates_sha256"),
        "pi_selected_path": str(pi_selected_path),
        "order_ready_path": str(order_ready_path),
        "master_path": str(master_path),
        "controls_path": str(controls_path),
        "dog_pdb_path": str(dog_pdb_path),
        "b1_3rep_rule_v311": pi_sel.get("b1_3rep_rule_v311"),
        "b1_3rep_finalized_utc": pi_sel.get("b1_3rep_finalized_utc"),
        "order_ready_updated_utc": ord_ready.get("updated_utc"),
        "shuffle_seed": SHUFFLE_SEED,
    }
    return pairs, meta


def write_blinded_tsv(rows: list[dict[str, Any]], path: Path) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=BLINDED_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for r in rows:
            out = {k: r[k] for k in BLINDED_COLUMNS}
            out["MW_kDa"] = f"{r['MW_kDa']:.2f}"
            out["pI"] = f"{r['pI']:.2f}"
            w.writerow(out)


def write_blinded_fasta(rows: list[dict[str, Any]], path: Path) -> None:
    lines: list[str] = []
    for r in rows:
        lines.append(f">{r['Gene_ID']}")
        lines.append(r["AA_Sequence"])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_blinded_xlsx(rows: list[dict[str, Any]], path: Path) -> None:
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = "Order_AA_Blinded"

    # Scrub all metadata/document properties so zero hints exist inside XML.
    neutral_dt = datetime(2026, 12, 23, 0, 0, 0)
    wb.properties.creator = ""
    wb.properties.lastModifiedBy = ""
    wb.properties.title = ""
    wb.properties.subject = ""
    wb.properties.description = ""
    wb.properties.keywords = ""
    wb.properties.category = ""
    wb.properties.company = ""
    wb.properties.manager = ""
    wb.properties.created = neutral_dt
    wb.properties.modified = neutral_dt

    header_fill = PatternFill(start_color="1F4E78", end_color="1F4E78", fill_type="solid")
    header_font = Font(name="Calibri", size=11, bold=True, color="FFFFFF")
    body_font = Font(name="Calibri", size=10, color="111111")
    seq_font = Font(name="Courier New", size=9.5, color="111111")
    alt_pair_fill = PatternFill(start_color="F4F7FA", end_color="F4F7FA", fill_type="solid")
    white_fill = PatternFill(start_color="FFFFFF", end_color="FFFFFF", fill_type="solid")
    thin = Side(style="thin", color="D0D7DE")
    med_bottom = Side(style="medium", color="1F4E78")
    pair_sep = Side(style="thin", color="8C959F")

    ws.append(BLINDED_COLUMNS)
    for col_idx in range(1, len(BLINDED_COLUMNS) + 1):
        cell = ws.cell(row=1, column=col_idx)
        cell.fill = header_fill
        cell.font = header_font
        cell.alignment = Alignment(horizontal="center", vertical="center")
        cell.border = Border(top=thin, left=thin, right=thin, bottom=med_bottom)
    ws.row_dimensions[1].height = 24

    for i, r in enumerate(rows):
        excel_row = i + 2
        pair_num = int(r["Pair_ID"][2:])
        fill = alt_pair_fill if pair_num % 2 == 0 else white_fill
        bottom_side = pair_sep if r["Component"] == "Tag" else thin
        for col_idx, col_name in enumerate(BLINDED_COLUMNS, start=1):
            val = r[col_name]
            cell = ws.cell(row=excel_row, column=col_idx, value=val)
            cell.fill = fill
            cell.border = Border(top=thin, left=thin, right=thin, bottom=bottom_side)
            if col_name == "AA_Sequence":
                cell.font = seq_font
                cell.alignment = Alignment(horizontal="left", vertical="center")
            elif col_name in ("Length_AA",):
                cell.font = body_font
                cell.number_format = "0"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            elif col_name in ("MW_kDa", "pI"):
                cell.font = body_font
                cell.number_format = "0.00"
                cell.alignment = Alignment(horizontal="right", vertical="center")
            else:
                cell.font = body_font
                cell.alignment = Alignment(horizontal="center", vertical="center")
        ws.row_dimensions[excel_row].height = 19

    col_widths = {
        "Gene_ID": 16,
        "Pair_ID": 10,
        "Component": 13,
        "Length_AA": 12,
        "MW_kDa": 10,
        "pI": 8,
        "AA_Sequence": 118,
    }
    for col_idx, col_name in enumerate(BLINDED_COLUMNS, start=1):
        ws.column_dimensions[get_column_letter(col_idx)].width = col_widths[col_name]

    ws.freeze_panes = "A2"
    ws.auto_filter.ref = f"A1:{get_column_letter(len(BLINDED_COLUMNS))}{len(rows) + 1}"
    ws.sheet_view.showGridLines = True
    ws.page_setup.orientation = ws.ORIENTATION_LANDSCAPE
    ws.page_setup.fitToWidth = 1
    ws.page_setup.fitToHeight = 1

    wb.save(path)


def verify_blinded_outputs(
    xlsx_path: Path,
    tsv_path: Path,
    fasta_path: Path,
    expected_rows: list[dict[str, Any]],
) -> dict[str, Any]:
    # --- Check TSV ---
    with tsv_path.open("r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if reader.fieldnames != BLINDED_COLUMNS:
            raise AssertionError(f"TSV columns mismatch: {reader.fieldnames}")
        tsv_rows = list(reader)
    if len(tsv_rows) != 20:
        raise AssertionError(f"TSV row count != 20: {len(tsv_rows)}")

    # --- Check FASTA ---
    fasta_lines = [ln.strip() for ln in fasta_path.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if len(fasta_lines) != 40:
        raise AssertionError(f"FASTA expected 40 lines (20 records), got {len(fasta_lines)}")
    fasta_records: list[tuple[str, str]] = []
    for i in range(0, 40, 2):
        hdr, seq = fasta_lines[i], fasta_lines[i + 1]
        if not hdr.startswith(">") or " " in hdr or "\t" in hdr:
            raise AssertionError(f"FASTA header not strictly neutral: {hdr!r}")
        fasta_records.append((hdr[1:], seq))

    # --- Check XLSX ---
    wb = openpyxl.load_workbook(xlsx_path, data_only=True)
    if wb.sheetnames != ["Order_AA_Blinded"]:
        raise AssertionError(f"Unexpected XLSX sheets: {wb.sheetnames}")
    ws = wb["Order_AA_Blinded"]
    if ws.max_row != 21 or ws.max_column != len(BLINDED_COLUMNS):
        raise AssertionError(f"Unexpected XLSX dims: {ws.max_row}x{ws.max_column}")
    xlsx_header = [ws.cell(row=1, column=c).value for c in range(1, len(BLINDED_COLUMNS) + 1)]
    if xlsx_header != BLINDED_COLUMNS:
        raise AssertionError(f"XLSX header mismatch: {xlsx_header}")
    xlsx_rows = [
        {
            BLINDED_COLUMNS[c - 1]: ws.cell(row=r, column=c).value
            for c in range(1, len(BLINDED_COLUMNS) + 1)
        }
        for r in range(2, 22)
    ]

    # --- Exact cross-file parity ---
    seen_seqs: set[str] = set()
    seen_pairs: set[str] = set()
    n_catchers = 0
    n_tags = 0
    for idx, exp in enumerate(expected_rows):
        tr = tsv_rows[idx]
        fr_id, fr_seq = fasta_records[idx]
        xr = xlsx_rows[idx]
        assert tr["Gene_ID"] == exp["Gene_ID"] == fr_id == xr["Gene_ID"]
        assert tr["Pair_ID"] == exp["Pair_ID"] == xr["Pair_ID"]
        assert tr["Component"] == exp["Component"] == xr["Component"]
        assert tr["AA_Sequence"] == exp["AA_Sequence"] == fr_seq == xr["AA_Sequence"]
        assert int(tr["Length_AA"]) == exp["Length_AA"] == int(xr["Length_AA"]) == len(exp["AA_Sequence"])
        assert abs(float(tr["MW_kDa"]) - exp["MW_kDa"]) < 1e-9
        assert abs(float(xr["MW_kDa"]) - exp["MW_kDa"]) < 1e-9
        assert abs(float(tr["pI"]) - exp["pI"]) < 1e-9
        assert abs(float(xr["pI"]) - exp["pI"]) < 1e-9
        seen_seqs.add(exp["AA_Sequence"])
        seen_pairs.add(exp["Pair_ID"])
        if exp["Component"] == "Catcher":
            n_catchers += 1
        elif exp["Component"] == "Tag":
            n_tags += 1
        else:
            raise AssertionError(f"Unexpected Component: {exp['Component']}")

    assert len(seen_seqs) == 20, f"Expected 20 unique sequences, got {len(seen_seqs)}"
    assert len(seen_pairs) == 10, f"Expected 10 distinct pairs, got {len(seen_pairs)}"
    assert n_catchers == 10 and n_tags == 10

    # --- Strict blinding leak scan across TSV, FASTA, and ALL XML members in XLSX ---
    # Keep raw hits ZERO for every real token in all headers, metadata, IDs, cell
    # values, and XML files. Separately classify ONLY provably benign hits:
    #   (a) tripeptide S-P-Y inside a verified canonical AA sequence string,
    #   (b) OOXML cell coordinate attribute r="C3" in sheet XML,
    #   (c) OOXML Unicode hex entity &#x30C3; inside default theme1.xml font table.
    raw_hits_total = 0
    leak_hits: list[dict[str, str]] = []
    benign_classified_hits: list[dict[str, str]] = []

    aa_seq_set = {exp["AA_Sequence"] for exp in expected_rows}

    def _is_benign_hit(source_name: str, tok: str, content: str, pos: int) -> str | None:
        if tok == "c3" and source_name.endswith("xl/worksheets/sheet1.xml"):
            ctx = content[max(0, pos - 4) : min(len(content), pos + 4)]
            if re.search(r'r="C3"', ctx, flags=re.IGNORECASE):
                return "ooxml_cell_coord_C3"
        if tok == "c3" and source_name.endswith("xl/theme/theme1.xml"):
            ctx = content[max(0, pos - 6) : min(len(content), pos + 4)]
            if "&#x30c3;" in ctx.lower():
                return "ooxml_theme_unicode_30C3"
        if tok == "spy":
            # Only benign if the exact match sits inside one of the 20 verified AA sequences
            for seq in aa_seq_set:
                if tok in seq.lower():
                    seq_pos = content.find(seq)
                    while seq_pos != -1:
                        if seq_pos <= pos < seq_pos + len(seq):
                            return "aa_tripeptide_SPY_in_sequence"
                        seq_pos = content.find(seq, seq_pos + 1)
        return None

    targets: list[tuple[str, str]] = [
        (tsv_path.name, tsv_path.read_text(encoding="utf-8")),
        (fasta_path.name, fasta_path.read_text(encoding="utf-8")),
    ]
    xlsx_xml_members: list[str] = []
    xlsx_docprops: dict[str, str] = {}
    with zipfile.ZipFile(xlsx_path, "r") as zf:
        for member in sorted(zf.namelist()):
            if member.endswith(".xml") or member.endswith(".rels"):
                xlsx_xml_members.append(member)
                raw = zf.read(member).decode("utf-8", errors="replace")
                targets.append((f"{xlsx_path.name}:{member}", raw))
                if member.startswith("docProps/"):
                    xlsx_docprops[member] = raw

    for source_name, content in targets:
        low = content.lower()
        for tok in FORBIDDEN_LEAK_TOKENS:
            start = 0
            while True:
                pos = low.find(tok, start)
                if pos == -1:
                    break
                raw_hits_total += 1
                snippet = content[max(0, pos - 20) : min(len(content), pos + len(tok) + 20)]
                reason = _is_benign_hit(source_name, tok, content, pos)
                entry = {"source": source_name, "token": tok, "snippet": snippet}
                if reason is not None:
                    entry["classification"] = reason
                    benign_classified_hits.append(entry)
                else:
                    leak_hits.append(entry)
                start = pos + 1

    if leak_hits:
        raise AssertionError(f"BLINDING LEAK DETECTED ({len(leak_hits)} hits): {leak_hits}")

    return {
        "n_rows": len(expected_rows),
        "n_catchers": n_catchers,
        "n_tags": n_tags,
        "n_unique_aa_seqs": len(seen_seqs),
        "n_distinct_pairs": len(seen_pairs),
        "xlsx_sheets": wb.sheetnames,
        "xlsx_xml_members_scanned": xlsx_xml_members,
        "xlsx_docprops_core_xml": xlsx_docprops.get("docProps/core.xml", ""),
        "leak_tokens_checked": list(FORBIDDEN_LEAK_TOKENS),
        "raw_substring_hits_total": raw_hits_total,
        "leak_hits": len(leak_hits),
        "benign_classified_hits": benign_classified_hits,
        "cross_file_parity_ok": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pi-selected", type=Path, default=DEFAULT_PI_SELECTED)
    parser.add_argument("--order-ready", type=Path, default=DEFAULT_ORDER_READY)
    parser.add_argument("--master", type=Path, default=DEFAULT_MASTER)
    parser.add_argument("--controls", type=Path, default=DEFAULT_CONTROLS)
    parser.add_argument("--dog-pdb", type=Path, default=DEFAULT_DOG_PDB)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args()

    pairs, meta = load_and_verify_inputs(
        pi_selected_path=args.pi_selected,
        order_ready_path=args.order_ready,
        master_path=args.master,
        controls_path=args.controls,
        dog_pdb_path=args.dog_pdb,
    )

    rng = random.Random(SHUFFLE_SEED)
    shuffled = list(pairs)
    rng.shuffle(shuffled)

    dog_positions = [i for i, p in enumerate(shuffled) if p["is_control"]]
    if len(dog_positions) != 1:
        raise RuntimeError(f"Expected 1 control pair, got positions {dog_positions}")
    dog_idx = dog_positions[0]
    if not (1 <= dog_idx <= 8):
        raise RuntimeError(
            f"Control landed at edge index {dog_idx} (PT{dog_idx + 1:02d}); must be PT02..PT09!"
        )

    blinded_rows: list[dict[str, Any]] = []
    key_rows: list[dict[str, Any]] = []
    hygiene_summary: dict[str, Any] = {
        "denovo_18_seqs": {"cys_total": 0, "nglyc_total": 0, "furin_total": 0, "non_canonical_total": 0},
        "control_2_seqs": {},
    }

    for idx, p in enumerate(shuffled):
        pair_id = f"PT{idx + 1:02d}"
        c_aa = p["catcher_aa"]
        t_aa = p["tag_aa"]
        c_mw = compute_mw_kda(c_aa)
        c_pi = compute_pi(c_aa)
        t_mw = compute_mw_kda(t_aa)
        t_pi = compute_pi(t_aa)

        blinded_rows.append(
            {
                "Gene_ID": f"{pair_id}_Catcher",
                "Pair_ID": pair_id,
                "Component": "Catcher",
                "Length_AA": len(c_aa),
                "MW_kDa": c_mw,
                "pI": c_pi,
                "AA_Sequence": c_aa,
            }
        )
        blinded_rows.append(
            {
                "Gene_ID": f"{pair_id}_Tag",
                "Pair_ID": pair_id,
                "Component": "Tag",
                "Length_AA": len(t_aa),
                "MW_kDa": t_mw,
                "pI": t_pi,
                "AA_Sequence": t_aa,
            }
        )

        if p["is_control"]:
            hygiene_summary["control_2_seqs"] = {
                "catcher": p["catcher_hygiene"],
                "tag": p["tag_hygiene"],
            }
        else:
            for hyg in (p["catcher_hygiene"], p["tag_hygiene"]):
                hygiene_summary["denovo_18_seqs"]["cys_total"] += hyg["cys_count"]
                hygiene_summary["denovo_18_seqs"]["nglyc_total"] += hyg["nglyc_count"]
                hygiene_summary["denovo_18_seqs"]["furin_total"] += hyg["furin_count"]
                hygiene_summary["denovo_18_seqs"]["non_canonical_total"] += hyg["non_canonical_count"]

        c_sha = sha256_hex(c_aa)
        t_sha = sha256_hex(t_aa)
        pair_sha = sha256_hex(f"{c_aa}|{t_aa}")

        key_rows.append(
            {
                "pair_id": pair_id,
                "is_control": p["is_control"],
                "cid": p["cid"],
                "short_name": p["short_name"],
                "rank": p["rank"],
                "bb_cluster": p["bb_cluster"],
                "fold_class": p["fold_class"],
                "chemistry": p["chemistry"],
                "stage2_logit": p["stage2_logit"],
                "b1_3rep_mean": p["b1_3rep_mean"],
                "b1_reps_p_dnz": p["b1_reps_p_dnz"],
                "qc_flags": p["qc_flags"],
                "catcher_len": len(c_aa),
                "catcher_mw_kda": c_mw,
                "catcher_pi": c_pi,
                "catcher_pi_ref": p["pi_ref_catcher"],
                "catcher_aa": c_aa,
                "catcher_sha256": c_sha,
                "catcher_hygiene": p["catcher_hygiene"],
                "tag_len": len(t_aa),
                "tag_mw_kda": t_mw,
                "tag_pi": t_pi,
                "tag_aa": t_aa,
                "tag_sha256": t_sha,
                "tag_hygiene": p["tag_hygiene"],
                "sha256": pair_sha,
                "source_parity": p["source_parity"],
            }
        )

    args.out_dir.mkdir(parents=True, exist_ok=True)
    xlsx_path = args.out_dir / f"round1_blinded_20genes_AA_{DATE_STAMP}.xlsx"
    tsv_path = args.out_dir / f"round1_blinded_20genes_AA_{DATE_STAMP}.tsv"
    fasta_path = args.out_dir / f"round1_blinded_20genes_AA_{DATE_STAMP}.fasta"
    key_tsv_path = args.out_dir / f"PI_ONLY_unblinding_key_{DATE_STAMP}.tsv"
    key_json_path = args.out_dir / f"PI_ONLY_unblinding_key_{DATE_STAMP}.json"

    write_blinded_tsv(blinded_rows, tsv_path)
    write_blinded_fasta(blinded_rows, fasta_path)
    write_blinded_xlsx(blinded_rows, xlsx_path)

    # Run full automated self-checks on all 3 blinded deliverables
    checks = verify_blinded_outputs(xlsx_path, tsv_path, fasta_path, blinded_rows)
    checks["hygiene"] = hygiene_summary
    checks["control_pair_id"] = f"PT{dog_idx + 1:02d}"
    checks["control_in_middle_PT02_to_PT09"] = True
    checks["de_novo_18_vs_order_ready_parity"] = True
    checks["dog_2_vs_master_controls_pdb_parity"] = True
    checks["excluded_short_names_absent"] = sorted(EXCLUDED_SHORT_NAMES)

    # Write PI-only unblinding TSV
    key_cols = [
        "pair_id",
        "is_control",
        "cid",
        "short_name",
        "rank",
        "bb_cluster",
        "fold_class",
        "chemistry",
        "stage2_logit",
        "b1_3rep_mean",
        "b1_reps_p_dnz",
        "qc_flags",
        "catcher_len",
        "catcher_mw_kda",
        "catcher_pi",
        "catcher_cys",
        "catcher_nglyc",
        "catcher_furin",
        "tag_len",
        "tag_mw_kda",
        "tag_pi",
        "tag_cys",
        "tag_nglyc",
        "tag_furin",
        "catcher_aa",
        "tag_aa",
        "catcher_sha256",
        "tag_sha256",
        "sha256",
    ]
    with key_tsv_path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=key_cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for kr in key_rows:
            w.writerow(
                {
                    "pair_id": kr["pair_id"],
                    "is_control": kr["is_control"],
                    "cid": kr["cid"],
                    "short_name": kr["short_name"],
                    "rank": "" if kr["rank"] is None else kr["rank"],
                    "bb_cluster": kr["bb_cluster"],
                    "fold_class": kr["fold_class"],
                    "chemistry": kr["chemistry"],
                    "stage2_logit": "" if kr["stage2_logit"] is None else kr["stage2_logit"],
                    "b1_3rep_mean": "" if kr["b1_3rep_mean"] is None else kr["b1_3rep_mean"],
                    "b1_reps_p_dnz": json.dumps(kr["b1_reps_p_dnz"]),
                    "qc_flags": ";".join(kr["qc_flags"]),
                    "catcher_len": kr["catcher_len"],
                    "catcher_mw_kda": kr["catcher_mw_kda"],
                    "catcher_pi": kr["catcher_pi"],
                    "catcher_cys": kr["catcher_hygiene"]["cys_count"],
                    "catcher_nglyc": kr["catcher_hygiene"]["nglyc_count"],
                    "catcher_furin": kr["catcher_hygiene"]["furin_count"],
                    "tag_len": kr["tag_len"],
                    "tag_mw_kda": kr["tag_mw_kda"],
                    "tag_pi": kr["tag_pi"],
                    "tag_cys": kr["tag_hygiene"]["cys_count"],
                    "tag_nglyc": kr["tag_hygiene"]["nglyc_count"],
                    "tag_furin": kr["tag_hygiene"]["furin_count"],
                    "catcher_aa": kr["catcher_aa"],
                    "tag_aa": kr["tag_aa"],
                    "catcher_sha256": kr["catcher_sha256"],
                    "tag_sha256": kr["tag_sha256"],
                    "sha256": kr["sha256"],
                }
            )

    key_json = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "warning": "PI_ONLY_UNBLINDING_KEY — DO NOT SHARE WITH WET-LAB OR SYNTHESIS VENDOR",
        "meta": meta,
        "files": {
            "blinded_xlsx": str(xlsx_path),
            "blinded_tsv": str(tsv_path),
            "blinded_fasta": str(fasta_path),
            "pi_only_key_tsv": str(key_tsv_path),
            "pi_only_key_json": str(key_json_path),
        },
        "checks": checks,
        "pairs": key_rows,
    }
    key_json_path.write_text(json.dumps(key_json, indent=2) + "\n", encoding="utf-8")

    # Print structured summary for caller
    print("=== BUILD & VERIFICATION PASSED ===")
    print(f"Control placed at: {checks['control_pair_id']} (strictly in PT02..PT09)")
    print(f"Outputs in: {args.out_dir}")
    for p in (xlsx_path, tsv_path, fasta_path, key_tsv_path, key_json_path):
        print(f"  {p} ({p.stat().st_size} bytes)")
    print(json.dumps(checks, indent=2))
    print("\n=== PI_ONLY UNBLINDING TABLE ===")
    for kr in key_rows:
        tag = "CONTROL" if kr["is_control"] else f"#{kr['rank']:02d}"
        print(
            f"{kr['pair_id']} | {tag:7s} | {kr['short_name']:20s} | {kr['bb_cluster']:7s} | "
            f"{kr['fold_class']:10s} | logit={str(kr['stage2_logit']):6s} | "
            f"b1={str(kr['b1_3rep_mean']):6s} | len=({kr['catcher_len']},{kr['tag_len']}) | "
            f"pI=({kr['catcher_pi']:.2f} vs ref {kr['catcher_pi_ref']}, {kr['tag_pi']:.2f}) | "
            f"qc={kr['qc_flags']}"
        )


if __name__ == "__main__":
    main()
