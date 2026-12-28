#!/usr/bin/env python3
"""Canonical (catcher_aa, tag_aa) sequence deduplication for v3.1.1 finalists.

Design rules (PI directive 2026-12-22):
  - Deduplicate strictly by exact (catcher_aa.strip().upper(), tag_aa.strip().upper()).
  - NEVER delete runs or candidate rows: duplicate entries are retained and annotated
    with `is_aa_duplicate_of: <first_cid>`.
  - NEVER block or filter on `exit_cone` / `exit_cone_deg` — exit cone is strictly
    informational (steric exit clearance is judged from the DLL4-C3 fusion AF3 check).
  - Never match two entries with missing/empty sequences as duplicates of each other.
"""
from __future__ import annotations

import os
import re
from typing import Any, Mapping, Optional, Sequence, Tuple

AA3TO1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "HID": "H",
    "HIE": "H",
    "HIP": "H",
    "HSD": "H",
    "HSE": "H",
    "HSP": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "MSE": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
}


def canonical_aa_pair(catcher_aa: Any, tag_aa: Any) -> Optional[Tuple[str, str]]:
    """Return normalized (CATCHER_AA, TAG_AA) tuple or None if either is empty."""
    c = str(catcher_aa or "").strip().upper()
    t = str(tag_aa or "").strip().upper()
    if not c or not t:
        return None
    return (c, t)


def read_chain_sequences_from_cif(cif_path: str) -> dict[str, str]:
    """Extract per-chain 1-letter AA sequences from _atom_site CA records in an mmCIF."""
    chains: dict[str, dict[int, str]] = {}
    cols: list[str] = []
    in_atom = False
    with open(cif_path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("_atom_site."):
                cols.append(s.split(".", 1)[1].strip())
                in_atom = True
                continue
            if in_atom and (s.startswith("ATOM") or s.startswith("HETATM")):
                parts = s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                atom_name = row.get("label_atom_id") or row.get("auth_atom_id")
                if atom_name != "CA":
                    continue
                ch = row.get("label_asym_id") or row.get("auth_asym_id") or "?"
                seq_raw = row.get("label_seq_id") or row.get("auth_seq_id") or "0"
                digits = re.sub(r"\D+", "", str(seq_raw))
                if not digits:
                    continue
                rn = int(digits)
                comp = (row.get("label_comp_id") or row.get("auth_comp_id") or "UNK").upper()
                aa = AA3TO1.get(comp, "X")
                chains.setdefault(ch, {})[rn] = aa
            elif in_atom and s == "#":
                break
    return {
        ch: "".join(res_aa for _, res_aa in sorted(res_map.items()))
        for ch, res_map in sorted(chains.items())
    }


def extract_aa_pair_from_cif(cif_path: str) -> Optional[Tuple[str, str]]:
    """Return (catcher_aa, tag_aa) from a holo mmCIF (longest chain = catcher, 2nd = tag)."""
    if not cif_path or not os.path.isfile(cif_path):
        return None
    chains = read_chain_sequences_from_cif(cif_path)
    if len(chains) < 2:
        return None
    ordered = sorted(chains.items(), key=lambda kv: (-len(kv[1]), kv[0]))
    return canonical_aa_pair(ordered[0][1], ordered[1][1])


def extract_aa_pair(
    entry: Mapping[str, Any],
    *,
    fallback_entry: Optional[Mapping[str, Any]] = None,
    allow_cif_parse: bool = True,
) -> Optional[Tuple[str, str]]:
    """Resolve canonical (catcher_aa, tag_aa) from an entry, optional manifest row, or CIF."""
    sources = [entry]
    if fallback_entry is not None:
        sources.append(fallback_entry)

    for src in sources:
        c_raw = src.get("catcher_aa") or src.get("cseq")
        t_raw = src.get("tag_aa") or src.get("tseq")
        pair = canonical_aa_pair(c_raw, t_raw)
        if pair is not None:
            return pair

    if allow_cif_parse:
        for src in sources:
            for key in ("work_input_cif", "holo_cif_s101", "holo_model_cif"):
                cif_p = src.get(key)
                if cif_p:
                    pair = extract_aa_pair_from_cif(str(cif_p))
                    if pair is not None:
                        return pair
    return None


def annotate_aa_duplicates(
    candidates: Sequence[Mapping[str, Any]],
    *,
    manifest_by_cid: Optional[Mapping[str, Mapping[str, Any]]] = None,
    manifest_by_name: Optional[Mapping[str, Mapping[str, Any]]] = None,
    allow_cif_parse: bool = True,
) -> dict[str, Any]:
    """Annotate candidates with `is_aa_duplicate_of` in order without dropping any row.

    Note: `exit_cone` / `exit_cone_deg` is deliberately ignored (informational only).
    """
    m_cid = manifest_by_cid or {}
    m_name = manifest_by_name or {}
    first_cid_by_aa: dict[Tuple[str, str], str] = {}
    out_candidates: list[dict[str, Any]] = []
    unique_cids: list[str] = []
    duplicate_map: dict[str, str] = {}
    missing_seq_cids: list[str] = []

    for raw in candidates:
        rec = dict(raw)
        cid = str(rec.get("catcher_id") or "")
        name = str(rec.get("name") or "")
        fb = m_cid.get(cid) or m_name.get(name)
        pair = extract_aa_pair(rec, fallback_entry=fb, allow_cif_parse=allow_cif_parse)

        # Preserve exit_cone strictly as informational metadata (no blocking).
        if pair is None:
            rec["is_aa_duplicate_of"] = None
            rec["aa_dedup_missing_seq"] = True
            missing_seq_cids.append(cid)
            unique_cids.append(cid)
            out_candidates.append(rec)
            continue

        c_aa, t_aa = pair
        rec["catcher_aa"] = c_aa
        rec["tag_aa"] = t_aa
        rec.pop("aa_dedup_missing_seq", None)

        first_cid = first_cid_by_aa.get(pair)
        if first_cid is not None and first_cid != cid:
            rec["is_aa_duplicate_of"] = first_cid
            duplicate_map[cid] = first_cid
        else:
            first_cid_by_aa[pair] = cid
            rec["is_aa_duplicate_of"] = None
            unique_cids.append(cid)
        out_candidates.append(rec)

    return {
        "candidates": out_candidates,
        "n_total": len(out_candidates),
        "n_unique": len(unique_cids),
        "n_duplicates": len(duplicate_map),
        "unique_cids": unique_cids,
        "duplicate_map": duplicate_map,
        "missing_seq_cids": missing_seq_cids,
    }
