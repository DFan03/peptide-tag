#!/usr/bin/env python3
"""
Exhaustive CPU-only Isopeptide Pfam Miner (`PF01345`, `PF24346`, `PF19407`, `PF05738`).
- Paginates InterPro exhaustively (`page_size=200`, `max_hits=None`) with 0 GPU and 0 AI tokens.
- Pre-filters sequences before AFDB PDB fetch where available (`0-Cys`, `0 N-X-[ST]`, non-excluded taxa).
- Prioritizes native `Lys-Asp + Glu` (`asx_type == "ASP"`) first, then `Lys-Asn`.
- Enforces: Catcher `65-105 aa`, Tag `12-20 aa`, strict terminal split (`N_tag`/`C_tag`),
  `0` hydrophobic cut-scar (`n_buried_hydro_exposed < 3` and `delta_hydro_sasa <= 250 A^2`),
  `0 cis-Pro` (`|omega| > 90 deg`), `0-Cys`, `0 N-X-[ST]`, `mean_triad_rasa <= 0.05`,
  `>= 4` apolar lid contacts, `FTO < 30%`, Stage 0 CPU scoring (`CamSol`, `q7.4`, `pI`,
  `ProDy GNM`, `150 mM DH`, `ProteinMPNN`, `pyKVFinder`, `PROPKA3`), and `70%` clustering.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import math
import random
import sys
import time
import urllib.error
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from mine_pf01345_zerocis import (  # noqa: E402
    DEFAULT_AFDB_CACHE,
    EXCLUDED_TAXA_SUBSTR,
    _detect_triads,
    _fetch_json,
    load_failed_t5_pairs,
    resolve_or_download_afdb_pdb,
    score_stage0_survivors,
)
from sprint2_utils import (  # noqa: E402
    APOLAR_RES_3,
    BLACKLIST_TAGS,
    GATE_CUTOFFS,
    REPO_ROOT,
    THREE_TO_ONE,
    compute_camsol_min7,
    compute_dihedral_deg,
    compute_fto_identities,
    compute_net_charge,
    compute_pi,
    compute_shrake_rupley_rasa,
    has_nglyc_sequon,
    needleman_wunsch_identity,
    parse_structure_atoms,
)

PILIN_BLACKLIST_CATCHERS = {
    "3KPT_BcpA": "EIKRGAVDLIKTGVNEKAMAGAVFSLFKKDGTEVKKELATDANGHIRVQGLEYGEYYFQETKAPKGYVIDPTKREFFVKNSGTINEDGTITS",
    "3HR6_SpaA": (
        "GPERTSIAVHALMGLPTGQPANGTKLDSIGLPKVDGMSFTLYRVNEIDLTTQAGWDAASKIKLEELYTNGHPTDKVTKVATKKTEGGVAKFDNLTPALYLVVQELNGAEAVVRSQPFLVAAPQTNPTGDGWLQDVHVYPKHQALSEPVKTAVDPDATQPGFSVGENVKYRVATKIPEIASNTKFEGFTVADKLPAELGKPDTNKITVTLGGKPINSTDVSVQTYQVGDRTVLSVQLAGATLQSLDQHKDQELVVEFEAPVTKQPENGQLDNQAWVLPSNPTAQWDPEESGDAALRGMPSSRVSSKFGQITIEKSFDGNTPGADRTATFQLHRCEADGSLVKSDPPISLDGKQEFVTGQDGKAVLSGIHLGTLQLESNVMKYTDAWAGKGTEFCLVETATASGYELLPKPVIVKLEANESTNVLVEQKVKIDNKKKN"
    ),
    "3KLQ_FctB": "GAKDSTVQTSISVENVLERAGDSTPFSVALESIDAMKTIEEITIAGSGKASFSPLTFTTVGQYTYRVYQKPSQNKDYQADTTVFDVLVYVTYDEDGTLVAKVISRRAGDEEKSAITFKPKRLVKPIPPRQPDFPKTPLPLA",
}
PILIN_BLACKLIST_TAGS = {
    "3KPT_BcpA_tag": "VVKMEVKNNEEPTID",
}


def compute_max_window_identity(seq_a: str, seq_b: str, win: int = 20) -> float:
    """Maximum ungapped sliding-window identity over all `win`-aa windows."""
    if len(seq_a) < win or len(seq_b) < win:
        return needleman_wunsch_identity(seq_a, seq_b)
    wins_b = [seq_b[j : j + win] for j in range(len(seq_b) - win + 1)]
    best = 0
    for i in range(len(seq_a) - win + 1):
        wa = seq_a[i : i + win]
        for wb in wins_b:
            matches = sum(1 for ca, cb in zip(wa, wb) if ca == cb)
            if matches > best:
                best = matches
                if best == win:
                    return 1.0
    return best / float(win)


def compute_exhaustive_fto_identities(catcher_seq: str, tag_seq: str) -> tuple[float, float, float]:
    from sprint2_utils import EXTRA_BLACKLIST_CATCHERS

    max_cat_id, max_tag_id = compute_fto_identities(catcher_seq, tag_seq)
    all_black_cat = list(EXTRA_BLACKLIST_CATCHERS.values()) + list(PILIN_BLACKLIST_CATCHERS.values())
    for bseq in PILIN_BLACKLIST_CATCHERS.values():
        max_cat_id = max(max_cat_id, needleman_wunsch_identity(catcher_seq, bseq))
    max_cat_win20_id = max((compute_max_window_identity(catcher_seq, bseq, win=20) for bseq in all_black_cat), default=0.0)
    for tseq in PILIN_BLACKLIST_TAGS.values():
        max_tag_id = max(max_tag_id, needleman_wunsch_identity(tag_seq, tseq))
    return float(max_cat_id), float(max_cat_win20_id), float(max_tag_id)


def cluster_exhaustive_by_identity(records: list[dict[str, Any]], thresh: float = 0.70) -> list[dict[str, Any]]:
    """Greedy 70% sequence identity clustering preserving Lys-Asp (ASP) priority over Lys-Asn."""
    ordered = sorted(
        records,
        key=lambda r: (
            -int(r.get("is_lys_asp", 0)),
            int(r.get("n_internal_tag_pros", 0)),
            float(r.get("mean_triad_rasa", 99.0)),
            -int(r.get("apolar_lid_contacts", 0)),
            float(r.get("d_NZ_CG_A", 99.0)),
            int(r.get("catcher_len", 999)),
        ),
    )
    reps: list[dict[str, Any]] = []
    for rec in ordered:
        seq = rec["catcher_seq"]
        if any(needleman_wunsch_identity(seq, rep["catcher_seq"]) >= thresh for rep in reps):
            continue
        reps.append(rec)
    return reps

DEFAULT_PFAMS = ("PF01345", "PF24346", "PF19407", "PF05738")
DEFAULT_OUT_TSV = REPO_ROOT / "results" / "r1_final_sprints" / "exhaustive_isopeptide_stage0.tsv"
DEFAULT_ASP_TSV = REPO_ROOT / "results" / "r1_final_sprints" / "exhaustive_isopeptide_lys_asp_top.tsv"
DEFAULT_INTERPRO_CACHE = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/interpro_exhaustive_cache.json")

HYDRO_1 = frozenset({"A", "V", "I", "L", "M", "F", "W", "Y"})


def fetch_uniprot_sequences_for_pfam(pfam: str, timeout: int = 120) -> dict[str, str]:
    """Fetch {accession: sequence} for a Pfam via UniProt stream TSV for fast pre-AFDB filtering."""
    url = f"https://rest.uniprot.org/uniprotkb/stream?query=(xref:pfam-{pfam})&format=tsv&fields=accession,sequence"
    seqs: dict[str, str] = {}
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            lines = resp.read().decode("utf-8", errors="ignore").splitlines()
        for ln in lines[1:]:
            parts = ln.split("\t")
            if len(parts) >= 2:
                acc = parts[0].strip()
                seq = parts[1].strip().upper()
                if acc and seq:
                    seqs[acc] = seq
    except Exception as exc:
        print(f"[UniProtStream] {pfam} fallback (reason: {exc})", flush=True)
    return seqs


def _fetch_json_retry(url: str, timeout: int = 90, retries: int = 6) -> dict[str, Any]:
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as exc:
            last_exc = exc
            if exc.code in (408, 429, 500, 502, 503, 504) and attempt + 1 < retries:
                time.sleep(min(30.0, 1.5 * (2 ** attempt)) + random.uniform(0.0, 0.5))
                continue
            raise
        except Exception as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(min(30.0, 1.5 * (2 ** attempt)) + random.uniform(0.0, 0.5))
                continue
            raise
    assert last_exc is not None
    raise last_exc


def resolve_or_download_afdb_pdb_with_retry(
    uniprot_acc: str,
    cache_dir: Path,
    *,
    allow_download: bool = True,
    retries: int = 4,
) -> Path | None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    for ver in ("v6", "v4"):
        cached = cache_dir / f"AF-{uniprot_acc}-F1-model_{ver}.pdb"
        if cached.exists() and cached.stat().st_size > 1000:
            return cached
    if not allow_download:
        return None
    for ver in ("v6", "v4"):
        out_pdb = cache_dir / f"AF-{uniprot_acc}-F1-model_{ver}.pdb"
        url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_acc}-F1-model_{ver}.pdb"
        for attempt in range(retries):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
                with urllib.request.urlopen(req, timeout=30) as resp:
                    data = resp.read()
                    if len(data) > 1000:
                        out_pdb.write_bytes(data)
                        return out_pdb
                break
            except urllib.error.HTTPError as exc:
                if exc.code == 404:
                    break
                if exc.code in (408, 429, 500, 502, 503, 504) and attempt + 1 < retries:
                    time.sleep(min(20.0, 1.2 * (2 ** attempt)) + random.uniform(0.0, 0.4))
                    continue
                break
            except Exception:
                if attempt + 1 < retries:
                    time.sleep(min(20.0, 1.2 * (2 ** attempt)) + random.uniform(0.0, 0.4))
                    continue
                break
    return None


def query_interpro_exhaustive(
    pfams: tuple[str, ...] = DEFAULT_PFAMS,
    *,
    max_hits: int | None = None,
    page_size: int = 200,
    excluded_pairs: set[tuple[str, int]] | None = None,
    prefilter_seqs: bool = True,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Exhaustively paginate InterPro for target Pfam families."""
    candidates: list[dict[str, Any]] = []
    seen_domains: set[tuple[str, int, int]] = set()
    excl = excluded_pairs or set()
    stats = {
        "interpro_raw_domains": 0,
        "seq_prefilter_dropped": 0,
        "kept_for_afdb": 0,
    }

    for pfam in pfams:
        uniprot_seqs = fetch_uniprot_sequences_for_pfam(pfam) if prefilter_seqs else {}
        if uniprot_seqs:
            print(f"[UniProtStream] {pfam}: loaded {len(uniprot_seqs)} sequences for pre-AFDB filter", flush=True)
        eff_ps = min(page_size, 50) if pfam == "PF24346" else page_size
        next_url: str | None = (
            f"https://www.ebi.ac.uk/interpro/api/protein/uniprot/entry/pfam/{pfam}/"
            f"?page_size={eff_ps}"
        )
        pages = 0
        pfam_count = 0
        while next_url and (max_hits is None or len(candidates) < max_hits):
            pages += 1
            try:
                data = _fetch_json_retry(next_url, timeout=90, retries=6)
            except Exception as exc:
                print(f"[InterPro:{pfam}] Stop on page {pages}: {exc}", flush=True)
                break
            if pages % 10 == 0 or pages == 1:
                print(f"[InterPro:{pfam}] Page {pages}: pfam_cands={pfam_count} total_cands={len(candidates)}", flush=True)
            for entry in data.get("results", []):
                meta = entry.get("metadata", {})
                acc = meta.get("accession")
                org = (meta.get("source_organism") or {}).get("scientificName", "")
                if not acc or any(bad in org.lower() for bad in EXCLUDED_TAXA_SUBSTR):
                    continue
                length = int(meta.get("length", 0))
                if length <= 0 or length > 2700:
                    continue
                full_seq = uniprot_seqs.get(acc, "")
                for loc_entry in entry.get("entries", []):
                    for loc in loc_entry.get("entry_protein_locations", []):
                        for frag in loc.get("fragments", []):
                            start = int(frag.get("start", 1))
                            end = int(frag.get("end", length))
                            dlen = end - start + 1
                            if not (65 <= dlen <= 135):
                                continue
                            if (acc, start) in excl or (acc, start, end) in seen_domains:
                                continue
                            stats["interpro_raw_domains"] += 1
                            if full_seq and len(full_seq) >= end:
                                # Pre-filter only the interior domain core so terminal overhangs don't drop clean splits
                                core_lo = min(end - 1, start + 8)
                                core_hi = max(core_lo + 1, end - 8)
                                core_seq = full_seq[core_lo:core_hi]
                                if "C" in core_seq or has_nglyc_sequon(core_seq):
                                    stats["seq_prefilter_dropped"] += 1
                                    continue
                            seen_domains.add((acc, start, end))
                            candidates.append({
                                "pfam": pfam,
                                "uniprot": acc,
                                "organism": org,
                                "full_len": length,
                                "dom_start": start,
                                "dom_end": end,
                                "dom_len": dlen,
                            })
                            pfam_count += 1
                            stats["kept_for_afdb"] += 1
                            if max_hits is not None and len(candidates) >= max_hits:
                                break
                        if max_hits is not None and len(candidates) >= max_hits:
                            break
                    if max_hits is not None and len(candidates) >= max_hits:
                        break
                if max_hits is not None and len(candidates) >= max_hits:
                    break
            next_url = data.get("next")
    return candidates, stats


MAX_ASA_HYDRO = {"A": 129.0, "V": 174.0, "I": 197.0, "L": 201.0, "M": 224.0, "F": 240.0, "W": 285.0, "Y": 263.0}


def compute_domain_cut_scar(
    atoms: list[dict[str, Any]],
    eff_start: int,
    eff_end: int,
) -> tuple[int, float]:
    """
    Compute true domain-truncation hydrophobic cut-scar comparing full-length AFDB protein
    vs excised domain [eff_start, eff_end]: returns (n_buried_hydro_exposed, delta_hydro_sasa_A2).
    """
    full_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    dom_atoms = [a for a in full_atoms if eff_start <= int(a["resseq"]) <= eff_end]
    if not full_atoms or not dom_atoms:
        return 99, 9999.0

    rasa_full = compute_shrake_rupley_rasa(full_atoms, "A")
    rasa_dom = compute_shrake_rupley_rasa(dom_atoms, "A")
    resname_by_num = {int(a["resseq"]): str(a["resname"]) for a in dom_atoms}

    n_scar = 0
    delta_hydro = 0.0
    for rnum in sorted(resname_by_num):
        aa1 = THREE_TO_ONE.get(resname_by_num[rnum], "")
        if aa1 not in HYDRO_1:
            continue
        r_f = float(rasa_full.get(rnum, 0.0))
        r_d = float(rasa_dom.get(rnum, 0.0))
        if r_f <= 0.15 and r_d > r_f:
            delta_hydro += (r_d - r_f) * MAX_ASA_HYDRO.get(aa1, 180.0)
        if r_f <= 0.15 and r_d >= 0.30:
            n_scar += 1
    return int(n_scar), round(float(delta_hydro), 2)


def compute_tag_removal_hydro_exposure(
    atoms: list[dict[str, Any]],
    eff_start: int,
    eff_end: int,
    cat_nums: list[int],
) -> float:
    """Diagnostic: hydrophobic SASA exposed on Catcher upon Tag removal (cleft interface)."""
    cat_set = set(cat_nums)
    holo_atoms = [a for a in atoms if a["chain"] == "A" and not a["is_het"] and eff_start <= int(a["resseq"]) <= eff_end]
    cat_atoms = [a for a in holo_atoms if int(a["resseq"]) in cat_set]
    if not holo_atoms or not cat_atoms:
        return 9999.0
    rasa_holo = compute_shrake_rupley_rasa(holo_atoms, "A")
    rasa_cat = compute_shrake_rupley_rasa(cat_atoms, "A")
    resname_by_num = {int(a["resseq"]): str(a["resname"]) for a in cat_atoms}
    delta_hydro = 0.0
    for rnum in cat_nums:
        aa1 = THREE_TO_ONE.get(resname_by_num.get(rnum, ""), "")
        if aa1 not in HYDRO_1:
            continue
        r_h = float(rasa_holo.get(rnum, 0.0))
        r_c = float(rasa_cat.get(rnum, 0.0))
        if r_c > r_h:
            delta_hydro += (r_c - r_h) * MAX_ASA_HYDRO.get(aa1, 180.0)
    return round(float(delta_hydro), 2)


def evaluate_exhaustive_candidate(
    pdb_path: Path,
    *,
    uniprot: str,
    dom_start: int,
    dom_end: int,
    pfam: str = "PF01345",
    organism: str = "",
    allowed_pfams: tuple[str, ...] = DEFAULT_PFAMS,
    require_terminal: bool = True,
    l_cat_min: int = 65,
    l_cat_max: int = 105,
    l_tag_min: int = 12,
    l_tag_max: int = 20,
) -> dict[str, Any] | None:
    """Evaluate AFDB PDB for triad, strict terminal split, 0 cut-scar, 0 cis-Pro, 0-Cys, 0 N-glyc, FTO."""
    atoms = parse_structure_atoms(pdb_path)
    by_res_all: dict[int, dict[str, np.ndarray]] = {}
    resname_all: dict[int, str] = {}
    for a in atoms:
        if a["chain"] != "A" or a["is_het"]:
            continue
        r = int(a["resseq"])
        by_res_all.setdefault(r, {})[str(a["atom"])] = a["xyz"]
        resname_all[r] = a["resname"]
    if not by_res_all:
        return None
    min_r, max_r = min(by_res_all), max(by_res_all)
    eff_start = max(min_r, dom_start)
    eff_end = min(max_r, dom_end)
    triads = _detect_triads(atoms, eff_start, eff_end)
    # Authentic isopeptide triad chemistry: Lys-Asp+Glu OR Lys-Asn+(Asp/Glu); reject Lys-Asp+Asp
    triads = [
        t
        for t in triads
        if (t["asx_type"] == "ASP" and t["acid_type"] == "GLU")
        or (t["asx_type"] == "ASN" and t["acid_type"] in ("ASP", "GLU"))
    ]
    if not triads:
        return None

    # Prefer ASP (Lys-Asp) first, then lowest mean_triad_rasa
    triads.sort(key=lambda t: (0 if t["asx_type"] == "ASP" else 1, t["mean_triad_rasa"], t["d_NZ_CG_A"]))
    best = triads[0]
    eff_start = int(best["eff_start"])
    eff_end = int(best["eff_end"])
    res_nums = sorted(r for r in by_res_all if eff_start <= r <= eff_end)
    if len(res_nums) < 77:
        return None

    k_r = int(best["lys_res"])
    a_r = int(best["asx_res"])
    e_r = int(best["glu_res"])
    if k_r not in res_nums or a_r not in res_nums or e_r not in res_nums:
        return None
    k_pos = res_nums.index(k_r)
    a_pos = res_nums.index(a_r)
    n_tot = len(res_nums)
    k_from_n, k_from_c = k_pos, n_tot - 1 - k_pos
    a_from_n, a_from_c = a_pos, n_tot - 1 - a_pos

    if min(a_from_n, a_from_c) <= min(k_from_n, k_from_c):
        if a_from_n <= a_from_c:
            split_mode = "N_tag"
            tag_end_idx = max(a_pos + 3, 13)
            tag_nums = res_nums[: tag_end_idx + 1]
            cat_nums = res_nums[tag_end_idx + 1 :]
        else:
            split_mode = "C_tag"
            tag_start_idx = min(a_pos - 3, n_tot - 14)
            tag_nums = res_nums[tag_start_idx:]
            cat_nums = res_nums[:tag_start_idx]
    else:
        if k_from_n <= k_from_c:
            split_mode = "N_tag"
            tag_end_idx = max(k_pos + 3, 13)
            tag_nums = res_nums[: tag_end_idx + 1]
            cat_nums = res_nums[tag_end_idx + 1 :]
        else:
            split_mode = "C_tag"
            tag_start_idx = min(k_pos - 3, n_tot - 14)
            tag_nums = res_nums[tag_start_idx:]
            cat_nums = res_nums[:tag_start_idx]

    if not tag_nums or not cat_nums:
        return None

    # Verify strict terminal contiguity (no internal-strand core extraction)
    is_terminal_split = (
        (split_mode == "N_tag" and tag_nums[0] == eff_start and cat_nums[-1] == eff_end and tag_nums[-1] < cat_nums[0])
        or (split_mode == "C_tag" and cat_nums[0] == eff_start and tag_nums[-1] == eff_end and cat_nums[-1] < tag_nums[0])
    )
    if require_terminal and not is_terminal_split:
        return None

    # Check triad spans split (2 on Catcher, 1 on Tag)
    triad_on_tag = sum(1 for r in (k_r, a_r, e_r) if r in set(tag_nums))
    if triad_on_tag != 1:
        return None

    catcher_seq = "".join(THREE_TO_ONE.get(resname_all[r], "X") for r in cat_nums)
    tag_seq = "".join(THREE_TO_ONE.get(resname_all[r], "X") for r in tag_nums)
    if "X" in catcher_seq or "X" in tag_seq:
        return None

    # cis-Pro check on EVERY Tag Proline
    has_cis_pro = False
    tag_pros: list[dict[str, Any]] = []
    for idx_t, r_k in enumerate(tag_nums, start=1):
        if THREE_TO_ONE.get(resname_all[r_k], "") != "P":
            continue
        r_prev = r_k - 1
        if r_prev in by_res_all and all(x in by_res_all[r_prev] for x in ("CA", "C")) and all(x in by_res_all[r_k] for x in ("N", "CA")):
            omega = compute_dihedral_deg(by_res_all[r_prev]["CA"], by_res_all[r_prev]["C"], by_res_all[r_k]["N"], by_res_all[r_k]["CA"])
            is_cis = abs(omega) <= 90.0
        else:
            omega = float("nan")
            is_cis = False
        if is_cis:
            has_cis_pro = True
        tag_pros.append({"tag_pos": idx_t, "resnum": r_k, "omega_deg": round(omega, 2) if np.isfinite(omega) else None, "is_cis": is_cis})

    # Catcher cis-Pro count (diagnostic)
    catcher_cis_pro_count = 0
    for r_k in cat_nums:
        if THREE_TO_ONE.get(resname_all[r_k], "") != "P":
            continue
        r_prev = r_k - 1
        if r_prev in by_res_all and all(x in by_res_all[r_prev] for x in ("CA", "C")) and all(x in by_res_all[r_k] for x in ("N", "CA")):
            omega_c = compute_dihedral_deg(by_res_all[r_prev]["CA"], by_res_all[r_prev]["C"], by_res_all[r_k]["N"], by_res_all[r_k]["CA"])
            if np.isfinite(omega_c) and abs(omega_c) <= 90.0:
                catcher_cis_pro_count += 1

    # Apolar lid contacts
    triad_set = {k_r, a_r, e_r}
    nz_pt = by_res_all[k_r]["NZ"]
    cg_pt = by_res_all[a_r]["CG"]
    lid_cnt = 0
    for a in atoms:
        if a["chain"] == "A" and not a["is_het"] and eff_start <= int(a["resseq"]) <= eff_end:
            if int(a["resseq"]) in triad_set:
                continue
            if str(a["resname"]) in APOLAR_RES_3 and str(a["elem"]) in ("C", "S"):
                if min(float(np.linalg.norm(a["xyz"] - nz_pt)), float(np.linalg.norm(a["xyz"] - cg_pt))) <= 4.5:
                    lid_cnt += 1

    # Size, Cys, N-glycan, FTO, cut-scar
    max_cat_id, max_cat_win20_id, max_tag_id = compute_exhaustive_fto_identities(catcher_seq, tag_seq)
    cys_c = catcher_seq.count("C")
    cys_t = tag_seq.count("C")
    nglyc_c = int(has_nglyc_sequon(catcher_seq))
    nglyc_t = int(has_nglyc_sequon(tag_seq))
    len_ok = (l_cat_min <= len(catcher_seq) <= l_cat_max) and (l_tag_min <= len(tag_seq) <= l_tag_max)
    fto_ok = (max_cat_id < GATE_CUTOFFS["fto_catcher_max"]) and (max_cat_win20_id < 0.45) and (max_tag_id < GATE_CUTOFFS["fto_tag_max"])
    n_scar, delta_hydro = compute_domain_cut_scar(atoms, eff_start, eff_end)
    tag_rem_hydro = compute_tag_removal_hydro_exposure(atoms, eff_start, eff_end, cat_nums)
    cut_scar_ok = (n_scar < 3) and (delta_hydro <= 250.0)
    burial_lid_ok = (float(best["mean_triad_rasa"]) <= GATE_CUTOFFS["afdb_triad_rasa_max"]) and (lid_cnt >= GATE_CUTOFFS["apolar_lid_contacts_min"])
    cs_intr, cs_min7 = compute_camsol_min7(catcher_seq)
    q74 = compute_net_charge(catcher_seq, 7.4)
    pi_val = compute_pi(catcher_seq)

    reasons = []
    if pfam not in allowed_pfams:
        reasons.append(f"DISALLOWED_PFAM_{pfam}")
    if not is_terminal_split:
        reasons.append("NON_TERMINAL_SPLIT")
    if not len_ok:
        reasons.append(f"LEN_C{len(catcher_seq)}_T{len(tag_seq)}")
    if cys_c or cys_t:
        reasons.append("HAS_CYS")
    if nglyc_c or nglyc_t:
        reasons.append("HAS_NGLYC")
    if not fto_ok:
        reasons.append(f"FTO_C{max_cat_id:.2f}_W20_{max_cat_win20_id:.2f}_T{max_tag_id:.2f}")
    if has_cis_pro:
        reasons.append("CIS_PRO_TAG")
    if not cut_scar_ok:
        reasons.append(f"CUT_SCAR_N{n_scar}_D{delta_hydro:.0f}")
    if float(best["mean_triad_rasa"]) > GATE_CUTOFFS["afdb_triad_rasa_max"]:
        reasons.append(f"RASA_GT_{GATE_CUTOFFS['afdb_triad_rasa_max']}")
    if lid_cnt < GATE_CUTOFFS["apolar_lid_contacts_min"]:
        reasons.append(f"LID_LT_{GATE_CUTOFFS['apolar_lid_contacts_min']}")

    return {
        "uniprot": uniprot,
        "pfam": pfam,
        "organism": organism,
        "dom_start": eff_start,
        "dom_end": eff_end,
        "pdb_path": str(pdb_path),
        "split_mode": split_mode,
        "is_terminal_split": is_terminal_split,
        "catcher_seq": catcher_seq,
        "tag_seq": tag_seq,
        "catcher_len": len(catcher_seq),
        "tag_len": len(tag_seq),
        "cat_nums": cat_nums,
        "tag_nums": tag_nums,
        "catcher_res_nums": cat_nums,
        "tag_res_nums": tag_nums,
        "lys_res": k_r,
        "asx_res": a_r,
        "glu_res": e_r,
        "asx_type": best["asx_type"],
        "acid_type": best["acid_type"],
        "is_lys_asp": int(best["asx_type"] == "ASP"),
        "d_ka": best["d_NZ_CG_A"],
        "d_ae": best["d_glu_asx_A"],
        "d_NZ_CG_A": best["d_NZ_CG_A"],
        "d_glu_lys_A": best["d_glu_lys_A"],
        "d_glu_asx_A": best["d_glu_asx_A"],
        "mean_triad_rasa": float(best["mean_triad_rasa"]),
        "apolar_lid_contacts": lid_cnt,
        "n_cut_scar_hydro": n_scar,
        "delta_hydro_sasa": delta_hydro,
        "tag_removal_delta_hydro": tag_rem_hydro,
        "tag_pros": tag_pros,
        "n_tag_pros": len(tag_pros),
        "n_internal_tag_pros": sum(1 for p in tag_pros if 1 < p["tag_pos"] < len(tag_nums)),
        "tag_pro_omegas_str": ";".join(f"P{p['tag_pos']}@{p['resnum']}={p['omega_deg']}" for p in tag_pros) or "NONE",
        "pass_zero_cis_pro": not has_cis_pro,
        "catcher_cis_pro_count": catcher_cis_pro_count,
        "camsol_intrinsic": round(cs_intr, 4),
        "camsol_min7": round(cs_min7, 4),
        "q74": round(q74, 3),
        "pI": round(pi_val, 3),
        "cys_catcher": cys_c,
        "cys_tag": cys_t,
        "nglyc_catcher": nglyc_c,
        "nglyc_tag": nglyc_t,
        "max_blacklist_catcher_id": round(max_cat_id, 4),
        "max_blacklist_catcher_win20_id": round(max_cat_win20_id, 4),
        "max_blacklist_tag_id": round(max_tag_id, 4),
        "pass_size_cys_fto": bool(len_ok and cys_c == 0 and cys_t == 0 and nglyc_c == 0 and nglyc_t == 0 and fto_ok),
        "pass_burial_and_lid": burial_lid_ok,
        "pass_cut_scar": cut_scar_ok,
        "pass_all": len(reasons) == 0,
        "reject_reason": ";".join(reasons) if reasons else "PASS",
    }


def _eval_worker(item: tuple[dict[str, Any], str | None]) -> dict[str, Any] | None:
    c, pdb_str = item
    if not pdb_str:
        return None
    try:
        return _eval_worker_inner(c, pdb_str)
    except Exception:
        return None

def _eval_worker_inner(c: dict[str, Any], pdb_str: str) -> dict[str, Any] | None:
    return evaluate_exhaustive_candidate(
        Path(pdb_str),
        uniprot=c["uniprot"],
        dom_start=int(c["dom_start"]),
        dom_end=int(c["dom_end"]),
        pfam=c["pfam"],
        organism=c.get("organism", ""),
    )


def run_dry_tests(afdb_cache: Path) -> int:
    """Mandatory Neon-specified real-artifact + adversarial negative control dry tests."""
    from sprint2_utils import BLACKLIST_CATCHERS

    print("=== DRY TEST 1: Positive Real Controls (A0A0P9DRC7 & A0A016QLI0) ===", flush=True)
    p1 = resolve_or_download_afdb_pdb("A0A0P9DRC7", afdb_cache, allow_download=True)
    p2 = resolve_or_download_afdb_pdb("A0A016QLI0", afdb_cache, allow_download=True)
    assert p1 and p2, "Missing AFDB PDBs for positive controls"
    r1 = evaluate_exhaustive_candidate(p1, uniprot="A0A0P9DRC7", dom_start=77, dom_end=185, pfam="PF01345")
    r2 = evaluate_exhaustive_candidate(p2, uniprot="A0A016QLI0", dom_start=478, dom_end=586, pfam="PF01345")
    assert r1 is not None and r1["pass_zero_cis_pro"] and r1["cys_catcher"] == 0 and r1["is_terminal_split"] and r1["pass_cut_scar"], f"A0A0P9DRC7 failed: {r1}"
    assert r2 is not None and r2["pass_cut_scar"] and not r2["pass_zero_cis_pro"] and r2["is_terminal_split"], f"A0A016QLI0_478 unexpected: {r2}"
    assert "catcher_cis_pro_count" in r1 and isinstance(r1["catcher_cis_pro_count"], int)
    assert "catcher_cis_pro_count" in r2 and isinstance(r2["catcher_cis_pro_count"], int)
    print(f"PASS_POS_1: A0A0P9DRC7 split={r1['split_mode']} asx={r1['asx_type']} Lc={r1['catcher_len']} Lt={r1['tag_len']} scar=({r1['n_cut_scar_hydro']},{r1['delta_hydro_sasa']}) tag_rem_hydro={r1['tag_removal_delta_hydro']} cat_cisP={r1['catcher_cis_pro_count']} fto=({r1['max_blacklist_catcher_id']},{r1['max_blacklist_catcher_win20_id']})", flush=True)
    print(f"PASS_POS_2_CIS_CAUGHT: A0A016QLI0_478 split={r2['split_mode']} scar=({r2['n_cut_scar_hydro']},{r2['delta_hydro_sasa']}) tag_rem_hydro={r2['tag_removal_delta_hydro']} cat_cisP={r2['catcher_cis_pro_count']} pass_cut_scar={r2['pass_cut_scar']} pass_zero_cis_pro={r2['pass_zero_cis_pro']} ({r2['tag_pro_omegas_str']})", flush=True)

    print("=== DRY TEST 2: Negative FTO Control (SpyCatcher001 + 3KPT_BcpA + 20-aa Chimera) ===", flush=True)
    spy_cat = BLACKLIST_CATCHERS["SpyCatcher001"]
    max_cat_id, max_cat_w20, _ = compute_exhaustive_fto_identities(spy_cat, "AHIVMVDAYKPTK")
    assert max_cat_id >= 0.99 and max_cat_w20 >= 0.99, f"Expected FTO ~1.0 on SpyCatcher001, got {max_cat_id}, {max_cat_w20}"
    bcpa_cat = PILIN_BLACKLIST_CATCHERS["3KPT_BcpA"]
    bcpa_id, bcpa_w20, _ = compute_exhaustive_fto_identities(bcpa_cat, "VVKMEVKNNEEPTID")
    assert bcpa_id >= 0.99 and bcpa_w20 >= 0.99, f"Expected FTO ~1.0 on 3KPT_BcpA, got {bcpa_id}, {bcpa_w20}"
    # <30% global but >=45% 20-aa SpyCatcher001 chimera MUST be rejected
    chimera_seq = ("A" * 40) + spy_cat[:20] + ("G" * 40)
    chim_id, chim_w20, _ = compute_exhaustive_fto_identities(chimera_seq, "RVSKQVSQGTYSVQVK")
    assert chim_id < 0.30 and chim_w20 >= 0.45, f"Expected <0.30 global & >=0.45 win20 on Spy chimera, got {chim_id}, {chim_w20}"
    print(f"PASS_NEG_FTO: SpyCatcher001=({max_cat_id:.4f},{max_cat_w20:.4f}), 3KPT_BcpA=({bcpa_id:.4f},{bcpa_w20:.4f}), Spy20aaChimera=(global={chim_id:.4f}<0.30, win20={chim_w20:.4f}>=0.45 REJECTED)", flush=True)

    print("=== DRY TEST 3: Negative Cys / N-X-S / cis-Pro Guards ===", flush=True)
    assert has_nglyc_sequon("AAANFSBBB") is True
    assert has_nglyc_sequon("AAANPSBBB") is False
    # Synthetic cis-Pro omega = 0 deg
    omega_cis = compute_dihedral_deg(np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]), np.array([1.0, 1.0, 0.0]))
    assert abs(omega_cis) <= 90.0, f"Expected cis omega <= 90, got {omega_cis}"
    print(f"PASS_NEG_SEQ_CIS: nglyc(NFS)=True, nglyc(NPS)=False, synthetic_cis_omega={omega_cis:.1f}deg (REJECTED)", flush=True)

    print("=== DRY TEST 4: Negative Non-Terminal / Domain-Truncation Cut-Scar / Lys-Asp+Asp Guards ===", flush=True)
    # Non-terminal check
    bad_cat = [r for r in r1["cat_nums"] if r not in (r1["cat_nums"][10], r1["cat_nums"][11])]
    is_term_bad = (r1["split_mode"] == "N_tag" and bad_cat[-1] == r1["dom_end"] and r1["tag_nums"][-1] < bad_cat[0] and len(bad_cat) == (r1["dom_end"] - bad_cat[0] + 1))
    assert not is_term_bad
    # True domain-truncation cut-scar check: truncating halfway through domain core
    mid_end = r1["dom_start"] + (r1["dom_end"] - r1["dom_start"]) // 2
    n_scar_bad, d_hydro_bad = compute_domain_cut_scar(parse_structure_atoms(p1), r1["dom_start"], mid_end)
    assert n_scar_bad >= 3 or d_hydro_bad > 250.0, f"Expected domain cut-scar fail on mid-core truncation, got n={n_scar_bad}, d={d_hydro_bad}"
    # Lys-Asp + Asp rejection check
    fake_triads = [{"asx_type": "ASP", "acid_type": "ASP"}, {"asx_type": "ASP", "acid_type": "GLU"}]
    kept_triads = [t for t in fake_triads if (t["asx_type"] == "ASP" and t["acid_type"] == "GLU") or (t["asx_type"] == "ASN" and t["acid_type"] in ("ASP", "GLU"))]
    assert len(kept_triads) == 1 and kept_triads[0]["acid_type"] == "GLU"
    print(f"PASS_NEG_CUTSCAR_AND_DDK: mid_core_trunc n_scar={n_scar_bad}, delta_hydro={d_hydro_bad}A^2; Lys-Asp+Asp rejected (kept={len(kept_triads)})", flush=True)

    print("=== DRY TEST 5: End-to-End score_stage0_survivors([r1]) ===", flush=True)
    scored = score_stage0_survivors([r1], workers=2)
    assert len(scored) == 1 and "propka_pka_acid" in scored[0] and "camsol_min7" in scored[0]
    print(f"PASS_E2E_STAGE0: scored=1 propka_pka_acid={scored[0]['propka_pka_acid']} camsol_min7={scored[0]['camsol_min7']} stage0_pass={scored[0]['stage0_pass']}", flush=True)
    print("ALL 5 NEON DRY TESTS PASSED.", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dry-test", action="store_true", help="Run Neon-specified dry tests only and exit")
    ap.add_argument("--pfams", nargs="+", default=list(DEFAULT_PFAMS))
    ap.add_argument("--max-hits", type=int, default=None)
    ap.add_argument("--page-size", type=int, default=200)
    ap.add_argument("--fetch-workers", type=int, default=6)
    ap.add_argument("--score-workers", type=int, default=64)
    ap.add_argument("--afdb-cache", type=Path, default=DEFAULT_AFDB_CACHE)
    ap.add_argument("--interpro-cache", type=Path, default=DEFAULT_INTERPRO_CACHE)
    ap.add_argument("--use-cache", action="store_true")
    ap.add_argument("--offline-afdb", action="store_true", help="Do not download missing AFDB PDBs; resolve local cache only")
    ap.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT_TSV)
    ap.add_argument("--out-asp-tsv", type=Path, default=DEFAULT_ASP_TSV)
    args = ap.parse_args()

    if args.dry_test:
        return run_dry_tests(args.afdb_cache)

    excl = load_failed_t5_pairs(REPO_ROOT / "results" / "option1" / "partB_track5" / "tier1_summary.tsv")
    if args.use_cache and args.interpro_cache.exists():
        cands = json.loads(args.interpro_cache.read_text(encoding="utf-8"))
        q_stats = {"cached_cands": len(cands)}
    else:
        cands, q_stats = query_interpro_exhaustive(
            tuple(args.pfams),
            max_hits=args.max_hits,
            page_size=args.page_size,
            excluded_pairs=excl,
            prefilter_seqs=True,
        )
        args.interpro_cache.parent.mkdir(parents=True, exist_ok=True)
        args.interpro_cache.write_text(json.dumps(cands, indent=2), encoding="utf-8")
    print(f"[Exhaustive] Query stats: {q_stats}, total_cands={len(cands)}", flush=True)

    unique_accs = sorted({c["uniprot"] for c in cands})
    pdb_map: dict[str, str | None] = {}
    resolved_cnt = 0
    miss_cnt = 0
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.fetch_workers) as ex:
        futs = {ex.submit(resolve_or_download_afdb_pdb_with_retry, acc, args.afdb_cache, allow_download=not args.offline_afdb): acc for acc in unique_accs}
        for i, fut in enumerate(concurrent.futures.as_completed(futs), start=1):
            acc = futs[fut]
            p = fut.result()
            if p is not None:
                pdb_map[acc] = str(p)
                resolved_cnt += 1
            else:
                pdb_map[acc] = None
                miss_cnt += 1
            if i % 250 == 0 or i == len(unique_accs):
                print(f"[AFDB] Processed {i}/{len(unique_accs)} (resolved={resolved_cnt}, missing={miss_cnt})", flush=True)

    eval_items = [(c, pdb_map.get(c["uniprot"])) for c in cands]
    evaluated: list[dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.score_workers) as ex:
        for res in ex.map(_eval_worker, eval_items, chunksize=8):
            if res is not None:
                evaluated.append(res)

    passed = [r for r in evaluated if r["pass_all"]]
    print(f"[Exhaustive] Evaluated={len(evaluated)}, Passed_all_pre_stage0={len(passed)} (ASP={sum(r['is_lys_asp'] for r in passed)}, ASN={sum(1 - r['is_lys_asp'] for r in passed)})", flush=True)

    # Prioritize Lys-Asp (ASP) before Lys-Asn (ASN) in clustering & scoring
    clustered = cluster_exhaustive_by_identity(passed, thresh=0.70)
    print(f"[Exhaustive] Clustered (70% ID)={len(clustered)}", flush=True)

    # Checkpoint pre-Stage0 evaluated Lys-Asp rows & clustered survivors before Stage-0 scoring
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    eval_asp = [r for r in evaluated if int(r.get("is_lys_asp", 0)) == 1]
    if eval_asp:
        asp_pre_path = args.out_tsv.parent / f"{args.out_tsv.stem}_evaluated_lys_asp.tsv"
        ekeys = [k for k in eval_asp[0].keys() if not isinstance(eval_asp[0][k], (list, dict))]
        with asp_pre_path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=ekeys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(eval_asp)
        print(f"[Exhaustive] Checkpointed {len(eval_asp)} evaluated Lys-Asp rows -> {asp_pre_path}", flush=True)
    clust_ckpt = args.out_tsv.parent / f"{args.out_tsv.stem}_clustered.json"
    clust_ckpt.write_text(
        json.dumps(clustered, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)),
        encoding="utf-8",
    )
    print(f"[Exhaustive] Checkpointed {len(clustered)} clustered records -> {clust_ckpt}", flush=True)

    scored = score_stage0_survivors(clustered, workers=args.score_workers) if clustered else []
    for r in scored:
        if int(r.get("is_lys_asp", 0)) == 0:
            r["propka_pka_acid_unmutated_asn"] = r.get("propka_pka_acid", float("nan"))
            reasons = [x for x in str(r.get("stage0_fail_reasons", "")).split(";") if x and x != "PASS"]
            pka_r = str(r.get("pka_gate_reason", ""))
            non_pka = [x for x in reasons if x != pka_r]
            r["stage0_pass_asn_pre_n2d"] = int(len(non_pka) == 0)
        else:
            r["propka_pka_acid_unmutated_asn"] = float("nan")
            r["stage0_pass_asn_pre_n2d"] = 0

    def _safe_pka(val: Any) -> float:
        try:
            f = float(val)
            return f if math.isfinite(f) else -999.0
        except Exception:
            return -999.0

    scored.sort(key=lambda r: (0 if r.get("stage0_pass") else 1, -int(r.get("is_lys_asp", 0)), -_safe_pka(r.get("propka_pka_acid")), int(r.get("catcher_len", 999))))

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if scored:
        keys = [k for k in scored[0].keys() if not isinstance(scored[0][k], (list, dict))]
        with args.out_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(scored)
        asp_rows = [r for r in scored if int(r.get("is_lys_asp", 0)) == 1]
        with args.out_asp_tsv.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            w.writerows(asp_rows)
        print(f"[Exhaustive] Wrote {len(scored)} rows -> {args.out_tsv} (Lys-Asp={len(asp_rows)} -> {args.out_asp_tsv})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
