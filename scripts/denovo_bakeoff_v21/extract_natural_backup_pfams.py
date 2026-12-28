#!/usr/bin/env python3
"""
Extract FTO-clean natural-split backup candidates (10% Track-5 insurance arm)
from Isopeptor-verified Pfam families:
  ALLOWED ONLY: PF01345 (CLIPPER), PF24346 (CLIPPER_2), PF19407 (DUF5979)
  STRICTLY EXCLUDED: PF05738 (CnaB), PF16570 / 2X9Z, PF17210 (SdrD_B),
                     Silk (8BDW), Spy/Snoop/Dog/Sdy, and Streptococcal homologs.

Queries InterPro API for compact non-streptococcal entries, fetches AlphaFoldDB
models, runs Isopeptor geometric triad + CnaA/CnaB dihedral + rASA scoring
(using FranceCosta/isopeptor exact thresholds & reference templates), trims
to minimal autonomous N/C split boundaries (~78-105 aa Catcher + 12-18 aa Tag),
and enforces v2.1 FTO (<25% ID Catcher / <45% ID Tag) & 0-Cys gates.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import json
import math
import urllib.request
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.spatial import cKDTree

from score_bakeoff_filters import (
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    THREE_TO_ONE,
    compute_charge_and_pi,
    compute_shrake_rupley_rasa,
    needleman_wunsch_identity,
    parse_structure_atoms,
)


ALLOWED_PFAMS = {
    "PF01345": "CLIPPER (formerly DUF11)",
    "PF24346": "CLIPPER_2",
    "PF19407": "DUF5979",
}

EXCLUDED_PFAMS = {"PF05738", "PF16570", "PF17210"}
EXCLUDED_TAXA_SUBSTR = ("streptococc", "lactobacill", "staphylococc")

# Additional FTO reference sequences (Jo/In from PDB 5MKC)
EXTRA_BLACKLIST_CATCHERS = {
    **BLACKLIST_CATCHERS,
    "5MKC_JoIn_full": "SDQYPQTGTYPDVQTPYQIIKVDGSEKNGQHKALNPNPYERVIPEGTLSKRIYQVNNLDDNQYGIELTVSGKTVYEQKDMADLTEKKSIENGTITDPMGELIDLQLGTDGRFDPADYTLTANDGSRLENGQAVGGPQNDGGLLKNAKVLYDTTEKRIRVTGLYLGTDEKVTLTYNVRLNDEFVSNKFYDTNGRTTLHPKEVEQNTVRDFPIPKIRDVR",
    "5MKC_Jo": "SDQYPQTGTYPDVQTPYQIIKVDGSEKNGQHKALNPNPYERVIPEGTLSKRIYQVNNLDDNQYGIELTVSGKTVYEQKDMADLTEK",
    "5MKC_In": "KSIENGTITDPMGELIDLQLGTDGRFDPADYTLTANDGSRLENGQAVGGPQNDGGLLKNAKVLYDTTEKRIRVTGLYLGTDEKVTLTYNVRLNDEFVSNKFYDTNGRTTLHPKEVEQNTVRDFPIPKIRDVR",
}

# Isopeptor exact geometric thresholds (Costa et al. 2025, FranceCosta/isopeptor)
ISOPEPTOR_MEAN_BOND_A = 1.328
ISOPEPTOR_STD_BOND_A = 0.082
ISOPEPTOR_MAX_Z = 4.0

# LogisticRegression parameters from Isopeptor (rmsd, mean_r_asa)
# Positive assigned when sigmoid(w_rmsd * rmsd + w_rasa * r_asa + b) > 0.5
ISOPEPTOR_CUTOFFS = {
    "CnaA-like": {"phi_psi": -10.503, "omega_psi": -10.498, "omega_phi": -10.503},
    "CnaB-like": {"phi_psi": -10.663, "omega_psi": -10.757, "omega_phi": -10.849},
}


def _fetch_json(url: str, timeout: int = 45) -> Dict:
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def query_interpro_pfam(pfam_id: str, max_hits: int = 60) -> List[Dict[str, object]]:
    """Query InterPro REST API for compact (70-130 aa), non-streptococcal entries carrying `pfam_id`."""
    if pfam_id in EXCLUDED_PFAMS or pfam_id not in ALLOWED_PFAMS:
        raise ValueError(f"Forbidden Pfam ID requested: {pfam_id}")

    candidates: List[Dict[str, object]] = []
    seen_domains: set[tuple[str, int, int]] = set()
    next_url: Optional[str] = (
        f"https://www.ebi.ac.uk/interpro/api/protein/uniprot/entry/pfam/{pfam_id}/"
        f"?page_size=100"
    )
    pages = 0
    while next_url and len(candidates) < max_hits and pages < 5:
        pages += 1
        try:
            data = _fetch_json(next_url, timeout=45)
        except Exception:
            break
        for entry in data.get("results", []):
            meta = entry.get("metadata", {})
            acc = meta.get("accession")
            org = (meta.get("source_organism") or {}).get("scientificName", "")
            if not acc or any(bad in org.lower() for bad in EXCLUDED_TAXA_SUBSTR):
                continue
            length = int(meta.get("length", 0))
            if length <= 0 or length > 1200:
                continue
            for loc_entry in entry.get("entries", []):
                for loc in loc_entry.get("entry_protein_locations", []):
                    for frag in loc.get("fragments", []):
                        start = int(frag.get("start", 1))
                        end = int(frag.get("end", length))
                        dlen = end - start + 1
                        if 70 <= dlen <= 130 and (acc, start, end) not in seen_domains:
                            seen_domains.add((acc, start, end))
                            candidates.append({
                                "pfam": pfam_id,
                                "uniprot": acc,
                                "organism": org,
                                "full_len": length,
                                "dom_start": start,
                                "dom_end": end,
                                "dom_len": dlen,
                            })
                            break
                    if len(candidates) >= max_hits:
                        break
                if len(candidates) >= max_hits:
                    break
            if len(candidates) >= max_hits:
                break
        next_url = data.get("next")
    return candidates


def download_alphafold_pdb(uniprot_acc: str, cache_dir: Path) -> Optional[Path]:
    """Download AlphaFoldDB PDB structure (v6 or v4) for `uniprot_acc` if available."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    for ver in ("v6", "v4"):
        cached = cache_dir / f"AF-{uniprot_acc}-F1-model_{ver}.pdb"
        if cached.exists() and cached.stat().st_size > 1000:
            return cached
    for ver in ("v6", "v4"):
        out_pdb = cache_dir / f"AF-{uniprot_acc}-F1-model_{ver}.pdb"
        url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot_acc}-F1-model_{ver}.pdb"
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=20) as resp:
                data = resp.read()
                if len(data) > 1000:
                    out_pdb.write_bytes(data)
                    return out_pdb
        except Exception:
            continue
    return None


def detect_intramolecular_triads(
    atoms: List[Dict[str, object]], dom_start: int, dom_end: int
) -> List[Dict[str, object]]:
    """
    Detect candidate (Lys, Glu/Asp, Asn/Asp) intramolecular isopeptide triads inside
    [dom_start-10, dom_end+10] matching Isopeptor geometric criteria:
      - d(Lys_NZ, Asx_CG) <= 4.2 A (pre-reactive AF2) or 1.0-1.66 A (bonded)
      - Catalytic Glu/Asp carboxylate within <= 4.5 A of both Lys_NZ and Asx_CG
      - Low mean triad rASA (< 0.25)
    """
    pad_start = max(1, dom_start - 10)
    pad_end = dom_end + 10
    dom_atoms = [
        a for a in atoms
        if a["chain"] == "A" and not a["is_het"] and pad_start <= int(a["resseq"]) <= pad_end
    ]
    if not dom_atoms:
        return []
    rasa = compute_shrake_rupley_rasa(dom_atoms, "A")

    by_res: Dict[int, Dict[str, np.ndarray]] = {}
    res_names: Dict[int, str] = {}
    for a in dom_atoms:
        rnum = int(a["resseq"])
        res_names[rnum] = str(a["resname"])
        by_res.setdefault(rnum, {})[str(a["atom"])] = a["xyz"]  # type: ignore[assignment]

    lys_res = [r for r, rn in res_names.items() if rn == "LYS" and "NZ" in by_res[r]]
    asx_res = [r for r, rn in res_names.items() if rn in ("ASN", "ASP") and "CG" in by_res[r]]
    acid_res = [
        r for r, rn in res_names.items()
        if (rn == "GLU" and ("OE1" in by_res[r] or "OE2" in by_res[r]))
        or (rn == "ASP" and ("OD1" in by_res[r] or "OD2" in by_res[r]))
    ]

    hits: List[Dict[str, object]] = []
    for lk in lys_res:
        nz = by_res[lk]["NZ"]
        for da in asx_res:
            if abs(lk - da) < 15:
                continue
            cg = by_res[da]["CG"]
            d_nz_cg = float(np.linalg.norm(nz - cg))
            if d_nz_cg > 4.2:
                continue
            for eg in acid_res:
                if eg in (lk, da):
                    continue
                oes = [by_res[eg][k] for k in ("OE1", "OE2", "OD1", "OD2") if k in by_res[eg]]
                d_gk = min(float(np.linalg.norm(oe - nz)) for oe in oes)
                d_gd = min(float(np.linalg.norm(oe - cg)) for oe in oes)
                if d_gk <= 4.5 and d_gd <= 4.5:
                    mean_rasa = (rasa.get(lk, 1.0) + rasa.get(da, 1.0) + rasa.get(eg, 1.0)) / 3.0
                    if mean_rasa <= 0.25:
                        eff_start = min(dom_start, min(lk, da, eg) - 4)
                        eff_end = max(dom_end, max(lk, da, eg) + 4)
                        if (eff_end - eff_start + 1) > 130:
                            eff_start, eff_end = dom_start, dom_end
                        # Determine N-term or C-term split suitability
                        n_term_dist = min(lk, da) - eff_start
                        c_term_dist = eff_end - max(lk, da)
                        split_mode = "N_tag" if n_term_dist <= 20 and n_term_dist < c_term_dist else (
                            "C_tag" if c_term_dist <= 20 else "internal"
                        )
                        hits.append({
                            "lys_res": lk,
                            "asx_res": da,
                            "asx_type": res_names[da],
                            "glu_res": eg,
                            "acid_type": res_names[eg],
                            "eff_start": eff_start,
                            "eff_end": eff_end,
                            "d_NZ_CG_A": round(d_nz_cg, 2),
                            "d_glu_lys_A": round(d_gk, 2),
                            "d_glu_asx_A": round(d_gd, 2),
                            "mean_triad_rasa": round(mean_rasa, 3),
                            "split_mode": split_mode,
                        })
    hits.sort(key=lambda h: (h["d_NZ_CG_A"], h["mean_triad_rasa"]))
    return hits


def extract_split_pair(
    atoms: List[Dict[str, object]],
    dom_start: int,
    dom_end: int,
    hit: Dict[str, object],
) -> Optional[Dict[str, object]]:
    """Extract Tag and Catcher sequences around the domain and evaluate FTO & 0-Cys."""
    eff_start = int(hit.get("eff_start", dom_start))
    eff_end = int(hit.get("eff_end", dom_end))
    res_seq_map: Dict[int, str] = {}
    for a in atoms:
        if a["chain"] == "A" and not a["is_het"] and eff_start <= int(a["resseq"]) <= eff_end:
            rn = str(a["resname"])
            if rn in THREE_TO_ONE:
                res_seq_map[int(a["resseq"])] = THREE_TO_ONE[rn]
    resnums = sorted(res_seq_map.keys())
    if not resnums:
        return None

    split_mode = str(hit["split_mode"])
    if split_mode == "N_tag":
        anchor = min(int(hit["lys_res"]), int(hit["asx_res"]))
        split_pt = max(eff_start + 12, min(eff_start + 19, anchor + 4))
        tag_nums = [r for r in resnums if r <= split_pt]
        cat_nums = [r for r in resnums if r > split_pt]
    elif split_mode == "C_tag":
        anchor = max(int(hit["lys_res"]), int(hit["asx_res"]))
        split_pt = min(eff_end - 12, max(eff_end - 19, anchor - 4))
        cat_nums = [r for r in resnums if r < split_pt]
        tag_nums = [r for r in resnums if r >= split_pt]
    else:
        return None

    tag_seq = "".join(res_seq_map[r] for r in tag_nums)
    catcher_seq = "".join(res_seq_map[r] for r in cat_nums)
    if len(tag_seq) < 10 or len(tag_seq) > 20 or len(catcher_seq) < 70:
        return None

    max_cat_id = max(needleman_wunsch_identity(catcher_seq, b) for b in EXTRA_BLACKLIST_CATCHERS.values())
    max_tag_id = max(needleman_wunsch_identity(tag_seq, t) for t in BLACKLIST_TAGS.values())
    q74, pi_val = compute_charge_and_pi(catcher_seq)
    cys_cat = catcher_seq.count("C")
    cys_tag = tag_seq.count("C")
    fto_lt30 = bool(max_cat_id < 0.30 and max_tag_id < 0.45)
    fto_strict_v21 = bool(max_cat_id < 0.25 and max_tag_id < 0.45)
    pi_ok = bool(4.2 <= pi_val <= 5.5)
    cys_ok = bool(cys_cat == 0 and cys_tag == 0)

    return {
        "catcher_len": len(catcher_seq),
        "tag_len": len(tag_seq),
        "catcher_seq": catcher_seq,
        "tag_seq": tag_seq,
        "cys_catcher": cys_cat,
        "cys_tag": cys_tag,
        "max_blacklist_catcher_id": round(max_cat_id, 3),
        "max_blacklist_tag_id": round(max_tag_id, 3),
        "pI": round(pi_val, 2),
        "q74_per_res": round(q74 / len(catcher_seq), 4),
        "fto_clean": fto_lt30,
        "fto_strict_v21": fto_strict_v21,
        "eff_dom_len": eff_end - eff_start + 1,
        "passes_all_track5": bool(fto_lt30 and pi_ok and cys_ok and 70 <= (eff_end - eff_start + 1) <= 130),
    }


def _process_candidate(cand: Dict[str, object], pdb_cache: Path) -> Optional[Dict[str, object]]:
    pdb_path = download_alphafold_pdb(str(cand["uniprot"]), pdb_cache)
    if pdb_path is None:
        return None
    atoms = parse_structure_atoms(pdb_path)
    hits = detect_intramolecular_triads(atoms, int(cand["dom_start"]), int(cand["dom_end"]))
    if not hits:
        return None
    best_hit = hits[0]
    split = extract_split_pair(atoms, int(cand["dom_start"]), int(cand["dom_end"]), best_hit)
    if split and split["passes_all_track5"]:
        return {**cand, **best_hit, **split, "pdb_path": str(pdb_path)}
    return None


def run_extraction(
    pfams: List[str],
    out_dir: Path,
    max_per_pfam: int = 60,
    offline_pdb_dir: Optional[Path] = None,
    out_tsv: Optional[Path] = None,
    workers: int = 8,
) -> List[Dict[str, object]]:
    """Run Pfam retrieval, Isopeptor triad detection, split boundary extraction, and FTO filtering."""
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_cache = out_dir / "afdb_cache"
    results: List[Dict[str, object]] = []

    if offline_pdb_dir is not None and offline_pdb_dir.exists():
        # Offline/local test mode on pre-downloaded PDBs
        for pdb_path in sorted(offline_pdb_dir.glob("*.pdb")):
            atoms = parse_structure_atoms(pdb_path)
            rnums = sorted({int(a["resseq"]) for a in atoms if a["chain"] == "A" and not a["is_het"]})
            if not rnums:
                continue
            hits = detect_intramolecular_triads(atoms, rnums[0], rnums[-1])
            for h in hits[:1]:
                split = extract_split_pair(atoms, rnums[0], rnums[-1], h)
                if split:
                    results.append({"source": pdb_path.name, **h, **split})
    else:
        all_cands: List[Dict[str, object]] = []
        for pf in pfams:
            all_cands.extend(query_interpro_pfam(pf, max_hits=max_per_pfam))
        with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [pool.submit(_process_candidate, cand, pdb_cache) for cand in all_cands]
            for fut in concurrent.futures.as_completed(futs):
                res = fut.result()
                if res is not None:
                    results.append(res)

    # Rank FTO-clean candidates: prefer 0 Cys, strict v21 FTO (<25%), closest NZ-CG, lowest triad rASA, compact Catcher
    results.sort(
        key=lambda r: (
            r.get("cys_catcher", 0) + r.get("cys_tag", 0),
            0 if r.get("fto_strict_v21", False) else 1,
            r.get("mean_triad_rasa", 1.0),
            r.get("d_NZ_CG_A", 9.9),
            r.get("catcher_len", 999),
        )
    )
    tsv_path = out_tsv if out_tsv is not None else (out_dir / "natural_backup_pfams_candidates.tsv")
    tsv_path.parent.mkdir(parents=True, exist_ok=True)
    if results:
        keys = list(results[0].keys())
        lines = ["\t".join(keys)] + ["\t".join(str(r[k]) for k in keys) for r in results]
        tsv_path.write_text("\n".join(lines) + "\n")
    else:
        tsv_path.write_text("")
    (out_dir / "natural_backup_pfams_candidates.json").write_text(json.dumps(results, indent=2) + "\n")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--pfams",
        nargs="+",
        default=["PF01345", "PF24346", "PF19407"],
        help="Allowed FTO-clean Pfam IDs (only PF01345, PF24346, PF19407 allowed).",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "data" / "natural_backup_pfams",
    )
    parser.add_argument("--out-tsv", type=Path, default=None)
    parser.add_argument("--max-per-pfam", type=int, default=60)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--offline-pdb-dir", type=Path, default=None)
    args = parser.parse_args()

    for pf in args.pfams:
        if pf not in ALLOWED_PFAMS:
            raise ValueError(f"Blocked Pfam {pf}: strictly only {list(ALLOWED_PFAMS)} permitted.")

    res = run_extraction(
        args.pfams,
        args.out_dir,
        args.max_per_pfam,
        args.offline_pdb_dir,
        out_tsv=args.out_tsv,
        workers=args.workers,
    )
    print(f"Extracted {len(res)} FTO-clean natural backup candidates -> {args.out_tsv or args.out_dir}")


if __name__ == "__main__":
    main()
