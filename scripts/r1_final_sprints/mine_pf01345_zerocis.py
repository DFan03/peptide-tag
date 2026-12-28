#!/usr/bin/env python3
"""
Sprint 2: Widen InterPro PF01345 (max_hits=1000) with HARD `0 cis-Pro` (`|omega| > 90 deg`
on every Tag Proline), `0 Cys`, `FTO < 30%`, `L_c = 88-112 aa`, `AFDB triad_rASA <= 0.05`,
`>= 4` apolar lid contacts, 70% diversity clustering, and full Stage 0 CPU triage:
  CamSol_min7 + CamSol_struct + q7.4 + pI, ProDy GNM, 150 mM DH patch,
  ProteinMPNN/SolubleMPNN NLL, pyKVFinder + polar_intrusion + PROPKA3 Asp-acid gate.

Saves ranked `results/r1_final_sprints/sprint2_pf01345_zerocis_stage0.tsv`.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import json
import sys
import tempfile
import urllib.request
from pathlib import Path
from typing import Any

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from sprint2_utils import (  # noqa: E402
    APOLAR_RES_3,
    GATE_CUTOFFS,
    REPO_ROOT,
    THREE_TO_ONE,
    check_stage1_pka_chemistry_gate,
    compute_camsol_min7,
    compute_dihedral_deg,
    compute_fto_identities,
    compute_net_charge,
    compute_pi,
    compute_shrake_rupley_rasa,
    has_nglyc_sequon,
    needleman_wunsch_identity,
    parse_structure_atoms,
    run_mpnn_pykv_prody_batch,
    run_p3_and_propka_batch,
)

EXCLUDED_TAXA_SUBSTR = ("streptococc", "lactobacill", "staphylococc")
DEFAULT_AFDB_CACHE = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/afdb_cache")
DEFAULT_TIER1_SUMMARY = REPO_ROOT / "results" / "option1" / "partB_track5" / "tier1_summary.tsv"
DEFAULT_OUT_TSV = REPO_ROOT / "results" / "r1_final_sprints" / "sprint2_pf01345_zerocis_stage0.tsv"

# Verified failed (uniprot, dom_start) pairs from t5_r9..t5_r22
FALLBACK_FAILED_T5 = {
    ("A0A0D0GDP5", 217), ("A0A0C5BIR9", 631), ("A0A016QLI0", 204), ("A0A016QLQ3", 546),
    ("A0A0C1RIV2", 536), ("A0A066WSJ8", 328), ("A0A066WSJ8", 592), ("A0A0C5BIR9", 763),
    ("A0A066WS34", 44), ("A0A066WSJ8", 460), ("A0A073K967", 340), ("A0A066WSJ8", 830),
    ("A0A073K724", 469), ("A0A066WSJ8", 711),
}


def load_failed_t5_pairs(summary_tsv: Path) -> set[tuple[str, int]]:
    pairs = set(FALLBACK_FAILED_T5)
    if summary_tsv.exists():
        with summary_tsv.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if str(row.get("tier1_pass", "0")).strip() in ("0", "False", "false"):
                    up = str(row.get("uniprot", "")).strip()
                    ds = str(row.get("dom_start", "")).strip()
                    if up and ds.isdigit():
                        pairs.add((up, int(ds)))
    return pairs


def _fetch_json(url: str, timeout: int = 90, retries: int = 4) -> dict[str, Any]:
    import time
    last_exc: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except Exception as exc:
            last_exc = exc
            if attempt + 1 < retries:
                time.sleep(2.0 * (attempt + 1))
    assert last_exc is not None
    raise last_exc


def query_interpro_pf01345(
    *,
    max_hits: int = 1000,
    max_pages: int = 80,
    page_size: int = 25,
    excluded_pairs: set[tuple[str, int]] | None = None,
) -> list[dict[str, Any]]:
    """Query InterPro REST API for PF01345 domains (70-130 aa, full_len <= 1500, non-excluded taxa)."""
    candidates: list[dict[str, Any]] = []
    seen_domains: set[tuple[str, int, int]] = set()
    excl = excluded_pairs or set()
    next_url: str | None = (
        f"https://www.ebi.ac.uk/interpro/api/protein/uniprot/entry/pfam/PF01345/"
        f"?page_size={page_size}"
    )
    pages = 0
    while next_url and len(candidates) < max_hits and pages < max_pages:
        pages += 1
        try:
            data = _fetch_json(next_url, timeout=90, retries=4)
        except Exception as exc:
            print(f"[InterPro] Stop on page {pages}: {exc}", flush=True)
            break
        if pages % 10 == 0 or pages == 1:
            print(f"[InterPro] Page {pages}: total_cands={len(candidates)}", flush=True)
        for entry in data.get("results", []):
            meta = entry.get("metadata", {})
            acc = meta.get("accession")
            org = (meta.get("source_organism") or {}).get("scientificName", "")
            if not acc or any(bad in org.lower() for bad in EXCLUDED_TAXA_SUBSTR):
                continue
            length = int(meta.get("length", 0))
            if length <= 0 or length > 1500:
                continue
            for loc_entry in entry.get("entries", []):
                for loc in loc_entry.get("entry_protein_locations", []):
                    for frag in loc.get("fragments", []):
                        start = int(frag.get("start", 1))
                        end = int(frag.get("end", length))
                        dlen = end - start + 1
                        if not (70 <= dlen <= 130):
                            continue
                        if (acc, start) in excl or (acc, start, end) in seen_domains:
                            continue
                        seen_domains.add((acc, start, end))
                        candidates.append({
                            "pfam": "PF01345",
                            "uniprot": acc,
                            "organism": org,
                            "full_len": length,
                            "dom_start": start,
                            "dom_end": end,
                            "dom_len": dlen,
                        })
                        if len(candidates) >= max_hits:
                            break
                    if len(candidates) >= max_hits:
                        break
                if len(candidates) >= max_hits:
                    break
            if len(candidates) >= max_hits:
                break
        next_url = data.get("next")
    return candidates


def resolve_or_download_afdb_pdb(uniprot_acc: str, cache_dir: Path, *, allow_download: bool = True) -> Path | None:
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


def _detect_triads(atoms: list[dict[str, Any]], dom_start: int, dom_end: int) -> list[dict[str, Any]]:
    pad_start = max(1, dom_start - 10)
    pad_end = dom_end + 10
    dom_atoms = [
        a for a in atoms
        if a["chain"] == "A" and not a["is_het"] and pad_start <= int(a["resseq"]) <= pad_end
    ]
    if not dom_atoms:
        return []
    rasa = compute_shrake_rupley_rasa(dom_atoms, "A")

    by_res: dict[int, dict[str, np.ndarray]] = {}
    res_names: dict[int, str] = {}
    for a in dom_atoms:
        rnum = int(a["resseq"])
        res_names[rnum] = str(a["resname"])
        by_res.setdefault(rnum, {})[str(a["atom"])] = a["xyz"]

    lys_res = [r for r, rn in res_names.items() if rn == "LYS" and "NZ" in by_res[r]]
    asx_res = [r for r, rn in res_names.items() if rn in ("ASN", "ASP") and "CG" in by_res[r]]
    acid_res = [
        r for r, rn in res_names.items()
        if (rn == "GLU" and ("OE1" in by_res[r] or "OE2" in by_res[r]))
        or (rn == "ASP" and ("OD1" in by_res[r] or "OD2" in by_res[r]))
    ]

    hits: list[dict[str, Any]] = []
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
                        n_term_dist = min(lk, da) - eff_start
                        c_term_dist = eff_end - max(lk, da)
                        split_mode = (
                            "N_tag" if n_term_dist <= 20 and n_term_dist < c_term_dist
                            else ("C_tag" if c_term_dist <= 20 else "internal")
                        )
                        hits.append({
                            "lys_res": lk,
                            "asx_res": da,
                            "asx_type": res_names[da],
                            "glu_res": eg,
                            "acid_type": res_names[eg],
                            "eff_start": eff_start,
                            "eff_end": eff_end,
                            "d_NZ_CG_A": round(d_nz_cg, 3),
                            "d_glu_lys_A": round(d_gk, 3),
                            "d_glu_asx_A": round(d_gd, 3),
                            "mean_triad_rasa": round(mean_rasa, 4),
                            "split_mode": split_mode,
                        })
    hits.sort(key=lambda h: (h["d_NZ_CG_A"], h["mean_triad_rasa"]))
    return hits


def evaluate_afdb_candidate(
    cand: dict[str, Any],
    pdb_path: Path,
    *,
    allowed_pfams: tuple[str, ...] = ("PF01345",),
) -> dict[str, Any]:
    """
    Evaluate all Sprint 2 AFDB hard pre-filters on a single candidate.
    Always returns a diagnostic dict with `pass_all`, `reject_reason`, and all measured fields.
    """
    pfam = str(cand.get("pfam", "PF01345"))
    uniprot = str(cand["uniprot"])
    dom_start = int(cand["dom_start"])
    dom_end = int(cand["dom_end"])
    base = {
        "pfam": pfam,
        "uniprot": uniprot,
        "dom_start": dom_start,
        "dom_end": dom_end,
        "organism": cand.get("organism", ""),
        "full_len": int(cand.get("full_len", 0)),
        "pdb_path": str(pdb_path),
        "has_triad": False,
        "pass_size_cys_fto": False,
        "pass_zero_cis_pro": False,
        "pass_burial_and_lid": False,
        "pass_all": False,
        "reject_reason": "",
    }

    atoms = parse_structure_atoms(pdb_path)
    hits = _detect_triads(atoms, dom_start, dom_end)
    if not hits:
        base["reject_reason"] = "NO_TRIAD"
        return base

    best = hits[0]
    base.update(best)
    if best["split_mode"] not in ("N_tag", "C_tag"):
        base["reject_reason"] = f"SPLIT_MODE_{best['split_mode']}"
        return base

    eff_start = int(best["eff_start"])
    eff_end = int(best["eff_end"])
    res_seq_map: dict[int, str] = {}
    by_res_all: dict[int, dict[str, np.ndarray]] = {}
    res_names_all: dict[int, str] = {}
    for a in atoms:
        if a["chain"] == "A" and not a["is_het"]:
            rn_i = int(a["resseq"])
            rn_s = str(a["resname"])
            res_names_all[rn_i] = rn_s
            by_res_all.setdefault(rn_i, {})[str(a["atom"])] = a["xyz"]
            if eff_start <= rn_i <= eff_end and rn_s in THREE_TO_ONE:
                res_seq_map[rn_i] = THREE_TO_ONE[rn_s]

    resnums = sorted(res_seq_map.keys())
    if not resnums:
        base["reject_reason"] = "EMPTY_RESNUMS"
        return base

    split_mode = str(best["split_mode"])
    if split_mode == "N_tag":
        anchor = min(int(best["lys_res"]), int(best["asx_res"]))
        split_pt = max(eff_start + 12, min(eff_start + 19, anchor + 4))
        tag_nums = [r for r in resnums if r <= split_pt]
        cat_nums = [r for r in resnums if r > split_pt]
    else:
        anchor = max(int(best["lys_res"]), int(best["asx_res"]))
        split_pt = min(eff_end - 12, max(eff_end - 19, anchor - 4))
        cat_nums = [r for r in resnums if r < split_pt]
        tag_nums = [r for r in resnums if r >= split_pt]

    tag_seq = "".join(res_seq_map[r] for r in tag_nums)
    catcher_seq = "".join(res_seq_map[r] for r in cat_nums)
    base["tag_seq"] = tag_seq
    base["catcher_seq"] = catcher_seq
    base["tag_len"] = len(tag_seq)
    base["catcher_len"] = len(catcher_seq)
    base["tag_nums"] = tag_nums
    base["cat_nums"] = cat_nums
    base["has_triad"] = True

    # Tag Proline omega dihedrals on intact AFDB PDB
    tag_pros: list[dict[str, Any]] = []
    has_cis_pro = False
    for idx_t, r_k in enumerate(tag_nums, start=1):
        if res_names_all.get(r_k) != "PRO":
            continue
        r_prev = r_k - 1
        if (
            r_prev in by_res_all
            and "CA" in by_res_all[r_prev]
            and "C" in by_res_all[r_prev]
            and "N" in by_res_all.get(r_k, {})
            and "CA" in by_res_all.get(r_k, {})
        ):
            omega = compute_dihedral_deg(
                by_res_all[r_prev]["CA"],
                by_res_all[r_prev]["C"],
                by_res_all[r_k]["N"],
                by_res_all[r_k]["CA"],
            )
            is_cis = bool(abs(omega) <= 90.0)
        else:
            omega = float("nan")
            is_cis = False
        if is_cis:
            has_cis_pro = True
        tag_pros.append({"tag_pos": idx_t, "resnum": r_k, "omega_deg": round(omega, 2) if np.isfinite(omega) else None, "is_cis": is_cis})

    base["tag_pros"] = tag_pros
    base["n_tag_pros"] = len(tag_pros)
    base["n_internal_tag_pros"] = sum(1 for p in tag_pros if 1 < p["tag_pos"] < len(tag_nums))
    base["tag_pro_omegas_str"] = ";".join(
        f"P{p['tag_pos']}@{p['resnum']}={p['omega_deg']}" for p in tag_pros
    ) or "NONE"
    base["pass_zero_cis_pro"] = not has_cis_pro

    # Apolar lid contacts (>= 4 non-triad hydrophobic heavy atoms C/S of A,V,I,L,M,F,W,Y,P within 4.5 A of NZ or CG)
    triad_set = {int(best["lys_res"]), int(best["asx_res"]), int(best["glu_res"])}
    nz_pt = by_res_all[int(best["lys_res"])]["NZ"]
    cg_pt = by_res_all[int(best["asx_res"])]["CG"]
    lid_cnt = 0
    for a in atoms:
        if a["chain"] == "A" and not a["is_het"] and eff_start <= int(a["resseq"]) <= eff_end:
            if int(a["resseq"]) in triad_set:
                continue
            if str(a["resname"]) in APOLAR_RES_3 and str(a["elem"]) in ("C", "S"):
                if min(float(np.linalg.norm(a["xyz"] - nz_pt)), float(np.linalg.norm(a["xyz"] - cg_pt))) <= 4.5:
                    lid_cnt += 1
    base["apolar_lid_contacts"] = lid_cnt

    # Size, Cys, N-glycan, FTO
    max_cat_id, max_tag_id = compute_fto_identities(catcher_seq, tag_seq)
    cys_c = catcher_seq.count("C")
    cys_t = tag_seq.count("C")
    nglyc_c = int(has_nglyc_sequon(catcher_seq))
    nglyc_t = int(has_nglyc_sequon(tag_seq))
    len_ok = (
        GATE_CUTOFFS["L_catcher_min"] <= len(catcher_seq) <= GATE_CUTOFFS["L_catcher_max"]
        and GATE_CUTOFFS["L_tag_min"] <= len(tag_seq) <= GATE_CUTOFFS["L_tag_max"]
    )
    fto_ok = (
        max_cat_id < GATE_CUTOFFS["fto_catcher_max"]
        and max_tag_id < GATE_CUTOFFS["fto_tag_max"]
    )
    # Note: N-glycan sequon (`N-X-[S/T]`) is recorded as a mammalian-developability flag,
    # NOT a hard pre-filter kill on E. coli-expressed PF01345 orthologs (S2.1 verified).
    size_cys_fto_ok = bool(len_ok and cys_c == 0 and cys_t == 0 and fto_ok)
    burial_lid_ok = bool(
        float(best["mean_triad_rasa"]) <= GATE_CUTOFFS["afdb_triad_rasa_max"]
        and lid_cnt >= GATE_CUTOFFS["apolar_lid_contacts_min"]
    )

    base.update({
        "mean_triad_rasa": float(best["mean_triad_rasa"]),
        "cys_catcher": cys_c,
        "cys_tag": cys_t,
        "nglyc_catcher": nglyc_c,
        "nglyc_tag": nglyc_t,
        "max_blacklist_catcher_id": round(max_cat_id, 4),
        "max_blacklist_tag_id": round(max_tag_id, 4),
        "pass_size_cys_fto": size_cys_fto_ok,
        "pass_burial_and_lid": burial_lid_ok,
    })

    reasons = []
    if pfam not in allowed_pfams:
        reasons.append(f"DISALLOWED_PFAM_{pfam}")
    if not size_cys_fto_ok:
        if not len_ok:
            reasons.append(f"LEN_C{len(catcher_seq)}_T{len(tag_seq)}")
        if cys_c or cys_t:
            reasons.append("HAS_CYS")
        if not fto_ok:
            reasons.append(f"FTO_C{max_cat_id:.2f}_T{max_tag_id:.2f}")
    if has_cis_pro:
        reasons.append("CIS_PRO_TAG")
    if float(best["mean_triad_rasa"]) > GATE_CUTOFFS["afdb_triad_rasa_max"]:
        reasons.append(f"RASA_GT_{GATE_CUTOFFS['afdb_triad_rasa_max']}")
    if lid_cnt < GATE_CUTOFFS["apolar_lid_contacts_min"]:
        reasons.append(f"LID_LT_{GATE_CUTOFFS['apolar_lid_contacts_min']}")

    base["pass_all"] = len(reasons) == 0
    base["reject_reason"] = ";".join(reasons) if reasons else "PASS"
    return base


def cluster_by_identity(records: list[dict[str, Any]], thresh: float = 0.70) -> list[dict[str, Any]]:
    """Greedy 70% sequence identity clustering keeping highest-quality representative per cluster."""
    ordered = sorted(
        records,
        key=lambda r: (
            r["n_internal_tag_pros"],
            r["mean_triad_rasa"],
            -r["apolar_lid_contacts"],
            r["d_NZ_CG_A"],
            r["catcher_len"],
        ),
    )
    reps: list[dict[str, Any]] = []
    for rec in ordered:
        seq = rec["catcher_seq"]
        if any(needleman_wunsch_identity(seq, rep["catcher_seq"]) >= thresh for rep in reps):
            continue
        reps.append(rec)
    return reps


def _write_split_pdbs(rec: dict[str, Any], out_dir: Path) -> dict[str, Any]:
    """Write Catcher-only `apo_pdb` (Chain A, 1..Lc) and Catcher+Tag `holo_pdb` (Chain A + Chain B)."""
    uid = f"{rec['uniprot']}_{rec['dom_start']}"
    parser = Bio.PDB.PDBParser(QUIET=True)
    src_model = parser.get_structure("s", rec["pdb_path"])[0]["A"]
    cat_map = {int(r): i + 1 for i, r in enumerate(rec["cat_nums"])}
    tag_map = {int(r): i + 1 for i, r in enumerate(rec["tag_nums"])}

    def _remap(res_nums: list[int], new_chain_id: str) -> Bio.PDB.Chain.Chain:
        ch = Bio.PDB.Chain.Chain(new_chain_id)
        for new_idx, old_rn in enumerate(res_nums, start=1):
            src_r = src_model[old_rn]
            nr = Bio.PDB.Residue.Residue((" ", new_idx, " "), src_r.get_resname(), src_r.get_segid())
            for a in src_r:
                if (a.element or a.get_name()[0]).strip().upper() == "H":
                    continue
                na = Bio.PDB.Atom.Atom(
                    a.get_name(), a.get_coord(), a.get_bfactor(), a.get_occupancy(),
                    a.get_altloc(), a.get_fullname(), a.get_serial_number(), element=a.element,
                )
                nr.add(na)
            ch.add(nr)
        return ch

    apo_pdb = out_dir / f"{uid}_apo.pdb"
    holo_pdb = out_dir / f"{uid}_holo.pdb"
    io = Bio.PDB.PDBIO()

    s_apo = Bio.PDB.Structure.Structure("apo")
    m_apo = Bio.PDB.Model.Model(0)
    ch_a1 = _remap(rec["cat_nums"], "A")
    m_apo.add(ch_a1)
    s_apo.add(m_apo)
    io.set_structure(s_apo)
    io.save(str(apo_pdb))

    s_holo = Bio.PDB.Structure.Structure("holo")
    m_holo = Bio.PDB.Model.Model(0)
    ch_a2 = _remap(rec["cat_nums"], "A")
    ch_b2 = _remap(rec["tag_nums"], "B")
    m_holo.add(ch_a2)
    m_holo.add(ch_b2)
    s_holo.add(m_holo)
    io.set_structure(s_holo)
    io.save(str(holo_pdb))

    # Map triad indices in split (Chain A = Catcher, Chain B = Tag)
    def _map_res(old_rn: int) -> tuple[str, int]:
        if old_rn in cat_map:
            return "A", cat_map[old_rn]
        return "B", tag_map[old_rn]

    lys_ch, lys_idx = _map_res(int(rec["lys_res"]))
    asx_ch, asx_idx = _map_res(int(rec["asx_res"]))
    glu_ch, glu_idx = _map_res(int(rec["glu_res"]))

    # Cleft residues in Catcher (Chain A) within <= 5.0 A of Tag (Chain B)
    b_pts = np.asarray([a.get_coord() for r in ch_b2 for a in r], dtype=np.float64)
    cleft_res = []
    for r in ch_a2:
        a_pts = np.asarray([a.get_coord() for a in r], dtype=np.float64)
        if float(np.min(np.linalg.norm(a_pts[:, None, :] - b_pts[None, :, :], axis=2))) <= 5.0:
            cleft_res.append(int(r.id[1]))

    return {
        "uid": uid,
        "apo_pdb": str(apo_pdb),
        "holo_pdb": str(holo_pdb),
        "cleft_res": cleft_res,
        "lys_chain": lys_ch,
        "lys_idx": lys_idx,
        "asx_chain": asx_ch,
        "asx_idx": asx_idx,
        "glu_chain": glu_ch,
        "glu_idx": glu_idx,
    }


def score_stage0_survivors(records: list[dict[str, Any]], *, workers: int = 32) -> list[dict[str, Any]]:
    if not records:
        return []
    with tempfile.TemporaryDirectory(prefix="pf01345_s0_", dir="<DATA_ROOT>/tmp") as td_s:
        td = Path(td_s)
        tasks = [_write_split_pdbs(rec, td) for rec in records]
        p3_pk = run_p3_and_propka_batch(tasks, workers=workers)
        mp_kv = run_mpnn_pykv_prody_batch(tasks, run_mpnn=True, run_pykv=True)

    scored: list[dict[str, Any]] = []
    for rec, t in zip(records, tasks):
        uid = t["uid"]
        m1 = p3_pk.get(uid) or {}
        m2 = mp_kv.get(uid) or {}
        row = {**rec, **m1, **m2}
        # Assert zero Rosetta BUNS anywhere
        assert not any("buns" in k.lower() for k in row), "Banned Rosetta BUNS key detected"

        pka_pass, pka_reason = check_stage1_pka_chemistry_gate(
            acid_type=str(row.get("glu_type", rec["acid_type"])),
            cat_competent=int(row.get("cat_competent", 0)),
            d_nz_cg_A=float(row.get("d_nz_cg_A", 99.0)),
            propka_pka_acid=float(row.get("propka_pka_acid", float("nan"))),
            propka_dG_pH74_gated=float(row.get("propka_dG_pH74_gated", 99.0)),
        )
        row["pka_gate_pass"] = int(pka_pass)
        row["pka_gate_reason"] = pka_reason

        required_keys = (
            "camsol_min7", "camsol_intrinsic", "pI", "q74",
            "dh_max_neg_patch_A2", "dh_tot_neg_patch_A2",
            "gnm_cleft_core_ratio", "ProteinMPNN_NLL_res",
            "kv_vol_6A_nz", "py_polar_intrusion_5p5A",
        )
        fail_reasons: list[str] = []
        missing_keys = [k for k in required_keys if k not in row or row[k] is None]
        if missing_keys:
            fail_reasons.append(f"SCORING_ERROR({','.join(missing_keys[:3])})")
        else:
            if row["camsol_min7"] < GATE_CUTOFFS["camsol_min7_min"]:
                fail_reasons.append("CAMSOL_MIN7")
            if row["camsol_intrinsic"] < GATE_CUTOFFS["camsol_intrinsic_min"]:
                fail_reasons.append("CAMSOL_INTR")
            if row["pI"] > GATE_CUTOFFS["pi_max"]:
                fail_reasons.append("PI_GT_5.68")
            if not (GATE_CUTOFFS["q74_min"] <= row["q74"] <= GATE_CUTOFFS["q74_max"]):
                fail_reasons.append("Q74_WINDOW")
            if row["dh_max_neg_patch_A2"] > GATE_CUTOFFS["dh_max_neg_patch_max"]:
                fail_reasons.append("DH_MAX_NEG")
            if row["dh_tot_neg_patch_A2"] > GATE_CUTOFFS["dh_tot_neg_patch_max"]:
                fail_reasons.append("DH_TOT_NEG")
            if row["gnm_cleft_core_ratio"] > GATE_CUTOFFS["gnm_cleft_core_ratio_max"]:
                fail_reasons.append("GNM_RATIO")
            if row["ProteinMPNN_NLL_res"] < GATE_CUTOFFS["pmpnn_nll_min"]:
                fail_reasons.append("PMPNN_NLL")
            if row["kv_vol_6A_nz"] > GATE_CUTOFFS["kv_vol_6a_nz_max"]:
                fail_reasons.append("KV_VOL")
            if row["py_polar_intrusion_5p5A"] > GATE_CUTOFFS["py_polar_intrusion_max"]:
                fail_reasons.append("POLAR_INTR")
        if not pka_pass:
            fail_reasons.append(pka_reason)

        row["stage0_pass"] = int(len(fail_reasons) == 0)
        row["stage0_fail_reasons"] = ";".join(fail_reasons) if fail_reasons else "PASS"
        scored.append(row)

    scored.sort(
        key=lambda r: (
            -int(r["stage0_pass"]),
            int(r.get("n_internal_tag_pros", 99)),
            float(r.get("kv_vol_6A_nz", 9999.0)),
            float(r.get("mean_triad_rasa", 99.0)),
            float(r.get("dh_max_neg_patch_A2", 9999.0)),
            float(r.get("gnm_cleft_core_ratio", 99.0)),
            -float(r.get("camsol_min7", -99.0)),
            int(r.get("catcher_len", 999)),
        )
    )
    return scored


def _eval_cand_pdb(item: tuple[dict[str, Any], str | None]) -> dict[str, Any] | None:
    cand, p_str = item
    if not p_str:
        return None
    return evaluate_afdb_candidate(cand, Path(p_str), allowed_pfams=("PF01345",))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--max-hits", type=int, default=1000)
    ap.add_argument("--max-pages", type=int, default=80)
    ap.add_argument("--page-size", type=int, default=25)
    ap.add_argument("--afdb-cache", type=Path, default=DEFAULT_AFDB_CACHE)
    ap.add_argument("--tier1-summary", type=Path, default=DEFAULT_TIER1_SUMMARY)
    ap.add_argument("--out-tsv", type=Path, default=DEFAULT_OUT_TSV)
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--include-failed-t5", action="store_true")
    ap.add_argument("--no-download", action="store_true")
    ap.add_argument("--interpro-cache", type=Path, default=DEFAULT_AFDB_CACHE.parent / "pf01345_interpro_1000.json")
    args = ap.parse_args()

    excluded = set() if args.include_failed_t5 else load_failed_t5_pairs(args.tier1_summary)
    if args.interpro_cache.exists() and args.interpro_cache.stat().st_size > 100:
        fetched = [
            c for c in json.loads(args.interpro_cache.read_text(encoding="utf-8"))
            if (c["uniprot"], int(c["dom_start"])) not in excluded
        ][: args.max_hits]
        print(f"[PF01345] Loaded {len(fetched)} InterPro hits from cache {args.interpro_cache}", flush=True)
    else:
        print(f"[PF01345] Querying InterPro PF01345 (max_hits={args.max_hits}, page_size={args.page_size}, excl_failed_t5={len(excluded)})...", flush=True)
        fetched = query_interpro_pf01345(
            max_hits=args.max_hits,
            max_pages=args.max_pages,
            page_size=args.page_size,
            excluded_pairs=excluded,
        )
        if fetched:
            args.interpro_cache.parent.mkdir(parents=True, exist_ok=True)
            args.interpro_cache.write_text(json.dumps(fetched, indent=2) + "\n", encoding="utf-8")
    print(f"[PF01345] Fetched {len(fetched)} InterPro domain hits", flush=True)

    # Download/resolve AFDB PDBs (reuse cache)
    dl_workers = min(16, max(1, args.workers))
    pdb_map: dict[str, Path | None] = {}
    unique_accs = sorted({c["uniprot"] for c in fetched})
    with concurrent.futures.ThreadPoolExecutor(max_workers=dl_workers) as ex:
        futs = {
            ex.submit(resolve_or_download_afdb_pdb, acc, args.afdb_cache, allow_download=not args.no_download): acc
            for acc in unique_accs
        }
        for f in concurrent.futures.as_completed(futs):
            pdb_map[futs[f]] = f.result()

    n_pdb_ok = sum(1 for c in fetched if pdb_map.get(c["uniprot"]) is not None)
    print(f"[PF01345] AFDB PDBs resolved: {n_pdb_ok}/{len(fetched)} (unique={len(unique_accs)})", flush=True)

    # Pre-filter evaluation
    eval_inputs = [
        (c, str(pdb_map[c["uniprot"]]) if pdb_map.get(c["uniprot"]) is not None else None)
        for c in fetched
    ]
    evals: list[dict[str, Any]] = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=min(args.workers, 32)) as ex:
        for r in ex.map(_eval_cand_pdb, eval_inputs):
            if r is not None:
                evals.append(r)

    triad_hits = [r for r in evals if r["has_triad"]]
    size_cys_fto_hits = [r for r in triad_hits if r["pass_size_cys_fto"]]
    zerocis_hits = [r for r in size_cys_fto_hits if r["pass_zero_cis_pro"]]
    burial_lid_hits = [r for r in zerocis_hits if r["pass_burial_and_lid"]]
    clustered_hits = cluster_by_identity(burial_lid_hits, thresh=0.70)

    print(f"[PF01345] Scoring {len(clustered_hits)} clustered 0-cisPro dry-lid candidates through Stage 0 CPU...", flush=True)
    scored = score_stage0_survivors(clustered_hits, workers=min(args.workers, 32))
    n_stage0_pass = sum(1 for r in scored if int(r["stage0_pass"]) == 1)

    funnel_counts = {
        "fetched_interpro_domains": len(fetched),
        "afdb_pdb_resolved": n_pdb_ok,
        "has_triad_and_split": len(triad_hits),
        "pass_0cys_nglyc_len_fto30": len(size_cys_fto_hits),
        "pass_zero_cis_pro": len(zerocis_hits),
        "pass_triad_rASA_le_0p05_and_lid_ge_4": len(burial_lid_hits),
        "after_70pct_clustering": len(clustered_hits),
        "stage0_pass": n_stage0_pass,
    }
    print("[PF01345 FUNNEL COUNTS]", json.dumps(funnel_counts, indent=2), flush=True)

    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    cols = [
        "uniprot", "dom_start", "dom_end", "organism", "split_mode", "catcher_len", "tag_len",
        "acid_type", "asx_type", "d_NZ_CG_A", "mean_triad_rasa", "apolar_lid_contacts",
        "n_tag_pros", "n_internal_tag_pros", "tag_pro_omegas_str",
        "max_blacklist_catcher_id", "max_blacklist_tag_id",
        "camsol_intrinsic", "camsol_min7", "camsol_struct_sp", "q74", "pI",
        "dh_max_neg_patch_A2", "dh_tot_neg_patch_A2", "gnm_cleft_core_ratio",
        "ProteinMPNN_NLL_res", "SolubleMPNN_NLL_res",
        "kv_vol_6A_nz", "kv_surf_open_6A", "py_polar_intrusion_5p5A", "holo_mean_triad_rASA",
        "propka_pka_lys", "propka_pka_acid", "propka_dG_pH74", "propka_dG_pH74_gated",
        "pka_gate_pass", "pka_gate_reason", "stage0_pass", "stage0_fail_reasons",
        "tag_seq", "catcher_seq", "pdb_path",
    ]
    with args.out_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in scored:
            fmt = {}
            for c in cols:
                v = r.get(c, "")
                if isinstance(v, float):
                    fmt[c] = "" if not np.isfinite(v) else f"{v:.4f}"
                else:
                    fmt[c] = v
            w.writerow(fmt)

    counts_json = args.out_tsv.with_name("sprint2_pf01345_funnel_counts.json")
    counts_json.write_text(json.dumps(funnel_counts, indent=2) + "\n", encoding="utf-8")
    print(f"[PF01345] Wrote {len(scored)} rows -> {args.out_tsv}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
