#!/usr/bin/env python3
"""Quantitative FTO Sequence Alignment & Patent Claim-Overlap Auditor.

Runs strictly on `work` over:
1. All 66 candidate Catchers & Tags (`our_candidates_catalog.json`).
2. Deduplicated patented + prior-art sequences (`spy_patented_seqs.json` +
   `competitor_patented_seqs.json`), separating exact AA sequences from
   UNVERIFIED placeholders and evaluating explicit patented Markush regexes.
3. All 202 archived natural clusters (`exhaustive_full_summary_clustered.json`).

Computes Global NW (BLOSUM62 open=-10, extend=-0.5 AND simple match=1/mismatch=0/gap=-1)
under 3 denominators (min_len, q_len, aln_len), Local SW (BLOSUM62 open=-10, extend=-0.5),
max exact contiguous k-mer, ungapped sliding-window identity (for Tags <= 20 aa),
and margin to claimed_min_identity_pct (default 70.0%).

To prevent the mathematical subsequence-scattering artifact when sequence lengths
differ by >2.5x (e.g., 14-aa Tag vs 705-aa precursor or 100-aa Catcher vs 12-aa Tag),
ranking & claim-margin evaluation uses `effective_identity_pct`:
  - if max_len / min_len <= 2.5: max(global_id_min_len_b62, local_id_over_min_len, [max_ungapped_q_id for tags])
  - if max_len / min_len >  2.5: max(local_id_over_min_len, [max_ungapped_q_id for tags])
while still recording all raw global (BLOSUM62 & simple) metrics in full.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import statistics
import time
from pathlib import Path
from typing import Any

from Bio.Align import PairwiseAligner, substitution_matrices

PURE_AA_RE = re.compile(r"^[ACDEFGHIKLMNPQRSTVWY]+$")

SPY_ESTATE_PATENT_HINTS = (
    "WO2011098772", "WO2011/098772", "US9547003", "US10247727", "US10527609", "EP2534484",
    "WO2016193746", "WO2016/193746", "US10526379", "EP3303374",
    "WO2018197854", "WO2018/197854", "US11059867", "US11873323", "EP3615556",
    "WO2018189517", "WO2018/189517", "US10889622",
    "WO2020183198", "WO2020/183198", "US11407786", "US12466861",
    "WO2020115252", "WO2020/115252", "US12275762", "EP3891172",
    "WO2022214795", "WO2022/214795", "US20240182530",
    "WO2023099876", "WO2023/099876", "EP4441079", "US20250002528",
    "WO2025046229", "WO2025/046229",
    "WO2025074091", "WO2025/074091", "EP4771037",
    "CN111073925", "CN110272913",
)

MARKUSH_REGEXES: list[dict[str, str]] = [
    {
        "name": "SpyTag002_WO2018_Markush_SEQ1",
        "pattern": r"(?:R?G?)?VP[HT]IVMVD[AGV]YK[RK]YK",
        "patent": "WO2018/197854A1 / US11059867B2",
    },
    {
        "name": "SpyTag001_003_core_9mer",
        "pattern": r"[AVP][HT]IVMVD[AGV]YK",
        "patent": "WO2011/098772A1 / WO2018/197854A1 / WO2020/183198A1",
    },
    {
        "name": "SpyTag_5mer_core",
        "pattern": r"IVMVD",
        "patent": "SpyTag001-003 / SdyTag / GvTag core motif",
    },
    {
        "name": "SnoopTag_Markush",
        "pattern": r"KLG[DS]IEFIKVNK",
        "patent": "WO2016/193746A1 / WO2018/189517A1",
    },
    {
        "name": "DogTag_R2Tag_full",
        "pattern": r"DIPA[TG]YEFT[DN][GD]KHYITNEPIPPK",
        "patent": "WO2022/214795A1 / WO2016/193746A1",
    },
    {
        "name": "DogTag_core_11mer",
        "pattern": r"YEFT[DN][GD]KHYITN",
        "patent": "WO2022/214795A1",
    },
    {
        "name": "Isopeptag_core",
        "pattern": r"TDKDMTITFTNKKD[FA]E",
        "patent": "WO2011/098772A1 / US10527609B2",
    },
    {
        "name": "SdyTag_core",
        "pattern": r"[DA]PIVM[IV]D[ND][DK]KP[IL]T",
        "patent": "WO2021/224451A1",
    },
    {
        "name": "Rum2Tag_core",
        "pattern": r"GTPIVIMVDEAKPSLP",
        "patent": "WO2021/224451A1",
    },
    {
        "name": "GvTag_PsTag_SaTag_core",
        "pattern": r"(?:KVG)?NTIVMVDKLK[EK][VLTP]P",
        "patent": "CN113621031A / WO2022/222700A1",
    },
    {
        "name": "LagTag_core",
        "pattern": r"PSMTLRVIKQDN",
        "patent": "CN115975055B",
    },
    {
        "name": "EsterTag_ETag",
        "pattern": r"DKKHEVEHKDPKDKSQTFVVK",
        "patent": "US11807671B2",
    },
    {
        "name": "ReverseTag_core",
        "pattern": r"DTKQVVKHEDKNDKAQTLIVEKPNR",
        "patent": "CN117417459B",
    },
    {
        "name": "KTag_core",
        "pattern": r"ATHIKFSKRD",
        "patent": "WO2016/193746A1",
    },
    {
        "name": "BDTag_core",
        "pattern": r"ATHIKFSKRDEDGKELAGATMELRD",
        "patent": "CN111073925B / WO2011/098772A1",
    },
    {
        "name": "FbaB_CnaB2_K_loop_motif",
        "pattern": r"AT[HT]IKF[SH][KR][RKHD][DE]",
        "patent": "SpyCatcher/SdyCatcher/SpySwitch K31 active-site motif",
    },
    {
        "name": "RrgA_D4_core_motif",
        "pattern": r"PLRGAVFSLQKQHPDYPDIYGAIDQNG",
        "patent": "Snoop/Dog/R2Catcher RrgA D4 core",
    },
    {
        "name": "Cpe0147_ester_motif",
        "pattern": r"(?:NGSGQWELDFGN|SGEGEWKLNFGK)",
        "patent": "US11807671B2 / CN117417459B",
    },
]
COMPILED_MARKUSH = [{**m, "regex": re.compile(m["pattern"])} for m in MARKUSH_REGEXES]


def parse_claimed_min_pct(val: Any) -> float:
    if val is None:
        return 70.0
    if isinstance(val, (int, float)):
        return float(val)
    nums = [float(x) for x in re.findall(r"(\d+(?:\.\d+)?)\s*%", str(val))]
    return min(nums) if nums else 70.0


def infer_spy_role(name: str, seq: str) -> str:
    nl = name.lower()
    if "spy0128" in nl and "pilin-c" not in nl and "isopeptag" not in nl:
        return "precursor"
    if "fbab cnab2" in nl or "doublecatcher" in nl:
        return "precursor"
    if len(seq) <= 30 and ("tag" in nl or "isopeptag" in nl or "ktag" in nl or "bdtag" in nl):
        return "tag"
    return "catcher"


def classify_source_group(patent_id: str, source_file: str, name: str) -> tuple[bool, str]:
    pid_u = (patent_id or "").upper()
    if "UNPATENTED" in pid_u:
        return False, "unpatented_prior_art"
    if source_file == "spy_patented_seqs.json":
        return True, "spy_estate"
    if any(h.upper() in pid_u for h in SPY_ESTATE_PATENT_HINTS):
        return True, "spy_estate"
    nl = name.lower()
    if any(k in nl for k in ("spy", "snoop", "dog", "lemon", "pilin-c", "isopeptag", "bdtag", "ngtag", "r2catcher", "r2tag")):
        if "rum2tag" not in nl:
            return True, "spy_estate"
    return True, "non_spy_competitor"


def load_and_dedup_patents(spy_path: Path, comp_path: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    raw_records: list[dict[str, Any]] = []

    for rec in json.loads(spy_path.read_text()):
        seq = (rec.get("sequence") or "").strip().upper()
        name = rec.get("name", "")
        pid = rec.get("patent_id", "")
        is_pat, grp = classify_source_group(pid, "spy_patented_seqs.json", name)
        raw_records.append({
            "source_file": "spy_patented_seqs.json",
            "name": name,
            "patent_id": pid,
            "role": infer_spy_role(name, seq),
            "sequence": seq,
            "claimed_min_identity_pct": parse_claimed_min_pct(rec.get("claimed_min_identity_pct")),
            "is_patented": is_pat,
            "source_group": grp,
        })

    for rec in json.loads(comp_path.read_text()):
        seq = (rec.get("sequence") or "").strip().upper()
        name = rec.get("system_name", "")
        pid = rec.get("patent_id", "")
        is_pat, grp = classify_source_group(pid, "competitor_patented_seqs.json", name)
        raw_records.append({
            "source_file": "competitor_patented_seqs.json",
            "name": name,
            "patent_id": pid,
            "role": rec.get("role", "catcher"),
            "sequence": seq,
            "claimed_min_identity_pct": parse_claimed_min_pct(rec.get("claimed_min_identity_pct")),
            "is_patented": is_pat,
            "source_group": grp,
        })

    excluded_unverified: list[dict[str, Any]] = []
    by_seq: dict[str, dict[str, Any]] = {}

    for r in raw_records:
        seq = r["sequence"]
        if not PURE_AA_RE.match(seq):
            excluded_unverified.append({
                "source_file": r["source_file"],
                "name": r["name"],
                "patent_id": r["patent_id"],
                "raw_sequence": seq,
            })
            continue
        if seq not in by_seq:
            by_seq[seq] = {
                "seq": seq,
                "length": len(seq),
                "primary_name": r["name"].split(" (")[0].strip(),
                "names": [r["name"]],
                "patent_ids": [r["patent_id"]],
                "source_files": [r["source_file"]],
                "roles": [r["role"]],
                "claimed_min_identity_pct": r["claimed_min_identity_pct"],
                "is_patented": r["is_patented"],
                "source_group": r["source_group"],
            }
        else:
            cur = by_seq[seq]
            for field, key in (("names", "name"), ("patent_ids", "patent_id"), ("source_files", "source_file"), ("roles", "role")):
                if r[key] not in cur[field]:
                    cur[field].append(r[key])
            cur["claimed_min_identity_pct"] = min(cur["claimed_min_identity_pct"], r["claimed_min_identity_pct"])
            cur["is_patented"] = cur["is_patented"] or r["is_patented"]
            if cur["source_group"] != "spy_estate" and r["source_group"] == "spy_estate":
                cur["source_group"] = "spy_estate"
            elif cur["source_group"] == "unpatented_prior_art" and r["is_patented"]:
                cur["source_group"] = r["source_group"]

    dedup_list = list(by_seq.values())
    for d in dedup_list:
        if "tag" in d["roles"]:
            d["role"] = "tag"
        elif "catcher" in d["roles"]:
            d["role"] = "catcher"
        else:
            d["role"] = "precursor"
        d["patent_id_str"] = " | ".join(d["patent_ids"])
    return dedup_list, excluded_unverified


def make_aligners() -> tuple[PairwiseAligner, PairwiseAligner, PairwiseAligner]:
    blosum62 = substitution_matrices.load("BLOSUM62")

    nw_b62 = PairwiseAligner()
    nw_b62.mode = "global"
    nw_b62.substitution_matrix = blosum62
    nw_b62.open_gap_score = -10.0
    nw_b62.extend_gap_score = -0.5

    nw_simple = PairwiseAligner()
    nw_simple.mode = "global"
    nw_simple.match_score = 1.0
    nw_simple.mismatch_score = 0.0
    nw_simple.open_gap_score = -1.0
    nw_simple.extend_gap_score = -1.0

    sw_b62 = PairwiseAligner()
    sw_b62.mode = "local"
    sw_b62.substitution_matrix = blosum62
    sw_b62.open_gap_score = -10.0
    sw_b62.extend_gap_score = -0.5

    return nw_b62, nw_simple, sw_b62


def max_exact_kmer(q: str, t: str) -> tuple[int, str]:
    lq, lt = len(q), len(t)
    if lq == 0 or lt == 0:
        return 0, ""
    best_len = 0
    best_sub = ""
    prev = [0] * (lt + 1)
    for i in range(1, lq + 1):
        qi = q[i - 1]
        curr = [0] * (lt + 1)
        for j in range(1, lt + 1):
            if qi == t[j - 1]:
                val = prev[j - 1] + 1
                curr[j] = val
                if val > best_len:
                    best_len = val
                    best_sub = q[i - val : i]
        prev = curr
    return best_len, (best_sub if best_len >= 4 else "")


def best_ungapped_window(q: str, t: str) -> tuple[int, float, float]:
    lq, lt = len(q), len(t)
    if lq == 0 or lt == 0:
        return 0, 0.0, 0.0
    short, long_s = (q, t) if lq <= lt else (t, q)
    ls, ll = len(short), len(long_s)
    best_m = 0
    for offset in range(ll - ls + 1):
        seg = long_s[offset : offset + ls]
        m = sum(1 for a, b in zip(short, seg) if a == b)
        if m > best_m:
            best_m = m
            if best_m == ls:
                break
    return best_m, 100.0 * best_m / min(lq, lt), 100.0 * best_m / lq


def align_pair(
    q: str,
    t: str,
    nw_b62: PairwiseAligner,
    nw_simple: PairwiseAligner,
    sw_b62: PairwiseAligner,
    compute_ungapped: bool = False,
) -> dict[str, Any]:
    lq, lt = len(q), len(t)
    min_len = min(lq, lt)
    len_ratio = max(lq, lt) / min_len

    aln_b = nw_b62.align(q, t)[0]
    m_b = aln_b.counts().identities
    cols_b = aln_b.shape[1]

    aln_s = nw_simple.align(q, t)[0]
    m_s = aln_s.counts().identities
    cols_s = aln_s.shape[1]

    sw_res = sw_b62.align(q, t)
    if len(sw_res) > 0:
        aln_l = sw_res[0]
        m_l = aln_l.counts().identities
        cols_l = aln_l.shape[1]
    else:
        m_l = 0
        cols_l = 0

    kmer_len, kmer_seq = max_exact_kmer(q, t)

    g_min_b = 100.0 * m_b / min_len
    g_q_b = 100.0 * m_b / lq
    g_aln_b = 100.0 * m_b / cols_b if cols_b else 0.0

    g_min_s = 100.0 * m_s / min_len
    g_q_s = 100.0 * m_s / lq
    g_aln_s = 100.0 * m_s / cols_s if cols_s else 0.0

    l_min = 100.0 * m_l / min_len
    l_aln = (100.0 * m_l / cols_l) if cols_l > 0 else 0.0

    if compute_ungapped:
        um, uid_min, uid_q = best_ungapped_window(q, t)
    else:
        um, uid_min, uid_q = None, None, None

    comparable_length = len_ratio <= 2.5
    if comparable_length:
        eff_id = max(g_min_b, l_min)
    else:
        eff_id = l_min
    if compute_ungapped and uid_q is not None:
        eff_id = max(eff_id, uid_q)

    return {
        "len_ratio": round(len_ratio, 2),
        "comparable_length": comparable_length,
        "global_matches_b62": int(m_b),
        "global_aln_len_b62": int(cols_b),
        "global_id_min_len_b62": round(g_min_b, 2),
        "global_id_q_len_b62": round(g_q_b, 2),
        "global_id_aln_len_b62": round(g_aln_b, 2),
        "global_matches_simple": int(m_s),
        "global_aln_len_simple": int(cols_s),
        "global_id_min_len_simple": round(g_min_s, 2),
        "global_id_q_len_simple": round(g_q_s, 2),
        "global_id_aln_len_simple": round(g_aln_s, 2),
        "local_matches": int(m_l),
        "local_aln_len": int(cols_l),
        "local_id_over_min_len": round(l_min, 2),
        "local_id_over_aln": round(l_aln, 2),
        "max_exact_kmer": int(kmer_len),
        "max_exact_kmer_seq": kmer_seq,
        "max_ungapped_matches": int(um) if um is not None else None,
        "max_ungapped_id": round(uid_min, 2) if uid_min is not None else None,
        "max_ungapped_q_id": round(uid_q, 2) if uid_q is not None else None,
        "effective_identity_pct": round(eff_id, 2),
    }


def check_markush(seq: str) -> list[str]:
    return [m["name"] for m in COMPILED_MARKUSH if m["regex"].search(seq)]


def role_matches_target(cand_type: str, pat_role: str) -> bool:
    if cand_type == "catcher":
        return pat_role in ("catcher", "precursor")
    return pat_role in ("tag", "precursor")


def summarize_hit(rec: dict[str, Any] | None) -> dict[str, Any] | None:
    if rec is None:
        return None
    return {
        "pat_name": rec["pat"]["primary_name"],
        "pat_names_all": rec["pat"]["names"],
        "patent_id": rec["pat"]["patent_id_str"],
        "source_group": rec["pat"]["source_group"],
        "pat_role": rec["pat"]["role"],
        "pat_len": rec["pat"]["length"],
        "claimed_min_identity_pct": rec["pat"]["claimed_min_identity_pct"],
        "margin_to_claim_pct": rec["margin_to_claim_pct"],
        **rec["metrics"],
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", default="<DATA_ROOT>/peptide_tag/tmp_fto_audit")
    ap.add_argument(
        "--clusters-json",
        default="<DATA_ROOT>/protein-design/peptide_tag/results/r1_final_sprints/natural_isopeptide_catalog_2026-12-16/exhaustive_full_summary_clustered.json",
    )
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/tmp_fto_audit/out")
    args = ap.parse_args()

    t0 = time.time()
    work_dir = Path(args.work_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    cat = json.loads((work_dir / "our_candidates_catalog.json").read_text())
    entries = cat["entries"]
    patents, excluded_unverified = load_and_dedup_patents(
        work_dir / "spy_patented_seqs.json",
        work_dir / "competitor_patented_seqs.json",
    )

    nw_b62, nw_simple, sw_b62 = make_aligners()

    cand_results: list[dict[str, Any]] = []
    tsv_rows: list[dict[str, Any]] = []

    for c in entries:
        q = c["seq"].strip().upper()
        ctype = c["component_type"]
        is_short_tag = (ctype == "tag" or len(q) <= 20)
        markush_hits = check_markush(q)

        pair_recs: list[dict[str, Any]] = []
        for p in patents:
            m = align_pair(q, p["seq"], nw_b62, nw_simple, sw_b62, compute_ungapped=is_short_tag)
            claim_pct = p["claimed_min_identity_pct"]
            margin = round(claim_pct - m["effective_identity_pct"], 2)
            pair_recs.append({
                "pat": p,
                "metrics": m,
                "margin_to_claim_pct": margin,
                "same_role": role_matches_target(ctype, p["role"]),
            })

        patented_recs = [r for r in pair_recs if r["pat"]["is_patented"]]
        prior_art_recs = [r for r in pair_recs if not r["pat"]["is_patented"]]

        def best_by_eff(recs: list[dict[str, Any]]) -> dict[str, Any] | None:
            if not recs:
                return None
            return max(
                recs,
                key=lambda r: (
                    r["metrics"]["effective_identity_pct"],
                    r["metrics"]["local_id_over_min_len"],
                    r["metrics"]["max_exact_kmer"],
                    -r["pat"]["claimed_min_identity_pct"],
                ),
            )

        worst_all_pat = best_by_eff(patented_recs)
        worst_same_role_pat = best_by_eff([r for r in patented_recs if r["same_role"]])
        worst_comp_len_pat = best_by_eff([r for r in patented_recs if r["metrics"]["comparable_length"]])
        worst_spy = best_by_eff([r for r in patented_recs if r["pat"]["source_group"] == "spy_estate"])
        worst_nonspy = best_by_eff([r for r in patented_recs if r["pat"]["source_group"] == "non_spy_competitor"])
        worst_prior = best_by_eff(prior_art_recs)
        cross_role_tag_catcher = (
            best_by_eff([r for r in patented_recs if r["pat"]["role"] == "catcher"])
            if ctype == "tag"
            else None
        )

        tightest_margin_rec = min(patented_recs, key=lambda r: r["margin_to_claim_pct"])

        top3_patents = sorted(
            patented_recs,
            key=lambda r: (
                r["metrics"]["effective_identity_pct"],
                r["metrics"]["local_id_over_min_len"],
                r["metrics"]["max_exact_kmer"],
            ),
            reverse=True,
        )[:3]

        top3_all_incl_prior = sorted(
            pair_recs,
            key=lambda r: (
                r["metrics"]["effective_identity_pct"],
                r["metrics"]["local_id_over_min_len"],
                r["metrics"]["max_exact_kmer"],
            ),
            reverse=True,
        )[:3]

        w_pct = worst_all_pat["metrics"]["effective_identity_pct"]
        min_margin = tightest_margin_rec["margin_to_claim_pct"]
        if min_margin <= 0.0 or w_pct >= 70.0 or markush_hits:
            fto_flag = "HIGH_RISK_CLAIM_OVERLAP"
        elif w_pct >= 50.0:
            fto_flag = "REVIEW_GE50_LOCAL_OR_TAG"
        elif w_pct >= 35.0:
            fto_flag = "WATCH_35_TO_50"
        else:
            fto_flag = "CLEAR_LT35"

        cand_obj = {
            "entry_id": c["entry_id"],
            "bucket": c["bucket"],
            "component_type": ctype,
            "status": c.get("status", ""),
            "length": len(q),
            "seq": q,
            "markush_hits": markush_hits,
            "fto_flag": fto_flag,
            "worst_case_all_patents": summarize_hit(worst_all_pat),
            "worst_case_same_role_or_precursor": summarize_hit(worst_same_role_pat),
            "worst_case_comparable_length_patent": summarize_hit(worst_comp_len_pat),
            "worst_case_spy_estate": summarize_hit(worst_spy),
            "worst_case_non_spy_competitor": summarize_hit(worst_nonspy),
            "worst_case_unpatented_prior_art": summarize_hit(worst_prior),
            "cross_role_tag_vs_catcher": summarize_hit(cross_role_tag_catcher),
            "lowest_margin_to_claim": summarize_hit(tightest_margin_rec),
            "top3_closest_patents": [summarize_hit(r) for r in top3_patents],
            "top3_closest_including_prior_art": [summarize_hit(r) for r in top3_all_incl_prior],
        }
        cand_results.append(cand_obj)

        wm = worst_all_pat["metrics"]
        wsr = worst_same_role_pat["metrics"]
        tsv_rows.append({
            "entry_id": c["entry_id"],
            "bucket": c["bucket"],
            "component_type": ctype,
            "status": c.get("status", ""),
            "length": len(q),
            "worst_patent_name": worst_all_pat["pat"]["primary_name"],
            "worst_patent_group": worst_all_pat["pat"]["source_group"],
            "worst_patent_role": worst_all_pat["pat"]["role"],
            "worst_patent_len": worst_all_pat["pat"]["length"],
            "worst_patent_id": worst_all_pat["pat"]["patent_id_str"],
            "effective_identity_pct": wm["effective_identity_pct"],
            "global_id_min_len_b62": wm["global_id_min_len_b62"],
            "global_id_min_len_simple": wm["global_id_min_len_simple"],
            "global_id_q_len_b62": wm["global_id_q_len_b62"],
            "global_id_aln_len_b62": wm["global_id_aln_len_b62"],
            "local_id_over_min_len": wm["local_id_over_min_len"],
            "local_id_over_aln": wm["local_id_over_aln"],
            "local_aln_len": wm["local_aln_len"],
            "max_exact_kmer": wm["max_exact_kmer"],
            "max_exact_kmer_seq": wm["max_exact_kmer_seq"],
            "max_ungapped_id": "" if wm["max_ungapped_id"] is None else wm["max_ungapped_id"],
            "max_ungapped_q_id": "" if wm["max_ungapped_q_id"] is None else wm["max_ungapped_q_id"],
            "worst_claimed_min_pct": worst_all_pat["pat"]["claimed_min_identity_pct"],
            "margin_to_claim_pct": worst_all_pat["margin_to_claim_pct"],
            "worst_same_role_name": worst_same_role_pat["pat"]["primary_name"],
            "worst_same_role_eff_pct": wsr["effective_identity_pct"],
            "worst_comp_len_name": worst_comp_len_pat["pat"]["primary_name"] if worst_comp_len_pat else "",
            "worst_comp_len_g_min_pct": worst_comp_len_pat["metrics"]["global_id_min_len_b62"] if worst_comp_len_pat else "",
            "worst_comp_len_g_aln_pct": worst_comp_len_pat["metrics"]["global_id_aln_len_b62"] if worst_comp_len_pat else "",
            "tightest_claim_patent": tightest_margin_rec["pat"]["primary_name"],
            "tightest_margin_pct": tightest_margin_rec["margin_to_claim_pct"],
            "worst_spy_name": worst_spy["pat"]["primary_name"] if worst_spy else "",
            "worst_spy_eff_pct": worst_spy["metrics"]["effective_identity_pct"] if worst_spy else "",
            "worst_nonspy_name": worst_nonspy["pat"]["primary_name"] if worst_nonspy else "",
            "worst_nonspy_eff_pct": worst_nonspy["metrics"]["effective_identity_pct"] if worst_nonspy else "",
            "worst_prior_art_name": worst_prior["pat"]["primary_name"] if worst_prior else "",
            "worst_prior_art_eff_pct": worst_prior["metrics"]["effective_identity_pct"] if worst_prior else "",
            "markush_hits": ";".join(markush_hits),
            "fto_flag": fto_flag,
        })

    matrix_out = {
        "metadata": {
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "candidate_count": len(entries),
            "raw_patent_entries": 27 + 48,
            "dedup_sequence_entries_total": len(patents),
            "dedup_patented_entries": sum(1 for p in patents if p["is_patented"]),
            "dedup_unpatented_prior_art_entries": sum(1 for p in patents if not p["is_patented"]),
            "excluded_unverified_placeholders": excluded_unverified,
            "markush_regex_count": len(MARKUSH_REGEXES),
            "markush_regexes": MARKUSH_REGEXES,
            "alignment_params": {
                "global_blosum62": {"mode": "global", "matrix": "BLOSUM62", "open": -10.0, "extend": -0.5},
                "global_simple": {"mode": "global", "match": 1.0, "mismatch": 0.0, "open": -1.0, "extend": -1.0},
                "local_blosum62": {"mode": "local", "matrix": "BLOSUM62", "open": -10.0, "extend": -0.5},
                "comparable_length_max_ratio": 2.5,
                "default_claimed_min_identity_pct": 70.0,
            },
        },
        "dedup_patent_catalog": patents,
        "candidates": cand_results,
    }
    (out_dir / "fto_alignment_matrix.json").write_text(json.dumps(matrix_out, indent=2))

    tsv_fields = list(tsv_rows[0].keys())
    with open(out_dir / "fto_alignment_summary.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=tsv_fields, delimiter="\t")
        w.writeheader()
        w.writerows(tsv_rows)

    # 202-cluster sweep
    clusters = json.loads(Path(args.clusters_json).read_text())
    patented_only = [p for p in patents if p["is_patented"]]
    prior_only = [p for p in patents if not p["is_patented"]]
    pat_catchers = [p for p in patented_only if p["role"] in ("catcher", "precursor")]
    pat_tags = [p for p in patented_only if p["role"] in ("tag", "precursor")]

    def pct_stats(vals: list[float]) -> dict[str, float]:
        s = sorted(vals)
        n = len(s)
        return {
            "count": n,
            "min": round(s[0], 2),
            "median": round(statistics.median(s), 2),
            "p90": round(s[min(n - 1, int(0.9 * (n - 1)))], 2),
            "max": round(s[-1], 2),
        }

    c_comp_global_vals: list[float] = []
    c_comp_aln_vals: list[float] = []
    c_local_vals: list[float] = []
    c_eff_vals: list[float] = []

    t_comp_global_vals: list[float] = []
    t_local_vals: list[float] = []
    t_ungap_vals: list[float] = []
    t_eff_vals: list[float] = []

    catcher_flagged_ge35g_or_ge50l: list[dict[str, Any]] = []
    tag_flagged_ge35g_or_ge50l: list[dict[str, Any]] = []
    tag_ge50_clusters: list[dict[str, Any]] = []
    cluster_markush_hits: list[dict[str, Any]] = []
    prior_art_flagged: list[dict[str, Any]] = []

    for cl in clusters:
        cseq = cl["catcher_seq"].strip().upper()
        tseq = cl["tag_seq"].strip().upper()
        cid = f"{cl['uniprot']}_{cl['dom_start']}"

        mh_c = check_markush(cseq)
        mh_t = check_markush(tseq)
        if mh_c or mh_t:
            cluster_markush_hits.append({"cluster_id": cid, "pfam": cl.get("pfam"), "catcher_hits": mh_c, "tag_hits": mh_t})

        # Catcher sweep against patented Catchers & precursors
        best_c_comp = None
        best_c_loc = None
        best_c_eff = None
        for p in pat_catchers:
            m = align_pair(cseq, p["seq"], nw_b62, nw_simple, sw_b62, compute_ungapped=False)
            if m["comparable_length"]:
                if best_c_comp is None or m["global_id_min_len_b62"] > best_c_comp["m"]["global_id_min_len_b62"]:
                    best_c_comp = {"pat": p, "m": m}
            if best_c_loc is None or m["local_id_over_min_len"] > best_c_loc["m"]["local_id_over_min_len"]:
                best_c_loc = {"pat": p, "m": m}
            if best_c_eff is None or m["effective_identity_pct"] > best_c_eff["m"]["effective_identity_pct"]:
                best_c_eff = {"pat": p, "m": m}

        c_comp_global_vals.append(best_c_comp["m"]["global_id_min_len_b62"])
        c_comp_aln_vals.append(best_c_comp["m"]["global_id_aln_len_b62"])
        c_local_vals.append(best_c_loc["m"]["local_id_over_min_len"])
        c_eff_vals.append(best_c_eff["m"]["effective_identity_pct"])

        # Tag sweep against patented Tags & precursors
        best_t_comp = None
        best_t_loc = None
        best_t_ung = None
        best_t_eff = None
        for p in pat_tags:
            m = align_pair(tseq, p["seq"], nw_b62, nw_simple, sw_b62, compute_ungapped=True)
            if m["comparable_length"]:
                if best_t_comp is None or m["global_id_min_len_b62"] > best_t_comp["m"]["global_id_min_len_b62"]:
                    best_t_comp = {"pat": p, "m": m}
            if best_t_loc is None or m["local_id_over_min_len"] > best_t_loc["m"]["local_id_over_min_len"]:
                best_t_loc = {"pat": p, "m": m}
            if best_t_ung is None or (m["max_ungapped_q_id"] or 0.0) > (best_t_ung["m"]["max_ungapped_q_id"] or 0.0):
                best_t_ung = {"pat": p, "m": m}
            if best_t_eff is None or m["effective_identity_pct"] > best_t_eff["m"]["effective_identity_pct"]:
                best_t_eff = {"pat": p, "m": m}

        t_comp_global_vals.append(best_t_comp["m"]["global_id_min_len_b62"])
        t_local_vals.append(best_t_loc["m"]["local_id_over_min_len"])
        t_ungap_vals.append(best_t_ung["m"]["max_ungapped_q_id"] or 0.0)
        t_eff_vals.append(best_t_eff["m"]["effective_identity_pct"])

        if best_c_comp["m"]["global_id_min_len_b62"] >= 35.0 or best_c_loc["m"]["local_id_over_min_len"] >= 50.0:
            catcher_flagged_ge35g_or_ge50l.append({
                "cluster_id": cid,
                "uniprot": cl["uniprot"],
                "pfam": cl.get("pfam"),
                "organism": cl.get("organism"),
                "split_mode": cl.get("split_mode"),
                "catcher_len": cl.get("catcher_len"),
                "best_comp_patent": best_c_comp["pat"]["primary_name"],
                "best_comp_patent_id": best_c_comp["pat"]["patent_id_str"],
                "comp_global_min_len_b62": best_c_comp["m"]["global_id_min_len_b62"],
                "comp_global_aln_len_b62": best_c_comp["m"]["global_id_aln_len_b62"],
                "best_local_patent": best_c_loc["pat"]["primary_name"],
                "local_id_over_min_len": best_c_loc["m"]["local_id_over_min_len"],
                "local_aln_len": best_c_loc["m"]["local_aln_len"],
                "max_exact_kmer": max(best_c_comp["m"]["max_exact_kmer"], best_c_loc["m"]["max_exact_kmer"]),
            })

        if best_t_comp["m"]["global_id_min_len_b62"] >= 35.0 or best_t_loc["m"]["local_id_over_min_len"] >= 50.0 or (best_t_ung["m"]["max_ungapped_q_id"] or 0.0) >= 50.0:
            t_rec = {
                "cluster_id": cid,
                "uniprot": cl["uniprot"],
                "pfam": cl.get("pfam"),
                "organism": cl.get("organism"),
                "tag_seq": tseq,
                "tag_len": cl.get("tag_len"),
                "best_comp_tag_patent": best_t_comp["pat"]["primary_name"],
                "comp_global_min_len_b62": best_t_comp["m"]["global_id_min_len_b62"],
                "best_local_patent": best_t_loc["pat"]["primary_name"],
                "local_id_over_min_len": best_t_loc["m"]["local_id_over_min_len"],
                "best_ungapped_patent": best_t_ung["pat"]["primary_name"],
                "max_ungapped_q_id": best_t_ung["m"]["max_ungapped_q_id"],
                "effective_identity_pct": best_t_eff["m"]["effective_identity_pct"],
            }
            tag_flagged_ge35g_or_ge50l.append(t_rec)
            if best_t_eff["m"]["effective_identity_pct"] >= 50.0:
                tag_ge50_clusters.append(t_rec)

        # Unpatented prior art check for Catchers
        best_pr = None
        for p in prior_only:
            m = align_pair(cseq, p["seq"], nw_b62, nw_simple, sw_b62, compute_ungapped=False)
            if best_pr is None or m["effective_identity_pct"] > best_pr["m"]["effective_identity_pct"]:
                best_pr = {"pat": p, "m": m}
        if best_pr and best_pr["m"]["effective_identity_pct"] >= 35.0:
            prior_art_flagged.append({
                "cluster_id": cid,
                "pfam": cl.get("pfam"),
                "best_prior_art": best_pr["pat"]["primary_name"],
                "effective_identity_pct": best_pr["m"]["effective_identity_pct"],
            })

    catcher_flagged_ge35g_or_ge50l.sort(key=lambda x: max(x["comp_global_min_len_b62"], x["local_id_over_min_len"]), reverse=True)
    tag_flagged_ge35g_or_ge50l.sort(key=lambda x: x["effective_identity_pct"], reverse=True)
    tag_ge50_clusters.sort(key=lambda x: x["effective_identity_pct"], reverse=True)

    sweep_out = {
        "metadata": {
            "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "cluster_count": len(clusters),
            "patented_catchers_precursors_checked": len(pat_catchers),
            "patented_tags_precursors_checked": len(pat_tags),
            "unpatented_prior_art_checked": len(prior_only),
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "distribution_vs_patented": {
            "catcher_comparable_global_min_len_b62_pct": pct_stats(c_comp_global_vals),
            "catcher_comparable_global_aln_len_b62_pct": pct_stats(c_comp_aln_vals),
            "catcher_local_min_len_pct": pct_stats(c_local_vals),
            "catcher_effective_identity_pct": pct_stats(c_eff_vals),
            "tag_comparable_global_min_len_b62_pct": pct_stats(t_comp_global_vals),
            "tag_local_min_len_pct": pct_stats(t_local_vals),
            "tag_ungapped_q_id_pct": pct_stats(t_ungap_vals),
            "tag_effective_identity_pct": pct_stats(t_eff_vals),
        },
        "catcher_flagged_ge35_global_or_ge50_local_count": len(catcher_flagged_ge35g_or_ge50l),
        "catcher_flagged_ge35_global_or_ge50_local": catcher_flagged_ge35g_or_ge50l,
        "tag_flagged_ge35_global_or_ge50_local_count": len(tag_flagged_ge35g_or_ge50l),
        "tag_ge50_effective_count": len(tag_ge50_clusters),
        "tag_ge50_effective": tag_ge50_clusters,
        "tag_flagged_ge35_global_or_ge50_local": tag_flagged_ge35g_or_ge50l,
        "cluster_markush_hits_count": len(cluster_markush_hits),
        "cluster_markush_hits": cluster_markush_hits,
        "unpatented_prior_art_ge35_count": len(prior_art_flagged),
        "unpatented_prior_art_ge35": prior_art_flagged,
    }
    (out_dir / "fto_202cluster_sweep.json").write_text(json.dumps(sweep_out, indent=2))
    print(
        f"DONE in {time.time() - t0:.2f}s | cands={len(cand_results)} | patents={len(patents)} "
        f"| clusters={len(clusters)} | c_flagged={len(catcher_flagged_ge35g_or_ge50l)} "
        f"| t_flagged={len(tag_flagged_ge35g_or_ge50l)} | t_ge50={len(tag_ge50_clusters)} "
        f"| markush={len(cluster_markush_hits)}"
    )


if __name__ == "__main__":
    main()
