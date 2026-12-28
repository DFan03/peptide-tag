#!/usr/bin/env python3
"""Build and verify the N = 22 Unified Real Catcher/Tag Manifest (controls_v3_unified.json & .tsv)."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
V2_JSON = REPO_ROOT / "scripts" / "controls_v2" / "controls_v2_verified.json"
OUT_DIR = Path(__file__).resolve().parent
OUT_JSON = OUT_DIR / "controls_v3_unified.json"
OUT_TSV = OUT_DIR / "controls_v3_unified.tsv"


def sha12(seq: str) -> str:
    return hashlib.sha256(seq.encode("utf-8")).hexdigest()[:12]


def main() -> int:
    v2_list = json.loads(V2_JSON.read_text(encoding="utf-8"))
    v2_by_id = {x["control_id"]: x for x in v2_list}

    spy001_c = v2_by_id["ctl_spy001"]["catcher_seq"]
    spy001_t = v2_by_id["ctl_spy001"]["tag_seq"]
    spy003_t = v2_by_id["ctl_spy003"]["tag_seq"]

    # Verified derived / new sequences from Spec §1.2
    spy001_dn1dc2_c = "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
    spy003_e77q_c = (
        "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVQTAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT"
    )
    spy001_f75v_f92a_list = list(spy001_c)
    assert spy001_f75v_f92a_list[77] == "F" and spy001_f75v_f92a_list[94] == "F"
    spy001_f75v_f92a_list[77] = "V"
    spy001_f75v_f92a_list[94] = "A"
    spy001_f75v_f92a_c = "".join(spy001_f75v_f92a_list)
    spy001_f75v_f92a_t = "AHYVMVDAYKPTK"

    c_3phs = "STGELDLLKVGVDGDTKKPLAGVVFELYEKNGRTPIRVKNGVHSQDIDAAKHLETDSSGHIRISGLIHGDYVLKEIETQSGYQIGQAETAVTIE"
    t_3phs = "KTVTVTIENKKVPTPK"

    # Master 22 specs matching Spec §1.1 & §4.1 exactly
    master_specs: list[dict[str, Any]] = [
        {
            "rank_id": 1, "control_id": "ctl_lemon", "tier": "GOOD", "log10_k2": 5.90,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E80 / c:M69/Q pocket (Spy003-like)",
        },
        {
            "rank_id": 2, "control_id": "ctl_spy003", "tier": "GOOD", "log10_k2": 5.74,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E80 (4MLI-type)",
        },
        {
            "rank_id": 3, "control_id": "ctl_spy001", "tier": "GOOD", "log10_k2": 3.19,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E80 (4MLI C:E77)",
        },
        {
            "rank_id": 4, "control_id": "ctl_spy001_dN1dC2", "tier": "GOOD", "log10_k2": 3.15,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E57 (4MLS C:E77)",
            "override": {
                "catcher_name": "SpyCatcher001_dN1dC2",
                "catcher_seq": spy001_dn1dc2_c,
                "catcher_source": "PDB:4MLS / Li 2014 (9.1 kDa minimal core)",
                "tag_name": "SpyTag001",
                "tag_seq": spy001_t,
                "tag_source": "PDB:4MLI / Zakeri 2012",
                "lys_chain": "catcher", "lys_idx": 11,
                "asx_chain": "tag", "asx_idx": 7, "asx_expected": "D",
                "glu_chain": "catcher", "glu_idx": 57, "glu_expected": "E",
                "k2_M_1_s_1": "1.4e3",
                "solubility_label": "soluble (9.1 kDa core)",
                "chemistry": "Lys-Asp",
                "source_citation": "Li et al. JMB 2014 (4MLS)",
            },
        },
        {
            "rank_id": 5, "control_id": "ctl_dog", "tier": "GOOD", "log10_k2": 2.88,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E73 / c:H (2WW8-type)",
        },
        {
            "rank_id": 6, "control_id": "ctl_snoop", "tier": "MID", "log10_k2": 2.30,
            "measured_k2": False, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E56 (2WW8)",
            "override": {"glu_idx": 56},
        },
        {
            "rank_id": 7, "control_id": "ctl_snoopjr_snoopc", "tier": "MID", "log10_k2": 2.30,
            "measured_k2": False, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E56 (2WW8)",
            "override": {"glu_idx": 56},
        },
        {
            "rank_id": 8, "control_id": "ctl_sdy_dang_short", "tier": "MID", "log10_k2": 1.88,
            "measured_k2": True, "sol_tier": 2, "sol_class": "Soluble_low", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E72 (CnaB)",
        },
        {
            "rank_id": 9, "control_id": "ctl_dog_r2c", "tier": "MID", "log10_k2": 1.48,
            "measured_k2": True, "sol_tier": 0, "sol_class": "Insol_Precip", "unique_fold_rep": False,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E70 (2WW8)",
        },
        {
            "rank_id": 10, "control_id": "ctl_sdy_wt_short", "tier": "MID", "log10_k2": 1.26,
            "measured_k2": False, "sol_tier": 2, "sol_class": "Soluble_low", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E72 (CnaB, steric I34)",
        },
        {
            "rank_id": 11, "control_id": "ctl_sdy_dang_long", "tier": "MID", "log10_k2": 1.18,
            "measured_k2": False, "sol_tier": 2, "sol_class": "Soluble_low", "unique_fold_rep": True,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E72 (CnaB, beta9 TLIVGD autoinhib)",
        },
        {
            "rank_id": 12, "control_id": "ctl_spy001_sdytag", "tier": "MID", "log10_k2": 0.00,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E80 (rim E34-D119 clash)",
            "override": {
                "catcher_name": "SpyCatcher001",
                "catcher_seq": spy001_c,
                "catcher_source": "GenBank:JQ478411 (post-TEV)",
                "tag_name": "SdyTag",
                "tag_seq": "DPIVMIDNDKPIT",
                "tag_source": "Tan 2016 PLOS ONE",
                "lys_chain": "catcher", "lys_idx": 34,
                "asx_chain": "tag", "asx_idx": 7, "asx_expected": "D",
                "glu_chain": "catcher", "glu_idx": 80, "glu_expected": "E",
                "k2_M_1_s_1": "1.0 (7% in 40 min)",
                "solubility_label": "soluble",
                "chemistry": "Lys-Asp",
                "source_citation": "Tan et al. PLOS ONE 2016 (10.1371/journal.pone.0165074)",
            },
        },
        {
            "rank_id": 13, "control_id": "ctl_spy001_e77d", "tier": "BAD", "log10_k2": -1.50,
            "measured_k2": False, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "TI_ASP_4H", "glu_var": "ASH", "oxyanion_donor": "c:D80 (-1 CH2 shuttle break)",
        },
        {
            "rank_id": 14, "control_id": "ctl_spy003_e77q", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "TI_ASP_4H", "glu_var": None, "oxyanion_donor": "NONE (Q80 amide knockout)",
            "override": {
                "catcher_name": "SpyCatcher003_E77Q",
                "catcher_seq": spy003_e77q_c,
                "catcher_source": "MN433887 + E77Q (Keeble 2019)",
                "tag_name": "SpyTag003",
                "tag_seq": spy003_t,
                "tag_source": "Keeble 2019",
                "lys_chain": "catcher", "lys_idx": 34,
                "asx_chain": "tag", "asx_idx": 10, "asx_expected": "D",
                "glu_chain": "catcher", "glu_idx": 80, "glu_expected": "Q",
                "k2_M_1_s_1": "0 (0% covalent; binds non-cov)",
                "solubility_label": "soluble",
                "chemistry": "Lys-Asp_E77Q",
                "source_citation": "Keeble et al. PNAS 2019 (10.1073/pnas.1909653116)",
            },
        },
        {
            "rank_id": 15, "control_id": "ctl_spy001_f75v_f92a_i3y", "tier": "BAD", "log10_k2": -1.00,
            "measured_k2": False, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "TI_ASP_4H", "glu_var": "GLH", "oxyanion_donor": "c:E80 (cavity waterflood)",
            "override": {
                "catcher_name": "SpyCatcher001_F75V_F92A",
                "catcher_seq": spy001_f75v_f92a_c,
                "catcher_source": "JQ478411 + F75V/F92A (Hagan / Li 2014)",
                "tag_name": "SpyTag001_I3Y",
                "tag_seq": spy001_f75v_f92a_t,
                "tag_source": "SpyTag001 I3Y",
                "lys_chain": "catcher", "lys_idx": 34,
                "asx_chain": "tag", "asx_idx": 7, "asx_expected": "D",
                "glu_chain": "catcher", "glu_idx": 80, "glu_expected": "E",
                "k2_M_1_s_1": "~0.1 (14% 5h 4C, 0% 30 uM)",
                "solubility_label": "soluble",
                "chemistry": "Lys-Asp",
                "source_citation": "Li et al. JMB 2014 (10.1016/j.jmb.2014.04.017)",
            },
        },
        {
            "rank_id": 16, "control_id": "ctl_dnipb2_split", "tier": "BAD", "log10_k2": -1.00,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E89 (9MXX)",
        },
        {
            "rank_id": 17, "control_id": "ctl_dnipb1_split", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E62 (9MXW, under-stabilized)",
        },
        {
            "rank_id": 18, "control_id": "ctl_lemon_dead", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": True, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "NO_ELECTROPHILE", "glu_var": None, "oxyanion_donor": "NONE (M115P/D117A null)",
        },
        {
            "rank_id": 19, "control_id": "ctl_r2", "tier": "BAD", "log10_k2": 0.48,
            "measured_k2": True, "sol_tier": 0, "sol_class": "Insol_Precip", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E70 (2WW8)",
        },
        {
            "rank_id": 20, "control_id": "ctl_3kptN", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": False, "sol_tier": 0, "sol_class": "100pct_Insoluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:E60 (3KPT)",
        },
        {
            "rank_id": 21, "control_id": "ctl_snoopjr_dogc_nonreactive", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": False, "sol_tier": 3, "sol_class": "Soluble", "unique_fold_rep": False,
            "ti_chem": "NO_ELECTROPHILE", "glu_var": None, "oxyanion_donor": "NONE (wrong N-strand clash)",
        },
        {
            "rank_id": 22, "control_id": "ctl_3phs", "tier": "BAD", "log10_k2": -3.00,
            "measured_k2": False, "sol_tier": 0, "sol_class": "100pct_Insoluble", "unique_fold_rep": True,
            "ti_chem": "TI_ASN_5H", "glu_var": "GLH", "oxyanion_donor": "c:T78 OG1 (2.93 A to N256:OD1 in 3PHS)",
            "override": {
                "catcher_name": "3PHS_GBS52_N2_catcher",
                "catcher_seq": c_3phs,
                "catcher_source": "PDB:3PHS Chain A 152-245 (Proschel 2017 Table 1)",
                "tag_name": "3PHS_GBS52_N2_tag",
                "tag_seq": t_3phs,
                "tag_source": "PDB:3PHS Chain A 248-263 (Proschel 2017 Table 1)",
                "lys_chain": "catcher", "lys_idx": 9,
                "asx_chain": "tag", "asx_idx": 9, "asx_expected": "N",
                "glu_chain": "catcher", "glu_idx": 75, "glu_expected": "E",
                "k2_M_1_s_1": "0 (100% insoluble apo in E. coli)",
                "solubility_label": "100pct_insoluble_in_Ecoli",
                "chemistry": "Lys-Asn",
                "source_citation": "Proschel et al. PLOS ONE 2017 (10.1371/journal.pone.0179740, Table 1; PDB 3PHS)",
            },
        },
    ]

    entries: list[dict[str, Any]] = []
    for spec in master_specs:
        cid = spec["control_id"]
        if cid in v2_by_id:
            base = dict(v2_by_id[cid])
        else:
            base = {"control_id": cid, "batch_group": "v3_unified"}
        if "override" in spec:
            base.update(spec["override"])

        c_seq = base["catcher_seq"]
        t_seq = base["tag_seq"]

        def _res_at(chain: str, idx1: int) -> str:
            s = c_seq if chain == "catcher" else t_seq
            assert 1 <= idx1 <= len(s), f"{cid}: {chain}:{idx1} out of range (len={len(s)})"
            return s[idx1 - 1]

        k_res = _res_at(base["lys_chain"], int(base["lys_idx"]))
        a_res = _res_at(base["asx_chain"], int(base["asx_idx"]))
        g_res = _res_at(base["glu_chain"], int(base["glu_idx"]))
        assert k_res == "K", f"{cid}: Lys mismatch {k_res}"
        assert a_res == base["asx_expected"], f"{cid}: Asx mismatch {a_res} != {base['asx_expected']}"
        assert g_res == base["glu_expected"], f"{cid}: Glu mismatch {g_res} != {base['glu_expected']}"

        base.update({
            "rank_id": spec["rank_id"],
            "tier": spec["tier"],
            "log10_k2": spec["log10_k2"],
            "measured_k2_flag": spec["measured_k2"],
            "sol_tier": spec["sol_tier"],
            "sol_class": spec["sol_class"],
            "unique_fold_rep": spec["unique_fold_rep"],
            "ti_chem": spec["ti_chem"],
            "glu_var": spec["glu_var"],
            "oxyanion_donor": spec["oxyanion_donor"],
            "catcher_sha12": sha12(c_seq),
            "tag_sha12": sha12(t_seq),
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "triad": (
                f"{base['lys_chain']}:{k_res}{base['lys_idx']}-"
                f"{base['asx_chain']}:{a_res}{base['asx_idx']}-"
                f"{base['glu_chain']}:{g_res}{base['glu_idx']}"
            ),
        })
        entries.append(base)

    assert len(entries) == 22
    assert all(e["control_id"] != "ctl_9n2x_proxy" for e in entries)
    uniq_catchers = {e["catcher_sha12"] for e in entries}
    assert len(uniq_catchers) == 17, f"Expected 17 unique catchers, got {len(uniq_catchers)}"
    fold_reps = [e for e in entries if e["unique_fold_rep"]]
    assert len(fold_reps) == 14, f"Expected 14 fold reps, got {len(fold_reps)}"
    assert sum(1 for e in fold_reps if e["sol_tier"] == 0) == 3
    assert sum(1 for e in fold_reps if e["sol_tier"] >= 2) == 11

    OUT_JSON.write_text(json.dumps(entries, indent=2) + "\n", encoding="utf-8")

    tsv_cols = [
        "rank_id", "control_id", "tier", "catcher_name", "tag_name",
        "catcher_len", "tag_len", "catcher_sha12", "tag_sha12", "triad",
        "ti_chem", "glu_var", "log10_k2", "measured_k2_flag", "sol_tier",
        "sol_class", "unique_fold_rep", "oxyanion_donor",
    ]
    with OUT_TSV.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=tsv_cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for e in entries:
            w.writerow(e)

    print(
        f"BUILT controls_v3_unified: n={len(entries)}, unique_catchers={len(uniq_catchers)}, "
        f"fold_reps={len(fold_reps)} (sol=11, insol=3)"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
