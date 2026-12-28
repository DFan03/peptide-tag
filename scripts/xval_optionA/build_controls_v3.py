#!/usr/bin/env python3
"""Build and freeze the verified N=22 Unified Real Catcher/Tag Panel (controls_v3_unified / xval_panel_n22)."""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[2]
CONTROLS_V2_JSON = REPO_ROOT / "scripts" / "controls_v2" / "controls_v2_verified.json"
OUT_V3_DIR = REPO_ROOT / "scripts" / "controls_v3"
OUT_XVAL_DIR = Path(__file__).resolve().parent

EXPECTED_SHA12 = {
    "ctl_lemon": "d46b8ad56f9d",
    "ctl_spy003": "6a27c2223635",
    "ctl_spy001": "e1161711f93e",
    "ctl_spy001_dN1dC2": "1e9a52aab9cd",
    "ctl_dog": "5abcd9835921",
    "ctl_snoop": "638b87684b28",
    "ctl_snoopjr_snoopc": "638b87684b28",
    "ctl_sdy_dang_short": "a1e34f3abbbd",
    "ctl_dog_r2c": "8c599f65fe18",
    "ctl_sdy_wt_short": "b48ce143a88c",
    "ctl_sdy_dang_long": "f19584d4101e",
    "ctl_spy001_sdytag": "e1161711f93e",
    "ctl_spy001_e77d": "deab65f4aa3d",
    "ctl_spy003_e77q": "e9ba0df19585",
    "ctl_spy001_f75v_f92a_i3y": "b2338cc88f0b",
    "ctl_dnipb2_split": "5692b32c307e",
    "ctl_dnipb1_split": "652bc5644c70",
    "ctl_lemon_dead": "d46b8ad56f9d",
    "ctl_r2": "8c599f65fe18",
    "ctl_3kptN": "6e3fefbf3478",
    "ctl_snoopjr_dogc_nonreactive": "5abcd9835921",
}


def seq_sha12(seq: str) -> str:
    return hashlib.sha256(seq.strip().upper().encode("utf-8")).hexdigest()[:12]


def _make_spy001_f75v_f92a_seq(spy001_seq: str) -> str:
    arr = list(spy001_seq)
    assert arr[77] == "F" and arr[94] == "F", f"Unexpected F75/F92: {arr[77]}, {arr[94]}"
    arr[77] = "V"
    arr[94] = "A"
    return "".join(arr)


def build_panel_n22(controls_v2_path: Path = CONTROLS_V2_JSON) -> list[dict[str, Any]]:
    raw_v2 = json.loads(controls_v2_path.read_text())
    v2_map = {r["control_id"]: r for r in raw_v2}

    spy001 = v2_map["ctl_spy001"]
    spy003 = v2_map["ctl_spy003"]
    sdy_short = v2_map["ctl_sdy_dang_short"]

    # Verbatim derived/added sequences per spec_xval_tier1_tier2_2026-12-15.md §1.2
    spy001_dn1dc2_catcher = (
        "EDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG"
    )
    spy003_e77q_catcher = (
        "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVQTAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT"
    )
    spy001_f75v_f92a_catcher = _make_spy001_f75v_f92a_seq(spy001["catcher_seq"])
    spy001_i3y_tag = "AHYVMVDAYKPTK"
    gbs52_3phs_catcher = (
        "STGELDLLKVGVDGDTKKPLAGVVFELYEKNGRTPIRVKNGVHSQDIDAAKHLETDSSGHIRISGLIHGDYVLKEIETQSGYQIGQAETAVTIE"
    )
    gbs52_3phs_tag = "KTVTVTIENKKVPTPK"

    derived_entries: dict[str, dict[str, Any]] = {
        "ctl_spy001_dN1dC2": {
            "control_id": "ctl_spy001_dN1dC2",
            "batch_group": "v3_derived",
            "axis": "Axis1_2",
            "chemistry": "Lys-Asp",
            "role": "+ctl_spy001_dN1dC2 (9.1 kDa minimal SpyCatcher001 core, 4MLS)",
            "catcher_name": "SpyCatcher001_dN1dC2",
            "catcher_seq": spy001_dn1dc2_catcher,
            "catcher_source": "PDB:4MLI/4MLS (2X5P res 21-104)",
            "tag_name": "SpyTag001",
            "tag_seq": spy001["tag_seq"],
            "tag_source": spy001["tag_source"],
            "lys_chain": "catcher",
            "lys_idx": 11,
            "glu_chain": "catcher",
            "glu_idx": 57,
            "asx_chain": "tag",
            "asx_idx": 7,
            "asx_expected": "D",
            "glu_expected": "E",
            "k2_M_1_s_1": "1.40e3",
            "solubility_label": "Soluble (9.1 kDa core)",
            "loop_label": "terminal_only",
            "source_citation": "Li et al. JMB 2014 (PDB 4MLS)",
        },
        "ctl_spy001_sdytag": {
            "control_id": "ctl_spy001_sdytag",
            "batch_group": "v3_derived",
            "axis": "Axis1",
            "chemistry": "Lys-Asp",
            "role": "ctl_spy001_sdytag (non-cognate slow 1 M^-1 s^-1; rim E34-D119 clash)",
            "catcher_name": "SpyCatcher001",
            "catcher_seq": spy001["catcher_seq"],
            "catcher_source": spy001["catcher_source"],
            "tag_name": "SdyTag",
            "tag_seq": sdy_short["tag_seq"],
            "tag_source": sdy_short["tag_source"],
            "lys_chain": "catcher",
            "lys_idx": 34,
            "glu_chain": "catcher",
            "glu_idx": 80,
            "asx_chain": "tag",
            "asx_idx": 7,
            "asx_expected": "D",
            "glu_expected": "E",
            "k2_M_1_s_1": "1.0",
            "solubility_label": "Soluble",
            "loop_label": "NA",
            "source_citation": "Tan et al. PLOS ONE 2016",
        },
        "ctl_spy003_e77q": {
            "control_id": "ctl_spy003_e77q",
            "batch_group": "v3_derived",
            "axis": "Axis1",
            "chemistry": "Lys-Asp",
            "role": "-ctl_spy003_e77q (E80Q amide knockout; binds non-cov, 0% cov)",
            "catcher_name": "SpyCatcher003_E77Q",
            "catcher_seq": spy003_e77q_catcher,
            "catcher_source": "MN433887 + E80Q (4MLI E77Q)",
            "tag_name": "SpyTag003",
            "tag_seq": spy003["tag_seq"],
            "tag_source": spy003["tag_source"],
            "lys_chain": "catcher",
            "lys_idx": 34,
            "glu_chain": "catcher",
            "glu_idx": 80,
            "asx_chain": "tag",
            "asx_idx": 10,
            "asx_expected": "D",
            "glu_expected": "Q",
            "k2_M_1_s_1": "0",
            "solubility_label": "Soluble",
            "loop_label": "NA",
            "source_citation": "Keeble et al. PNAS 2019",
        },
        "ctl_spy001_f75v_f92a_i3y": {
            "control_id": "ctl_spy001_f75v_f92a_i3y",
            "batch_group": "v3_derived",
            "axis": "Axis1",
            "chemistry": "Lys-Asp",
            "role": "-ctl_spy001_f75v_f92a_i3y (cavity waterflood mutant)",
            "catcher_name": "SpyCatcher001_F75V_F92A",
            "catcher_seq": spy001_f75v_f92a_catcher,
            "catcher_source": "JQ478411 + F75V/F92A (2X5P numbering)",
            "tag_name": "SpyTag001_I3Y",
            "tag_seq": spy001_i3y_tag,
            "tag_source": "SpyTag001 I3Y",
            "lys_chain": "catcher",
            "lys_idx": 34,
            "glu_chain": "catcher",
            "glu_idx": 80,
            "asx_chain": "tag",
            "asx_idx": 7,
            "asx_expected": "D",
            "glu_expected": "E",
            "k2_M_1_s_1": "~0.1",
            "solubility_label": "Soluble",
            "loop_label": "NA",
            "source_citation": "Li et al. JMB 2014 / Khairil Anuar 2019",
        },
        "ctl_3phs": {
            "control_id": "ctl_3phs",
            "batch_group": "v3_added",
            "axis": "Axis2",
            "chemistry": "Lys-Asn",
            "role": "-ctl_3phs (S. agalactiae GBS52 N2 split; 100% insoluble in E. coli, Proschel 2017 Table 1)",
            "catcher_name": "GBS52_3PHS_catcher",
            "catcher_seq": gbs52_3phs_catcher,
            "catcher_source": "PDB:3PHS Chain A 152-245",
            "tag_name": "GBS52_3PHS_tag",
            "tag_seq": gbs52_3phs_tag,
            "tag_source": "PDB:3PHS Chain A 248-263",
            "lys_chain": "catcher",
            "lys_idx": 9,
            "glu_chain": "catcher",
            "glu_idx": 75,
            "asx_chain": "tag",
            "asx_idx": 9,
            "asx_expected": "N",
            "glu_expected": "E",
            "k2_M_1_s_1": "0 (insol apo; 0%)",
            "solubility_label": "100% Insoluble (Proschel 2017 Table 1)",
            "loop_label": "NA",
            "source_citation": "Proschel et al. PLOS ONE 2017 (Table 1); PDB 3PHS",
        },
    }

    # Exact Table 1.1 order (#1..#22) and verified metadata
    specs = [
        # (rank, control_id, short_id, tier, oxyanion_donor, ti_chem, glu_var, log10_k2_all, log10_k2_measured, cat_axis1a, cat_axis1b, sol_tier_ord, sol_bin_all, sol_bin_strict, unique_fold_rep)
        (1, "ctl_lemon", "lemon", "GOOD", "c:E80 / c:M69/Q pocket", "TI_ASP_4H", "GLH", 5.90, 5.7404, 1, 1, 3, 1, 1, True),
        (2, "ctl_spy003", "spy003", "GOOD", "c:E80 (4MLI-type)", "TI_ASP_4H", "GLH", 5.7404, 5.7404, 1, 1, 3, 1, 1, True),
        (3, "ctl_spy001", "spy001", "GOOD", "c:E80 (4MLI C:E77)", "TI_ASP_4H", "GLH", 3.1903, 3.1903, 1, 1, 3, 1, 1, True),
        (4, "ctl_spy001_dN1dC2", "spy001_dN1dC2", "GOOD", "c:E57 (4MLS C:E77)", "TI_ASP_4H", "GLH", 3.1461, 3.1461, 1, 1, 3, 1, 1, True),
        (5, "ctl_dog", "dog", "GOOD", "c:E73 / c:H (2WW8-type)", "TI_ASN_5H", "GLH", 2.8808, 2.8808, 1, 1, 3, 1, 1, True),
        (6, "ctl_snoop", "snoop", "MID", "c:E56 (2WW8)", "TI_ASN_5H", "GLH", 2.30, None, None, 1, 3, 1, 1, True),
        (7, "ctl_snoopjr_snoopc", "snoopjr_snoopc", "MID", "c:E56 (2WW8)", "TI_ASN_5H", "GLH", 2.30, None, None, 1, 3, 1, 1, False),
        (8, "ctl_sdy_dang_short", "sdy_dC6", "MID", "c:E72 (CnaB)", "TI_ASP_4H", "GLH", 1.8751, 1.8751, None, 1, 2, 1, None, True),
        (9, "ctl_dog_r2c", "dog_r2c", "MID", "c:E70 (2WW8)", "TI_ASN_5H", "GLH", 1.4771, 1.4771, None, 1, 0, 0, 0, False),
        (10, "ctl_sdy_wt_short", "sdy_wt_short", "MID", "c:E72 (CnaB, steric I34)", "TI_ASP_4H", "GLH", 1.26, None, None, 1, 2, 1, None, True),
        (11, "ctl_sdy_dang_long", "sdy_long", "MID", "c:E72 (CnaB, beta9 TLIVGD)", "TI_ASP_4H", "GLH", 1.18, None, None, 1, 2, 1, None, True),
        (12, "ctl_spy001_sdytag", "spy001_sdytag", "MID", "c:E80 (rim E34-D119 clash)", "TI_ASP_4H", "GLH", 0.00, 0.00, None, 1, 3, 1, 1, False),
        (13, "ctl_spy001_e77d", "spy001_e77d", "BAD_Cat", "c:D80 (-1 CH2 shuttle break)", "TI_ASP_4H", "ASH", -1.50, None, 0, 0, 3, 1, 1, False),
        (14, "ctl_spy003_e77q", "spy003_e77q", "BAD_Cat", "NONE (Q80 amide knockout)", "TI_ASP_4H", "None", -3.00, -3.00, 0, 0, 3, 1, 1, False),
        (15, "ctl_spy001_f75v_f92a_i3y", "spy001_f75v_f92a_i3y", "BAD_Cat", "c:E80 (cavity waterflood)", "TI_ASP_4H", "GLH", -1.00, None, 0, 0, 3, 1, 1, False),
        (16, "ctl_dnipb2_split", "dnipb2", "BAD_Cat", "c:E89 (9MXX)", "TI_ASN_5H", "GLH", -1.00, -1.00, 0, 0, 3, 1, 1, True),
        (17, "ctl_dnipb1_split", "dnipb1", "BAD_Cat", "c:E62 (9MXW)", "TI_ASN_5H", "GLH", -3.00, -3.00, 0, 0, 3, 1, 1, True),
        (18, "ctl_lemon_dead", "lemon_dead", "BAD_Cat", "NONE (M115P/D117A null)", "NO_ELECTROPHILE", "None", -3.00, -3.00, 0, 0, 3, 1, 1, False),
        (19, "ctl_r2", "r2", "BAD_Sol_Cat", "c:E70 (2WW8)", "TI_ASN_5H", "GLH", 0.4771, 0.4771, 0, 0, 0, 0, 0, True),
        (20, "ctl_3kptN", "3kptN", "BAD_Sol", "c:E60 (3KPT)", "TI_ASN_5H", "GLH", -3.00, None, 0, 0, 0, 0, 0, True),
        (21, "ctl_snoopjr_dogc_nonreactive", "snoopjr_dogc_bad", "BAD_Cross", "NONE (wrong N-strand clash)", "NO_ELECTROPHILE", "None", -3.00, None, 0, 0, 3, 1, 1, False),
        (22, "ctl_3phs", "3phs", "BAD_Sol", "c:T78 OG1 (3PHS)", "TI_ASN_5H", "GLH", -3.00, None, 0, 0, 0, 0, 0, True),
    ]

    panel: list[dict[str, Any]] = []
    seen_ids: set[str] = set()
    for (
        rank_idx, cid, short_id, tier, oxy_donor, ti_chem, glu_var,
        log10_k2_all, log10_k2_meas, cat1a, cat1b, sol_ord, sol_bin_all, sol_bin_strict, ufold
    ) in specs:
        assert cid != "ctl_9n2x_proxy"
        assert cid not in seen_ids
        seen_ids.add(cid)

        base = dict(derived_entries[cid] if cid in derived_entries else v2_map[cid])
        if cid in ("ctl_snoop", "ctl_snoopjr_snoopc"):
            base["glu_idx"] = 56
        c_seq = base["catcher_seq"].strip().upper()
        t_seq = base["tag_seq"].strip().upper()
        sha = seq_sha12(c_seq)
        if cid in EXPECTED_SHA12:
            assert sha == EXPECTED_SHA12[cid], f"{cid} sha12 {sha} != {EXPECTED_SHA12[cid]}"

        # Programmatic 1-based triad verification
        lys_seq = c_seq if base["lys_chain"] == "catcher" else t_seq
        asx_seq = c_seq if base["asx_chain"] == "catcher" else t_seq
        glu_seq = c_seq if base["glu_chain"] == "catcher" else t_seq
        k_aa = lys_seq[int(base["lys_idx"]) - 1]
        a_aa = asx_seq[int(base["asx_idx"]) - 1]
        e_aa = glu_seq[int(base["glu_idx"]) - 1]
        assert k_aa == "K", f"{cid}: expected K at lys_idx={base['lys_idx']}, got {k_aa}"
        assert a_aa == base["asx_expected"], f"{cid}: expected {base['asx_expected']}, got {a_aa}"
        assert e_aa == base["glu_expected"], f"{cid}: expected {base['glu_expected']}, got {e_aa}"

        # Unique-catcher Apo short id (for matching existing af3_apo_* / chai_apo_*)
        apo_short_map = {
            "ctl_lemon": "lemon",
            "ctl_lemon_dead": "lemon",
            "ctl_spy003": "spy003",
            "ctl_spy001": "spy001",
            "ctl_spy001_sdytag": "spy001",
            "ctl_spy001_dN1dC2": "spy001_dN1dC2",
            "ctl_dog": "dog",
            "ctl_snoopjr_dogc_nonreactive": "dog",
            "ctl_snoop": "snoop",
            "ctl_snoopjr_snoopc": "snoop",
            "ctl_sdy_dang_short": "sdy_dC6",
            "ctl_r2": "r2",
            "ctl_dog_r2c": "r2",
            "ctl_sdy_wt_short": "sdy_wt_short",
            "ctl_sdy_dang_long": "sdy_long",
            "ctl_spy001_e77d": "spy001_e77d",
            "ctl_spy003_e77q": "spy003_e77q",
            "ctl_spy001_f75v_f92a_i3y": "spy001_f75v_f92a",
            "ctl_dnipb2_split": "dnipb2",
            "ctl_dnipb1_split": "dnipb1",
            "ctl_3kptN": "3kptN",
            "ctl_3phs": "3phs",
        }

        rec = {
            "rank_idx": rank_idx,
            "control_id": cid,
            "short_id": short_id,
            "apo_short_id": apo_short_map[cid],
            "tier": tier,
            "catcher_name": base["catcher_name"],
            "tag_name": base["tag_name"],
            "catcher_seq": c_seq,
            "tag_seq": t_seq,
            "catcher_len": len(c_seq),
            "tag_len": len(t_seq),
            "catcher_sha12": sha,
            "chemistry": base["chemistry"],
            "lys_chain": base["lys_chain"],
            "lys_idx": int(base["lys_idx"]),
            "asx_chain": base["asx_chain"],
            "asx_idx": int(base["asx_idx"]),
            "glu_chain": base["glu_chain"],
            "glu_idx": int(base["glu_idx"]),
            "asx_expected": base["asx_expected"],
            "glu_expected": base["glu_expected"],
            "oxyanion_donor": oxy_donor,
            "ti_chem": ti_chem,
            "glu_var": glu_var,
            "k2_M_1_s_1": base["k2_M_1_s_1"],
            "log10_k2_all": log10_k2_all,
            "log10_k2_measured": log10_k2_meas,
            "cat_axis1a": cat1a,
            "cat_axis1b": cat1b,
            "sol_tier_ord": sol_ord,
            "sol_binary_all": sol_bin_all,
            "sol_binary_strict": sol_bin_strict,
            "unique_fold_rep": bool(ufold),
            "solubility_label": base["solubility_label"],
            "loop_label": base.get("loop_label", "NA"),
            "source_citation": base["source_citation"],
        }
        panel.append(rec)

    assert len(panel) == 22, f"Expected 22 entries, got {len(panel)}"
    unique_catchers = {r["catcher_sha12"] for r in panel}
    assert len(unique_catchers) == 17, f"Expected 17 unique Catchers, got {len(unique_catchers)}"
    unique_folds = [r for r in panel if r["unique_fold_rep"]]
    assert len(unique_folds) == 14, f"Expected 14 distinct-fold Catchers, got {len(unique_folds)}"
    assert sum(1 for r in unique_folds if r["sol_binary_all"] == 1) == 11
    assert sum(1 for r in unique_folds if r["sol_binary_all"] == 0) == 3
    return panel


def write_panel_outputs(panel: list[dict[str, Any]]) -> None:
    OUT_V3_DIR.mkdir(parents=True, exist_ok=True)
    OUT_XVAL_DIR.mkdir(parents=True, exist_ok=True)

    json_txt = json.dumps(panel, indent=2) + "\n"
    (OUT_V3_DIR / "controls_v3_unified.json").write_text(json_txt)
    (OUT_XVAL_DIR / "xval_panel_n22.json").write_text(json_txt)

    fields = list(panel[0].keys())
    for tsv_path in (
        OUT_V3_DIR / "controls_v3_unified.tsv",
        OUT_XVAL_DIR / "xval_panel_n22.tsv",
    ):
        with tsv_path.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            for r in panel:
                w.writerow({k: ("" if r[k] is None else r[k]) for k in fields})


def main() -> int:
    panel = build_panel_n22()
    write_panel_outputs(panel)
    u_cat = len({r["catcher_sha12"] for r in panel})
    u_fold = sum(1 for r in panel if r["unique_fold_rep"])
    print(f"[build_controls_v3] PASS: N={len(panel)}, unique_catchers={u_cat}, unique_folds={u_fold}")
    for r in panel:
        print(f"  {r['rank_idx']:2d}. {r['control_id']:28s} | {r['tier']:11s} | L={r['catcher_len']:3d}/{r['tag_len']:2d} | sha={r['catcher_sha12']} | {r['ti_chem']} ({r['glu_var']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
