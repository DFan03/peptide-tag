#!/usr/bin/env python3
"""Build verified 3D data bundle for the PI Human Visual Audit HTML.

Modes:
  --mode work      Run on `work` (<DATA_ROOT>/peptide_tag) to extract new static
                   CIFs (az21, az04 misfold, specD host complexes, annotated
                   t5_r8) and new MD movies (az21 pH7.4, pH5.5, az21_ti_4h_rep1).
  --mode assemble  Run on `<WORKSTATION>` to merge reused structures/movies from
                   dashboard_bundle_2026-12-14.json, the `work` extraction JSON,
                   and the 2 local Colab MD runs (v43_bb03_apo_open_310K,
                   spy003_apo_closed_310K via lightweight 22-frame DCD seek).

Every static structure and every MD frame is strictly gated by
`verify_krypton_frame_geometry` (max_ca_step < 4.5 A, max_triad_bond < 2.2 A,
Catcher ss_H + ss_S >= 15, and 0 NaN/Infinity).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

import extract_dashboard_remote as edr  # noqa: E402


# Extend sidechain visualization maps for CYS, PRO, ARG, GLN, MET, HIS
EXTRA_SHOW_ATOMS = {
    "CYS": ("CA", "CB", "SG"),
    "CYX": ("CA", "CB", "SG"),
    "PRO": ("N", "CA", "CB", "CG", "CD"),
    "MET": ("CA", "CB", "CG", "SD", "CE"),
}
for k, v in EXTRA_SHOW_ATOMS.items():
    edr.SIDECHAIN_SHOW_ATOMS.setdefault(k, v)

EXTRA_BONDS = [
    ("CB", "SG"),
    ("N", "CD"),
    ("CG", "SD"),
    ("SD", "CE"),
]
for b in EXTRA_BONDS:
    if b not in edr.SIDECHAIN_BOND_PAIRS:
        edr.SIDECHAIN_BOND_PAIRS.append(b)


HIGHLIGHT_ROLE_COLORS = {
    "triad": "#e11d48",
    "oxyanion": "#f59e0b",
    "cys_site": "#06b6d4",
    "cys_handle": "#0891b2",
    "b4_patch": "#2563eb",
    "arm1": "#16a34a",
    "arm2_ejected": "#dc2626",
    "b3_sticky": "#9333ea",
    "cis_pro": "#ea580c",
    "buried_pro": "#d97706",
    "salt_bridge": "#0d9488",
    "solv_free": "#6366f1",
}


def sanitize_obj(obj: Any) -> Any:
    if isinstance(obj, float):
        return round(obj, 4) if math.isfinite(obj) else None
    if isinstance(obj, dict):
        return {k: sanitize_obj(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [sanitize_obj(v) for v in obj]
    return obj


def verify_entry_strict(ks: dict[str, Any], label: str) -> dict[str, Any]:
    """Enforce verify_krypton_frame_geometry on Catcher + Host/Tag + Highlights."""
    res = edr.verify_krypton_frame_geometry(ks, label)
    ca_b = ks.get("ca_b", [])
    if ca_b and str(ca_b[0][5]) == "CATCHER":
        ss_hs_b = sum(1 for x in ca_b if str(x[6]) in ("H", "S"))
        assert ss_hs_b >= 15, f"{label}: Catcher (ca_b) ss_H+ss_S={ss_hs_b} < 15"
        res["catcher_b_ss_hs"] = ss_hs_b

    # Verify highlight bonds if present
    ha = ks.get("highlight_atoms", [])
    max_hb = 0.0
    for i1, i2 in ks.get("highlight_bonds", []):
        p1, p2 = ha[i1], ha[i2]
        d = math.sqrt(
            (float(p1[0]) - float(p2[0])) ** 2
            + (float(p1[1]) - float(p2[1])) ** 2
            + (float(p1[2]) - float(p2[2])) ** 2
        )
        if d > max_hb:
            max_hb = d
    assert max_hb < 2.2, f"{label}: max_highlight_bond={max_hb:.3f} A >= 2.2 A"
    if ha:
        res["max_highlight_bond_A"] = round(max_hb, 3)
    return res


def attach_highlights(
    ks: dict[str, Any],
    atoms: list[dict[str, Any]],
    specs: list[tuple[str, int, str, str]],
    link_specs: list[tuple[tuple[str, int, str], tuple[str, int, str], str]] | None = None,
) -> None:
    """Attach structured residue highlight markers, sidechain sticks, and distance links.

    specs: list of (chain, resnum, label, role)
    link_specs: list of ((ch1, rn1, atom1), (ch2, rn2, atom2), label)
    """
    by_chain = edr.group_residues(atoms)
    res_lookup = {(r["chain"], r["resnum"]): r for ch in by_chain for r in by_chain[ch]}

    highlights: list[dict[str, Any]] = []
    highlight_atoms: list[list[Any]] = []
    highlight_bonds: list[list[int]] = []
    coord_lookup: dict[tuple[str, int, str], np.ndarray] = {}

    for ch, rn, label, role in specs:
        r = res_lookup.get((ch, rn))
        if not r:
            raise KeyError(f"Missing highlight residue {(ch, rn)} ({label})")
        rname = r["resname"]
        show_names = edr.SIDECHAIN_SHOW_ATOMS.get(
            rname, ("CA", "CB", "CG", "CD", "CE", "NZ", "OD1", "OD2", "OE1", "OE2", "ND2")
        )
        local_idx: dict[str, int] = {}
        for an in show_names:
            if an in r["atoms"]:
                idx = len(highlight_atoms)
                local_idx[an] = idx
                elem = (
                    "N" if an.startswith("N")
                    else ("O" if an.startswith("O") else ("S" if an.startswith("S") else "C"))
                )
                highlight_atoms.append(edr._r2(r["atoms"][an]) + [an, elem, rn, label, role])
                coord_lookup[(ch, rn, an)] = r["atoms"][an]
        for b1, b2 in edr.SIDECHAIN_BOND_PAIRS:
            if b1 in local_idx and b2 in local_idx:
                highlight_bonds.append([local_idx[b1], local_idx[b2]])

        anchor = r["atoms"].get("CA")
        if anchor is None:
            anchor = next(iter(r["atoms"].values()))
        # Prefer key functional sidechain tip for marker focus when available
        tip = None
        for cand in ("SG", "NZ", "OH", "OE1", "OE2", "OD1", "OD2", "CG", "CB"):
            if cand in r["atoms"]:
                tip = r["atoms"][cand]
                break
        highlights.append({
            "chain": ch,
            "resnum": rn,
            "resname": rname,
            "label": label,
            "role": role,
            "color": HIGHLIGHT_ROLE_COLORS.get(role, "#f59e0b"),
            "pos": edr._r2(anchor),
            "tip_pos": edr._r2(tip if tip is not None else anchor),
        })

    highlight_links: list[dict[str, Any]] = []
    for k1, k2, lbl in link_specs or []:
        c1 = coord_lookup.get(k1)
        c2 = coord_lookup.get(k2)
        if c1 is None:
            r1 = res_lookup.get((k1[0], k1[1]))
            if r1 and k1[2] in r1["atoms"]:
                c1 = r1["atoms"][k1[2]]
        if c2 is None:
            r2 = res_lookup.get((k2[0], k2[1]))
            if r2 and k2[2] in r2["atoms"]:
                c2 = r2["atoms"][k2[2]]
        if c1 is not None and c2 is not None:
            d = float(np.linalg.norm(c1 - c2))
            highlight_links.append({
                "p1": edr._r2(c1),
                "p2": edr._r2(c2),
                "dist_A": round(d, 2),
                "label": lbl,
            })

    ks["highlights"] = highlights
    ks["highlight_atoms"] = highlight_atoms
    ks["highlight_bonds"] = highlight_bonds
    ks["highlight_links"] = highlight_links


def compute_d_wall_from_atoms(atoms: list[dict[str, Any]], sys_family: str, chain: str = "A") -> float:
    spec = edr.SYSTEM_SPECS[sys_family]
    ca = {a["resnum"]: a["xyz"] for a in atoms if a["chain"] == chain and a["name"] == "CA"}
    w1 = [ca[r] for r in spec["W1"] if r in ca]
    w2 = [ca[r] for r in spec["W2"] if r in ca]
    return round(float(np.linalg.norm(np.mean(w1, axis=0) - np.mean(w2, axis=0))), 2)


def extract_work_entries() -> dict[str, Any]:
    root = Path("<DATA_ROOT>/peptide_tag")
    structs: dict[str, Any] = {}
    ref_cores: dict[str, np.ndarray] = {}

    # Seed reference cores from canonical holo structures so all alignments share orientation
    bb08_ref_path = root / "option1_apo/inputs/res3_holo.cif"
    bb08_ref_atoms = edr.load_structure_atoms(bb08_ref_path)
    ref_cores["bb08_s1"] = edr.get_core_coords(bb08_ref_atoms, edr.SYSTEM_SPECS["bb08_s1"]["core_CA"], "A")

    t5_ref_path = root / "r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/t5_r8_A0A016QLI0_478_holo_model.cif"
    t5_ref_atoms = edr.load_structure_atoms(t5_ref_path)
    ref_cores["t5_r8"] = edr.get_core_coords(t5_ref_atoms, edr.SYSTEM_SPECS["t5_r8"]["core_CA"], "A")

    def _build_and_store(
        key: str,
        cif_path: Path,
        sys_family: str,
        is_holo: bool,
        hl_specs: list[tuple[str, int, str, str]],
        hl_links: list[tuple[tuple[str, int, str], tuple[str, int, str], str]] | None = None,
        host_mode: str | None = None,
        host_tag_range: tuple[int, int] | None = None,
        host_link_ranges: list[tuple[int, int]] | None = None,
        cys_override: list[dict[str, Any]] | None = None,
        extra_meta: dict[str, Any] | None = None,
    ) -> None:
        if not cif_path.exists():
            raise FileNotFoundError(f"Missing required CIF for {key}: {cif_path}")
        atoms = edr.load_structure_atoms(cif_path)
        core_res = edr.SYSTEM_SPECS[sys_family]["core_CA"]
        c_ch = sorted({a["chain"] for a in atoms})[-1] if host_mode is not None else "A"
        edr.align_atoms_to_ref(atoms, ref_cores[sys_family], core_res, c_ch)
        ks = edr.build_krypton_struct(
            atoms,
            sys_family=sys_family,
            is_holo=is_holo,
            host_mode=host_mode,
            host_tag_range=host_tag_range,
            host_link_ranges=host_link_ranges,
        )
        if cys_override is not None:
            ks["cys_markers"] = cys_override
        attach_highlights(ks, atoms, hl_specs, hl_links)
        ks["source_file"] = str(cif_path)
        if extra_meta:
            ks["meta"] = extra_meta
        v = verify_entry_strict(ks, key)
        print(f"  [OK] struct {key}: {v}")
        structs[key] = ks

    # 1) az21_holo
    _build_and_store(
        "az21_holo",
        root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo/az21_az18_qbal14__holo_model.cif",
        "bb08_s1",
        True,
        hl_specs=[
            ("A", 66, "Y66 (oxyanion)", "oxyanion"),
            ("A", 95, "K95 (nuc)", "triad"),
            ("A", 87, "E87 (base)", "triad"),
            ("B", 13, "T:D13", "triad"),
            ("A", 61, "E61 (Cys site)", "cys_site"),
            ("A", 81, "D81 (b4)", "b4_patch"),
            ("A", 82, "E82 (b4)", "b4_patch"),
            ("A", 84, "E84 (b4)", "b4_patch"),
        ],
        hl_links=[
            (("A", 95, "NZ"), ("B", 13, "CG"), "d_K95_D13"),
            (("A", 87, "OE1"), ("A", 95, "NZ"), "d_E87_K95"),
            (("A", 66, "OH"), ("B", 13, "OD1"), "d_Y66_OD1"),
        ],
        cys_override=[],
        extra_meta={"model_source": "AF3 top (seed-101_sample-4, score=0.9926)"},
    )

    # 2) az21_apo_af3_open
    az21_apo_af3_path = (
        root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x/seed-202_sample-0/az21_az18_qbal14__apo1x_seed-202_sample-0_model.cif"
    )
    _build_and_store(
        "az21_apo_af3_open",
        az21_apo_af3_path,
        "bb08_s1",
        False,
        hl_specs=[
            ("A", 95, "K95", "triad"),
            ("A", 87, "E87", "triad"),
            ("A", 66, "Y66", "oxyanion"),
            ("A", 61, "E61 (Cys site)", "cys_site"),
            ("A", 81, "D81 (b4)", "b4_patch"),
            ("A", 82, "E82 (b4)", "b4_patch"),
            ("A", 84, "E84 (b4)", "b4_patch"),
        ],
        cys_override=[],
        extra_meta={"model_source": "AF3 open sample (seed-202_sample-0)", "d_wall_A": 13.19},
    )

    # 3) az21_apo_chai1
    az21_apo_c1_path = root / "option1/partA_v3/tier1_chai1/preds/az21_az18_qbal14__apo1x/pred.model_idx_1.cif"
    _build_and_store(
        "az21_apo_chai1",
        az21_apo_c1_path,
        "bb08_s1",
        False,
        hl_specs=[
            ("A", 95, "K95", "triad"),
            ("A", 87, "E87", "triad"),
            ("A", 66, "Y66", "oxyanion"),
            ("A", 61, "E61 (Cys site)", "cys_site"),
            ("A", 81, "D81 (b4)", "b4_patch"),
            ("A", 82, "E82 (b4)", "b4_patch"),
            ("A", 84, "E84 (b4)", "b4_patch"),
        ],
        cys_override=[],
        extra_meta={"model_source": "Chai-1 best pTM open (model_idx_1, pTM=0.8467)", "d_wall_A": 10.89},
    )

    # 4) az21_E61C_holo
    e61c_path = root / "option1/partA_v3/sidecar_af3/preds/az21_az18_qbal14__E61C__holo/az21_az18_qbal14__E61C__holo_model.cif"
    e61c_atoms = edr.load_structure_atoms(e61c_path)
    edr.align_atoms_to_ref(e61c_atoms, ref_cores["bb08_s1"], edr.SYSTEM_SPECS["bb08_s1"]["core_CA"], "A")
    c61_ca = next(a["xyz"] for a in e61c_atoms if a["chain"] == "A" and a["resnum"] == 61 and a["name"] == "CA")
    _build_and_store(
        "az21_E61C_holo",
        e61c_path,
        "bb08_s1",
        True,
        hl_specs=[
            ("A", 61, "C61 (maleimide)", "cys_handle"),
            ("A", 66, "Y66", "oxyanion"),
            ("A", 95, "K95", "triad"),
            ("A", 87, "E87", "triad"),
            ("B", 13, "T:D13", "triad"),
            ("A", 81, "D81", "b4_patch"),
            ("A", 82, "E82", "b4_patch"),
            ("A", 84, "E84", "b4_patch"),
        ],
        hl_links=[(("A", 95, "NZ"), ("B", 13, "CG"), "d_K95_D13")],
        cys_override=[{"pos": edr._r2(c61_ca), "label": "C61 (dye)"}],
        extra_meta={"model_source": "AF3 E61C holo top (score=0.9920)"},
    )

    # 5) az21_sfGFP_Nterm_bare16 (3.19 A catalytic!)
    _build_and_store(
        "az21_sfGFP_Nterm_bare16",
        root / "option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_Nterm_bare16/seed-101_sample-3/az21_az18_qbal14__sfGFP_Nterm_bare16_seed-101_sample-3_model.cif",
        "bb08_s1",
        True,
        host_mode="az21_sfGFP_Nterm_bare16",
        host_tag_range=(1, 16),
        host_link_ranges=None,
        hl_specs=[
            ("B", 95, "K95", "triad"),
            ("A", 13, "T:D13 (3.19A)", "triad"),
            ("B", 87, "E87", "triad"),
            ("B", 66, "Y66", "oxyanion"),
            ("B", 61, "E61 (Cys site)", "cys_site"),
            ("B", 81, "D81", "b4_patch"),
            ("B", 82, "E82", "b4_patch"),
            ("B", 84, "E84", "b4_patch"),
        ],
        hl_links=[(("B", 95, "NZ"), ("A", 13, "CG"), "d_K95_D13=3.19A")],
        cys_override=[],
        extra_meta={"d_K95_D13_A": 3.19, "body_clashes": 0},
    )

    # 6) az21_sfGFP_Nterm_stem20 (Arm-2 ejected 29.0 A smoking gun!)
    _build_and_store(
        "az21_sfGFP_Nterm_stem20",
        root / "option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_Nterm_stem20/az21_az18_qbal14__sfGFP_Nterm_stem20_model.cif",
        "bb08_s1",
        True,
        host_mode="az21_sfGFP_Nterm_stem20",
        host_tag_range=(3, 18),
        host_link_ranges=[(1, 2), (19, 20)],
        hl_specs=[
            ("A", 3, "Arm1:R1 (on b2)", "arm1"),
            ("A", 6, "Arm1:V4 (on b2)", "arm1"),
            ("B", 54, "W1:I54 (b2)", "arm1"),
            ("A", 15, "Arm2:D13 (ejected 29A)", "arm2_ejected"),
            ("B", 95, "K95", "triad"),
            ("B", 87, "E87", "triad"),
            ("B", 81, "D81 (b4)", "b4_patch"),
            ("B", 82, "E82 (b4)", "b4_patch"),
            ("B", 84, "E84 (b4)", "b4_patch"),
        ],
        hl_links=[(("B", 95, "NZ"), ("A", 15, "CG"), "Arm2 ejected 29.0A")],
        cys_override=[],
        extra_meta={"d_K95_D13_A": 29.04, "body_clashes": 1},
    )

    # 7) az21_sfGFP_172_loop22 (0 clashes, 3.23 A, 4.45 A body clearance)
    _build_and_store(
        "az21_sfGFP_172_loop22",
        root / "option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__sfGFP_172_loop22/seed-101_sample-1/az21_az18_qbal14__sfGFP_172_loop22_seed-101_sample-1_model.cif",
        "bb08_s1",
        True,
        host_mode="az21_sfGFP_172_loop22",
        host_tag_range=(176, 191),
        host_link_ranges=[(173, 175), (192, 194)],
        hl_specs=[
            ("B", 95, "K95", "triad"),
            ("A", 188, "T:D13 (3.23A)", "triad"),
            ("B", 87, "E87", "triad"),
            ("B", 66, "Y66", "oxyanion"),
            ("B", 61, "E61 (Cys site)", "cys_site"),
            ("B", 81, "D81", "b4_patch"),
            ("B", 82, "E82", "b4_patch"),
            ("B", 84, "E84", "b4_patch"),
        ],
        hl_links=[(("B", 95, "NZ"), ("A", 188, "CG"), "d_K95_D13=3.23A")],
        cys_override=[],
        extra_meta={"d_K95_D13_A": 3.23, "min_body_dist_A": 4.45, "body_clashes": 0},
    )

    # 8) az21_1HZH_CH3_S428_loop22 (PASS, 0 clashes, 3.28 A)
    _build_and_store(
        "az21_1HZH_CH3_S428_loop22",
        root / "option1/specD_partD1/tag_stem_af3/preds/az21_az18_qbal14__1HZH_CH3_S428_loop22/az21_az18_qbal14__1HZH_CH3_S428_loop22_model.cif",
        "bb08_s1",
        True,
        host_mode="az21_1HZH_CH3_S428_loop22",
        host_tag_range=(174, 189),
        host_link_ranges=[(171, 173), (190, 192)],
        hl_specs=[
            ("B", 95, "K95", "triad"),
            ("A", 186, "T:D13 (3.28A)", "triad"),
            ("B", 87, "E87", "triad"),
            ("B", 66, "Y66", "oxyanion"),
            ("B", 61, "E61 (Cys site)", "cys_site"),
            ("B", 81, "D81", "b4_patch"),
            ("B", 82, "E82", "b4_patch"),
            ("B", 84, "E84", "b4_patch"),
        ],
        hl_links=[(("B", 95, "NZ"), ("A", 186, "CG"), "d_K95_D13=3.28A")],
        cys_override=[],
        extra_meta={"d_K95_D13_A": 3.28, "min_body_dist_A": 3.19, "body_clashes": 0, "status": "PASS"},
    )

    # 9) az21_tag_scr_v2 (non-catalytic b3-edge sticking)
    _build_and_store(
        "az21_tag_scr_v2",
        root / "option1/specD_partD1/selectivity_af3/preds/az21__own_scr/az21__own_scr_model.cif",
        "bb08_s1",
        True,
        hl_specs=[
            ("A", 66, "Y66 (b3 edge)", "b3_sticky"),
            ("A", 64, "I64 (b3 edge)", "b3_sticky"),
            ("B", 2, "Scr:D2 (off-target)", "b3_sticky"),
            ("B", 9, "Scr:Y9 (b3 stick)", "b3_sticky"),
            ("A", 95, "K95 (unreacted)", "triad"),
            ("A", 87, "E87", "triad"),
            ("A", 81, "D81 (b4 vacant)", "b4_patch"),
            ("A", 82, "E82 (b4 vacant)", "b4_patch"),
            ("A", 84, "E84 (b4 vacant)", "b4_patch"),
        ],
        hl_links=[(("A", 95, "NZ"), ("B", 2, "CG"), "Non-catalytic off-target")],
        cys_override=[],
        extra_meta={"med_ipsae": 0.6485, "n_any_asx_cat_pass": 0, "med_hb_b3": 9.0, "med_hb_b4": 0.0},
    )

    # 10) t5_r8_holo_annotated
    t5_path = root / "r2_track5_af3/preds/t5_r8_A0A016QLI0_478_holo/t5_r8_A0A016QLI0_478_holo_model.cif"
    t5_atoms = edr.load_structure_atoms(t5_path)
    edr.align_atoms_to_ref(t5_atoms, ref_cores["t5_r8"], edr.SYSTEM_SPECS["t5_r8"]["core_CA"], "A")
    s50_ca = next(a["xyz"] for a in t5_atoms if a["chain"] == "A" and a["resnum"] == 50 and a["name"] == "CA")
    e60_ca = next(a["xyz"] for a in t5_atoms if a["chain"] == "A" and a["resnum"] == 60 and a["name"] == "CA")
    _build_and_store(
        "t5_r8_holo_annotated",
        t5_path,
        "t5_r8",
        True,
        hl_specs=[
            ("B", 8, "T:Ser8 (cis-Pro)", "cis_pro"),
            ("B", 9, "T:Pro9 (cis-Pro)", "cis_pro"),
            ("B", 11, "T:P11 (buried)", "buried_pro"),
            ("B", 2, "T:E2 (salt-br)", "salt_bridge"),
            ("A", 15, "R15 (salt-br)", "salt_bridge"),
            ("B", 10, "T:E10 (solv-free)", "solv_free"),
            ("B", 5, "T:K5", "triad"),
            ("A", 88, "N88", "triad"),
            ("A", 29, "D29", "triad"),
            ("A", 50, "S50 (Cys site)", "cys_site"),
            ("A", 60, "E60 (Cys site)", "cys_site"),
        ],
        hl_links=[
            (("B", 2, "OE1"), ("A", 15, "NH1"), "E2-R15 salt bridge (2.98A)"),
            (("B", 5, "NZ"), ("A", 88, "CG"), "K5-N88 triad (2.83A)"),
            (("A", 29, "OD1"), ("B", 5, "NZ"), "D29-K5 triad"),
        ],
        cys_override=[
            {"pos": edr._r2(s50_ca), "label": "S50 (Cys site)"},
            {"pos": edr._r2(e60_ca), "label": "E60 (Cys site)"},
        ],
        extra_meta={"ser8_pro9_omega_deg": -11.1, "d_K5_N88_A": 2.83, "d_E2_R15_A": 2.98},
    )

    # 11) az04 flip-zip misfold (mpnn3 lineage dead-end)
    _build_and_store(
        "az04__af3_apo_misfold",
        root / "option1/partA_antizip/tier1_af3/preds/az04_mpnn3_combE_E86Q__apo1x/az04_mpnn3_combE_E86Q__apo1x_model.cif",
        "bb08_s1",
        False,
        hl_specs=[
            ("A", 95, "K95", "triad"),
            ("A", 87, "E87", "triad"),
            ("A", 66, "Y66 (flipped b34)", "b3_sticky"),
            ("A", 81, "D81 (flipped b4)", "b4_patch"),
            ("A", 82, "E82 (flipped b4)", "b4_patch"),
            ("A", 84, "E84 (flipped b4)", "b4_patch"),
        ],
        cys_override=[],
        extra_meta={"fold_guard_pass": 0, "med_b34_rmsd_A": 22.38, "med_core_rmsd_A": 3.76, "hb_zipped": 15},
    )

    # Extract 3 NEW MD movies on work
    movies: dict[str, Any] = {}
    work_md_specs = [
        ("az21_apo_open_pH74_310K", root / "option1/specD_partD2/az21_apo_open_pH74_310K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False),
        ("az21_apo_open_pH55_310K", root / "option1/specD_partD2/az21_apo_open_pH55_310K", "cv_timeseries.tsv", "apo_cv", "bb08_s1", False),
        ("az21_ti_4h_rep1", root / "option1/specD_partD2/az21_ti_4h_rep1", "az21_ti_4h_rep1_metrics.tsv", "r2_metrics", "bb08_s1", True),
    ]
    for rid, rdir, ts_name, ts_kind, sfam, is_holo in work_md_specs:
        dcd = rdir / f"{rid}.dcd"
        pdb = rdir / f"{rid}_solvated.pdb"
        tsv = rdir / ts_name
        mv = edr.extract_md_movie(
            rid, rdir, dcd, pdb, tsv, ts_kind, sfam, is_holo,
            ref_core_coords=ref_cores[sfam], n_frames_target=22, compute_apo_cvs=False,
        )
        # Clear spurious D37C marker on az21 frames
        for fr in mv["frames"]:
            fr["cys_markers"] = []
            verify_entry_strict(fr, f"{rid}_t{fr['t_ns']}")
        print(f"  [OK] movie {rid}: {mv['n_movie_frames']}/{mv['total_dcd_frames']} frames verified")
        movies[rid] = mv

    return {
        "host": "work",
        "structures": structs,
        "movies": movies,
        "ref_cores": {k: v.tolist() for k, v in ref_cores.items()},
    }


def assemble_bundle(work_part_path: Path, base_bundle_path: Path, out_path: Path) -> None:
    root = Path("<HOME>/protein-design/peptide_tag")
    base = json.loads(base_bundle_path.read_text())
    work_part = json.loads(work_part_path.read_text())

    reused_struct_keys = [
        "Spy003__af3_holo", "Spy003__af3_apo_closed", "Spy003__af3_apo_open",
        "Spy003__chai1_holo", "Spy003__chai1_apo",
        "Dog__af3_holo", "Dog__af3_apo", "Dog__chai1_holo", "Dog__chai1_apo",
        "w5c_res3__af3_holo", "w5c_res3__af3_apo_open", "w5c_res3__af3_apo_closed",
        "w5c_res3__chai1_holo", "w5c_res3__chai1_apo",
        "az01__af3_holo", "az01__af3_apo_open", "az01__af3_apo_closed",
        "az01__chai1_holo", "az01__chai1_apo",
        "az18__af3_holo", "az18__af3_apo_open", "az18__chai1_holo", "az18__chai1_apo",
        "w5c_mpnn3__af3_holo", "w5c_mpnn3__af3_apo_open", "w5c_mpnn3__af3_apo_closed",
        "w5c_mpnn3__chai1_holo", "w5c_mpnn3__chai1_apo",
        "bb04_v04__af3_holo", "bb04_v04__af3_apo_open", "bb04_v04__chai1_holo", "bb04_v04__chai1_apo",
        "t5_r8__af3_holo", "t5_r8__af3_apo",
        "v43_bb03__af3_holo", "v43_bb03__af3_apo_closed", "v43_bb03__af3_apo_open",
    ]
    reused_movie_keys = [
        "az01_apo_open_310K",
        "az18_apo_open_310K",
        "res3_apo_closed_310K",
        "w5c_res3_ti_4h_rep1",
        "w5c_mpnn3_ti_4h_rep1",
        "t5_r8_A0A016QLI0_478_ti_rep1",
        "w5b_bb04_v04_ti_4h_rep1",
    ]

    structures: dict[str, Any] = {}
    for k in reused_struct_keys:
        if k not in base["structures"]:
            raise KeyError(f"Missing reused structure in {base_bundle_path}: {k}")
        s = base["structures"][k]
        verify_entry_strict(s, f"reused:{k}")
        structures[k] = s

    for k, s in work_part["structures"].items():
        verify_entry_strict(s, f"new:{k}")
        structures[k] = s

    movies: dict[str, Any] = {}
    for k in reused_movie_keys:
        if k not in base["movies"]:
            raise KeyError(f"Missing reused movie in {base_bundle_path}: {k}")
        mv = base["movies"][k]
        for fi, fr in enumerate(mv["frames"]):
            verify_entry_strict(fr, f"reused_movie:{k}:f{fi}")
        movies[k] = mv

    for k, mv in work_part["movies"].items():
        for fi, fr in enumerate(mv["frames"]):
            verify_entry_strict(fr, f"new_movie:{k}:f{fi}")
        movies[k] = mv

    # Extract 2 Colab apo MD movies (lightweight 22-frame seek from DCD)
    for rid, sfam in [
        ("v43_bb03_apo_open_310K", "v43_bb03"),
        ("spy003_apo_closed_310K", "spy003"),
    ]:
        rdir = root / "results/option1_apo" / rid
        dcd = rdir / f"{rid}.dcd"
        pdb = rdir / f"{rid}_solvated.pdb"
        tsv = rdir / "cv_timeseries.tsv"
        # Compute reference core from corresponding AF3 holo structure in base bundle
        holo_key = "v43_bb03__af3_holo" if sfam == "v43_bb03" else "Spy003__af3_holo"
        ca_a = base["structures"][holo_key]["ca_a"]
        core_set = set(edr.SYSTEM_SPECS[sfam]["core_CA"])
        ref_pts = np.array([x[:3] for x in ca_a if int(x[3]) in core_set], dtype=np.float64)
        mv = edr.extract_md_movie(
            rid, rdir, dcd, pdb, tsv, "apo_cv", sfam, False,
            ref_core_coords=ref_pts, n_frames_target=22, compute_apo_cvs=False,
        )
        for fi, fr in enumerate(mv["frames"]):
            verify_entry_strict(fr, f"colab_movie:{rid}:f{fi}")
        print(f"  [OK] colab movie {rid}: {mv['n_movie_frames']}/{mv['total_dcd_frames']} frames verified")
        movies[rid] = mv

    bundle = sanitize_obj({
        "meta": {
            "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "project": "peptide_tag",
            "purpose": "PI Human Visual Audit HTML",
            "viewer_schema": "KryptonCartoonViewer",
            "n_structures": len(structures),
            "n_movies": len(movies),
            "geometry_gate": {
                "max_ca_step_A_lt": 4.5,
                "max_triad_bond_A_lt": 2.2,
                "catcher_ss_hs_ge": 15,
                "nan_count": 0,
            },
        },
        "structures": structures,
        "movies": movies,
        "tables": base.get("tables", {}),
    })

    out_path.parent.mkdir(parents=True, exist_ok=True)
    txt = json.dumps(bundle, separators=(",", ":"), allow_nan=False)
    assert "NaN" not in txt and "Infinity" not in txt, "Found NaN or Infinity in JSON output!"
    out_path.write_text(txt)
    print(f"Wrote {out_path} ({len(txt) / (1024 * 1024):.3f} MB), structures={len(structures)}, movies={len(movies)}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["work", "assemble"], required=True)
    ap.add_argument("--work-json", default="<DATA_ROOT>/peptide_tag/results/option1/pi_work_part.json")
    ap.add_argument("--base-bundle", default="<HOME>/protein-design/peptide_tag/results/option1/dashboard_bundle_2026-12-14.json")
    ap.add_argument("--out", default="<HOME>/protein-design/peptide_tag/results/option1/pi_human_audit_bundle_2026-12-15.json")
    args = ap.parse_args()

    if args.mode == "work":
        res = sanitize_obj(extract_work_entries())
        out_p = Path(args.work_json)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        txt = json.dumps(res, separators=(",", ":"), allow_nan=False)
        assert "NaN" not in txt and "Infinity" not in txt
        out_p.write_text(txt)
        print(f"Wrote {out_p} ({len(txt) / 1024:.1f} KB), structs={len(res['structures'])}, movies={len(res['movies'])}")
    else:
        assemble_bundle(Path(args.work_json), Path(args.base_bundle), Path(args.out))


if __name__ == "__main__":
    main()
