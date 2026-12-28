#!/usr/bin/env python3
"""
Headless PyMOL (.pse) Session Builder for Blind Zero-Leak DLL4-C3 Visualization.

Run via:
  pymol -cq build_dll4_c3_pse.py -- --input-dir <dir> --out-dir <dir>

Generates color-coded, labeled .pse files for 3:3 complexes (and optional
independent 3x C3-Catcher trimer + 1x DLL4-Tag monomer if fallback was triggered).
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path
from typing import Any

from pymol import cmd


COMPLEX_SPECS: dict[str, dict[str, Any]] = {
    "dll4_c3_spy001_3x3": {
        "c3_len": 346,
        "dll4_len": 400,
        "nhis": (1, 8),
        "catcher": (9, 124),
        "linker251": (125, 132),
        "c3_core": (133, 336),
        "chis": (337, 346),
        "dll4_core": (1, 376),
        "dll4_gs": (377, 378),
        "tag": (379, 391),
        "dll4_chis": (392, 400),
        "lys": 42,
        "glu": 88,
        "asp": 385,
        "catcher_label": "SpyCatcher001",
        "tag_label": "SpyTag001",
    },
    "dll4_c3_res3_t2wt_3x3": {
        "c3_len": 336,
        "dll4_len": 403,
        "nhis": (1, 8),
        "catcher": (9, 114),
        "linker251": (115, 122),
        "c3_core": (123, 326),
        "chis": (327, 336),
        "dll4_core": (1, 376),
        "dll4_gs": (377, 378),
        "tag": (379, 394),
        "dll4_chis": (395, 403),
        "lys": 103,
        "glu": 95,
        "asp": 391,
        "catcher_label": "res3_0cys",
        "tag_label": "T2_WT",
    },
}

C3_COLORS = {"A": "slate", "B": "tv_blue", "C": "marine"}
DLL4_COLORS = {"D": "wheat", "E": "lightorange", "F": "paleyellow"}
CATCHER_COLORS = {"A": "forest", "B": "lime", "C": "chartreuse"}
TAG_COLORS = {"D": "firebrick", "E": "red", "F": "magenta"}


def _atom_xyz(sel: str) -> tuple[float, float, float] | None:
    coords = cmd.get_coords(sel, 1)
    if coords is None or len(coords) == 0:
        return None
    return float(coords[0][0]), float(coords[0][1]), float(coords[0][2])


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _apply_style_defaults() -> None:
    cmd.bg_color("white")
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("dash_width", 2.5)
    cmd.set("dash_gap", 0.3)
    cmd.set("label_size", 16)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("stick_radius", 0.22)


def build_3x3_pse(cif_path: Path, pse_path: Path, job_name: str) -> None:
    spec = COMPLEX_SPECS[job_name]
    cmd.reinitialize()
    _apply_style_defaults()

    obj = job_name
    cmd.load(str(cif_path), obj)
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)

    # Named domain selections
    c3_chains = ["A", "B", "C"]
    dll4_chains = ["D", "E", "F"]

    cmd.select("C3_cores", f"{obj} and chain A+B+C and resi {spec['c3_core'][0]}-{spec['c3_core'][1]}")
    cmd.select("DLL4_ectodomains", f"{obj} and chain D+E+F and resi {spec['dll4_core'][0]}-{spec['dll4_core'][1]}")
    cmd.select("Linker_251", f"{obj} and chain A+B+C and resi {spec['linker251'][0]}-{spec['linker251'][1]}")
    cmd.select(
        "His6_tails",
        f"({obj} and chain A+B+C and (resi {spec['nhis'][0]}-{spec['nhis'][1]} or resi {spec['chis'][0]}-{spec['chis'][1]})) "
        f"or ({obj} and chain D+E+F and resi {spec['dll4_chis'][0]}-{spec['dll4_chis'][1]})",
    )
    cmd.select("DLL4_GS_junction", f"{obj} and chain D+E+F and resi {spec['dll4_gs'][0]}-{spec['dll4_gs'][1]}")
    cmd.select(spec["catcher_label"], f"{obj} and chain A+B+C and resi {spec['catcher'][0]}-{spec['catcher'][1]}")
    cmd.select(spec["tag_label"], f"{obj} and chain D+E+F and resi {spec['tag'][0]}-{spec['tag'][1]}")

    # Color chains & domains cleanly
    for ch in c3_chains:
        cmd.color(C3_COLORS[ch], f"{obj} and chain {ch} and resi {spec['c3_core'][0]}-{spec['c3_core'][1]}")
        cmd.color(CATCHER_COLORS[ch], f"{obj} and chain {ch} and resi {spec['catcher'][0]}-{spec['catcher'][1]}")
        cmd.color("gray70", f"{obj} and chain {ch} and resi {spec['linker251'][0]}-{spec['linker251'][1]}")
        cmd.color(
            "gray50",
            f"{obj} and chain {ch} and (resi {spec['nhis'][0]}-{spec['nhis'][1]} or resi {spec['chis'][0]}-{spec['chis'][1]})",
        )

    for ch in dll4_chains:
        cmd.color(DLL4_COLORS[ch], f"{obj} and chain {ch} and resi {spec['dll4_core'][0]}-{spec['dll4_core'][1]}")
        cmd.color("gray60", f"{obj} and chain {ch} and resi {spec['dll4_gs'][0]}-{spec['dll4_gs'][1]}")
        cmd.color(TAG_COLORS[ch], f"{obj} and chain {ch} and resi {spec['tag'][0]}-{spec['tag'][1]}")
        cmd.show("sticks", f"{obj} and chain {ch} and resi {spec['tag'][0]}-{spec['tag'][1]} and sidechain")
        cmd.color("gray50", f"{obj} and chain {ch} and resi {spec['dll4_chis'][0]}-{spec['dll4_chis'][1]}")

    # Match C3 chains A,B,C -> DLL4 chains D,E,F by minimum Lys NZ - Asp CG distance
    pair_d: dict[tuple[str, str], float] = {}
    for c_ch in c3_chains:
        nz = _atom_xyz(f"{obj} and chain {c_ch} and resi {spec['lys']} and name NZ")
        for d_ch in dll4_chains:
            cg = _atom_xyz(f"{obj} and chain {d_ch} and resi {spec['asp']} and name CG")
            pair_d[(c_ch, d_ch)] = _dist(nz, cg) if (nz and cg) else 9999.0

    best_perm = min(
        itertools.permutations(dll4_chains),
        key=lambda perm: sum(pair_d[(c_ch, d_ch)] for c_ch, d_ch in zip(c3_chains, perm)),
    )

    # Highlight catalytic triad (Lys/Glu yellow, Asp cyan) + distance dashes + labels
    triad_sel_parts = []
    for c_ch, d_ch in zip(c3_chains, best_perm):
        k_sel = f"{obj} and chain {c_ch} and resi {spec['lys']}"
        e_sel = f"{obj} and chain {c_ch} and resi {spec['glu']}"
        d_sel = f"{obj} and chain {d_ch} and resi {spec['asp']}"
        triad_sel_parts.extend([f"({k_sel})", f"({e_sel})", f"({d_sel})"])

        cmd.show("sticks", f"({k_sel}) or ({e_sel}) or ({d_sel})")
        cmd.color("yellow", f"({k_sel}) or ({e_sel})")
        cmd.color("cyan", d_sel)
        cmd.util.cnc(f"({k_sel}) or ({e_sel}) or ({d_sel})")

        # Closest Glu OE and Asp OD for clean measurements
        nz_xyz = _atom_xyz(f"{k_sel} and name NZ")
        oe_best = "OE1"
        oe_best_d = 9999.0
        for oe_name in ("OE1", "OE2"):
            xyz = _atom_xyz(f"{e_sel} and name {oe_name}")
            if nz_xyz and xyz and _dist(nz_xyz, xyz) < oe_best_d:
                oe_best_d = _dist(nz_xyz, xyz)
                oe_best = oe_name

        od_best = "OD1"
        od_best_d = 9999.0
        oe_xyz = _atom_xyz(f"{e_sel} and name {oe_best}")
        for od_name in ("OD1", "OD2"):
            xyz = _atom_xyz(f"{d_sel} and name {od_name}")
            if oe_xyz and xyz and _dist(oe_xyz, xyz) < od_best_d:
                od_best_d = _dist(oe_xyz, xyz)
                od_best = od_name

        cmd.distance(f"dist_{c_ch}{d_ch}_Lys_Asp", f"{k_sel} and name NZ", f"{d_sel} and name CG")
        cmd.distance(f"dist_{c_ch}_Glu_Lys", f"{e_sel} and name {oe_best}", f"{k_sel} and name NZ")
        cmd.distance(f"dist_{c_ch}{d_ch}_Glu_Asp", f"{e_sel} and name {oe_best}", f"{d_sel} and name {od_best}")

        cmd.label(f"{k_sel} and name CA", f'"{c_ch}:K{spec["lys"]}"')
        cmd.label(f"{e_sel} and name CA", f'"{c_ch}:E{spec["glu"]}"')
        cmd.label(f"{d_sel} and name CA", f'"{d_ch}:D{spec["asp"]}"')

    cmd.select("Catalytic_triads", " or ".join(triad_sel_parts))
    cmd.group("Distances", "dist_*")
    cmd.deselect()
    cmd.orient(obj)
    cmd.zoom(obj, 4.0)
    pse_path.parent.mkdir(parents=True, exist_ok=True)
    cmd.save(str(pse_path))
    print(f"SAVED {pse_path}")


def build_independent_c3_pse(cif_path: Path, pse_path: Path, base_key: str) -> None:
    spec = COMPLEX_SPECS[base_key]
    cmd.reinitialize()
    _apply_style_defaults()
    obj = f"{base_key.replace('_3x3', '')}_c3_trimer"
    cmd.load(str(cif_path), obj)
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)

    for ch in ("A", "B", "C"):
        cmd.color(C3_COLORS[ch], f"{obj} and chain {ch} and resi {spec['c3_core'][0]}-{spec['c3_core'][1]}")
        cmd.color(CATCHER_COLORS[ch], f"{obj} and chain {ch} and resi {spec['catcher'][0]}-{spec['catcher'][1]}")
        cmd.color("gray70", f"{obj} and chain {ch} and resi {spec['linker251'][0]}-{spec['linker251'][1]}")
        cmd.color(
            "gray50",
            f"{obj} and chain {ch} and (resi {spec['nhis'][0]}-{spec['nhis'][1]} or resi {spec['chis'][0]}-{spec['chis'][1]})",
        )
        k_sel = f"{obj} and chain {ch} and resi {spec['lys']}"
        e_sel = f"{obj} and chain {ch} and resi {spec['glu']}"
        cmd.show("sticks", f"({k_sel}) or ({e_sel})")
        cmd.color("yellow", f"({k_sel}) or ({e_sel})")
        cmd.util.cnc(f"({k_sel}) or ({e_sel})")
        cmd.label(f"{k_sel} and name CA", f'"{ch}:K{spec["lys"]}"')
        cmd.label(f"{e_sel} and name CA", f'"{ch}:E{spec["glu"]}"')

    cmd.select("C3_cores", f"{obj} and resi {spec['c3_core'][0]}-{spec['c3_core'][1]}")
    cmd.select(spec["catcher_label"], f"{obj} and resi {spec['catcher'][0]}-{spec['catcher'][1]}")
    cmd.select("Linker_251", f"{obj} and resi {spec['linker251'][0]}-{spec['linker251'][1]}")
    cmd.select(
        "His6_tails",
        f"{obj} and (resi {spec['nhis'][0]}-{spec['nhis'][1]} or resi {spec['chis'][0]}-{spec['chis'][1]})",
    )
    cmd.deselect()
    cmd.orient(obj)
    cmd.zoom(obj, 4.0)
    cmd.save(str(pse_path))
    print(f"SAVED {pse_path}")


def build_independent_dll4_pse(cif_path: Path, pse_path: Path, base_key: str) -> None:
    spec = COMPLEX_SPECS[base_key]
    cmd.reinitialize()
    _apply_style_defaults()
    obj = f"{base_key.replace('_3x3', '')}_dll4_monomer"
    cmd.load(str(cif_path), obj)
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)

    cmd.color("wheat", f"{obj} and chain A and resi {spec['dll4_core'][0]}-{spec['dll4_core'][1]}")
    cmd.color("gray60", f"{obj} and chain A and resi {spec['dll4_gs'][0]}-{spec['dll4_gs'][1]}")
    cmd.color("firebrick", f"{obj} and chain A and resi {spec['tag'][0]}-{spec['tag'][1]}")
    cmd.show("sticks", f"{obj} and chain A and resi {spec['tag'][0]}-{spec['tag'][1]} and sidechain")
    cmd.color("gray50", f"{obj} and chain A and resi {spec['dll4_chis'][0]}-{spec['dll4_chis'][1]}")

    d_sel = f"{obj} and chain A and resi {spec['asp']}"
    cmd.show("sticks", d_sel)
    cmd.color("cyan", d_sel)
    cmd.util.cnc(d_sel)
    cmd.label(f"{d_sel} and name CA", f'"A:D{spec["asp"]}"')

    cmd.select("DLL4_ectodomain", f"{obj} and resi {spec['dll4_core'][0]}-{spec['dll4_core'][1]}")
    cmd.select(spec["tag_label"], f"{obj} and resi {spec['tag'][0]}-{spec['tag'][1]}")
    cmd.select("His6_tail", f"{obj} and resi {spec['dll4_chis'][0]}-{spec['dll4_chis'][1]}")
    cmd.deselect()
    cmd.orient(obj)
    cmd.zoom(obj, 4.0)
    cmd.save(str(pse_path))
    print(f"SAVED {pse_path}")


def main() -> None:
    ap = argparse.ArgumentParser(description="Build PyMOL .pse files for DLL4-C3 AF3 predictions")
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    for job_name in COMPLEX_SPECS:
        cif = args.input_dir / f"{job_name}_model.cif"
        if cif.exists():
            build_3x3_pse(cif, args.out_dir / f"{job_name}.pse", job_name)

        prefix = job_name.replace("_3x3", "")
        c3_cif = args.input_dir / f"{prefix}_c3_trimer_model.cif"
        dll4_cif = args.input_dir / f"{prefix}_dll4_monomer_model.cif"
        if c3_cif.exists():
            build_independent_c3_pse(c3_cif, args.out_dir / f"{prefix}_c3_trimer.pse", job_name)
        if dll4_cif.exists():
            build_independent_dll4_pse(dll4_cif, args.out_dir / f"{prefix}_dll4_monomer.pse", job_name)


if __name__ in ("__main__", "pymol", Path(__file__).stem):
    main()
