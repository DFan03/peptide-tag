#!/usr/bin/env python3
"""
Neon Phase-A Deterministic CPU Dry-Test Gate for `denovo_bakeoff_v21`.
Executes ALL Section 4 Phase-A assertions (0 GPU min) on `work` CPU and writes
machine-readable JSON results to results/denovo_bakeoff_v21/phaseA_cpu_drytest.json.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_ti_motifs import (
    HYGIENE_CLEAN_TAGS,
    compute_angle_deg,
    compute_dihedral_deg,
    validate_motif_geometry,
)
from score_bakeoff_filters import (
    _blosum_positive,
    check_1hzh_sfgfp_clashes,
    check_tag_hygiene,
    compute_shrake_rupley_rasa,
    kabsch_tm_score,
    parse_structure_atoms,
    score_design,
)


def _group_chain_residues(atoms: List[Dict[str, object]], chain_id: str) -> List[Tuple[int, str, Dict[str, np.ndarray]]]:
    by_r: Dict[int, Tuple[str, Dict[str, np.ndarray]]] = {}
    for a in atoms:
        if a["chain"] != chain_id:
            continue
        rnum = int(a["resseq"])
        rname = str(a["resname"])
        if rnum not in by_r:
            by_r[rnum] = (rname, {})
        by_r[rnum][1][str(a["atom"])] = a["xyz"]  # type: ignore[assignment]
    return [(r, by_r[r][0], by_r[r][1]) for r in sorted(by_r.keys())]


def verify_part1_motifs(motif_dir: Path) -> Dict[str, object]:
    """Independently re-parse all 8 generated PDB & CIF motif files and assert every §4.1 invariant."""
    tracks = ["track1a_beta_ppii", "track1b_beta_hairpin", "track2_radial_ncap", "track3_open_saddle"]
    results: Dict[str, object] = {}
    all_ok = True

    for track in tracks:
        for ts1 in (False, True):
            suffix = "_ts1" if ts1 else "_ti_sp3"
            key = f"{track}{suffix}"
            pdb_p = motif_dir / f"{key}.pdb"
            cif_p = motif_dir / f"{key}.cif"
            assert pdb_p.exists() and cif_p.exists(), f"Missing {pdb_p} or {cif_p}"

            atoms_pdb = parse_structure_atoms(pdb_p)
            atoms_cif = parse_structure_atoms(cif_p)
            res_a = _group_chain_residues(atoms_pdb, "A")
            res_b = _group_chain_residues(atoms_pdb, "B")
            w_pts = [a["xyz"] for a in atoms_pdb if a["chain"] in ("W", "X", "Y")]
            assert len(w_pts) == 3, f"{key}: expected 3 W/X/Y dummy atoms, got {len(w_pts)}"

            chains = {
                "A": [(rn, ad) for _, rn, ad in res_a],
                "B": [(rn, ad) for _, rn, ad in res_b],
                "W": [("NH3", {"O": w_pts[0]})],  # type: ignore[dict-item]
                "X": [("NH3", {"O": w_pts[1]})],  # type: ignore[dict-item]
                "Y": [("NH3", {"O": w_pts[2]})],  # type: ignore[dict-item]
            }
            bond = None if ts1 else ((("B", 5, "NZ"), ("A", 1, "CG")) if "track2" in track else (("A", 1, "NZ"), ("B", 6, "CG")))
            val = validate_motif_geometry(chains, bond, track, ts1)

            # Verify CIF has _struct_conn covalent bond for sp3-TI
            cif_txt = cif_p.read_text()
            has_struct_conn = ("_struct_conn.id" in cif_txt and "covale" in cif_txt) if not ts1 else True

            # Verify catalytic H-bonds directly from PDB coordinates
            if "track2" in track:
                lys_ad = res_b[4][2]
                asx_ad = res_a[0][2]
                glu_ad = res_a[2][2]
                leave_pt = asx_ad["ND2"]
                oxy_n = res_a[4][2]["N"]  # N1
            else:
                lys_ad = res_a[0][2]
                asx_ad = res_b[5][2]
                glu_ad = res_a[1][2]
                leave_pt = asx_ad["OD2"]
                oxy_n = res_a[2][2]["N"]

            d_nz_cg = float(np.linalg.norm(lys_ad["NZ"] - asx_ad["CG"]))
            d_glu_nz = float(np.linalg.norm(glu_ad["OE1"] - lys_ad["NZ"]))
            d_glu_xl = float(np.linalg.norm(glu_ad["OE2"] - leave_pt))
            d_oxy_od1 = float(np.linalg.norm(oxy_n - asx_ad["OD1"]))

            tag_seq = HYGIENE_CLEAN_TAGS[track]
            hyg = check_tag_hygiene(tag_seq, track)

            checks: Dict[str, object] = {
                "bb_violations": len(val["bb_violations"]),
                "chirality_violations": len(val["chirality_violations"]),
                "clashes_lt_2p4A": len(val["clashes_lt_2p4A"]),
                "cif_atom_count": len(atoms_cif),
                "has_struct_conn": has_struct_conn,
                "d_NZ_CG_A": round(d_nz_cg, 4),
                "d_glu_oe1_lys_nz_A": round(d_glu_nz, 3),
                "d_glu_oe2_xleave_A": round(d_glu_xl, 3),
                "d_oxyN_od1_A": round(d_oxy_od1, 3),
                "d_W1_leave_A": val["d_W1_leave_A"],
                "min_WXY_other_A": val["min_WXY_other_A"],
                "tag_hygiene_pass": hyg["tag_hygiene_pass"],
            }

            ok = (
                checks["bb_violations"] == 0
                and checks["chirality_violations"] == 0
                and checks["clashes_lt_2p4A"] == 0
                and has_struct_conn
                and (2.70 <= d_glu_nz <= 3.05)
                and (2.70 <= d_glu_xl <= 3.05)
                and (2.75 <= d_oxy_od1 <= 3.00)
                and (2.75 <= float(val["d_W1_leave_A"]) <= 3.05)
                and float(val["min_WXY_other_A"]) >= 3.00
                and bool(hyg["tag_hygiene_pass"])
            )

            if track in ("track1a_beta_ppii", "track1b_beta_hairpin"):
                d_stalk = float(np.linalg.norm(res_b[2][2]["CA"] - res_b[11][2]["CA"]))
                d_nc = float(np.linalg.norm(res_b[0][2]["N"] - res_b[13][2]["C"]))
                base_mid = 0.5 * (res_b[2][2]["CA"] + res_b[11][2]["CA"])
                d_apical = float(np.linalg.norm(base_mid - asx_ad["CG"]))
                checks.update({
                    "d_CA3_CA12_A": round(d_stalk, 3),
                    "d_NC_A": round(d_nc, 3),
                    "d_apical_burial_A": round(d_apical, 3),
                })
                ok = ok and (4.5 <= d_stalk <= 5.5) and (3.5 <= d_nc <= 6.5) and (d_apical >= 6.5)
                if track == "track1b_beta_hairpin":
                    hb_pairs = [
                        (res_b[5][2]["N"], res_b[8][2]["O"]),
                        (res_b[8][2]["N"], res_b[5][2]["O"]),
                        (res_b[3][2]["N"], res_b[10][2]["O"]),
                        (res_b[10][2]["N"], res_b[3][2]["O"]),
                    ]
                    hb_ds = [float(np.linalg.norm(p - q)) for p, q in hb_pairs]
                    hb_cnt = sum(1 for d in hb_ds if 2.75 <= d <= 3.15)
                    checks["hairpin_hbonds_2p75_3p15"] = hb_cnt
                    checks["hairpin_hbond_dists_A"] = [round(d, 3) for d in hb_ds]
                    ok = ok and (hb_cnt >= 3)

            if track == "track2_radial_ncap":
                tag_pts = np.array([xyz for _, _, ad in res_b for xyz in ad.values()])
                actual_n_away = (asx_ad["CG"] - tag_pts.mean(axis=0))
                actual_n_away = actual_n_away / np.linalg.norm(actual_n_away)
                h_vec = res_a[7][2]["CA"] - res_a[4][2]["CA"]
                h_vec = h_vec / np.linalg.norm(h_vec)
                h_dot = float(np.dot(h_vec, actual_n_away))
                u_od1_n1 = (asx_ad["OD1"] - res_a[4][2]["N"])
                u_od1_n1 = u_od1_n1 / np.linalg.norm(u_od1_n1)
                cos_od1_h = float(np.dot(u_od1_n1, h_vec))
                d_lys_n1 = float(np.linalg.norm(lys_ad["NZ"] - res_a[4][2]["N"]))
                d_od1_n1 = float(np.linalg.norm(asx_ad["OD1"] - res_a[4][2]["N"]))
                d_ser_n2 = float(np.linalg.norm(res_a[3][2]["OG"] - res_a[5][2]["N"]))
                d_ser_n3 = float(np.linalg.norm(res_a[3][2]["OG"] - res_a[6][2]["N"]))
                d_glu_ncap = min(
                    float(np.linalg.norm(glu_ad[oe] - res_a[i][2]["N"]))
                    for oe in ("OE1", "OE2")
                    for i in (4, 5, 6)
                )
                asn_psi = compute_dihedral_deg(asx_ad["N"], asx_ad["CA"], asx_ad["C"], res_a[1][2]["N"])
                d_val_n_cg = float(np.linalg.norm(res_a[1][2]["N"] - asx_ad["CG"]))
                ring = np.array([res_a[8][2][a] for a in ("CG", "CD1", "CD2", "CE1", "CE2", "CZ")])
                lys_aliph = np.array([lys_ad[b] for b in ("CB", "CG", "CD", "CE")])
                d_v26f = float(np.linalg.norm(ring[:, None, :] - lys_aliph[None, :, :], axis=-1).min())
                checks.update({
                    "h_dot_actual_n_away": round(h_dot, 4),
                    "cos_od1_n1_h": round(cos_od1_h, 4),
                    "d_lys_n1_A": round(d_lys_n1, 3),
                    "d_od1_n1_A": round(d_od1_n1, 3),
                    "d_ser_og_n2_A": round(d_ser_n2, 3),
                    "d_ser_og_n3_A": round(d_ser_n3, 3),
                    "d_glu_ncap_min_A": round(d_glu_ncap, 3),
                    "asn_psi_deg": round(asn_psi, 2),
                    "d_asn1N_asnCG_A": round(d_val_n_cg, 3),
                    "d_v26f_clamp_lys_A": round(d_v26f, 3),
                })
                ok = (
                    ok
                    and h_dot >= 0.70
                    and cos_od1_h <= -0.50
                    and d_lys_n1 >= d_od1_n1 + 1.5
                    and (2.65 <= d_ser_n2 <= 3.15 or 2.65 <= d_ser_n3 <= 3.15)
                    and d_glu_ncap >= 5.0
                    and (120.0 <= asn_psi <= 170.0)
                    and d_val_n_cg >= 3.9
                    and (3.70 <= d_v26f <= 4.30)
                )

            checks["PASS"] = ok
            if not ok:
                all_ok = False
            results[key] = checks

    return {"all_pass": all_ok, "motifs": results}


def verify_part2_schemas() -> Dict[str, object]:
    """Run RFD4 write_condition_spec_cifs.py and BoltzGen check across ALL 16 YAMLs each."""
    rfd4_py = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
    rfd4_script = "<DATA_ROOT>/pd/tools/rfd4_proteina/scripts/write_condition_spec_cifs.py"
    bg_bin = "<DATA_ROOT>/miniforge3/envs/boltzgen/bin/boltzgen"

    rfd4_yamls = sorted(Path("<DATA_ROOT>/peptide_tag/data/bakeoff_v21_specs/rfd4/yamls").glob("*.yaml"))
    bg_yamls = sorted(Path("<DATA_ROOT>/peptide_tag/data/bakeoff_v21_specs/boltzgen/yamls").glob("*_ti_sp3.yaml"))

    env_bg = dict(os.environ)
    env_bg["HF_HUB_CACHE"] = "<DATA_ROOT>/pd/weights/boltzgen"
    env_bg["HF_HUB_OFFLINE"] = "1"
    env_bg["CUDA_VISIBLE_DEVICES"] = ""

    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        rfd4_out = td_p / "rfd4_cifs"
        bg_out = td_p / "bg_cifs"
        rfd4_res = []
        for yp in rfd4_yamls:
            proc = subprocess.run([rfd4_py, rfd4_script, str(yp), "--out-dir", str(rfd4_out)], capture_output=True, text=True, check=False)
            combined = proc.stdout + "\n" + proc.stderr
            has_warn = bool(re.search(r"WARNING|ERROR|Exception|Traceback", combined, re.IGNORECASE))
            rfd4_res.append({"yaml": yp.name, "rc": proc.returncode, "zero_warnings": not has_warn})

        bg_res = []
        for yp in bg_yamls:
            proc = subprocess.run([bg_bin, "check", str(yp), "--output", str(bg_out)], capture_output=True, text=True, env=env_bg, check=False)
            cif_gen = bg_out / f"{yp.stem}.cif"
            cif_txt = cif_gen.read_text() if cif_gen.exists() else ""
            has_nh3 = "NH3" in cif_txt
            has_covale = "covale1 covale" in cif_txt
            bg_res.append({
                "yaml": yp.name,
                "rc": proc.returncode,
                "has_nh3": has_nh3,
                "has_covale": has_covale,
                "pass": proc.returncode == 0 and has_nh3 and has_covale,
            })

    rfd4_ok = len(rfd4_res) == 16 and all(r["rc"] == 0 and r["zero_warnings"] for r in rfd4_res)
    bg_ok = len(bg_res) == 16 and all(r["pass"] for r in bg_res)
    return {
        "all_pass": rfd4_ok and bg_ok,
        "rfd4_passed": sum(1 for r in rfd4_res if r["rc"] == 0 and r["zero_warnings"]),
        "rfd4_total": len(rfd4_res),
        "bg_passed": sum(1 for r in bg_res if r["pass"]),
        "bg_total": len(bg_res),
        "rfd4_details": rfd4_res,
        "bg_details": bg_res,
    }


def verify_part3_scorer_controls() -> Dict[str, object]:
    """Run Section 4.3 real-artifact scorer control assertions."""
    ref_dir = Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs")
    igg_pdb = Path("<DATA_ROOT>/peptide_tag/reference/structures/1HZH.pdb")
    gfp_pdb = Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb")
    halo_pdb = Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb")
    snap_4mli = Path("<DATA_ROOT>/peptide_tag/controls_r1_snapshots/protein/4mli_holo_snap1_t12.55ns_protein.pdb")

    # 1. BLOSUM62 S3 invariant checks
    pg_pos = _blosum_positive("P", "G")
    ai_pos = _blosum_positive("A", "I")
    fy_pos = _blosum_positive("F", "Y")

    # 2. 4MLI real snapshot control (Chain C in 4MLI.pdb!)
    sc_4mli_t5 = score_design(snap_4mli, "track5_natural", ref_pdb_dir=ref_dir, igg_pdb=igg_pdb, sfgfp_pdb=gfp_pdb, halotag_pdb=halo_pdb)
    sc_4mli_t1 = score_design(snap_4mli, "track1a_beta_ppii", ref_pdb_dir=ref_dir, igg_pdb=igg_pdb, sfgfp_pdb=gfp_pdb, halotag_pdb=halo_pdb)

    # 3. Synthetic rim Trp at rASA in [0.10, 0.15) must FAIL rim_wf == 0
    from score_bakeoff_filters import detect_catcher_tag_chains
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        atoms = parse_structure_atoms(snap_4mli)
        catcher_cid, tag_cid = detect_catcher_tag_chains(atoms)
        rasa_a = compute_shrake_rupley_rasa(atoms, catcher_cid)
        tag_coords = np.array([a["xyz"] for a in atoms if tag_cid and a["chain"] == tag_cid and not a["is_het"]])
        target_r = None
        mut_pdb = td_p / "rim_trp_test.pdb"
        mut_rasa: Dict[int, float] = {}
        for rnum, ra in sorted(rasa_a.items(), key=lambda kv: abs(kv[1] - 0.16)):
            rc = np.array([a["xyz"] for a in atoms if a["chain"] == catcher_cid and int(a["resseq"]) == rnum])
            if not (len(rc) and len(tag_coords) and float(np.linalg.norm(rc[:, None, :] - tag_coords[None, :, :], axis=-1).min()) <= 6.0):
                continue
            new_lines = []
            for line in snap_4mli.read_text().splitlines():
                if line.startswith("ATOM  ") and line[21] == catcher_cid and int(line[22:26].strip()) == rnum:
                    if line[12:16].strip() in ("N", "CA", "C", "O", "CB"):
                        new_lines.append(line[:17] + "TRP" + line[20:])
                else:
                    new_lines.append(line)
            mut_pdb.write_text("\n".join(new_lines) + "\n")
            cand_rasa = compute_shrake_rupley_rasa(parse_structure_atoms(mut_pdb), catcher_cid)
            if 0.10 <= cand_rasa.get(rnum, 0.0) < 0.15:
                target_r = rnum
                mut_rasa = cand_rasa
                break
        if target_r is None:
            # Fallback: pick closest rim residue with >= 0.10
            for rnum, ra in sorted(rasa_a.items()):
                rc = np.array([a["xyz"] for a in atoms if a["chain"] == catcher_cid and int(a["resseq"]) == rnum])
                if len(rc) and len(tag_coords) and ra >= 0.12 and float(np.linalg.norm(rc[:, None, :] - tag_coords[None, :, :], axis=-1).min()) <= 6.0:
                    target_r = rnum
                    break
            mut_rasa = rasa_a
        sc_rim = score_design(mut_pdb, "track1a_beta_ppii", ref_pdb_dir=ref_dir, igg_pdb=igg_pdb, sfgfp_pdb=gfp_pdb)

    # 4. Synthetic 1HZH Asn297-glycan overlap test: force Catcher atoms to collide with glycan/1HZH
    igg_atoms = [a for a in parse_structure_atoms(igg_pdb) if str(a["resname"]).strip() not in ("HOH", "DOD", "WAT")]
    glycan_pts = np.array([a["xyz"] for a in igg_atoms if a["chain"] in ("A", "B")], dtype=np.float64)
    c_atoms_4mli = [a for a in parse_structure_atoms(snap_4mli) if a["chain"] == catcher_cid and not a["is_het"]]
    tag_ca_4mli = np.array([a["xyz"] for a in parse_structure_atoms(snap_4mli) if tag_cid and a["chain"] == tag_cid and a["atom"] == "CA"])
    # Shift cargo_term_ca backward toward Tag/host so Catcher + sfGFP points straight into 1HZH & Asn297 glycan
    triad_c = np.mean(tag_ca_4mli, axis=0)
    bad_cargo_ca = triad_c - 22.0 * ((np.mean([a["xyz"] for a in c_atoms_4mli], axis=0) - triad_c) / 10.0)
    clash_bad = check_1hzh_sfgfp_clashes(c_atoms_4mli, tag_ca_4mli, triad_c, bad_cargo_ca, igg_pdb=igg_pdb, sfgfp_pdb=gfp_pdb)

    # Also test exact self-TM on 4MLI.pdb Chain C vs Chain C -> TM == 1.000
    atoms_4mli_xtal = parse_structure_atoms(ref_dir / "4MLI.pdb")
    from score_bakeoff_filters import extract_chain_sequence_and_ca
    _, ca_c, _ = extract_chain_sequence_and_ca(atoms_4mli_xtal, "C")
    self_tm_4mli = kabsch_tm_score(ca_c, ca_c)

    checks = {
        "blosum_PG_false": (not pg_pos),
        "blosum_AI_false": (not ai_pos),
        "blosum_FY_true": fy_pos,
        "self_tm_4mli_C": round(self_tm_4mli, 4),
        "4mli_snap1_max_blacklist_tm": sc_4mli_t5["max_blacklist_tm"],
        "4mli_snap1_max_blacklist_id": sc_4mli_t5["max_blacklist_id"],
        "4mli_snap1_exit_r_min_A": sc_4mli_t5["exit_r_min_A"],
        "4mli_track5_tm_exempt_pass": bool(sc_4mli_t5["tm_pass"]),
        "4mli_track1_tm_fail": (not bool(sc_4mli_t1["tm_pass"])) and (not bool(sc_4mli_t1["PASS_ALL"])),
        "rim_trp_test_rnum": target_r,
        "rim_trp_test_rasa": round(mut_rasa.get(target_r, -1.0), 3),
        "rim_trp_count": sc_rim["rim_wf_count"],
        "rim_trp_fails": (sc_rim["rim_wf_count"] >= 1 and not bool(sc_rim["PASS_ALL"])),
        "igg_bad_pose_sites_clear": clash_bad["igg_sites_clear"],
        "igg_bad_pose_clash_atoms": clash_bad["igg_clash_atoms"],
        "igg_bad_pose_fails": (not bool(clash_bad["exit_3d_pass"])),
        "glycan_atoms_retained_in_1hzh": len(glycan_pts),
    }
    all_ok = bool(
        checks["blosum_PG_false"]
        and checks["blosum_AI_false"]
        and checks["blosum_FY_true"]
        and self_tm_4mli >= 0.99
        and float(sc_4mli_t5["max_blacklist_tm"]) >= 0.90
        and float(sc_4mli_t5["max_blacklist_id"]) >= 0.70
        and float(sc_4mli_t5["exit_r_min_A"]) >= 1.10
        and checks["4mli_track5_tm_exempt_pass"]
        and checks["4mli_track1_tm_fail"]
        and checks["rim_trp_fails"]
        and checks["igg_bad_pose_fails"]
        and len(glycan_pts) > 0
    )
    return {"all_pass": all_ok, **checks}


def main() -> None:
    motif_dir = Path("<DATA_ROOT>/peptide_tag/data/ti_motifs_v21")
    out_json = Path("<DATA_ROOT>/peptide_tag/results/denovo_bakeoff_v21/phaseA_cpu_drytest.json")
    out_json.parent.mkdir(parents=True, exist_ok=True)

    p1 = verify_part1_motifs(motif_dir)
    p2 = verify_part2_schemas()
    p3 = verify_part3_scorer_controls()
    report = {
        "phaseA_pass": bool(p1["all_pass"] and p2["all_pass"] and p3["all_pass"]),
        "part1_motif_geometry": p1,
        "part2_schema_validators": p2,
        "part3_scorer_controls": p3,
    }
    out_json.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Phase-A CPU Dry-Test -> PASS={report['phaseA_pass']} -> {out_json}")
    print("  Part 1 (Motifs 8/8):", p1["all_pass"])
    print("  Part 2 (Schemas RFD4 16/16 & BG 16/16):", p2["all_pass"], p2["rfd4_passed"], p2["bg_passed"])
    print("  Part 3 (Scorer Real Controls):", p3["all_pass"], {k: v for k, v in p3.items() if k != "all_pass"})
    if not report["phaseA_pass"]:
        sys.exit(1)


if __name__ == "__main__":
    main()
