#!/usr/bin/env python3
"""Wave-9 Catalytic-Triad Motif-Scaffolding RFD4:
- Dry test: 1-min C_CATH ON + C_HOT OFF (8x 2.60.x L102 + 8x 3.10.x L100)
- Wave-9A: 768 linear backbones (C_CATH ON if >=2/8 pass dry test, else 768 uncond)
- Wave-9B: 256 2nd-hairpin backbones (poly-ALA16 stripped bb08 K95/D13/E87 theozyme, 0.0% seq retention)
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import gemmi
import numpy as np

sys.path.insert(0, "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints")
from build_sprint3_diversity import _to_yaml, detect_rfd4_bin

SRC_LINEAR_CIF = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_holo_spy003/af3_holo_spy003_model.cif")
SRC_HP16_CIF = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/inputs/res3_D41S_K43E_0cys/res3_D41S_K43E_0cys_holo.cif")

W9_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave9")
YAML_DIR = W9_DIR / "yamls"
MOTIF_LINEAR_CIF = W9_DIR / "inputs" / "spy003_triad_polyala14.cif"
MOTIF_HP16_CIF = W9_DIR / "inputs" / "bb08_triad_polyala16.cif"

DRY_TEST_CFGS = [
    ("dry_260x_L102", "linear14", 102, "2.60.x", 8, 8, 9001),
    ("dry_310x_L100", "linear14", 100, "3.10.x", 8, 8, 9002),
]

W9A_CATH_CFGS = [
    ("w9a_polyala14_L96_260x",  "linear14", 96,  "2.60.x", 64, 8, 9101),
    ("w9a_polyala14_L100_260x", "linear14", 100, "2.60.x", 64, 8, 9102),
    ("w9a_polyala14_L104_260x", "linear14", 104, "2.60.x", 64, 8, 9103),
    ("w9a_polyala14_L108_260x", "linear14", 108, "2.60.x", 64, 8, 9104),
    ("w9a_polyala14_L94_310x",  "linear14", 94,  "3.10.x", 64, 8, 9201),
    ("w9a_polyala14_L98_310x",  "linear14", 98,  "3.10.x", 64, 8, 9202),
    ("w9a_polyala14_L102_310x", "linear14", 102, "3.10.x", 64, 8, 9203),
    ("w9a_polyala14_L106_310x", "linear14", 106, "3.10.x", 64, 8, 9204),
    ("w9a_polyala14_L96_340x",  "linear14", 96,  "3.40.x", 64, 8, 9301),
    ("w9a_polyala14_L102_340x", "linear14", 102, "3.40.x", 64, 8, 9302),
    ("w9a_polyala14_L96_uncond",  "linear14", 96,  "uncond", 64, 8, 9401),
    ("w9a_polyala14_L104_uncond", "linear14", 104, "uncond", 64, 8, 9402),
]

W9A_UNCOND_CFGS = [
    ("w9a_polyala14_L94_uncond",  "linear14", 94,  "uncond", 96, 8, 9101),
    ("w9a_polyala14_L96_uncond",  "linear14", 96,  "uncond", 96, 8, 9201),
    ("w9a_polyala14_L98_uncond",  "linear14", 98,  "uncond", 96, 8, 9301),
    ("w9a_polyala14_L100_uncond", "linear14", 100, "uncond", 96, 8, 9401),
    ("w9a_polyala14_L102_uncond", "linear14", 102, "uncond", 96, 8, 9501),
    ("w9a_polyala14_L104_uncond", "linear14", 104, "uncond", 96, 8, 9601),
    ("w9a_polyala14_L106_uncond", "linear14", 106, "uncond", 96, 8, 9701),
    ("w9a_polyala14_L108_uncond", "linear14", 108, "uncond", 96, 8, 9801),
]

W9B_HP16_CFGS = [
    ("w9b_hp16_L96_uncond",  "hp16", 96,  "uncond", 64, 8, 9501),
    ("w9b_hp16_L100_uncond", "hp16", 100, "uncond", 64, 8, 9502),
    ("w9b_hp16_L104_uncond", "hp16", 104, "uncond", 64, 8, 9503),
    ("w9b_hp16_L108_uncond", "hp16", 108, "uncond", 64, 8, 9504),
]


def _strip_h(res: gemmi.Residue) -> None:
    for aname in [a.name for a in res if a.element.name == "H" or a.name.startswith("H")]:
        res.remove_atom(aname, " ", gemmi.Element("H"))


def _strip_to_ala(res: gemmi.Residue) -> None:
    res.name = "ALA"
    keep = {"N", "CA", "C", "O", "CB"}
    for aname in [a.name for a in res if a.name not in keep]:
        res.remove_atom(aname, " ", gemmi.Element("X"))
    if "CB" not in res:
        n = np.array(res["N"][0].pos.tolist())
        ca = np.array(res["CA"][0].pos.tolist())
        c = np.array(res["C"][0].pos.tolist())
        u_bn = (n - ca) / np.linalg.norm(n - ca)
        u_bc = (c - ca) / np.linalg.norm(c - ca)
        bis = (u_bn + u_bc) / np.linalg.norm(u_bn + u_bc)
        perp = np.cross(u_bn, u_bc)
        perp /= np.linalg.norm(perp)
        # Tetrahedral L-amino acid CB: cos(54.74 deg) opposite bisector, sin(54.74 deg) along perp
        cb_dir = -np.sqrt(1.0 / 3.0) * bis + np.sqrt(2.0 / 3.0) * perp
        cb_pos = ca + 1.522 * cb_dir
        cb = gemmi.Atom()
        cb.name = "CB"
        cb.element = gemmi.Element("C")
        cb.pos = gemmi.Position(*cb_pos)
        cb.occ = 1.0
        cb.b_iso = 20.0
        res.add_atom(cb)


def _build_polyala_motif(
    src_cif: Path,
    dst_cif: Path,
    tag_range: tuple[int, int],
    asp_src_res: int,
    lys_src_res: int,
    glu_src_res: int,
    graft_triad_from: Path | None = None,
) -> None:
    st = gemmi.read_structure(str(src_cif))
    m_src = st[0]
    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")

    ch_a = gemmi.Chain("A")
    for idx, rnum in enumerate(range(tag_range[0], tag_range[1] + 1), start=1):
        res = m_src["B"][str(rnum)][0].clone()
        _strip_h(res)
        res.subchain = "A"
        res.seqid = gemmi.SeqId(idx, " ")
        res.label_seq = idx
        if rnum != asp_src_res and res.name != "GLY":
            _strip_to_ala(res)
        ch_a.add_residue(res)

    if graft_triad_from is not None:
        m_ref = gemmi.read_structure(str(graft_triad_from))[0]
        ref_asp = m_ref["A"]["8"][0]
        dst_asp = ch_a[asp_src_res - tag_range[0]]
        sup = gemmi.superpose_positions(
            [dst_asp[an][0].pos for an in ("CB", "CG", "OD2", "OD1")],
            [ref_asp[an][0].pos for an in ("CB", "CG", "OD1", "OD2")],
        )
        for a in dst_asp:
            if a.name in ("CG", "OD1", "OD2"):
                a.pos = gemmi.Position(sup.transform.apply(ref_asp[a.name][0].pos))
        new_m.add_chain(ch_a)
        ch_b = gemmi.Chain("B")
        for idx in (1, 2):
            res = m_ref["B"][str(idx)][0].clone()
            _strip_h(res)
            for a in res:
                a.pos = gemmi.Position(sup.transform.apply(a.pos))
            res.subchain = "B"
            res.seqid = gemmi.SeqId(idx, " ")
            res.label_seq = idx
            ch_b.add_residue(res)
        new_m.add_chain(ch_b)
    else:
        new_m.add_chain(ch_a)
        ch_b = gemmi.Chain("B")
        for idx, rnum in enumerate((lys_src_res, glu_src_res), start=1):
            res = m_src["A"][str(rnum)][0].clone()
            _strip_h(res)
            res.subchain = "B"
            res.seqid = gemmi.SeqId(idx, " ")
            res.label_seq = idx
            ch_b.add_residue(res)
        new_m.add_chain(ch_b)

    coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for ch in new_m for r in ch for a in r], dtype=float)
    com = coords.mean(axis=0)
    for ch in new_m:
        for r in ch:
            for a in r:
                a.pos = gemmi.Position(a.pos.x - com[0], a.pos.y - com[1], a.pos.z - com[2])

    new_st.add_model(new_m)
    new_st.setup_entities()
    new_st.assign_label_seq_id()
    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    new_st.make_mmcif_document().write_file(str(dst_cif))


def check_generated_sanity(cif_path: Path, ref_cif: Path, tag_len: int, asp_idx1: int) -> tuple[bool, dict[str, float | int | bool]]:
    ref = gemmi.read_structure(str(ref_cif))[0]
    gen = gemmi.read_structure(str(cif_path))[0]

    tag_ch = [c for c in gen if len(c) == tag_len][0]
    cat_ch = [c for c in gen if len(c) != tag_len][0]

    sup = gemmi.superpose_positions(
        [ref["A"][str(i)][0][an][0].pos for i in range(1, tag_len + 1) for an in ("N", "CA", "C", "O")],
        [tag_ch[i - 1][an][0].pos for i in range(1, tag_len + 1) for an in ("N", "CA", "C", "O")],
    )

    def _xform(pos: gemmi.Position) -> np.ndarray:
        p = sup.transform.apply(pos)
        return np.array([p.x, p.y, p.z])

    ref_nz = np.array(ref["B"]["1"][0]["NZ"][0].pos.tolist())
    ref_cd = np.array(ref["B"]["2"][0]["CD"][0].pos.tolist())
    ref_cg = np.array(ref["A"][str(asp_idx1)][0]["CG"][0].pos.tolist())

    best_k = min(
        ((np.linalg.norm(_xform(r["NZ"][0].pos) - ref_nz), r) for r in cat_ch if r.name == "LYS" and "NZ" in r),
        key=lambda x: x[0],
        default=(99.0, None),
    )
    best_e = min(
        ((np.linalg.norm(_xform(r["CD"][0].pos) - ref_cd), r) for r in cat_ch if r.name == "GLU" and "CD" in r),
        key=lambda x: x[0],
        default=(99.0, None),
    )
    if best_k[1] is None or best_e[1] is None:
        return False, {"ok": False, "tip_rmsd": 99.0}

    gen_asp = tag_ch[asp_idx1 - 1]
    ref_asp = ref["A"][str(asp_idx1)][0]
    sq_dists = [
        np.sum((_xform(gen_asp["CG"][0].pos) - ref_cg) ** 2),
        np.sum((_xform(best_e[1]["CD"][0].pos) - ref_cd) ** 2),
    ]
    for an in ("CE", "NZ"):
        sq_dists.append(np.sum((_xform(best_k[1][an][0].pos) - np.array(ref["B"]["1"][0][an][0].pos.tolist())) ** 2))

    od_p1 = np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2
    )
    od_p2 = np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2
    )
    oe_p1 = np.sum((_xform(best_e[1]["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(best_e[1]["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2
    )
    oe_p2 = np.sum((_xform(best_e[1]["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(best_e[1]["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2
    )
    tip_rmsd = float(np.sqrt((sum(sq_dists) + min(od_p1, od_p2) + min(oe_p1, oe_p2)) / 8.0))

    nz = _xform(best_k[1]["NZ"][0].pos)
    cg = _xform(gen_asp["CG"][0].pos)
    od1, od2 = _xform(gen_asp["OD1"][0].pos), _xform(gen_asp["OD2"][0].pos)
    oe1, oe2 = _xform(best_e[1]["OE1"][0].pos), _xform(best_e[1]["OE2"][0].pos)
    d_k_cg = float(np.linalg.norm(nz - cg))
    d_e_d = float(min(np.linalg.norm(oe1 - od1), np.linalg.norm(oe1 - od2), np.linalg.norm(oe2 - od1), np.linalg.norm(oe2 - od2)))
    d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))

    bb_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r if a.name in ("N", "CA", "C", "O")])
    bb_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r if a.name in ("N", "CA", "C", "O")])
    n_clash = int(np.sum(np.linalg.norm(bb_a[:, None, :] - bb_c[None, :, :], axis=-1) < 2.2))

    ca_n = np.array(tag_ch[0]["CA"][0].pos.tolist())
    ca_c = np.array(tag_ch[-1]["CA"][0].pos.tolist())
    tag_end_dist = float(np.linalg.norm(ca_n - ca_c))

    ok = (tip_rmsd <= 0.8) and (d_k_cg <= 3.5) and (d_e_d <= 3.2) and (d_e_k >= 3.2) and (n_clash == 0)
    return ok, {
        "ok": ok,
        "tip_rmsd": round(tip_rmsd, 3),
        "d_k_cg": round(d_k_cg, 2),
        "d_e_d": round(d_e_d, 2),
        "d_e_k": round(d_e_k, 2),
        "bb_clash": n_clash,
        "tag_end_dist": round(tag_end_dist, 2),
    }


def build_annotated_theozyme_cif(base_cif: Path, dst_cif: Path, lc: int, cath: str, asp_idx1: int) -> None:
    """Build AtomWorks annotated CIF with C_CATH (optional) and C_HOT strictly OFF."""
    import rfproteina.conditions  # noqa: F401
    from atomworks.io import parse
    from atomworks.io.transforms.atom_array import add_id_and_entity_annotations, add_iid_annotations
    from atomworks.io.utils.annotator import ensure_annotations
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
    from atomworks.ml.utils.expandable_segment import insert_expandable_segment
    from rfproteina.conditions import C_IDXGRP, C_SEQ_PROB_CYS
    from rfproteina.conditions_reporting import sync_index_groups
    from rfproteina.utils.condition_resolution import set_cath_condition
    from rfproteina.utils.parse_presets import DISTILLATION

    parsed = parse(str(base_cif), config=DISTILLATION)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    ensure_annotations(aa, "is_res_start", "is_protein")

    anchor = np.flatnonzero((aa.chain_id == "B") & (aa.res_id == 1) & aa.is_res_start)
    assert len(anchor) == 1, f"Expected 1 anchor for B/1, got {len(anchor)}"
    aa = insert_expandable_segment(aa, seg_min=int(lc), seg_max=int(lc), atom_idx=int(anchor[0]), insert_before=True, new_chain=False)
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)

    crd_mask = (
        ((aa.chain_id == "A") & np.isin(aa.atom_name, ["N", "CA", "C", "O"]))
        | ((aa.chain_id == "A") & (aa.res_id == asp_idx1) & np.isin(aa.atom_name, ["CG", "OD1", "OD2"]))
        | ((aa.chain_id == "B") & (aa.res_id == 1) & np.isin(aa.atom_name, ["CG", "CD", "CE", "NZ"]))
        | ((aa.chain_id == "B") & (aa.res_id == 2) & np.isin(aa.atom_name, ["CG", "CD", "OE1", "OE2"]))
    )
    C_CRD.set_annotation_from_ground_truth(aa, crd_mask)

    seq_mask = ((aa.chain_id == "A") & (aa.res_id == asp_idx1)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
    if asp_idx1 == 13:
        seq_mask = seq_mask | ((aa.chain_id == "A") & (aa.res_id == 9))
    C_SEQ.set_annotation_from_ground_truth(aa, seq_mask)

    k_mask = (aa.chain_id == "B") & (aa.res_id == 1)
    e_mask = (aa.chain_id == "B") & (aa.res_id == 2)
    indexed = np.ones(aa.array_length(), dtype=bool)
    indexed[k_mask | e_mask] = False
    C_IDX.set_annotation(aa, indexed)
    sync_index_groups(aa, preserve_manual_edits=True)
    groups = C_IDXGRP.annotation(aa, default="generate").copy()
    next_grp = int(groups.max()) + 1
    groups[k_mask] = next_grp
    groups[e_mask] = next_grp + 1
    C_IDXGRP.set_annotation(aa, groups)

    if cath and cath != "uncond":
        set_cath_condition(aa, np.flatnonzero(aa.chain_id == "B"), cath)

    cys_prob = C_SEQ_PROB_CYS.default_annotation(aa).copy()
    des_mask = ((aa.chain_id == "B") & (aa.res_id == 0)) | ((aa.chain_id == "A") & (aa.res_id != asp_idx1))
    cys_prob[des_mask] = 0.0
    C_SEQ_PROB_CYS.set_annotation(aa, cys_prob)

    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(aa, str(dst_cif), save_standard_annotations=True, chain_disambiguation="chain_iid")


def _run_cfgs(cfgs: list[tuple], rfd4_bin: str, env: dict[str, str], prepare_only: bool) -> list[dict]:
    specs = []
    for key, mode_tag, lc, cath, n_rep, bsz, seed in cfgs:
        base_cif = MOTIF_LINEAR_CIF if mode_tag == "linear14" else MOTIF_HP16_CIF
        tag_len = 14 if mode_tag == "linear14" else 16
        asp_idx1 = 8 if mode_tag == "linear14" else 13
        ann_cif = W9_DIR / "inputs" / f"{key}_theozyme.cif"
        build_annotated_theozyme_cif(base_cif, ann_cif, lc, cath, asp_idx1)
        yp = YAML_DIR / f"{key}.yaml"
        yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
        specs.append({
            "key": key, "mode_tag": mode_tag, "tag_len": tag_len, "asp_idx1": asp_idx1,
            "base_cif": str(base_cif), "L_c": lc, "cath": cath, "n_rep": n_rep,
            "batch_size": bsz, "seed": seed, "yaml_path": str(yp),
        })

    if prepare_only:
        return specs

    for i, sp in enumerate(specs, 1):
        key = sp["key"]
        out_dir = W9_DIR / "rfd4_out" / key
        existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
        if len(existing) >= sp["n_rep"]:
            print(f"[{i}/{len(specs)}] SKIP {key} ({len(existing)} cifs)", flush=True)
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{i}/{len(specs)}] START {key} cath={sp['cath']} n_rep={sp['n_rep']} bsz={sp['batch_size']} seed={sp['seed']}", flush=True)
        cmd = [
            rfd4_bin,
            f"inputs={sp['yaml_path']}",
            "recycle_strategy=medium/front_loaded",
            f"num_replicates={sp['n_rep']}",
            f"batch_size={sp['batch_size']}",
            f"seed={sp['seed']}",
            "prevalidate_inputs=true",
            "compile_lengths=null",
            f"out_dir={out_dir}",
        ]
        subprocess.run(cmd, env=env, check=True)
        done_cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
        print(f"[{i}/{len(specs)}] DONE {key} cifs={len(done_cifs)}", flush=True)
    return specs


def _eval_dry_test(specs: list[dict]) -> dict[str, bool]:
    summary = {}
    class_ok: dict[str, bool] = {}
    for sp in specs:
        cifs = sorted((W9_DIR / "rfd4_out" / sp["key"] / "inference_samples").rglob("*_generated.cif"))
        hits = 0
        details = []
        for cp in cifs:
            ok, info = check_generated_sanity(cp, Path(sp["base_cif"]), sp["tag_len"], sp["asp_idx1"])
            hits += int(ok)
            details.append({"cif": cp.name, **info})
        passed = hits >= 2
        class_ok[sp["cath"]] = passed
        summary[sp["key"]] = {"cath": sp["cath"], "pass": hits, "total": len(cifs), "passed_gate": passed, "details": details}
        print(f"[DRY-TEST] {sp['key']} ({sp['cath']}): {hits}/{len(cifs)} pass check_generated_sanity -> {'PASS' if passed else 'FAIL'}", flush=True)
    (W9_DIR / "dry_test_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return class_ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("dry-test", "wave9a-cath", "wave9a-uncond", "wave9b", "all-auto"), default="all-auto")
    ap.add_argument("--prepare-only", action="store_true")
    args = ap.parse_args()

    W9_DIR.mkdir(parents=True, exist_ok=True)
    YAML_DIR.mkdir(parents=True, exist_ok=True)
    _build_polyala_motif(SRC_LINEAR_CIF, MOTIF_LINEAR_CIF, (3, 16), 10, 34, 80)
    ok_lin, info_lin = check_generated_sanity(MOTIF_LINEAR_CIF, MOTIF_LINEAR_CIF, 14, 8)
    assert ok_lin, f"MOTIF_LINEAR_CIF self-check failed: {info_lin}"
    _build_polyala_motif(SRC_HP16_CIF, MOTIF_HP16_CIF, (1, 16), 13, 95, 87, graft_triad_from=MOTIF_LINEAR_CIF)
    ok_hp, info_hp = check_generated_sanity(MOTIF_HP16_CIF, MOTIF_HP16_CIF, 16, 13)
    assert ok_hp, f"MOTIF_HP16_CIF self-check failed: {info_hp}"
    hp_m = gemmi.read_structure(str(MOTIF_HP16_CIF))[0]
    hp_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in hp_m["A"] for a in r])
    hp_b = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in hp_m["B"] for a in r])
    min_ab = float(np.min(np.linalg.norm(hp_a[:, None, :] - hp_b[None, :, :], axis=-1)))
    assert min_ab >= 2.4, f"MOTIF_HP16_CIF heavy-atom steric clash A-B min_dist={min_ab:.2f} A < 2.4 A"
    print(f"[MOTIF_HP16_CIF] sanity={info_hp} min_heavy_dist_AB={min_ab:.2f}A", flush=True)

    rfd4_bin = detect_rfd4_bin()
    if not rfd4_bin and not args.prepare_only:
        raise RuntimeError("rfd4-generate binary not found")

    env = os.environ.copy()
    env["HF_HOME"] = "<DATA_ROOT>/hf_cache"
    env["HF_HUB_CACHE"] = "<DATA_ROOT>/hf_cache/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = "0"

    if args.mode == "dry-test":
        specs = _run_cfgs(DRY_TEST_CFGS, rfd4_bin or "", env, args.prepare_only)
        if not args.prepare_only:
            class_ok = _eval_dry_test(specs)
            print(f"DRY_TEST_VERDICT={json.dumps(class_ok)}", flush=True)
        return 0

    if args.mode == "wave9a-cath":
        specs = _run_cfgs(W9A_CATH_CFGS, rfd4_bin or "", env, args.prepare_only)
    elif args.mode == "wave9a-uncond":
        specs = _run_cfgs(W9A_UNCOND_CFGS, rfd4_bin or "", env, args.prepare_only)
    elif args.mode == "wave9b":
        specs = _run_cfgs(W9B_HP16_CFGS, rfd4_bin or "", env, args.prepare_only)
    else:
        dry_specs = _run_cfgs(DRY_TEST_CFGS, rfd4_bin or "", env, args.prepare_only)
        class_ok = {"2.60.x": True, "3.10.x": True} if args.prepare_only else _eval_dry_test(dry_specs)
        w9a_cfgs = []
        for key, mode_tag, lc, cath, n_rep, bsz, seed in W9A_CATH_CFGS:
            if cath in ("2.60.x", "3.10.x") and not class_ok.get(cath, False):
                w9a_cfgs.append((f"{key}_fb_uncond", mode_tag, lc, "uncond", n_rep, bsz, seed))
            elif cath == "3.40.x" and not (class_ok.get("2.60.x", False) or class_ok.get("3.10.x", False)):
                w9a_cfgs.append((f"{key}_fb_uncond", mode_tag, lc, "uncond", n_rep, bsz, seed))
            else:
                w9a_cfgs.append((key, mode_tag, lc, cath, n_rep, bsz, seed))
        assert len({s[0] for s in w9a_cfgs}) == len(w9a_cfgs), "Duplicate Wave-9A keys"
        specs = _run_cfgs(w9a_cfgs + W9B_HP16_CFGS, rfd4_bin or "", env, args.prepare_only)

    manifest = {"mode": args.mode, "total_backbones": sum(s["n_rep"] for s in specs), "specs": specs}
    (W9_DIR / f"track3b_wave9_{args.mode}_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if not args.prepare_only:
        (W9_DIR / f".done_track3b_wave9_{args.mode}").write_text(f"DONE {manifest['total_backbones']}\n")
    print(f"WAVE-9 ({args.mode}) COMPLETE total_backbones={manifest['total_backbones']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
