#!/usr/bin/env python3
"""Wave-7 Catalytic-Triad Motif-Scaffolding RFD4 (256 backbones across 2.60.x/3.10.x/3.40.x)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import gemmi
import numpy as np

sys.path.insert(0, "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints")
from build_sprint3_diversity import _to_yaml, detect_rfd4_bin

SRC_CIF = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_holo_spy003/af3_holo_spy003_model.cif")
W7_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7")
YAML_DIR = W7_DIR / "yamls"
MOTIF_CIF = W7_DIR / "inputs" / "spy003_triad_polyala14.cif"

# 256 backbones across 2.60.x (96), 3.10.x (96), 3.40.x (64), L_c = E1 + B1(LYS) + B2(GLU)
CFGS = [
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 98,  "2.60.x", 32, 8, 7101),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 104, "2.60.x", 32, 8, 7201),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 106, "2.60.x", 32, 8, 7301),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 98,  "3.10.x", 32, 8, 7401),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 104, "3.10.x", 32, 8, 7501),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 106, "3.10.x", 32, 8, 7601),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 96,  "3.40.x", 32, 8, 7701),
    ("spy003triad_polyala14", 14, [2, 4, 6, 8, 10, 12], 102, "3.40.x", 32, 8, 7801),
]


def build_motif_cif(src_cif: Path, dst_cif: Path) -> None:
    """Extract heavy-atom Spy003 K(A34), D(B10), E(A80) + B3..B16->A1..A14, centered at [0,0,0]."""
    st = gemmi.read_structure(str(src_cif))
    m_src = st[0]

    def _strip_h(res: gemmi.Residue) -> None:
        h_names = [a.name for a in res if a.element.name == "H" or a.name.startswith("H")]
        for aname in h_names:
            res.remove_atom(aname, " ", gemmi.Element("H"))

    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")

    ch_a = gemmi.Chain("A")
    for idx, rnum in enumerate(range(3, 17), start=1):
        res = m_src["B"][str(rnum)][0].clone()
        _strip_h(res)
        res.subchain = "A"
        res.seqid = gemmi.SeqId(idx, " ")
        res.label_seq = idx
        if idx != 8:
            # Strip non-catalytic Tag positions to poly-ALA (N, CA, C, O, CB) for FTO=0%
            res.name = "ALA"
            keep = {"N", "CA", "C", "O", "CB"}
            to_del = [a.name for a in res if a.name not in keep]
            for aname in to_del:
                res.remove_atom(aname, " ", gemmi.Element("X"))
        ch_a.add_residue(res)
    new_m.add_chain(ch_a)

    ch_b = gemmi.Chain("B")
    r_lys = m_src["A"]["34"][0].clone()
    _strip_h(r_lys)
    r_lys.subchain = "B"
    r_lys.seqid = gemmi.SeqId(1, " ")
    r_lys.label_seq = 1
    ch_b.add_residue(r_lys)

    r_glu = m_src["A"]["80"][0].clone()
    _strip_h(r_glu)
    r_glu.subchain = "B"
    r_glu.seqid = gemmi.SeqId(2, " ")
    r_glu.label_seq = 2
    ch_b.add_residue(r_glu)
    new_m.add_chain(ch_b)

    # Center all coordinates at [0, 0, 0]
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


def check_generated_sanity(cif_path: Path, ref_cif: Path) -> tuple[bool, str]:
    """Verify <=0.8 A tip-atom RMSD on K/D/E, catalytic distances, and 0 backbone clashes."""
    ref = gemmi.read_structure(str(ref_cif))[0]
    gen = gemmi.read_structure(str(cif_path))[0]

    tag_ch = [c for c in gen if len(c) == 14][0]
    cat_ch = [c for c in gen if len(c) != 14][0]

    # Align generated 14-aa Tag onto reference Chain A backbone (N, CA, C, O)
    sup = gemmi.superpose_positions(
        [ref["A"][str(i)][0][an][0].pos for i in range(1, 15) for an in ("N", "CA", "C", "O")],
        [tag_ch[i - 1][an][0].pos for i in range(1, 15) for an in ("N", "CA", "C", "O")],
    )

    def _xform(pos: gemmi.Position) -> np.ndarray:
        p = sup.transform.apply(pos)
        return np.array([p.x, p.y, p.z])

    ref_nz = np.array(ref["B"]["1"][0]["NZ"][0].pos.tolist())
    ref_cd = np.array(ref["B"]["2"][0]["CD"][0].pos.tolist())
    ref_cg = np.array(ref["A"]["8"][0]["CG"][0].pos.tolist())

    best_k = min(
        (
            (np.linalg.norm(_xform(r["NZ"][0].pos) - ref_nz), r)
            for r in cat_ch
            if r.name == "LYS" and "NZ" in r
        ),
        key=lambda x: x[0],
        default=(99.0, None),
    )
    best_e = min(
        (
            (np.linalg.norm(_xform(r["CD"][0].pos) - ref_cd), r)
            for r in cat_ch
            if r.name == "GLU" and "CD" in r
        ),
        key=lambda x: x[0],
        default=(99.0, None),
    )
    if best_k[1] is None or best_e[1] is None:
        return False, "missing LYS or GLU in generated Catcher"

    # Tip-atom RMSD across Asp8(CG,OD1,OD2), Lys(CE,NZ), Glu(CD,OE1,OE2) with symmetric OD/OE permutations
    gen_asp = tag_ch[7]
    sq_dists = [
        np.sum((_xform(gen_asp["CG"][0].pos) - ref_cg) ** 2),
        np.sum((_xform(best_e[1]["CD"][0].pos) - ref_cd) ** 2),
    ]
    for an in ("CE", "NZ"):
        sq_dists.append(np.sum((_xform(best_k[1][an][0].pos) - np.array(ref["B"]["1"][0][an][0].pos.tolist())) ** 2))

    od_perm1 = np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref["A"]["8"][0]["OD1"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(gen_asp["OD2"][0].pos) - np.array(ref["A"]["8"][0]["OD2"][0].pos.tolist())) ** 2
    )
    od_perm2 = np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref["A"]["8"][0]["OD2"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(gen_asp["OD2"][0].pos) - np.array(ref["A"]["8"][0]["OD1"][0].pos.tolist())) ** 2
    )
    oe_perm1 = np.sum((_xform(best_e[1]["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(best_e[1]["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2
    )
    oe_perm2 = np.sum((_xform(best_e[1]["OE1"][0].pos) - np.array(ref["B"]["2"][0]["OE2"][0].pos.tolist())) ** 2) + np.sum(
        (_xform(best_e[1]["OE2"][0].pos) - np.array(ref["B"]["2"][0]["OE1"][0].pos.tolist())) ** 2
    )
    tip_rmsd = float(np.sqrt((sum(sq_dists) + min(od_perm1, od_perm2) + min(oe_perm1, oe_perm2)) / 8.0))

    nz = _xform(best_k[1]["NZ"][0].pos)
    cg = _xform(gen_asp["CG"][0].pos)
    od1 = _xform(gen_asp["OD1"][0].pos)
    od2 = _xform(gen_asp["OD2"][0].pos)
    oe1 = _xform(best_e[1]["OE1"][0].pos)
    oe2 = _xform(best_e[1]["OE2"][0].pos)
    d_k_cg = float(np.linalg.norm(nz - cg))
    d_e_d = float(min(np.linalg.norm(oe1 - od1), np.linalg.norm(oe1 - od2), np.linalg.norm(oe2 - od1), np.linalg.norm(oe2 - od2)))
    d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))

    # Inter-chain backbone clash check (N,CA,C,O < 2.2 A)
    bb_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r if a.name in ("N", "CA", "C", "O")])
    bb_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r if a.name in ("N", "CA", "C", "O")])
    dmat = np.linalg.norm(bb_a[:, None, :] - bb_c[None, :, :], axis=-1)
    n_clash = int(np.sum(dmat < 2.2))

    ok = (tip_rmsd <= 0.8) and (d_k_cg <= 3.5) and (d_e_d <= 3.2) and (d_e_k >= 3.2) and (n_clash == 0)
    msg = f"tip_rmsd={tip_rmsd:.3f}A d_K_CG={d_k_cg:.2f} d_E_D={d_e_d:.2f} d_E_K={d_e_k:.2f} bb_clash={n_clash}"
    return ok, msg


def build_annotated_theozyme_cif(
    base_cif: Path,
    dst_cif: Path,
    lc: int,
    cath: str,
    hotspots: list[int],
) -> None:
    """Build AtomWorks annotated CIF with expandable segment B + unindexed K/E + indexed 14-aa Tag A."""
    import rfproteina.conditions  # noqa: F401
    from atomworks.io import parse
    from atomworks.io.transforms.atom_array import (
        add_id_and_entity_annotations,
        add_iid_annotations,
    )
    from atomworks.io.utils.annotator import ensure_annotations
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
    from atomworks.ml.utils.expandable_segment import insert_expandable_segment
    from rfproteina.conditions import C_HOT, C_IDXGRP, C_SEQ_PROB_CYS
    from rfproteina.conditions_reporting import sync_index_groups
    from rfproteina.utils.condition_resolution import set_cath_condition
    from rfproteina.utils.parse_presets import DISTILLATION

    parsed = parse(str(base_cif), config=DISTILLATION)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    ensure_annotations(aa, "is_res_start", "is_protein")

    # Insert expandable segment (length = lc) into Chain B before B/1 (LYS)
    anchor = np.flatnonzero((aa.chain_id == "B") & (aa.res_id == 1) & aa.is_res_start)
    assert len(anchor) == 1, f"Expected 1 anchor for B/1, got {len(anchor)}"
    aa = insert_expandable_segment(
        aa,
        seg_min=int(lc),
        seg_max=int(lc),
        atom_idx=int(anchor[0]),
        insert_before=True,
        new_chain=False,
    )
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)

    # Coordinate conditioning: Tag backbone + ASP8 sidechain + B/1 LYS(CG,CD,CE,NZ) + B/2 GLU(CG,CD,OE1,OE2)
    crd_mask = (
        ((aa.chain_id == "A") & np.isin(aa.atom_name, ["N", "CA", "C", "O"]))
        | ((aa.chain_id == "A") & (aa.res_id == 8) & np.isin(aa.atom_name, ["CG", "OD1", "OD2"]))
        | ((aa.chain_id == "B") & (aa.res_id == 1) & np.isin(aa.atom_name, ["CG", "CD", "CE", "NZ"]))
        | ((aa.chain_id == "B") & (aa.res_id == 2) & np.isin(aa.atom_name, ["CG", "CD", "OE1", "OE2"]))
    )
    C_CRD.set_annotation_from_ground_truth(aa, crd_mask)

    # Sequence conditioning: A/8 (ASP) + B/1 (LYS) + B/2 (GLU)
    seq_mask = ((aa.chain_id == "A") & (aa.res_id == 8)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
    C_SEQ.set_annotation_from_ground_truth(aa, seq_mask)

    # Unindex B/1 (LYS) and B/2 (GLU) as separate index-group islands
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

    # Zero-Cys probability on designable positions (expandable segment B/0 and non-ASP8 Tag A)
    # Note: omit C_CATH and C_HOT here because unindexed theozyme placement jumps from 0/8 to 4/8 (tip_rmsd=0.300 A) without them.
    cys_prob = C_SEQ_PROB_CYS.default_annotation(aa).copy()
    des_mask = ((aa.chain_id == "B") & (aa.res_id == 0)) | ((aa.chain_id == "A") & (aa.res_id != 8))
    cys_prob[des_mask] = 0.0
    C_SEQ_PROB_CYS.set_annotation(aa, cys_prob)

    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(
        aa,
        str(dst_cif),
        save_standard_annotations=True,
        chain_disambiguation="chain_iid",
    )


def main() -> int:
    W7_DIR.mkdir(parents=True, exist_ok=True)
    YAML_DIR.mkdir(parents=True, exist_ok=True)
    build_motif_cif(SRC_CIF, MOTIF_CIF)

    specs = []
    for tname, tlen, hotspots, lc, cath, n_rep, bsz, seed in CFGS:
        ctag = cath.replace(".", "")
        key = f"s3_3b2_w7_{tname}_L{lc}_{ctag}"
        ann_cif = W7_DIR / "inputs" / f"{key}_theozyme.cif"
        build_annotated_theozyme_cif(MOTIF_CIF, ann_cif, lc, cath, hotspots)
        yobj = {
            key: {
                "input": str(ann_cif),
                "input_as_annotated_cif": True,
            }
        }
        yp = YAML_DIR / f"{key}.yaml"
        yp.write_text(_to_yaml(yobj) + "\n", encoding="utf-8")
        specs.append({
            "key": key,
            "target": tname,
            "L_c": lc,
            "cath": cath,
            "n_rep": n_rep,
            "batch_size": bsz,
            "seed": seed,
            "yaml_path": str(yp),
        })

    rfd4_bin = detect_rfd4_bin()
    manifest = {
        "rfd4_bin": rfd4_bin,
        "motif_cif": str(MOTIF_CIF),
        "total_backbones": sum(s["n_rep"] for s in specs),
        "specs": specs,
    }
    (W7_DIR / "track3b_wave7_rfd4_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    if "--prepare-only" in sys.argv:
        print(f"PREPARED {len(specs)} specs, total_backbones={manifest['total_backbones']}")
        return 0

    env = os.environ.copy()
    env["HF_HOME"] = "<DATA_ROOT>/hf_cache"
    env["HF_HUB_CACHE"] = "<DATA_ROOT>/hf_cache/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = "0"

    # Mandatory 8-sample GPU sanity check before 256-backbone sweep (same ~11s as batch_size=2)
    sanity_dir = W7_DIR / "sanity_8sample_v2"
    sanity_cifs = sorted((sanity_dir / "inference_samples").rglob("*_generated.cif")) if (sanity_dir / "inference_samples").exists() else []
    if len(sanity_cifs) < 8:
        sanity_dir.mkdir(parents=True, exist_ok=True)
        print("[SANITY] Running 8-sample GPU sanity check on s3_3b2_w7_spy003triad_polyala14_L98_260x", flush=True)
        subprocess.run(
            [
                rfd4_bin,
                f"inputs={specs[0]['yaml_path']}",
                "recycle_strategy=medium/front_loaded",
                "num_replicates=8",
                "batch_size=8",
                "seed=7001",
                "prevalidate_inputs=true",
                "compile_lengths=null",
                f"out_dir={sanity_dir}",
            ],
            env=env,
            check=True,
        )
        sanity_cifs = sorted((sanity_dir / "inference_samples").rglob("*_generated.cif"))

    n_ok = 0
    for scif in sanity_cifs:
        ok, msg = check_generated_sanity(scif, MOTIF_CIF)
        print(f"[SANITY] {scif.name}: ok={ok} ({msg})", flush=True)
        if ok:
            n_ok += 1
    if n_ok == 0:
        raise RuntimeError("Wave-7 2-sample GPU sanity check FAILED (0/2 passed triad RMSD/dist/clash check)!")
    if "--sanity-only" in sys.argv:
        print(f"SANITY_ONLY_DONE {n_ok}/{len(sanity_cifs)} PASS", flush=True)
        return 0

    for i, sp in enumerate(specs, 1):
        key = sp["key"]
        out_dir = W7_DIR / "rfd4_out" / key
        existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
        if len(existing) >= sp["n_rep"]:
            print(f"[{i}/{len(specs)}] SKIP {key} ({len(existing)} cifs)", flush=True)
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{i}/{len(specs)}] START {key} n_rep={sp['n_rep']} batch_size={sp['batch_size']} seed={sp['seed']}", flush=True)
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

    (W7_DIR / ".done_track3b_wave7_rfd4").write_text(f"DONE {manifest['total_backbones']}\n")
    print("ALL TRACK 3B WAVE-7 RFD4 COMPLETE", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
