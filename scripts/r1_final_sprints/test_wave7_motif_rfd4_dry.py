#!/usr/bin/env python3
"""1-min CPU dry test: verify RFD4 discontinuous 3-residue catalytic-triad + 14-aa linear beta-strand motif scaffolding."""
from __future__ import annotations

import json
from pathlib import Path

import gemmi

SRC_CIF = Path(
    "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/stage1a_af3/preds/"
    "res3_D41S_K43E_0cys__T2_E8Q_Q14S_Q16K__holo/"
    "res3_D41S_K43E_0cys__T2_E8Q_Q14S_Q16K__holo_model.cif"
)
OUT_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/dry_test")


def build_motif_cif(src_cif: Path, dst_cif: Path) -> None:
    st = gemmi.read_structure(str(src_cif))
    m_src = st[0]

    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")

    # Chain A: 14-aa linear beta-strand (B 3..16 -> A 1..14; ASP13 -> A11)
    ch_a = gemmi.Chain("A")
    for idx, rnum in enumerate(range(3, 17), start=1):
        res = m_src["B"][str(rnum)][0].clone()
        res.subchain = "A"
        res.seqid = gemmi.SeqId(idx, " ")
        res.label_seq = idx
        ch_a.add_residue(res)
    new_m.add_chain(ch_a)

    # Chain B: unindexed catalytic residues (A LYS95 -> B1, A GLU87 -> B2)
    ch_b = gemmi.Chain("B")
    r_lys = m_src["A"]["95"][0].clone()
    r_lys.subchain = "B"
    r_lys.seqid = gemmi.SeqId(1, " ")
    r_lys.label_seq = 1
    ch_b.add_residue(r_lys)

    r_glu = m_src["A"]["87"][0].clone()
    r_glu.subchain = "B"
    r_glu.seqid = gemmi.SeqId(2, " ")
    r_glu.label_seq = 2
    ch_b.add_residue(r_glu)
    new_m.add_chain(ch_b)

    new_st.add_model(new_m)
    new_st.setup_entities()
    new_st.assign_label_seq_id()
    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    new_st.make_mmcif_document().write_file(str(dst_cif))


def main() -> int:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    motif_cif = OUT_DIR / "bb08_triad_linear14.cif"
    build_motif_cif(SRC_CIF, motif_cif)

    hotspots = [2, 4, 6, 8, 10, 12]
    c_hot_expr = " or ".join(f"sel('A/*/{r}/[CA,CB]')" for r in hotspots)
    spec = {
        "w7_dry_triad_260x": {
            "input": str(motif_cif),
            "input_as_annotated_cif": False,
            "contig": "E1:98-98, B1-1, B2-2, /0, A1-14",
            "conditions": {
                "C_CRDGRP": {1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}]},
                "C_CRD": {
                    True: [
                        {"select": "sel('A/*/11/[CG,OD1,OD2]')"},
                        {"select": "sel('B/*/1/[CE,NZ]')"},
                        {"select": "sel('B/*/2/[CD,OE1,OE2]')"},
                    ]
                },
                "C_SEQ": {
                    True: [
                        {"select": "sel('A/*/*/*')"},
                        {"select": "sel('B/*/[1,2]/*')"},
                    ]
                },
                "C_IDX": {
                    False: [
                        {"select": "sel('B/*/1/*')", "group": "k_triad"},
                        {"select": "sel('B/*/2/*')", "group": "e_triad"},
                    ]
                },
                "C_HOT": {True: [{"select": c_hot_expr}]},
                "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('*/E1')"}]},
                "C_CATH": {"2.60.x": [{"select": "sel('*/E1')"}]},
            },
        }
    }
    yaml_path = OUT_DIR / "w7_dry_triad.yaml"
    import yaml

    yaml_path.write_text(yaml.safe_dump(spec, sort_keys=False), encoding="utf-8")

    from rfproteina.generate import get_contig_or_design_problem_dataset

    ds = get_contig_or_design_problem_dataset(str(yaml_path), num_replicates=1, prevalidate=True)
    item = ds[0]
    aa = item["atom_array"] if isinstance(item, dict) and "atom_array" in item else item
    print(f"DRY_TEST_OK len_ds={len(ds)} type={type(item).__name__}")
    if hasattr(aa, "shape"):
        print(f"atom_array n_atoms={len(aa)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
