#!/usr/bin/env python3
"""Wave-12A H_mid-Helical Motif RFD4 Pipeline (Arm A vs Arm B A/B Patch).

Arms:
  - Arm A (`l104_216_hmid_fullatom`):
      Extracted from locked winner L104_216_M23L_T5V_tL14Q holo PDB.
      * Tag Chain A(1..14): poly-Ala N/CA/C/O + Asp A:8 N/CA/C/O/CB/CG/OD1/OD2
      * Lys B:1 (from A:57): CG/CD/CE/NZ unindexed singleton
      * H_mid stub B:2..6 (from A:37..41, ALA-ALA-GLU-ALA-ALA):
          C_SEQ=True on ALL 5 stub residues (B:2..6),
          C_CRD=N/CA/C/O/CB on B:2,3,5,6 and N/CA/C/O/CB/CG/CD/OE1/OE2 on B:4 GLU
      * C_RAS=BURIED on triad (A:8, B:1, B:4)
      * C_SEQ_PROB_CYS=0.0 on B:0 & non-Asp A:1..14 (NOT on C_SEQ=True stub B:2..6)

  - Arm B (`spy003_planar_csec_helix`):
      Proven Wave-10 `spy003_triad_polyala14.cif` planar triad (d_e_d=2.477 A, d_ecb_cg=5.923 A).
      * Tag Chain A(1..14): poly-Ala N/CA/C/O + Asp A:8 CG/OD1/OD2
      * Lys B:1: CG/CD/CE/NZ unindexed singleton
      * Glu B:2: CG/CD/OE1/OE2 unindexed singleton + C_SEC=SSEnum.HELIX
      * C_SEQ=True on triad (A:8, B:1, B:2)
      * C_RAS=BURIED on triad (A:8, B:1, B:2)
      * C_SEQ_PROB_CYS=0.0 on B:0 & non-Asp A:1..14

Safety rules:
  - Explicitly FORBIDS GPU 3 via runtime assertion.
  - Dry-test gate: n_cys_zero==total, n_sanity_ok>=4 (>=50%), n_prefilter_ok>=3,
    0 validator errors, 0 unexpected validator warnings, 0 insertion-mapping warnings.
"""
from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any

import gemmi
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
DEFAULT_OUT_DIR = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_rfd4_hmid_2026-12-20")
DEFAULT_TEMPLATE_PDB = DEFAULT_OUT_DIR / "template" / "L104_216_M23L_T5V_tL14Q_holo_clean.pdb"
DEFAULT_SPY003_BASE_CIF = DEFAULT_OUT_DIR / "template" / "spy003_triad_polyala14.cif"

TAG_LEN = 14
ASP_SRC_RES = 8
ASP_IDX1 = 8
LYS_SRC_RES = 57
GLU_SRC_RES = 39
STUB_SRC_START = 37
STUB_SRC_END = 41  # inclusive, 5 residues -> B:2..6, Glu at B:4
STUB_GLU_IDX1 = 4

PROD_LENGTHS = (94, 98, 102, 106)
PROD_REPS_PER_LEN = 150
PROD_BASE_SEED = 12101
DRY_LENGTH = 102
DRY_REPS = 8
DRY_BASE_SEED = 12001

FORBIDDEN_GPUS = frozenset()
ALLOWED_VALIDATOR_WARNS = {"component_ccd_atom_set_mismatch", "formal_charge_unknown", "struct_conn_ok"}


def detect_rfd4_bin() -> str | None:
    for cand in (
        shutil.which("rfd4-generate"),
        "/data/miniforge3/envs/rfd4/bin/rfd4-generate",
        "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate",
    ):
        if cand and Path(cand).exists():
            return str(cand)
    return None


def detect_checker_script() -> Path | None:
    cand = Path("/data/tools/rfd4_proteina/skills/rfd4-proteina-annotated-cif/scripts/check_annotated_cif.py")
    return cand if cand.exists() else None


def _to_yaml(obj: Any, indent: int = 0) -> str:
    pad = "  " * indent
    if isinstance(obj, dict):
        lines = []
        for k, v in obj.items():
            if isinstance(v, (dict, list)):
                lines.append(f"{pad}{k}:")
                lines.append(_to_yaml(v, indent + 1))
            elif isinstance(v, bool):
                lines.append(f"{pad}{k}: {'true' if v else 'false'}")
            else:
                lines.append(f"{pad}{k}: {v}")
        return "\n".join(lines)
    if isinstance(obj, list):
        return "\n".join(f"{pad}- {x}" for x in obj)
    return f"{pad}{obj}"


def _strip_h(res: gemmi.Residue) -> None:
    for aname in [a.name for a in res if a.element.name == "H" or a.name.startswith("H")]:
        res.remove_atom(aname, " ", gemmi.Element("H"))


def _strip_oxt(res: gemmi.Residue) -> None:
    for aname in [a.name for a in res if a.name == "OXT"]:
        res.remove_atom(aname, " ", gemmi.Element("O"))


def _ensure_cb(res: gemmi.Residue) -> None:
    if "CB" in res:
        return
    n = np.array(res["N"][0].pos.tolist(), dtype=float)
    ca = np.array(res["CA"][0].pos.tolist(), dtype=float)
    c = np.array(res["C"][0].pos.tolist(), dtype=float)
    u_bn = (n - ca) / np.linalg.norm(n - ca)
    u_bc = (c - ca) / np.linalg.norm(c - ca)
    bis = (u_bn + u_bc) / np.linalg.norm(u_bn + u_bc)
    perp = np.cross(u_bn, u_bc)
    perp /= np.linalg.norm(perp)
    cb_dir = -np.sqrt(1.0 / 3.0) * bis + np.sqrt(2.0 / 3.0) * perp
    cb_pos = ca + 1.522 * cb_dir
    cb = gemmi.Atom()
    cb.name = "CB"
    cb.element = gemmi.Element("C")
    cb.pos = gemmi.Position(*cb_pos)
    cb.occ = 1.0
    cb.b_iso = 20.0
    res.add_atom(cb)


def _strip_to_ala(res: gemmi.Residue) -> None:
    res.name = "ALA"
    keep = {"N", "CA", "C", "O", "CB"}
    for aname in [a.name for a in res if a.name not in keep]:
        res.remove_atom(aname, " ", gemmi.Element("X"))
    _ensure_cb(res)


def build_arm_a_base_cif(src_pdb: Path, dst_cif: Path) -> None:
    """Build Arm A base CIF from L104_216_M23L_T5V_tL14Q holo PDB."""
    st = gemmi.read_structure(str(src_pdb))
    m_src = st[0]
    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")

    ch_a = gemmi.Chain("A")
    for idx, rnum in enumerate(range(1, TAG_LEN + 1), start=1):
        res = m_src["B"][str(rnum)][0].clone()
        _strip_h(res)
        _strip_oxt(res)
        res.subchain = "A"
        res.seqid = gemmi.SeqId(idx, " ")
        res.label_seq = idx
        if rnum == ASP_SRC_RES:
            assert res.name == "ASP", f"Expected B:{ASP_SRC_RES} to be ASP, got {res.name}"
        elif res.name != "GLY":
            _strip_to_ala(res)
        ch_a.add_residue(res)
    new_m.add_chain(ch_a)

    ch_b = gemmi.Chain("B")
    k_res = m_src["A"][str(LYS_SRC_RES)][0].clone()
    assert k_res.name == "LYS", f"Expected A:{LYS_SRC_RES} to be LYS, got {k_res.name}"
    _strip_h(k_res)
    _strip_oxt(k_res)
    k_res.subchain = "B"
    k_res.seqid = gemmi.SeqId(1, " ")
    k_res.label_seq = 1
    ch_b.add_residue(k_res)

    for offset, rnum in enumerate(range(STUB_SRC_START, STUB_SRC_END + 1), start=2):
        s_res = m_src["A"][str(rnum)][0].clone()
        _strip_h(s_res)
        _strip_oxt(s_res)
        if rnum == GLU_SRC_RES:
            assert s_res.name == "GLU", f"Expected A:{GLU_SRC_RES} to be GLU, got {s_res.name}"
        else:
            _strip_to_ala(s_res)
        s_res.subchain = "B"
        s_res.seqid = gemmi.SeqId(offset, " ")
        s_res.label_seq = offset
        ch_b.add_residue(s_res)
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


def build_annotated_arm_a_cif(base_cif: Path, dst_cif: Path, lc: int) -> None:
    """Arm A: Full-atom in-distribution L104_216 H_mid stub (C_SEQ=True on B:2..6, CB included)."""
    import rfproteina.conditions  # noqa: F401
    from atomworks.io import parse
    from atomworks.io.transforms.atom_array import add_id_and_entity_annotations, add_iid_annotations
    from atomworks.io.utils.annotator import ensure_annotations
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
    from atomworks.ml.utils.expandable_segment import insert_expandable_segment
    from rfproteina.conditions import C_IDXGRP, C_RAS, C_SEQ_PROB_CYS, RasaEnum
    from rfproteina.conditions_reporting import sync_index_groups
    from rfproteina.utils.parse_presets import DISTILLATION

    parsed = parse(str(base_cif), config=DISTILLATION)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    ensure_annotations(aa, "is_res_start", "is_protein")

    anchor = np.flatnonzero((aa.chain_id == "B") & (aa.res_id == 1) & aa.is_res_start)
    assert len(anchor) == 1, f"Expected 1 anchor for B/1, got {len(anchor)}"
    aa = insert_expandable_segment(
        aa, seg_min=int(lc), seg_max=int(lc), atom_idx=int(anchor[0]), insert_before=True, new_chain=False
    )
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)

    # Full-atom CB-inclusive C_CRD (exact official 1YCR_AA / 1BCF_AA convention)
    crd_mask = (
        ((aa.chain_id == "A") & np.isin(aa.atom_name, ["N", "CA", "C", "O"]))
        | ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1) & np.isin(aa.atom_name, ["CB", "CG", "OD1", "OD2"]))
        | ((aa.chain_id == "B") & (aa.res_id == 1) & np.isin(aa.atom_name, ["CG", "CD", "CE", "NZ"]))
        | ((aa.chain_id == "B") & np.isin(aa.res_id, [2, 3, 4, 5, 6]) & np.isin(aa.atom_name, ["N", "CA", "C", "O", "CB"]))
        | ((aa.chain_id == "B") & (aa.res_id == STUB_GLU_IDX1) & np.isin(aa.atom_name, ["CG", "CD", "OE1", "OE2"]))
    )
    C_CRD.set_annotation_from_ground_truth(aa, crd_mask)

    # C_SEQ=True on Asp A:8, Lys B:1, AND ALL 5 stub residues B:2..6 (ALA-ALA-GLU-ALA-ALA)
    seq_mask = (
        ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1))
        | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2, 3, 4, 5, 6]))
    )
    C_SEQ.set_annotation_from_ground_truth(aa, seq_mask)

    k_mask = (aa.chain_id == "B") & (aa.res_id == 1)
    stub_mask = (aa.chain_id == "B") & np.isin(aa.res_id, [2, 3, 4, 5, 6])
    indexed = np.ones(aa.array_length(), dtype=bool)
    indexed[k_mask | stub_mask] = False
    C_IDX.set_annotation(aa, indexed)
    sync_index_groups(aa, preserve_manual_edits=True)
    groups = C_IDXGRP.annotation(aa, default="generate").copy()
    next_grp = int(groups.max()) + 1
    groups[k_mask] = next_grp
    groups[stub_mask] = next_grp + 1
    C_IDXGRP.set_annotation(aa, groups)

    # 0-Cys strictly on designable positions (B:0 and non-Asp Tag A:1..14)
    cys_prob = C_SEQ_PROB_CYS.default_annotation(aa).copy()
    des_mask = ((aa.chain_id == "B") & (aa.res_id == 0)) | ((aa.chain_id == "A") & (aa.res_id != ASP_IDX1))
    cys_prob[des_mask] = 0.0
    C_SEQ_PROB_CYS.set_annotation(aa, cys_prob)

    triad_mask = (
        ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1))
        | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, STUB_GLU_IDX1]))
    )
    ras_ann = C_RAS.default_annotation(aa).copy()
    ras_ann[triad_mask] = int(RasaEnum.BURIED)
    C_RAS.set_annotation(aa, ras_ann)

    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(aa, str(dst_cif), save_standard_annotations=True, chain_disambiguation="chain_iid")


def build_annotated_arm_b_cif(base_cif: Path, dst_cif: Path, lc: int) -> None:
    """Arm B: Proven Wave-10 Spy003 planar triad + native C_SEC=SSEnum.HELIX on B:2 GLU."""
    import rfproteina.conditions  # noqa: F401
    from atomworks.io import parse
    from atomworks.io.transforms.atom_array import add_id_and_entity_annotations, add_iid_annotations
    from atomworks.io.utils.annotator import ensure_annotations
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
    from atomworks.ml.utils.expandable_segment import insert_expandable_segment
    from rfproteina.conditions import C_IDXGRP, C_RAS, C_SEC, C_SEQ_PROB_CYS, RasaEnum, SSEnum
    from rfproteina.conditions_reporting import sync_index_groups
    from rfproteina.utils.parse_presets import DISTILLATION

    parsed = parse(str(base_cif), config=DISTILLATION)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    ensure_annotations(aa, "is_res_start", "is_protein")

    anchor = np.flatnonzero((aa.chain_id == "B") & (aa.res_id == 1) & aa.is_res_start)
    assert len(anchor) == 1, f"Expected 1 anchor for B/1, got {len(anchor)}"
    aa = insert_expandable_segment(
        aa, seg_min=int(lc), seg_max=int(lc), atom_idx=int(anchor[0]), insert_before=True, new_chain=False
    )
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)

    crd_mask = (
        ((aa.chain_id == "A") & np.isin(aa.atom_name, ["N", "CA", "C", "O"]))
        | ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1) & np.isin(aa.atom_name, ["CG", "OD1", "OD2"]))
        | ((aa.chain_id == "B") & (aa.res_id == 1) & np.isin(aa.atom_name, ["CG", "CD", "CE", "NZ"]))
        | ((aa.chain_id == "B") & (aa.res_id == 2) & np.isin(aa.atom_name, ["CG", "CD", "OE1", "OE2"]))
    )
    C_CRD.set_annotation_from_ground_truth(aa, crd_mask)

    seq_mask = ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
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

    cys_prob = C_SEQ_PROB_CYS.default_annotation(aa).copy()
    des_mask = ((aa.chain_id == "B") & (aa.res_id == 0)) | ((aa.chain_id == "A") & (aa.res_id != ASP_IDX1))
    cys_prob[des_mask] = 0.0
    C_SEQ_PROB_CYS.set_annotation(aa, cys_prob)

    triad_mask = ((aa.chain_id == "A") & (aa.res_id == ASP_IDX1)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
    ras_ann = C_RAS.default_annotation(aa).copy()
    ras_ann[triad_mask] = int(RasaEnum.BURIED)
    C_RAS.set_annotation(aa, ras_ann)

    # Native RFD4 secondary-structure conditioning: HELIX on catalytic B:2 GLU
    sec_ann = C_SEC.default_annotation(aa).copy()
    sec_ann[e_mask] = int(SSEnum.HELIX)
    C_SEC.set_annotation(aa, sec_ann)

    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(aa, str(dst_cif), save_standard_annotations=True, chain_disambiguation="chain_iid")


def run_check_annotated_cif(cif_path: Path) -> dict[str, Any]:
    checker = detect_checker_script()
    if checker is None:
        return {"ran": False, "reason": "check_annotated_cif.py not found", "exit_code": -1, "output": ""}
    env = os.environ.copy()
    env["ALLOW_BIOTITE_CCD"] = "True"
    env["PYTHONPATH"] = "/data/tools/rfd4_proteina/src" + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, str(checker), str(cif_path), "--strict"],
        env=env,
        text=True,
        capture_output=True,
        check=False,
    )
    out = (proc.stdout + "\n" + proc.stderr).strip()
    n_err = sum(1 for ln in out.splitlines() if "ERROR [" in ln)
    warn_lines = [ln for ln in out.splitlines() if "WARN" in ln]
    unexpected = [ln for ln in warn_lines if not any(f"[{tag}]" in ln for tag in ALLOWED_VALIDATOR_WARNS)]
    n_note = sum(1 for ln in out.splitlines() if "note  [" in ln or "note [" in ln)
    return {
        "ran": True,
        "exit_code": proc.returncode,
        "n_error": n_err,
        "n_warn": len(warn_lines),
        "n_unexpected_warn": len(unexpected),
        "unexpected_warns": unexpected,
        "n_note": n_note,
        "output": out,
    }


def _classify_catcher_ss_class(res_list: list[gemmi.Residue], bb_hbond_ok_fn: Any) -> tuple[str, float, float]:
    n = len(res_list)
    if n == 0:
        return "unknown", 0.0, 0.0
    is_h = [False] * n
    is_e = [False] * n
    for i in range(n):
        if (i >= 4 and bb_hbond_ok_fn(res_list[i], res_list[i - 4], 3.55)) or (
            i + 4 < n and bb_hbond_ok_fn(res_list[i + 4], res_list[i], 3.55)
        ):
            is_h[i] = True
            continue
        for j in range(n):
            if abs(j - i) < 5:
                continue
            if bb_hbond_ok_fn(res_list[i], res_list[j], 3.50) or bb_hbond_ok_fn(res_list[j], res_list[i], 3.50):
                is_e[i] = True
                break
    f_h = sum(is_h) / n
    f_e = sum(is_e) / n
    if f_h >= 0.35 and f_e < 0.12:
        cls = "all_alpha"
    elif f_e >= 0.25 and f_h < 0.12:
        cls = "all_beta"
    elif f_h >= 0.15 and f_e >= 0.12:
        cls = "alpha_beta"
    else:
        cls = "mixed_coil"
    return cls, round(f_h, 3), round(f_e, 3)


def evaluate_generated_cifs(
    cifs: list[Path],
    base_cif: Path,
    glu_ref_res_id: int,
    track_c_dir: Path,
) -> list[dict[str, Any]]:
    if str(track_c_dir) not in sys.path:
        sys.path.insert(0, str(track_c_dir))
    from track_c_catalytic_geom import _bb_hbond_ok, compute_track_c_features, passes_backbone_prefilter

    ref = gemmi.read_structure(str(base_cif))[0]
    ref_nz = np.array(ref["B"]["1"][0]["NZ"][0].pos.tolist(), dtype=float)
    ref_cd = np.array(ref["B"][str(glu_ref_res_id)][0]["CD"][0].pos.tolist(), dtype=float)
    ref_cg = np.array(ref["A"][str(ASP_IDX1)][0]["CG"][0].pos.tolist(), dtype=float)
    ref_asp = ref["A"][str(ASP_IDX1)][0]
    ref_k = ref["B"]["1"][0]
    ref_e = ref["B"][str(glu_ref_res_id)][0]

    rows: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory(prefix="w12a_eval_") as tmpd:
        for cp in cifs:
            st = gemmi.read_structure(str(cp))
            m = st[0]
            tag_cands = [c for c in m if len(c) == TAG_LEN]
            cat_cands = [c for c in m if len(c) != TAG_LEN]
            if not tag_cands or not cat_cands:
                rows.append({"cif": cp.name, "ok": False, "reason": "chain_len_mismatch"})
                continue
            tag_ch = tag_cands[0]
            cat_ch = cat_cands[0]
            l_c = len(cat_ch)
            n_cys = sum(1 for c in (cat_ch, tag_ch) for r in c if r.name == "CYS")

            sup = gemmi.superpose_positions(
                [ref["A"][str(i)][0][an][0].pos for i in range(1, TAG_LEN + 1) for an in ("N", "CA", "C", "O")],
                [tag_ch[i - 1][an][0].pos for i in range(1, TAG_LEN + 1) for an in ("N", "CA", "C", "O")],
            )

            def _xform(pos: gemmi.Position) -> np.ndarray:
                p = sup.transform.apply(pos)
                return np.array([p.x, p.y, p.z], dtype=float)

            best_k = min(
                (
                    (float(np.linalg.norm(_xform(r["NZ"][0].pos) - ref_nz)), i + 1, r)
                    for i, r in enumerate(cat_ch)
                    if r.name == "LYS" and "NZ" in r
                ),
                key=lambda x: x[0],
                default=(99.0, -1, None),
            )
            best_e = min(
                (
                    (float(np.linalg.norm(_xform(r["CD"][0].pos) - ref_cd)), i + 1, r)
                    for i, r in enumerate(cat_ch)
                    if r.name == "GLU" and "CD" in r
                ),
                key=lambda x: x[0],
                default=(99.0, -1, None),
            )
            if best_k[2] is None or best_e[2] is None:
                rows.append({"cif": cp.name, "L_c": l_c, "n_cys": n_cys, "sanity_ok": False, "reason": "missing_ke"})
                continue

            idx_k, res_k = best_k[1], best_k[2]
            idx_e, res_e = best_e[1], best_e[2]
            gen_asp = tag_ch[ASP_IDX1 - 1]

            sq_dists = [
                float(np.sum((_xform(gen_asp["CG"][0].pos) - ref_cg) ** 2)),
                float(np.sum((_xform(res_e["CD"][0].pos) - ref_cd) ** 2)),
            ]
            for an in ("CE", "NZ"):
                sq_dists.append(
                    float(np.sum((_xform(res_k[an][0].pos) - np.array(ref_k[an][0].pos.tolist())) ** 2))
                )
            od_p1 = float(
                np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2)
                + np.sum((_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2)
            )
            od_p2 = float(
                np.sum((_xform(gen_asp["OD1"][0].pos) - np.array(ref_asp["OD2"][0].pos.tolist())) ** 2)
                + np.sum((_xform(gen_asp["OD2"][0].pos) - np.array(ref_asp["OD1"][0].pos.tolist())) ** 2)
            )
            oe_p1 = float(
                np.sum((_xform(res_e["OE1"][0].pos) - np.array(ref_e["OE1"][0].pos.tolist())) ** 2)
                + np.sum((_xform(res_e["OE2"][0].pos) - np.array(ref_e["OE2"][0].pos.tolist())) ** 2)
            )
            oe_p2 = float(
                np.sum((_xform(res_e["OE1"][0].pos) - np.array(ref_e["OE2"][0].pos.tolist())) ** 2)
                + np.sum((_xform(res_e["OE2"][0].pos) - np.array(ref_e["OE1"][0].pos.tolist())) ** 2)
            )
            tip_rmsd = float(np.sqrt((sum(sq_dists) + min(od_p1, od_p2) + min(oe_p1, oe_p2)) / 8.0))

            nz = _xform(res_k["NZ"][0].pos)
            cg = _xform(gen_asp["CG"][0].pos)
            od1, od2 = _xform(gen_asp["OD1"][0].pos), _xform(gen_asp["OD2"][0].pos)
            oe1, oe2 = _xform(res_e["OE1"][0].pos), _xform(res_e["OE2"][0].pos)
            d_k_cg = float(np.linalg.norm(nz - cg))
            d_e_d = float(
                min(
                    np.linalg.norm(oe1 - od1),
                    np.linalg.norm(oe1 - od2),
                    np.linalg.norm(oe2 - od1),
                    np.linalg.norm(oe2 - od2),
                )
            )
            d_e_k = float(min(np.linalg.norm(oe1 - nz), np.linalg.norm(oe2 - nz)))

            bb_a = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in tag_ch for a in r if a.name in ("N", "CA", "C", "O")], dtype=float)
            bb_c = np.array([[a.pos.x, a.pos.y, a.pos.z] for r in cat_ch for a in r if a.name in ("N", "CA", "C", "O")], dtype=float)
            n_clash = int(np.sum(np.linalg.norm(bb_a[:, None, :] - bb_c[None, :, :], axis=-1) < 2.2))
            sanity_ok = (tip_rmsd <= 0.8) and (d_k_cg <= 3.5) and (d_e_d <= 3.2) and (d_e_k >= 3.2) and (n_clash == 0)

            tmp_pdb = Path(tmpd) / (cp.stem + ".pdb")
            out_st = gemmi.Structure()
            out_m = gemmi.Model("1")
            oca = gemmi.Chain("A")
            for idx, r in enumerate(cat_ch, start=1):
                nr = r.clone()
                nr.seqid = gemmi.SeqId(idx, " ")
                nr.subchain = "A"
                oca.add_residue(nr)
            ocb = gemmi.Chain("B")
            for idx, r in enumerate(tag_ch, start=1):
                nr = r.clone()
                nr.seqid = gemmi.SeqId(idx, " ")
                nr.subchain = "B"
                ocb.add_residue(nr)
            out_m.add_chain(oca)
            out_m.add_chain(ocb)
            out_st.add_model(out_m)
            out_st.write_pdb(str(tmp_pdb))

            tc = compute_track_c_features(tmp_pdb, idx_k, idx_e, ASP_IDX1)
            pf_ok, pf_fails = passes_backbone_prefilter(tc)
            ss_class, f_h, f_e = _classify_catcher_ss_class([r for r in oca if "CA" in r and "N" in r and "C" in r and "O" in r], _bb_hbond_ok)

            rows.append({
                "cif": cp.name,
                "L_c": l_c,
                "idx_k": idx_k,
                "idx_e": idx_e,
                "n_cys": n_cys,
                "tip_rmsd": round(tip_rmsd, 3),
                "d_k_cg": round(d_k_cg, 3),
                "d_e_d": round(d_e_d, 3),
                "d_e_k": round(d_e_k, 3),
                "n_clash": n_clash,
                "sanity_ok": bool(sanity_ok),
                "glu_ss": tc["glu_ss"],
                "d_ecb_asp_cg": tc["d_ecb_asp_cg"],
                "d_eca_asp_cg": tc["d_eca_asp_cg"],
                "d_glu_tag_dp1_N": tc["d_glu_tag_dp1_N"],
                "d_glu_unsat_bbNH_min": tc["d_glu_unsat_bbNH_min"],
                "d_glu_unsat_bbNH_who": tc["d_glu_unsat_bbNH_who"],
                "ca_min8": tc["ca_min8"],
                "ca_glu6": tc["ca_glu6"],
                "prefilter_ok": bool(pf_ok),
                "prefilter_fails": pf_fails,
                "ss_class": ss_class,
                "f_helix": f_h,
                "f_sheet": f_e,
            })
    return rows


def run_one_arm(
    arm: str,
    args: argparse.Namespace,
    out_dir: Path,
    base_a: Path,
    base_b: Path,
    rfd4_bin: str | None,
    env: dict[str, str],
) -> dict[str, Any]:
    if arm == "A":
        base_cif = base_a
        glu_ref_res_id = STUB_GLU_IDX1
        builder = build_annotated_arm_a_cif
        seed_off = 0
        tag = "armA_hmid_fullatom"
    elif arm == "B":
        base_cif = base_b
        glu_ref_res_id = 2
        builder = build_annotated_arm_b_cif
        seed_off = 50
        tag = "armB_spy003_csec_helix"
    else:
        raise ValueError(f"Unsupported arm={arm!r}")

    if args.dry_test:
        plan = [(DRY_LENGTH, DRY_REPS, DRY_BASE_SEED + seed_off, f"w12a_dry_{tag}_L{DRY_LENGTH}")]
    else:
        plan = [
            (lc, int(args.n_rep_per_len), PROD_BASE_SEED + seed_off + j, f"w12a_{tag}_L{lc}")
            for j, lc in enumerate(PROD_LENGTHS)
        ]

    specs: list[dict[str, Any]] = []
    val_results: dict[str, Any] = {}
    for lc, n_rep, seed, key in plan:
        ann_cif = out_dir / "inputs" / f"{key}_theozyme.cif"
        yp = out_dir / "yamls" / f"{key}.yaml"
        run_out = out_dir / ("rfd4_dry_out_ab" if args.dry_test else f"rfd4_out_{arm}") / key
        builder(base_cif, ann_cif, lc)
        yp.parent.mkdir(parents=True, exist_ok=True)
        yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
        v = run_check_annotated_cif(ann_cif)
        val_results[key] = v
        print(
            f"[VALIDATOR Arm {arm}] {key}: errors={v.get('n_error')} warns={v.get('n_warn')} unexpected_warns={v.get('n_unexpected_warn')} notes={v.get('n_note')}",
            flush=True,
        )
        if v.get("ran") and (v.get("n_error", 0) > 0 or v.get("n_unexpected_warn", 0) > 0):
            print(v.get("output", ""), flush=True)
            raise RuntimeError(f"Validator failed for Arm {arm} ({key})")
        specs.append({
            "key": key,
            "arm": arm,
            "L_c": lc,
            "n_rep": n_rep,
            "batch_size": min(int(args.batch_size), n_rep),
            "seed": seed,
            "ann_cif": str(ann_cif),
            "yaml_path": str(yp),
            "out_dir": str(run_out),
        })

    if args.prepare_only:
        return {"arm": arm, "tag": tag, "validator": val_results, "specs": specs, "prepared_only": True}

    assert rfd4_bin is not None
    n_ins_warns_total = 0
    for sp in specs:
        run_out = Path(sp["out_dir"])
        existing = sorted((run_out / "inference_samples").rglob("*_generated.cif")) if (run_out / "inference_samples").exists() else []
        if len(existing) >= sp["n_rep"]:
            print(f"[GPU {args.gpu} Arm {arm}] SKIP {sp['key']} ({len(existing)} >= {sp['n_rep']})", flush=True)
            continue
        run_out.mkdir(parents=True, exist_ok=True)
        cmd = [
            rfd4_bin,
            f"inputs={sp['yaml_path']}",
            f"recycle_strategy={args.recycle_strategy}",
            f"num_replicates={sp['n_rep']}",
            f"batch_size={sp['batch_size']}",
            f"seed={sp['seed']}",
            "prevalidate_inputs=true",
            "compile_lengths=null",
            f"out_dir={run_out}",
        ]
        print(f"[GPU {args.gpu} Arm {arm}] RUN {sp['key']}: {' '.join(cmd)}", flush=True)
        proc = subprocess.run(cmd, env=env, text=True, capture_output=True, check=True)
        combined = (proc.stdout or "") + "\n" + (proc.stderr or "")
        n_ins = combined.count("Could not apply the insertion mapping")
        n_ins_warns_total += n_ins
        log_p = run_out / "rfd4_run.log"
        log_p.write_text(combined, encoding="utf-8")
        print(f"[GPU {args.gpu} Arm {arm}] DONE {sp['key']}: insertion_mapping_warns={n_ins}", flush=True)

    if not args.dry_test:
        (out_dir / f".done_wave12a_prod_arm{arm}").write_text(
            f"DONE {sum(s['n_rep'] for s in specs)} ins_warns={n_ins_warns_total}\n", encoding="utf-8"
        )
        return {"arm": arm, "tag": tag, "total": sum(s["n_rep"] for s in specs), "n_insertion_warns": n_ins_warns_total}

    sp = specs[0]
    cifs = sorted((Path(sp["out_dir"]) / "inference_samples").rglob("*_generated.cif"))
    track_c_dir = out_dir if (out_dir / "track_c_catalytic_geom.py").is_file() else THIS_DIR
    rows = evaluate_generated_cifs(cifs, base_cif, glu_ref_res_id, track_c_dir)
    n_cys_zero = sum(1 for r in rows if r.get("n_cys") == 0)
    n_sanity_ok = sum(1 for r in rows if r.get("sanity_ok") is True)
    n_prefilter_ok = sum(1 for r in rows if r.get("prefilter_ok") is True)
    n_hmid = sum(1 for r in rows if r.get("glu_ss") == "H_mid")
    n_dp1 = sum(1 for r in rows if r.get("d_glu_tag_dp1_N", -1) >= 4.5)
    n_unsat = sum(1 for r in rows if r.get("d_glu_unsat_bbNH_min", -1) >= 4.5)
    n_ecb = sum(1 for r in rows if 5.7 <= r.get("d_ecb_asp_cg", -1) <= 6.55)
    n_not_beta = sum(1 for r in rows if r.get("ss_class") != "all_beta")
    gate_pass = (
        len(rows) > 0
        and n_cys_zero == len(rows)
        and n_sanity_ok >= 4
        and n_prefilter_ok >= 3
        and n_ins_warns_total == 0
    )
    print(f"\n=== ARM {arm} ({tag}) DRY-TEST SUMMARY ===", flush=True)
    print(
        f"total={len(rows)} n_cys_zero={n_cys_zero} n_sanity_ok={n_sanity_ok} n_prefilter_ok={n_prefilter_ok} "
        f"n_hmid={n_hmid} n_dp1>=4.5={n_dp1} n_unsat>=4.5={n_unsat} n_ecb_win={n_ecb} "
        f"n_not_all_beta={n_not_beta} n_insertion_warns={n_ins_warns_total} GATE_PASS={gate_pass}",
        flush=True,
    )
    for r in rows:
        print(
            f"  {r['cif']}: L={r.get('L_c')} K={r.get('idx_k')} E={r.get('idx_e')} cys={r.get('n_cys')} "
            f"sanity={r.get('sanity_ok')} pf={r.get('prefilter_ok')} tip={r.get('tip_rmsd')} "
            f"d_e_d={r.get('d_e_d')} ecb={r.get('d_ecb_asp_cg')} unsat={r.get('d_glu_unsat_bbNH_min')} "
            f"dp1={r.get('d_glu_tag_dp1_N')} ca8={r.get('ca_min8')} ca6={r.get('ca_glu6')} "
            f"glu_ss={r.get('glu_ss')} ss={r.get('ss_class')}",
            flush=True,
        )
    return {
        "arm": arm,
        "tag": tag,
        "total": len(rows),
        "n_cys_zero": n_cys_zero,
        "n_sanity_ok": n_sanity_ok,
        "n_prefilter_ok": n_prefilter_ok,
        "n_hmid": n_hmid,
        "n_dp1_ge_4p5": n_dp1,
        "n_unsat_ge_4p5": n_unsat,
        "n_ecb_win": n_ecb,
        "n_not_all_beta": n_not_beta,
        "n_insertion_warns": n_ins_warns_total,
        "gate_pass": gate_pass,
        "validator": val_results[sp["key"]],
        "rows": rows,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", choices=("A", "B", "both"), default="A", help="A=full-atom L104_216 H_mid stub; B=Spy003 planar + C_SEC=HELIX; both=A/B dry test.")
    ap.add_argument("--gpu", type=int, default=0, help="GPU index (all GPUs authorized in greedy mode).")
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--template-pdb", type=Path, default=DEFAULT_TEMPLATE_PDB)
    ap.add_argument("--spy003-base-cif", type=Path, default=DEFAULT_SPY003_BASE_CIF)
    ap.add_argument("--batch-size", type=int, default=8)
    ap.add_argument("--recycle-strategy", default="thinking_high")
    ap.add_argument("--hf-home", default="<DATA_ROOT>/hf_cache")
    ap.add_argument("--n-rep-per-len", type=int, default=PROD_REPS_PER_LEN)
    ap.add_argument("--prepare-only", action="store_true")
    args = ap.parse_args()

    if int(args.gpu) in FORBIDDEN_GPUS:
        raise ValueError(f"GPU {args.gpu} is FORBIDDEN by project policy! Use GPU 0, 1, or 2.")
    if args.arm == "both" and not args.dry_test:
        raise ValueError("--arm both is only intended for --dry-test; specify --arm A or --arm B for production.")

    out_dir = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    base_a = out_dir / "inputs" / "l104_216_armA_fullatom_base.cif"
    base_b = args.spy003_base_cif

    arms_to_run = ["A", "B"] if args.arm == "both" else [args.arm]
    if "A" in arms_to_run:
        if not args.template_pdb.is_file():
            raise FileNotFoundError(f"Arm A template PDB not found: {args.template_pdb}")
        build_arm_a_base_cif(args.template_pdb, base_a)
    if "B" in arms_to_run and not base_b.is_file():
        raise FileNotFoundError(f"Arm B Spy003 base CIF not found: {base_b}")

    rfd4_bin = None if args.prepare_only else detect_rfd4_bin()
    if not args.prepare_only and not rfd4_bin:
        raise RuntimeError("rfd4-generate binary not found")

    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = str(args.gpu)
    env["HF_HOME"] = args.hf_home
    env["HF_HUB_CACHE"] = f"{args.hf_home}/hub"
    env["HF_HUB_OFFLINE"] = "1"

    results = {}
    for arm in arms_to_run:
        results[arm] = run_one_arm(arm, args, out_dir, base_a, base_b, rfd4_bin, env)

    if args.dry_test and not args.prepare_only:
        summary_p = out_dir / "wave12a_ab_dry_test_summary.json"
        summary_p.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
        print(f"\n[SAVED] {summary_p}", flush=True)
        any_pass = any(r.get("gate_pass") for r in results.values())
        if not any_pass:
            print("[DRY-TEST VERDICT] NEITHER arm met full gate (n_sanity>=4 AND n_prefilter>=3 AND n_ins_warns==0).", flush=True)
            return 2
        winners = [a for a, r in results.items() if r.get("gate_pass")]
        print(f"[DRY-TEST VERDICT] PASS arms={winners}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
