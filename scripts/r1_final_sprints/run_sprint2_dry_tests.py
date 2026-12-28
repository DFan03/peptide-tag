#!/usr/bin/env python3
"""
Neon-specified real-artifact dry tests S2.1v2 - S2.4v2 on `work` CPU (`CUDA_VISIBLE_DEVICES=""`)
in isolated `r1_sprint2_dry_tmp/`. Prints EVERY raw measured value before asserting pass criteria.
"""

from __future__ import annotations

import json
import math
import os
import subprocess
import sys
from pathlib import Path

import Bio.PDB
import numpy as np

os.environ["CUDA_VISIBLE_DEVICES"] = ""

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
OPTION1_DIR = REPO_ROOT / "scripts" / "option1"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR), str(XVAL_SOTA_DIR), str(OPTION1_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_sprint2_t5r8 import (  # noqa: E402
    DEFAULT_T5R8_HOLO_CIF,
    EXPECTED_CATCHER_SEQS,
    T5_R8_CATCHER_SPECS,
    T5_R8_TAGS,
    T5_R8_WT_CATCHER,
    T5_R8_WT_TAG,
    build_and_score_t5r8,
    build_cleaved_paired_and_query_guard_jsons,
    validate_host_junction_hygiene,
    validate_t5r8_pairing,
    validate_t5r8_tag,
    write_sprint2_gpu_manifests,
)
from mine_pf01345_zerocis import evaluate_afdb_candidate  # noqa: E402
from sprint2_utils import (  # noqa: E402
    BANNED_METRICS,
    GATE_CUTOFFS,
    MPNN_PY,
    MTGASE_PREP_PY,
    RISM_BIN_DIR,
    RISM_XVV_KH,
    SOTA_PYDEPS_PY311,
    SOTA_PYDEPS_TORCH,
    TORCH_PY,
    _run_json_subprocess,
    check_stage1_pka_chemistry_gate,
)

NAT_JSON = Path("<DATA_ROOT>/peptide_tag/data_track5_natural_backup/natural_backup_pfams_candidates.json")
DRY_TMP = Path("<DATA_ROOT>/peptide_tag/r1_sprint2_dry_tmp")


def run_s2_1v2() -> None:
    print("\n" + "=" * 72)
    print("DRY TEST S2.1v2 — PF01345 0 cis-Pro Dihedral, Apolar Lid, 0-Cys & 0-DLL4 Hygiene")
    print("=" * 72)
    b2_txt = (SCRIPT_DIR / "build_sprint2_t5r8.py").read_text(encoding="utf-8")
    assert "removes N88-T89-F90" not in b2_txt, "False N88-T89-F90 sequon comment still present"
    assert "dll4" not in b2_txt.lower(), "DLL4 reference still present in build_sprint2_t5r8.py"
    for cid, cseq in EXPECTED_CATCHER_SEQS.items():
        assert cseq.count("C") == 0, f"{cid} has Cys!"
    for t in T5_R8_TAGS:
        assert t["seq"].count("C") == 0, f"{t['tag_id']} has Cys!"

    nat_entries = json.loads(NAT_JSON.read_text(encoding="utf-8"))
    by_key = {(e["uniprot"], int(e["dom_start"])): e for e in nat_entries}
    test_keys = [
        ("A0A016QLI0", 478, "REJECT_CIS_PRO"),
        ("A0A0A2X7A7", 458, "REJECT_CIS_PRO"),
        ("A0A0C1DEH7", 107, "PASS_0PRO"),
        ("A0A0D0GDP5", 217, "PASS_0PRO"),
        ("A0A016QLQ3", 546, "PASS_TRANS_PRO"),
        ("A0A066WSJ8", 328, "REJECT_PF24346_UNLIDDED"),
    ]
    results = {}
    for acc, ds, expected in test_keys:
        c = by_key[(acc, ds)]
        pdb_p = Path(c["pdb_path"])
        assert pdb_p.exists(), f"Missing AFDB PDB: {pdb_p}"
        ev = evaluate_afdb_candidate(c, pdb_p, allowed_pfams=("PF01345",))
        results[f"{acc}_{ds}"] = ev
        print(
            f"[S2.1v2 RAW] {acc}_{ds} ({c['pfam']}) | expected={expected} | "
            f"pros={ev.get('tag_pro_omegas_str')} | rASA={ev.get('mean_triad_rasa')} | "
            f"lid_cnt={ev.get('apolar_lid_contacts')} | pass_all={ev['pass_all']}",
            flush=True,
        )

    for k in ("A0A016QLI0_478", "A0A0A2X7A7_458"):
        ev = results[k]
        assert not ev["pass_all"] and not ev["pass_zero_cis_pro"] and "CIS_PRO_TAG" in ev["reject_reason"]
    for k in ("A0A0C1DEH7_107", "A0A0D0GDP5_217"):
        assert results[k]["pass_all"] and results[k]["n_tag_pros"] == 0
    assert results["A0A016QLQ3_546"]["pass_all"] and results["A0A016QLQ3_546"]["pass_zero_cis_pro"]
    assert not results["A0A066WSJ8_328"]["pass_all"] and results["A0A066WSJ8_328"]["mean_triad_rasa"] > 0.05
    print("[S2.1v2 PASS] All 6 real AFDB dihedral/lid + 0-Cys + N88-T89-F90 + 0-DLL4 assertions verified.")


def _parse_a3m_seqs(a3m: str) -> list[str]:
    lines = [ln.strip() for ln in a3m.splitlines() if ln.strip()]
    return [lines[i + 1] for i in range(0, len(lines) - 1, 2) if lines[i].startswith(">")]


def run_s2_2v2() -> None:
    print("\n" + "=" * 72)
    print("DRY TEST S2.2v2 — Cleaved-Precursor pairedMsa (>=75% Pruning) + Mandatory Query-Only Guard")
    print("=" * 72)
    from run_af3_controls_r2 import run_msa_for_sequence  # noqa: E402

    s22_dir = DRY_TMP / "s2_2v2"
    s22_dir.mkdir(parents=True, exist_ok=True)
    msa_cache_dir = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint2_msa_cache")
    msa_cache_dir.mkdir(parents=True, exist_ok=True)

    # Precursor = native N_tag order (Tag + Catcher, zero fake GSGS linker)
    precursor_seq = T5_R8_WT_TAG + T5_R8_WT_CATCHER
    msa_json_p = msa_cache_dir / "t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor" / "msa_t5_r8_ntag_precursor_data.json"
    if not msa_json_p.exists():
        msa_json_p = run_msa_for_sequence("t5_r8_ntag_precursor", precursor_seq, msa_cache_dir / "t5_r8_ntag_precursor", jackhmmer_n_cpu=8)
    raw_a3m = json.loads(msa_json_p.read_text())["sequences"][0]["protein"]["unpairedMsa"]

    # Inject a synthetic truncated-Tag fragment row (100% Catcher, 0% Tag) to prove per-chain pruning rejects it
    frag_seq = ("-" * len(T5_R8_WT_TAG)) + T5_R8_WT_CATCHER
    raw_a3m_with_frag = raw_a3m.rstrip() + "\n>synthetic_short_frag\n" + frag_seq + "\n"

    c_seq = EXPECTED_CATCHER_SEQS["t5_r8_N88D_rimA_0cys"]
    t_seq = next(t["seq"] for t in T5_R8_TAGS if t["tag_id"] == "t5_E10K")
    ta_p, tb_p = build_cleaved_paired_and_query_guard_jsons(
        raw_a3m_with_frag,
        catcher_seq=c_seq,
        tag_seq=t_seq,
        catcher_cols_0based=(len(t_seq), len(t_seq) + len(c_seq)),
        tag_cols_0based=(0, len(t_seq)),
        job_id="t5_r8_N88D_rimA_0cys__t5_E10K",
        out_dir=s22_dir,
        seeds=(101, 202, 303),
        min_cov=0.75,
    )
    pa = json.loads(ta_p.read_text())
    pb = json.loads(tb_p.read_text())

    seq_a, seq_b = pa["sequences"][0]["protein"], pa["sequences"][1]["protein"]
    assert seq_a["templates"] == [] and seq_b["templates"] == []
    rows_a = _parse_a3m_seqs(seq_a["pairedMsa"])
    rows_b = _parse_a3m_seqs(seq_b["pairedMsa"])
    assert len(rows_a) == len(rows_b) >= 100, f"Expected >=100 paired rows, got {len(rows_a)}"
    assert rows_a[0] == c_seq and rows_a[0][87] == "D" and rows_a[0][94] == "E"
    assert rows_b[0] == t_seq and rows_b[0][9] == "K"
    assert ">synthetic_short_frag" not in seq_a["pairedMsa"]
    cat_covs = [sum(1 for ch in ra if ch != "-") / float(len(c_seq)) for ra in rows_a]
    tag_covs = [sum(1 for ch in rb if ch != "-") / float(len(t_seq)) for rb in rows_b]
    assert min(cat_covs) >= 0.75, f"Catcher fragment slipped through: min={min(cat_covs):.3f}"
    assert min(tag_covs) >= 0.75, f"Tag fragment slipped through: min={min(tag_covs):.3f}"
    assert float(np.mean(tag_covs)) >= 0.80, f"Mean tag_cov {np.mean(tag_covs):.3f} < 0.80"

    qb_a, qb_b = pb["sequences"][0]["protein"], pb["sequences"][1]["protein"]
    assert qb_a["unpairedMsa"] == "" and qb_a["pairedMsa"] == "" and qb_a["templates"] == []
    assert qb_b["unpairedMsa"] == "" and qb_b["pairedMsa"] == "" and qb_b["templates"] == []

    # Verify manifest enforces dual_track_required for N88D/rimA/swapR15E
    out_tsv = s22_dir / "s22_shortlist.tsv"
    rows, valid_pairs = build_and_score_t5r8(out_tsv=out_tsv, workers=8)
    panel_p = s22_dir / "panel.json"
    man_p = s22_dir / "manifest.json"
    write_sprint2_gpu_manifests(rows, valid_pairs, panel_p, man_p)
    panel = json.loads(panel_p.read_text())
    t5_entries = [e for e in panel["entries"] if e["family"] == "t5_r8_0cys"]
    assert t5_entries and all(e["dual_track_required"] for e in t5_entries)
    print(f"[S2.2v2 RAW] paired_rows={len(rows_a)} | min_cat_cov={min(cat_covs):.3f} | min_tag_cov={min(tag_covs):.3f} | mean_tag_cov={float(np.mean(tag_covs)):.3f} | D88={rows_a[0][87]} E95={rows_a[0][94]} K10={rows_b[0][9]} | query_only_clean=True | dual_track_entries={len(t5_entries)}")
    print("[S2.2v2 PASS] Cleaved-precursor pairedMsa (>=75% pruning) + mandatory query-only guard verified.")


def run_s2_3v2() -> None:
    print("\n" + "=" * 72)
    print("DRY TEST S2.3v2 — 0-Cys t5_r8 Atomic Protection, Host Hygiene & Chemistry-Calibrated pKa/RISM")
    print("=" * 72)
    tags_by_id = {t["tag_id"]: t["seq"] for t in T5_R8_TAGS}

    caught_uncoupled = False
    try:
        validate_t5r8_pairing("t5_r8_N88D_0cys", EXPECTED_CATCHER_SEQS["t5_r8_N88D_0cys"], "t5_E2K_E10K", tags_by_id["t5_E2K_E10K"])
    except ValueError as exc:
        caught_uncoupled = True
        print(f"[S2.3v2 GUARD RAW] Uncoupled E2K + R15 WT blocked -> {exc}")
    assert caught_uncoupled

    caught_p11 = False
    try:
        validate_t5r8_tag("bad_P11A", "PELLKTVSPEATR")
    except ValueError as exc:
        caught_p11 = True
        print(f"[S2.3v2 GUARD RAW] Mutated P11 blocked -> {exc}")
    assert caught_p11

    validate_t5r8_pairing("t5_r8_swapR15E_rimA_0cys", EXPECTED_CATCHER_SEQS["t5_r8_swapR15E_rimA_0cys"], "t5_E2K_E10K", tags_by_id["t5_E2K_E10K"])
    print("[S2.3v2 GUARD RAW] Coupled t5_r8_swapR15E_rimA_0cys + t5_E2K_E10K -> ALLOWED (0 Cys)")

    # Chemistry-calibrated pKAI + PROPKA3 + 3D-RISM on real t5_r8 holo CIF
    t5_holo_cif = DEFAULT_T5R8_HOLO_CIF
    s23_dir = DRY_TMP / "s2_3v2"
    s23_dir.mkdir(parents=True, exist_ok=True)
    holo_pdb = s23_dir / "t5_r8_holo.pdb"

    prep_helper = r"""
import json, sys
from pathlib import Path
sys.path.insert(0, %r)
from run_p4_pka_mlip_xval import _cif_to_clean_pdb_and_geom, _run_propka_on_pdb, _coupled_dg
cif, pdb = sys.argv[1], Path(sys.argv[2])
geom = _cif_to_clean_pdb_and_geom(cif, pdb, "B", 5, "A", 88, "A", 29)
pk = _run_propka_on_pdb(pdb)
pk_k, pk_e = pk[("B", 5)], pk[("A", 29)]
print("JSON_RESULT:" + json.dumps({**geom, "propka_pka_lys": pk_k, "propka_pka_acid": pk_e, "propka_dG_pH74": _coupled_dg(pk_k, pk_e, 7.4)}))
""" % str(XVAL_SOTA_DIR)
    pk_res = _run_json_subprocess([MTGASE_PREP_PY, "-c", prep_helper, str(t5_holo_cif), str(holo_pdb)], {})

    pkai_helper = r"""
import json, sys
from pkai.pKAI import pKAI
pmap = {f"{str(it[0]).strip()}:{int(it[1])}": float(it[3]) for it in pKAI(sys.argv[1], model_name="pKAI", device="cpu", threads=1)}
print("JSON_RESULT:" + json.dumps({"pkai_pka_lys": pmap.get("B:5"), "pkai_pka_acid": pmap.get("A:29")}))
"""
    pkai_res = _run_json_subprocess([TORCH_PY, "-c", pkai_helper, str(holo_pdb)], {}, env_extra={"PYTHONPATH": SOTA_PYDEPS_TORCH})

    rism_helper = r"""
import json, sys
from pathlib import Path
import Bio.PDB, numpy as np
sys.path.insert(0, %r)
from run_p1_water_xval import _run_3drism
pdb = Path(sys.argv[1])
m = Bio.PDB.PDBParser(QUIET=True).get_structure("t", str(pdb))[0]
nz = np.asarray(m["B"][5]["NZ"].get_coord(), dtype=float)
tri_pts = np.asarray([
    m["B"][5]["NZ"].get_coord(),
    m["A"][88]["CG"].get_coord(), m["A"][88]["OD1"].get_coord(), m["A"][88]["ND2"].get_coord(),
    m["A"][29]["CG"].get_coord(), m["A"][29]["OD1"].get_coord(), m["A"][29]["OD2"].get_coord(),
], dtype=float)
print("JSON_RESULT:" + json.dumps(_run_3drism(pdb, nz, tri_pts, Path(sys.argv[2]), "t5r8_dry", "kh", 0.6, 1e-3, 10.0)))
""" % str(XVAL_SOTA_DIR)
    rism_res = _run_json_subprocess([MPNN_PY, "-c", rism_helper, str(holo_pdb), str(s23_dir)], {}, env_extra={"PYTHONPATH": SOTA_PYDEPS_PY311})

    pka_pass, pka_reason = check_stage1_pka_chemistry_gate(
        acid_type="ASP",
        cat_competent=int(pk_res["cat_competent"]),
        d_nz_cg_A=float(pk_res["d_nz_cg_A"]),
        propka_pka_acid=float(pk_res["propka_pka_acid"]),
        propka_dG_pH74_gated=float(pk_res["propka_dG_pH74"]),
        pkai_pka_acid=float(pkai_res["pkai_pka_acid"]),
    )
    print(
        f"[S2.3v2 HOLO RAW] d_nz_cg={pk_res['d_nz_cg_A']:.3f} | propka_acid={pk_res['propka_pka_acid']:.3f} | "
        f"propka_dG74={pk_res['propka_dG_pH74']:.3f} | rism_Nwat={rism_res['rism_Nwat_4A_nz']:.4f} | pka_pass={pka_pass} ({pka_reason})"
    )
    assert pk_res["propka_pka_acid"] >= 5.20 and pk_res["propka_dG_pH74"] <= 5.55
    assert pka_pass and rism_res["rism_Nwat_4A_nz"] <= GATE_CUTOFFS["rism_nwat_pf01345_max"]
    print("[S2.3v2 PASS] All 0-Cys atomic guards and pKa/RISM assertions verified.")


def run_s2_4v2() -> None:
    print("\n" + "=" * 72)
    print("DRY TEST S2.4v2 — 0-Cys OpenMM 100-step TI_ASN & t5_r8_N88D_0cys TI_ASP_4H + Lane Guard")
    print("=" * 72)
    s24_dir = DRY_TMP / "s2_4v2"
    s24_dir.mkdir(parents=True, exist_ok=True)
    helper = r"""
import json, sys
from pathlib import Path
import Bio.PDB, numpy as np
sys.path.insert(0, %r)
from run_cloud_md_r2 import run_system

out_dir = Path(sys.argv[1])
pdb_cache = out_dir / "pdb_cache"
params_dir = Path(%r)
holo_cif = %r

specs = {
    "s24_t5r8_ti_asn_5h": {
        "mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN",
        "source": f"CIF_{holo_cif}", "default_ns": 2.0, "default_temp_K": 300.0,
        "lys": ("B", "5"), "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": "ASH",
        "max_t0_d_nz_cg_A": 4.5,
    },
    "s24_t5r8_n88d_0cys_ti_asp_4h": {
        "mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H",
        "source": f"CIF_{holo_cif}",
        "mutations_by_chain": {"A": ["ASN-88-ASP"]},
        "default_ns": 2.0, "default_temp_K": 300.0,
        "lys": ("B", "5"), "asx": ("A", "88"), "glu": ("A", "29"), "glu_var": "ASH",
        "max_t0_d_nz_cg_A": 4.5,
    },
}

out = {}
for name, spec in specs.items():
    res = run_system(
        name, out_dir, pdb_cache, [], params_dir,
        replicate=1, dry_test=True, dry_steps=200, dt_fs=2.0,
        platform_name="CPU", cpu_threads=16, spec_override=spec,
        box_shape="dodecahedron",
    )
    final_pdb = out_dir / f"{name}_dry" / f"{name}_dry_final.pdb"
    m = Bio.PDB.PDBParser(QUIET=True).get_structure("fin", str(final_pdb))[0]
    d_nz_cg_fin = float(np.linalg.norm(m["B"][5]["NZ"].get_coord() - m["A"][88]["CG"].get_coord()))
    out[name] = {
        "ti_mode_status": res.get("ti_mode_status"),
        "d_nz_cg_final_A": round(d_nz_cg_fin, 4),
        "mean_pe_kj_mol": res.get("mean_pe_kj_mol"),
        "mean_p_glu_near_leave_3p5": res.get("mean_p_glu_near_leave_3p5"),
        "mean_waters_4A_nz": res.get("mean_waters_4A_nz"),
    }
print("JSON_RESULT:" + json.dumps(out))
""" % (str(R2_CAL_DIR), str(R2_CAL_DIR), str(DEFAULT_T5R8_HOLO_CIF))

    res = _run_json_subprocess([MTGASE_PREP_PY, "-c", helper, str(s24_dir)], {})
    for name, info in res.items():
        print(f"[S2.4v2 RAW] {name}:", json.dumps(info), flush=True)
        assert info["ti_mode_status"] == "TI_COVALENT"
        assert 1.45 <= info["d_nz_cg_final_A"] <= 1.60
        assert math.isfinite(info["mean_pe_kj_mol"]) and info["mean_pe_kj_mol"] < 0.0
        assert info["mean_p_glu_near_leave_3p5"] is not None

    # Verify both pipeline scripts refuse work GPU 0 execution
    for sh in ("run_sprint1_gpu_pipeline.sh", "run_sprint2_gpu_pipeline.sh"):
        env_gpu = dict(os.environ)
        env_gpu["CUDA_VISIBLE_DEVICES"] = "0"
        p = subprocess.run(["bash", str(SCRIPT_DIR / sh), "--dry-run", "--gpu-device", "0"], env=env_gpu, capture_output=True, text=True)
        assert p.returncode == 2 and "WORK_GPU_LANE_GUARD" in p.stderr, (sh, p.returncode, p.stderr)
        print(f"[S2.4v2 LANE GUARD] {sh} --dry-run --gpu-device 0 on work -> REJECTED (rc=2)")

    print("[S2.4v2 PASS] 0-Cys OpenMM TI_ASN & TI_ASP_4H + work GPU lane guard verified.")


def main() -> int:
    DRY_TMP.mkdir(parents=True, exist_ok=True)
    run_s2_1v2()
    run_s2_2v2()
    run_s2_3v2()
    run_s2_4v2()
    print("\nALL S2.1v2 - S2.4v2 DRY TESTS PASSED.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
