#!/usr/bin/env python3
"""
Wave-8 Rescue & Interface Packing-Polish CPU Funnel (#607/#608):
  Target: w8_L104_310x_48_s5 (104+14 aa, Lys A53, Asp B8, Glu A34, Y66)
  1. 4 zero-cavity Y66 knockouts: Y66F, Y66L, Y66I, Y66V (NO ->A)
     -> Rosetta IA + PROPKA3.
  2. 2 top Y66F-fixed, core-frozen, interface-only (<=6.0 A to partner)
     SolubleMPNN (5.5/6.8 A CHDEKRSNTQYW spectator ban) packing polishes
     targeting packstat >= 0.675, sc_value >= 0.755 -> Rosetta IA + PROPKA3.
  3. Assemble 24 3-seed AF3 JSONs (holo, apo1x, apo2x, sel_tag_scr_v2) + validate.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint1_denovo import thread_pdb_from_cif  # noqa: E402
from build_sprint3_diversity import (  # noqa: E402
    SOLUBLEMPNN_CKPT_DEFAULT,
    _write_af3_json,
    check_sequence_hygiene,
    detect_ligandmpnn_run,
    detect_mpnn_python,
)
from build_wave7_af3_manifest import (  # noqa: E402
    AF3_PYTHON,
    _parse_mpnn_seqs,
    _virtual_cb,
    make_same_comp_scramble,
    run_rosetta_single_relax_ia,
)
from score_sprint1_stage1 import evaluate_af3_dir_metrics  # noqa: E402
from score_v21_pipeline import run_propka_v21  # noqa: E402
from sprint2_utils import compute_fto_identities, compute_net_charge  # noqa: E402

W8_MANIFEST = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/wave8_stage1a_manifest.json")
W8_AF3_OUT = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out")
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/w8_rescue_af3_2026-12-17")


def build_omit_per_residue_json_yw(pdb_p: Path, idx_k: int, idx_e: int, out_json: Path) -> None:
    """Ban CHDEKRSNTQYW when d_all_heavy < 5.5 A OR (d_CB < 6.8 A AND cos(CA->CB, CA->KE) >= 0.50)."""
    st = gemmi.read_structure(str(pdb_p))[0]
    cat_ch = st["A"]
    tag_ch = st["B"]
    res_k = cat_ch[idx_k - 1]
    res_e = cat_ch[idx_e - 1]
    ke_pts = np.array([
        [a.pos.x, a.pos.y, a.pos.z]
        for r, anames in ((res_k, ("CG", "CD", "CE", "NZ")), (res_e, ("CG", "CD", "OE1", "OE2")))
        for an in anames if an in r
        for a in [r[an][0]]
    ])
    omit_map: dict[str, str] = {}
    for ch_id, ch, skip_set in (("A", cat_ch, {idx_k, idx_e}), ("B", tag_ch, {8})):
        for i, r in enumerate(ch, 1):
            if i in skip_set:
                continue
            pts = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r])
            d_all = float(np.min(np.linalg.norm(pts[:, None, :] - ke_pts[None, :, :], axis=-1)))
            ban = d_all < 5.5
            if not ban and "CA" in r:
                ca = np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
                cb = _virtual_cb(r)
                if cb is not None:
                    dists_cb = np.linalg.norm(ke_pts - cb[None, :], axis=-1)
                    j_min = int(np.argmin(dists_cb))
                    if float(dists_cb[j_min]) < 6.8:
                        v_cb = cb - ca
                        v_ke = ke_pts[j_min] - ca
                        cos_ang = float(np.dot(v_cb, v_ke) / ((np.linalg.norm(v_cb) * np.linalg.norm(v_ke)) + 1e-12))
                        if cos_ang >= 0.50:
                            ban = True
            if ban:
                omit_map[f"{ch_id}{i}"] = "CHDEKRSNTQYW"
    out_json.write_text(json.dumps(omit_map) + "\n")


def compute_fixed_non_interface_residues(
    pdb_p: Path,
    always_fixed: set[str],
    iface_cutoff_A: float = 6.0,
) -> list[str]:
    """Return sorted list of chain-resnum IDs to freeze (everything NOT at the A-B interface, plus always_fixed)."""
    st = gemmi.read_structure(str(pdb_p))[0]
    pts_a = [np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r]) for r in st["A"]]
    pts_b = [np.array([[a.pos.x, a.pos.y, a.pos.z] for a in r]) for r in st["B"]]
    fixed: set[str] = set(always_fixed)
    for i, pa in enumerate(pts_a, 1):
        d_min = min(float(np.min(np.linalg.norm(pa[:, None, :] - pb[None, :, :], axis=-1))) for pb in pts_b)
        if d_min > iface_cutoff_A:
            fixed.add(f"A{i}")
    for j, pb in enumerate(pts_b, 1):
        d_min = min(float(np.min(np.linalg.norm(pb[:, None, :] - pa[None, :, :], axis=-1))) for pa in pts_a)
        if d_min > iface_cutoff_A:
            fixed.add(f"B{j}")
    return sorted(fixed, key=lambda x: (x[0], int(x[1:])))


def _score_and_filter_variant(
    uid: str,
    base_cif: Path,
    cseq: str,
    tseq: str,
    idx_k: int,
    idx_e: int,
    work_dir: Path,
    min_dG: float = -65.0,
) -> dict[str, Any] | None:
    qc = compute_net_charge(cseq)
    qt = compute_net_charge(tseq)
    if not (qc * qt < 0.0):
        return None
    try:
        check_sequence_hygiene(cseq, uid, is_tag=False)
        hyg_t = check_sequence_hygiene(tseq, f"{uid}_tag", is_tag=True)
        if hyg_t["fto_global"] >= 0.35:
            return None
        fto_c, _ = compute_fto_identities(cseq, tseq)
        if fto_c >= 0.30:
            return None
    except AssertionError:
        return None

    thr_pdb = work_dir / f"{uid}_threaded.pdb"
    if not thr_pdb.exists():
        thread_pdb_from_cif(base_cif, thr_pdb, {"A": cseq, "B": tseq})
    ia = run_rosetta_single_relax_ia(thr_pdb, work_dir, uid)
    if not ia or ia["dG_separated"] > min_dG:
        return None
    pk = run_propka_v21(
        Path(ia["relaxed_pdb"]),
        lys_ref=("A", idx_k),
        asx_ref=("B", 8),
        acid_ref=("A", idx_e),
        chem="Lys-Asp",
        tmp_dir=work_dir,
        uid=uid,
    )
    return {
        "catcher_id": uid,
        "L_c": len(cseq),
        "L_T": len(tseq),
        "chemistry": "Lys-Asp",
        "lys": ["A", idx_k],
        "asx": ["B", 8],
        "glu": ["A", idx_e],
        "cseq": cseq,
        "tseq": tseq,
        "qC": round(qc, 2),
        "qT": round(qt, 2),
        "relaxed_pdb": ia["relaxed_pdb"],
        **{k: v for k, v in ia.items() if k != "relaxed_pdb"},
        **pk,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--top-pol", type=int, default=2)
    args = ap.parse_args()

    out_root = args.out_root
    work_dir = out_root / "work"
    af3_dir = out_root / "assembled_jsons"
    work_dir.mkdir(parents=True, exist_ok=True)
    af3_dir.mkdir(parents=True, exist_ok=True)

    rows = {r["catcher_id"]: r for r in json.loads(W8_MANIFEST.read_text())}
    w8_row = next(v for k, v in rows.items() if "L104_310x_48_s5" in k)
    w8_cid = w8_row["catcher_id"]
    w8_cif = Path(evaluate_af3_dir_metrics(W8_AF3_OUT / f"{w8_cid}__holo")["best_cif"])
    c_wt = w8_row["cseq"]
    t_wt = w8_row["tseq"]
    idx_k = int(w8_row["lys"][1])
    idx_e = int(w8_row["glu"][1])
    assert c_wt[65] == "Y", f"Expected Y at 1-idx 66 (0-idx 65), got {c_wt[65]}"

    # 1. 4 zero-cavity Y66 knockouts: Y66F, Y66L, Y66I, Y66V (NO ->A)
    y66_muts = [
        ("w8_L104_48_s5_Y66F", {65: "F"}),
        ("w8_L104_48_s5_Y66L", {65: "L"}),
        ("w8_L104_48_s5_Y66I", {65: "I"}),
        ("w8_L104_48_s5_Y66V", {65: "V"}),
    ]
    y66_scored: list[dict[str, Any]] = []
    for uid, mdict in y66_muts:
        chars = list(c_wt)
        for idx0, aa in mdict.items():
            chars[idx0] = aa
        res = _score_and_filter_variant(
            uid, w8_cif, "".join(chars), t_wt, idx_k, idx_e, work_dir / "y66",
        )
        if res is not None:
            y66_scored.append(res)
            print(
                f"[Y66] {uid}: dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, "
                f"sc={res['sc_value']:.3f}, pk_acid={res['pka_acid']:.2f}, pk_ok={res['propka_v21_pass']}",
                flush=True,
            )

    y66f_res = next(r for r in y66_scored if r["catcher_id"] == "w8_L104_48_s5_Y66F")
    y66f_pdb = Path(y66f_res["relaxed_pdb"])

    # 2. Y66F-fixed, core-frozen, interface-only SolubleMPNN packing polish (5.5/6.8 A CHDEKRSNTQYW)
    pol_dir = work_dir / "pol"
    pol_dir.mkdir(parents=True, exist_ok=True)
    omit_json = pol_dir / "omit_per_res_yw.json"
    build_omit_per_residue_json_yw(y66f_pdb, idx_k, idx_e, omit_json)
    fixed_res = compute_fixed_non_interface_residues(y66f_pdb, {f"A{idx_k}", f"A{idx_e}", "A66", "B8"}, iface_cutoff_A=6.0)
    print(f"[POL] Fixed {len(fixed_res)}/118 residues; designing {118 - len(fixed_res)} interface residues", flush=True)

    mpnn_out = pol_dir / "sol_mpnn"
    if not list((mpnn_out / "seqs").glob("*.fa")):
        mpnn_out.mkdir(parents=True, exist_ok=True)
        mpnn_env = dict(os.environ)
        mpnn_env["CUDA_VISIBLE_DEVICES"] = ""
        mpnn_env["OMP_NUM_THREADS"] = "1"
        mpnn_env["MKL_NUM_THREADS"] = "1"
        mpnn_env["OPENBLAS_NUM_THREADS"] = "1"
        mpnn_env["TORCH_NUM_THREADS"] = "1"
        cmd = [
            detect_mpnn_python(),
            detect_ligandmpnn_run(),
            "--model_type", "soluble_mpnn",
            "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
            "--pdb_path", str(y66f_pdb),
            "--out_folder", str(mpnn_out),
            "--fixed_residues", " ".join(fixed_res),
            "--omit_AA", "C",
            "--omit_AA_per_residue", str(omit_json),
            "--temperature", "0.10",
            "--batch_size", "16",
            "--number_of_batches", "2",
            "--seed", "8802",
        ]
        subprocess.run(cmd, env=mpnn_env, check=True, capture_output=True, text=True)

    seq_cands = _parse_mpnn_seqs(mpnn_out / "seqs", y66f_pdb.stem)
    seq_cands.sort(key=lambda x: (x[0], x[1]), reverse=True)
    pol_scored: list[dict[str, Any]] = []
    seen_seqs: set[tuple[str, str]] = {(y66f_res["cseq"], y66f_res["tseq"])}
    for s_idx, (_, conf, cseq, tseq, _, _) in enumerate(seq_cands, 1):
        if (cseq, tseq) in seen_seqs:
            continue
        seen_seqs.add((cseq, tseq))
        uid = f"w8_L104_48_s5_Y66F_pol_s{s_idx}"
        res = _score_and_filter_variant(
            uid, w8_cif, cseq, tseq, idx_k, idx_e, pol_dir,
        )
        if res is not None:
            pol_scored.append(res)
            print(
                f"[POL] {uid}: dG={res['dG_separated']:.1f}, pack={res['packstat']:.3f}, "
                f"sc={res['sc_value']:.3f}, pk_acid={res['pka_acid']:.2f}, pk_ok={res['propka_v21_pass']}",
                flush=True,
            )

    pol_scored.sort(
        key=lambda x: (
            0 if (x.get("propka_v21_pass") and x["packstat"] >= 0.675 and x["sc_value"] >= 0.755) else 1,
            0 if x.get("propka_v21_pass") else 1,
            -(x["packstat"] + x["sc_value"]),
            x["dG_separated"],
        )
    )
    pol_top = pol_scored[: args.top_pol]

    # 3. Assemble 24 3-seed AF3 JSONs (holo, apo1x, apo2x, sel_tag_scr_v2) + validate Input.from_json
    survivors = y66_scored + pol_top
    seeds = (101, 202, 303)
    af3_jobs: list[dict[str, Any]] = []
    written_jsons: list[Path] = []
    for s in survivors:
        cid = s["catcher_id"]
        cseq = s["cseq"]
        tseq = s["tseq"]
        scr = make_same_comp_scramble(tseq, cat_pos_1idx=8, seed=42)
        for em, chs in (
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
            ("sel_tag_scr_v2", [("A", cseq), ("B", scr)]),
        ):
            jid = f"{cid}__{em}"
            jp = af3_dir / f"{jid}.json"
            _write_af3_json(jp, jid, chs, seeds)
            written_jsons.append(jp)
            af3_jobs.append({k: v for k, v in s.items() if k != "relaxed_pdb"} | {"job_id": jid, "eval_mode": em, "json_path": str(jp)})

    if written_jsons:
        val_code = (
            "from pathlib import Path; import sys; "
            "from alphafold3.common import folding_input; "
            "[folding_input.Input.from_json(Path(p).read_text()) for p in sys.argv[1:]]; "
            "print(f'[Validate] {len(sys.argv)-1}/{len(sys.argv)-1} Input.from_json PASSED')"
        )
        val_env = {**os.environ, "CUDA_VISIBLE_DEVICES": "", "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
        subprocess.run([AF3_PYTHON, "-c", val_code, *[str(p) for p in written_jsons]], env=val_env, check=True)

    man_p = out_root / "w8_rescue_af3_manifest.json"
    man_p.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    print(f"[W8 Rescue] DONE: {len(y66_scored)} Y66 + {len(pol_top)} pol ({len(af3_jobs)} AF3 JSONs) -> {man_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
