#!/usr/bin/env python3
"""Unit tests for Master Fix Plan v3.1 Tier A1 (Boltz-2 C4) and Tier A4 (MD runners)."""
from __future__ import annotations

import json
import sys
import types
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
for p in (
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "option1"),
):
    if p not in sys.path:
        sys.path.insert(0, p)


def test_a1_boltz2_c4_per_chain_msa_cognate_and_cargo_parse(tmp_path: Path) -> None:
    sys.modules.setdefault("gemmi", types.SimpleNamespace())
    import run_boltz2_c4 as c4

    assert len(c4.WT_SFGFP_238) == 238
    assert c4.WT_SFGFP_238.startswith("MRKGEELFT")
    assert "ARYPDHMKQ" in c4.WT_SFGFP_238

    targets = [
        {
            "catcher_id": "bb08_res3",
            "cseq": "A" * 106,
            "tseq": "D" * 14,
            "scr_seq": "E" * 14,
            "zero_msa": True,
            "asx_pos": 8,
            "af3_holo_cif": None,
        },
        {
            "catcher_id": "ctl_spy003",
            "cseq": "M" * 113,
            "tseq": c4.SPYTAG003,
            "scr_seq": "S" * 16,
            "zero_msa": False,
            "asx_pos": 10,
            "af3_holo_cif": None,
        },
    ]
    stale_yaml = tmp_path / "yamls" / "zero_msa" / "stale_cargo_sfgfp_n.yaml"
    stale_yaml.parent.mkdir(parents=True, exist_ok=True)
    stale_yaml.write_text("stale: true\n")
    jobs, dir_map = c4.build_target_jobs(targets, tmp_path / "yamls")
    assert not stale_yaml.exists()
    assert len(jobs) == 16

    cargo_n = next(j for j in jobs if j["job_id"] == "bb08_res3__cargo_sfgfp_n")
    assert cargo_n["batch_name"] == "msa"
    yaml_txt = Path(cargo_n["yaml_path"]).read_text()
    assert yaml_txt.count("msa: empty") == 1
    assert f"{'D'*14}GSG{c4.WT_SFGFP_238}" in yaml_txt
    assert "GGGSGGGS" not in yaml_txt

    cog_decoy = next(j for j in jobs if j["job_id"] == "ctl_spy003__decoy_spy003")
    assert cog_decoy["is_cognate_control"] is True

    # Synthetic PAE + confidence parse for cargo_sfgfp_n
    pred_root = tmp_path / "preds"
    out_sub = pred_root / "seed_101" / "boltz_results_msa" / "predictions" / "bb08_res3__cargo_sfgfp_n"
    out_sub.mkdir(parents=True)
    (out_sub / "confidence_bb08_res3__cargo_sfgfp_n_model_0.json").write_text(
        json.dumps({"iptm": 0.75, "ptm": 0.85, "complex_plddt": 0.90})
    )
    n_tot = cargo_n["chain_lens"][0] + cargo_n["chain_lens"][1]
    pae = np.full((n_tot, n_tot), 20.0, dtype=np.float32)
    # Strong interface between Catcher (0..106) and Tag slice (106..120), weak/high PAE to sfGFP (123..361)
    pae[:106, 106:120] = 1.5
    pae[106:120, :106] = 1.5
    np.savez(out_sub / "pae_bb08_res3__cargo_sfgfp_n_model_0.npz", pae=pae)

    res = c4.parse_boltz_outputs(pred_root, cargo_n, seeds=(101,))
    assert res["tag_ipSAE"] is not None and res["tag_ipSAE"] > 0.25
    assert res["nontag_ipSAE"] is not None and res["nontag_ipSAE"] <= 0.05
    assert res["nontag_ipSAE_pass"] is True


def test_a4_source_invariants() -> None:
    apo_src = (REPO_ROOT / "scripts" / "option1" / "run_apo_bidir_md.py").read_text()
    assert "run_cloud_md_r2" not in apo_src
    assert "_fast_step(sim, chunk)" in apo_src
    assert "integrator.step(chunk)" not in apo_src
    assert "compute_min_periodic_image_dist_nm" in apo_src
    assert "min_img_gate_pass" in apo_src

    ti_src = (REPO_ROOT / "scripts" / "r2_calibration" / "build_ti_openmm.py").read_text()
    precond_idx = ti_src.index("def precondition_ti_geometry(")
    precond_tail = ti_src[precond_idx:]
    assert 'variant == "TI_ASN"' not in precond_tail
    assert 'is_asn = "ASN" in variant' in precond_tail
    assert 'base_var = "TI_ASN" if "ASN" in variant else "TI_ASP"' in precond_tail

    r2_src = (REPO_ROOT / "scripts" / "r2_calibration" / "run_cloud_md_r2.py").read_text()
    assert 'all(k in glu for k in ("CG", "OD1", "OD2", "HD2"))' in r2_src
    assert "hmr_mass = 4.0 * unit.amu" not in r2_src

    bb_src = (REPO_ROOT / "scripts" / "r1_final_sprints" / "run_bb08_stage3_cloud.py").read_text()
    assert 'ap.add_argument("--dt-fs", type=float, default=1.0)' in bb_src
