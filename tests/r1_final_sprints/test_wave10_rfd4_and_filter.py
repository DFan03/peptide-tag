from __future__ import annotations

import json
from pathlib import Path
import sys

import numpy as np
import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from filter_wave10_buried import (  # noqa: E402
    DEFAULT_REF_CIFS,
    approx_tm_score,
    cluster_and_filter_novel,
    export_standardized_prep_pdb,
)
from run_wave10_rfd4 import (  # noqa: E402
    HP16_FALLBACK_LENGTHS,
    build_prod_specs,
    select_best_arm,
)


def _helix_ca(n: int = 90, shift: float = 0.0) -> np.ndarray:
    t = np.arange(n, dtype=float)
    return np.column_stack([2.3 * np.cos(t * 1.745), 2.3 * np.sin(t * 1.745), 1.5 * t + shift])


def _sheet_ca(n: int = 90) -> np.ndarray:
    t = np.arange(n, dtype=float)
    return np.column_stack([t * 3.4, ((t % 8) - 4.0) * 1.8, np.sin(t * 0.4) * 5.0])


def test_select_best_arm_prefers_buried_sanity_then_tiebreak() -> None:
    stats = {
        "arm0_uncond": {"n_buried_sanity": 2, "n_sanity": 10},
        "arm1_ras": {"n_buried_sanity": 5, "n_sanity": 8},
        "arm2_ras_hphob": {"n_buried_sanity": 5, "n_sanity": 7},
    }
    assert select_best_arm(stats) == "arm1_ras"

    tie_stats = {
        "arm0_uncond": {"n_buried_sanity": 3, "n_sanity": 9},
        "arm1_ras": {"n_buried_sanity": 3, "n_sanity": 9},
        "arm2_ras_hphob": {"n_buried_sanity": 3, "n_sanity": 9},
    }
    assert select_best_arm(tie_stats) == "arm1_ras"


def test_build_prod_specs_hp16_fallback_reallocates_to_linear14(tmp_path: Path) -> None:
    lin = tmp_path / "lin.cif"
    hp = tmp_path / "hp.cif"
    lin.write_text("data_lin\n", encoding="utf-8")
    hp.write_text("data_hp\n", encoding="utf-8")

    specs = build_prod_specs(
        w10_dir=tmp_path,
        motif_linear_cif=lin,
        motif_hp16_cif=hp,
        gpus=[0, 1, 2, 3, 4],
        selected_arms={"linear14": "arm1_ras", "hp16": "arm0_uncond"},
        hp16_enabled=False,
        n_rep_per_len=125,
        batch_size=8,
        prepare_only=True,
    )
    assert len(specs) == 20
    assert sum(s["n_rep"] for s in specs) == 2500
    assert all(s["mode_tag"] == "linear14" for s in specs)
    slot3_lens = [s["L_c"] for s in specs if s["slot"] == 3]
    slot4_lens = [s["L_c"] for s in specs if s["slot"] == 4]
    assert slot3_lens == HP16_FALLBACK_LENGTHS[3]
    assert slot4_lens == HP16_FALLBACK_LENGTHS[4]


def test_cluster_and_filter_novel_gates_and_hp16_relaxation() -> None:
    ref_helix = _helix_ca(90)
    novel_sheet = _sheet_ca(90)
    assert approx_tm_score(ref_helix, ref_helix) > 0.8
    assert approx_tm_score(novel_sheet, ref_helix) < 0.55

    records = [
        # Rejected by ok_geom=False
        {"cif": "bad_geom.cif", "ok_geom": False, "pre_mean_rasa": 0.01, "k_rasa": 0.01, "ca_min8": 20, "tip_rmsd": 0.3, "mode_tag": "linear14", "cat_ca": novel_sheet.tolist()},
        # Rejected by ca_min8 < 12
        {"cif": "low_ca.cif", "ok_geom": True, "pre_mean_rasa": 0.02, "k_rasa": 0.01, "ca_min8": 11, "tip_rmsd": 0.3, "mode_tag": "linear14", "cat_ca": novel_sheet.tolist()},
        # Rejected by ref TM >= 0.55
        {"cif": "known_fold.cif", "ok_geom": True, "pre_mean_rasa": 0.01, "k_rasa": 0.01, "ca_min8": 18, "tip_rmsd": 0.3, "mode_tag": "linear14", "cat_ca": ref_helix.tolist()},
        # Novel linear14 winner
        {"cif": "win_lin.cif", "ok_geom": True, "pre_mean_rasa": 0.03, "k_rasa": 0.02, "ca_min8": 16, "tip_rmsd": 0.4, "mode_tag": "linear14", "cat_ca": novel_sheet.tolist()},
        # Duplicate fold in same cluster (higher rASA -> should be clustered out)
        {"cif": "dup_lin.cif", "ok_geom": True, "pre_mean_rasa": 0.06, "k_rasa": 0.03, "ca_min8": 15, "tip_rmsd": 0.4, "mode_tag": "linear14", "cat_ca": novel_sheet.tolist()},
        # hp16 with k_rasa=0.055 (< 0.06 fallback when <20 hp16 pass)
        {"cif": "hp16_relax.cif", "ok_geom": True, "pre_mean_rasa": 0.04, "k_rasa": 0.055, "ca_min8": 14, "tip_rmsd": 0.4, "mode_tag": "hp16", "cat_ca": (novel_sheet * 1.15).tolist()},
    ]
    clusters, stats = cluster_and_filter_novel(records, [("ref_helix", ref_helix)], max_clusters=160, skip_tm_filter=False, cluster_tm=0.70)
    kept_cifs = {Path(c["cif"]).name for c in clusters}
    assert stats["geom_pass"] == 5
    assert "win_lin.cif" in kept_cifs
    assert "dup_lin.cif" not in kept_cifs
    assert "known_fold.cif" not in kept_cifs
    assert "hp16_relax.cif" in kept_cifs

    clusters_keep, _ = cluster_and_filter_novel(records, [("ref_helix", ref_helix)], max_clusters=160, skip_tm_filter=True)
    kept_keep = {Path(c["cif"]).name for c in clusters_keep}
    assert "known_fold.cif" in kept_keep
    assert "win_lin.cif" in kept_keep
    assert "dup_lin.cif" not in kept_keep


def test_default_ref_cifs_count_and_export_standardized_prep_pdb(tmp_path: Path) -> None:
    import gemmi

    assert len(DEFAULT_REF_CIFS) == 11
    st = gemmi.Structure()
    m = gemmi.Model("1")
    for ch_id, n_res in (("A", 14), ("B", 50)):
        ch = gemmi.Chain(ch_id)
        for i in range(1, n_res + 1):
            r = gemmi.Residue()
            r.name = "ALA"
            r.seqid = gemmi.SeqId(i, " ")
            a = gemmi.Atom()
            a.name = "CA"
            a.element = gemmi.Element("C")
            a.pos = gemmi.Position(float(i), 0.0, 0.0)
            r.add_atom(a)
            ch.add_residue(r)
        m.add_chain(ch)
    st.add_model(m)
    in_cif = tmp_path / "raw_gen.cif"
    st.make_mmcif_document().write_file(str(in_cif))

    out_pdb = export_standardized_prep_pdb(in_cif, tmp_path / "prep" / "raw_gen_prep.pdb", tag_len=14)
    assert out_pdb.exists()
    out_m = gemmi.read_structure(str(out_pdb))[0]
    assert len(out_m["A"]) == 50
    assert len(out_m["B"]) == 14


def test_rfd4_triad_burial_metric_interface_and_npz(tmp_path: Path) -> None:
    from rfd4_triad_burial_metric import PeptideTagTriadBurialMetric, _exit_cone_deg, _load_ref_cas_from_npz

    npz_p = tmp_path / "refs.npz"
    np.savez(str(npz_p), ref_0=_helix_ca(80))
    loaded = _load_ref_cas_from_npz(npz_p)
    assert len(loaded) == 1 and loaded[0].shape == (80, 3)

    m = PeptideTagTriadBurialMetric(ref_npz=str(npz_p), ref_linear_cif="/nonexistent.cif", ref_hp16_cif="/nonexistent.cif")
    assert m.kwargs_to_compute_args == {"atom_array_or_stack": ("predicted_atom_array",)}
    # Unobstructed outward terminus has 180 deg cone
    cat_heavy = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]])
    deg = _exit_cone_deg(cat_heavy, np.array([10.0, 0.0, 0.0]), np.array([0.0, 0.0, 0.0]))
    assert deg == 180.0


