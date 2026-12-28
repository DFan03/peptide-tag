import sys
import types
from pathlib import Path

import numpy as np


def _install_openmm_mocks(monkeypatch):
    openmm_mod = types.ModuleType("openmm")
    app_mod = types.ModuleType("openmm.app")
    unit_mod = types.ModuleType("openmm.unit")
    unit_mod.angstrom = 1.0
    unit_mod.nanometer = 10.0
    unit_mod.dalton = 1.0
    unit_mod.amu = 1.0
    unit_mod.kelvin = 1.0
    unit_mod.bar = 1.0
    unit_mod.picosecond = 1.0
    unit_mod.femtoseconds = 1.0
    unit_mod.molar = 1.0
    unit_mod.kilojoules_per_mole = 1.0
    unit_mod.elementary_charge = 1.0
    openmm_mod.app = app_mod
    openmm_mod.unit = unit_mod
    pdbfixer_mod = types.ModuleType("pdbfixer")
    pdbfixer_mod.PDBFixer = object
    monkeypatch.setitem(sys.modules, "openmm", openmm_mod)
    monkeypatch.setitem(sys.modules, "openmm.app", app_mod)
    monkeypatch.setitem(sys.modules, "openmm.unit", unit_mod)
    monkeypatch.setitem(sys.modules, "pdbfixer", pdbfixer_mod)

    r2_dir = str(Path(__file__).resolve().parents[1] / "scripts" / "r2_calibration")
    if r2_dir not in sys.path:
        sys.path.insert(0, r2_dir)


def test_catalog_and_free_tag_variants(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    assert rcm.SYSTEM_CATALOG["t5_r8_A0A016QLI0_478_ti"]["variant"] == "TI_ASN"
    assert rcm.SYSTEM_CATALOG["t5_r8_A0A016QLI0_478_ti"]["glu"] == ("A", "29")
    assert rcm.SYSTEM_CATALOG["t5_r8_A0A016QLI0_478_ti"]["glu_var"] == "ASH"
    assert rcm.SYSTEM_CATALOG["t5_r3_A0A0G3GTT5_ti"]["variant"] == "TI_ASN"
    assert rcm.SYSTEM_CATALOG["t5_r3_A0A0G3GTT5_ti"]["glu_var"] == "GLH"
    assert rcm.SYSTEM_CATALOG["free_tag_h2_ip_eg_v2"]["mode"] == "b1_free_tag"

    class FakeTop:
        def getNumResidues(self):
            return 16

    assert rcm.build_variants_list(FakeTop(), rcm.SYSTEM_CATALOG["free_tag_h2_ip_eg_v2"]) == [None] * 16


def test_free_tag_metrics_geometry(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    # Synthetic 16-res hairpin with antiparallel pairs (1-16, 3-14, 5-12, 7-10)
    coords = []
    res_atoms = []
    idx = 0
    for i in range(16):
        strand_y = 0.0 if i < 8 else 4.6
        x = (i * 3.5) if i < 8 else ((15 - i) * 3.5)
        n_pt = np.array([x, strand_y + (0.0 if i < 8 else -1.8), 0.0])
        ca_pt = np.array([x + 1.0, strand_y, 0.0])
        c_pt = np.array([x + 2.0, strand_y, 0.0])
        o_pt = np.array([x + 2.0, strand_y + (1.2 if i < 8 else -1.2), 0.0])
        h_pt = n_pt + np.array([0.0, 1.0 if i < 8 else -1.0, 0.0])
        d = {}
        for nm, pt in [("N", n_pt), ("CA", ca_pt), ("C", c_pt), ("O", o_pt), ("H", h_pt)]:
            d[nm] = idx
            coords.append(pt)
            idx += 1
        res_atoms.append(d)
    pos_A = np.asarray(coords, dtype=float)
    bb4_idx = np.array([r[a] for r in res_atoms for a in ("N", "CA", "C", "O")], dtype=int)
    m = rcm.compute_free_tag_metrics(pos_A, res_atoms, bb4_idx, pos_A[bb4_idx], [(1, 16), (3, 14), (5, 12), (7, 10)])
    assert m["tmpl_bb_rmsd_A"] < 1e-6
    assert m["d_nc_A"] > 0.0
    assert 0.0 <= m["dssp_e_frac"] <= 1.0
    assert m["core_pairs_intact"] >= 0.0


def test_bb04_catalog_and_holo_retention_metrics(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    assert rcm.SYSTEM_CATALOG["bb04_pretriad_apo"]["mode"] == "b1_apo"
    assert rcm.SYSTEM_CATALOG["bb04_pretriad_holo"]["mode"] == "b1_holo"
    assert rcm.SYSTEM_CATALOG["bb04_t2_s02_apo"]["lys"] == ("A", "6")
    assert rcm.SYSTEM_CATALOG["bb04_t2_s02_mc_4h"]["asx"] == ("B", "13")
    assert rcm.SYSTEM_CATALOG["bb04_t2_s02_mc_4h"]["glu"] == ("A", "80")
    assert rcm.SYSTEM_CATALOG["bb04_t2_s02_mc_4h"]["glu_var"] == "GLH"

    class FakeTop:
        def getNumResidues(self):
            return 118

    assert rcm.build_variants_list(FakeTop(), rcm.SYSTEM_CATALOG["bb04_pretriad_holo"]) == [None] * 118

    pos_A = np.array([
        [0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [1.0, 1.0, 0.0],
        [3.0, 0.0, 0.0], [4.0, 0.0, 0.0], [4.0, 1.0, 0.0],
    ], dtype=float)
    a_idx = np.array([0, 1, 2], dtype=int)
    b_idx = np.array([3, 4, 5], dtype=int)
    # Shift Chain B by +50 A along x (box = 50 A) -> PBC unwrap should recover exact 0 RMSD
    pos_pbc = pos_A.copy()
    pos_pbc[b_idx] += np.array([50.0, 0.0, 0.0])
    m = rcm.compute_holo_retention_metrics(
        pos_pbc, np.array([5.0, 5.0, 5.0]),
        a_idx, b_idx, pos_A[a_idx], pos_A[b_idx], a_idx, b_idx,
    )
    assert m["catcher_core_rmsd_A"] < 1e-6
    assert m["tag_aligned_rmsd_A"] < 1e-6
    assert m["n_inter_heavy_contacts_4p5A"] == 3.0


def test_w5c_superstar_catalog_entries(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    expected = {
        "mpnn3": "w5c_arm2B_s1_mpnn3_E86_Q91_T2",
        "res1": "w5c_arm2B_s1_res1_T86_E91_T2",
        "res3": "w5c_arm2B_s1_res3_E86_Q91_T2",
    }
    for short, stem in expected.items():
        mc = rcm.SYSTEM_CATALOG[f"w5c_{short}_mc_4h"]
        ti = rcm.SYSTEM_CATALOG[f"w5c_{short}_ti_4h"]
        apo = rcm.SYSTEM_CATALOG[f"w5c_{short}_apo"]
        assert mc["variant"] == "MC_ASP_4H"
        assert ti["variant"] == "TI_ASP_4H"
        assert apo["variant"] == "APO"
        for spec in (mc, ti):
            assert spec["lys"] == ("A", "95")
            assert spec["asx"] == ("B", "13")
            assert spec["glu"] == ("A", "87")
            assert spec["glu_var"] == "GLH"
            assert spec["source"].endswith(f"wave5c_superstar_inputs/{stem}__holo_model.cif")
        assert apo["lys"] == ("A", "95")
        assert apo["asx"] is None
        assert apo["glu"] == ("A", "87")
        assert apo["glu_var"] is None
        assert apo["source"].endswith(f"wave5c_superstar_inputs/{stem}__apo1x_model.cif")


def test_min_img_gates_by_box_shape(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    assert rcm.get_min_img_gates_nm("cube") == (1.5, 1.3)
    assert rcm.get_min_img_gates_nm("dodecahedron") == (2.0, 1.8)


def test_none_metric_serialization_and_summary_aggregation(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    cols = [
        "step", "time_ps", "pe_kj_mol", "temp_K", "density_g_cm3",
        "d_nz_cg_A", "p_apo_bridging_water", "waters_4A_nz", "burgi_dunitz_deg",
    ]
    row = rcm._format_metrics_row(
        10,
        0.02,
        -12345.678,
        309.95,
        1.00234,
        cols,
        {
            "d_nz_cg_A": 3.4912,
            "p_apo_bridging_water": None,
            "waters_4A_nz": 0,
            "burgi_dunitz_deg": float("nan"),
        },
    )
    assert row == "10\t0.02\t-12345.68\t309.95\t1.0023\t3.491\tnan\t0.000\tnan\n"
    assert rcm._fmt_metric_val(None) == "nan"
    assert rcm._fmt_metric_val(float("nan")) == "nan"
    assert rcm._fmt_metric_val(1.23456) == "1.235"

    # Summary aggregation ignores None / NaN / Inf and returns None when empty
    assert rcm._safe_agg([None, 2.0, float("nan"), 4.0], np.mean, 3) == 3.0
    assert rcm._safe_agg([None, 1.0, float("inf"), 5.0], np.median, 3) == 3.0
    assert rcm._safe_agg([None, float("nan"), None], np.mean, 3) is None
    assert rcm._safe_agg([], np.mean, 3) is None

    arr = rcm._to_float_array([1.5, None, float("nan"), 3.0])
    assert arr.dtype == float
    assert np.isfinite(arr).tolist() == [True, False, False, True]


def _load_orchestrator(monkeypatch):
    import importlib
    scripts_dir = str(Path(__file__).resolve().parents[1] / "scripts")
    if scripts_dir not in sys.path:
        sys.path.insert(0, scripts_dir)
    mod = importlib.import_module("run_depth_first_stage2_orchestrator")
    importlib.reload(mod)
    return mod


def _write_minimal_pdb(path: Path, records: list[tuple[str, str, int, str]]) -> None:
    lines = []
    for i, (rec, resn, resi, ch) in enumerate(records, start=1):
        lines.append(
            f"{rec:<6}{i:>5}  CA  {resn:>3} {ch}{resi:>4}    "
            f"{0.0:>8.3f}{0.0:>8.3f}{0.0:>8.3f}  1.00  0.00           C  "
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_b1_apo_strip_and_fail_closed_guard(monkeypatch):
    _install_openmm_mocks(monkeypatch)
    import importlib
    import pytest

    rcm = importlib.import_module("run_cloud_md_r2")
    importlib.reload(rcm)

    class _FakeRes:
        def __init__(self, name):
            self.name = name

    class _FakeAtom:
        def __init__(self, res_name):
            self.residue = _FakeRes(res_name)

    class _FakeChain:
        def __init__(self, cid, res_names):
            self.id = cid
            self._atoms = [_FakeAtom(rn) for rn in res_names]

        def atoms(self):
            return list(self._atoms)

    class _FakeTop:
        def __init__(self, chains):
            self._chains = list(chains)

        def chains(self):
            return list(self._chains)

    class _FakeModeller:
        def __init__(self, chains):
            self.topology = _FakeTop(chains)
            self.deleted = []

        def delete(self, to_delete):
            drop = set(to_delete)
            self.deleted.extend(c.id for c in to_delete)
            self.topology._chains = [c for c in self.topology._chains if c not in drop]

    # 2-chain holo (A + B + solvent HOH/NA/CL) -> strip to A only
    mod = _FakeModeller([
        _FakeChain("A", ["ALA", "LYS"]),
        _FakeChain("B", ["GLY", "ASP"]),
        _FakeChain("C", ["HOH", "NA", "CL"]),
    ])
    kept, stripped = rcm.strip_apo_to_catcher_chain(mod, keep_chain="A")
    assert kept == ["A"]
    assert stripped == ["B"]
    assert mod.deleted == ["B"]
    assert rcm._get_protein_chain_ids(mod.topology) == ["A"]

    # Requesting missing chain on multi-chain fails closed
    mod_bad = _FakeModeller([
        _FakeChain("A", ["ALA"]),
        _FakeChain("B", ["ASP"]),
    ])
    with pytest.raises(RuntimeError, match="APO_MULTI_CHAIN_VIOLATION"):
        rcm.strip_apo_to_catcher_chain(mod_bad, keep_chain="Z")


def test_orchestrator_apo_monomer_validator_legacy_and_contaminated(monkeypatch, tmp_path):
    import json

    orch = _load_orchestrator(monkeypatch)

    # 1) Valid legacy 1-chain apo (no apo_monomer_verified stamped)
    legacy_dir = tmp_path / "L106_100_w12a_1_apo_pH74_350K"
    legacy_dir.mkdir()
    _write_minimal_pdb(
        legacy_dir / f"{legacy_dir.name}_solvated.pdb",
        [("ATOM", "ALA", 1, "A"), ("HETATM", "HOH", 200, "B"), ("HETATM", "NA", 201, "C")],
    )
    (legacy_dir / f"{legacy_dir.name}_summary.json").write_text(
        json.dumps({"freesasa_status": "OK"}), encoding="utf-8"
    )
    ok, status, det = orch.validate_apo_monomer_dir(legacy_dir)
    assert ok is True
    assert status == "OK"
    assert det["protein_chains"] == ["A"]
    assert orch._is_leg_done(legacy_dir, is_apo=True) is True

    # 2) Contaminated 2-chain holo-in-apo
    contam_dir = tmp_path / "L108_428_w12a_5_apo_pH74_350K"
    contam_dir.mkdir()
    _write_minimal_pdb(
        contam_dir / f"{contam_dir.name}_solvated.pdb",
        [("ATOM", "ALA", 1, "A"), ("ATOM", "ASP", 10, "B"), ("HETATM", "HOH", 200, "C")],
    )
    (contam_dir / f"{contam_dir.name}_summary.json").write_text(
        json.dumps({"freesasa_status": "OK"}), encoding="utf-8"
    )
    ok2, status2, det2 = orch.validate_apo_monomer_dir(contam_dir)
    assert ok2 is False
    assert status2 == "INVALID_APO_HOLO_CONTAMINATED"
    assert det2["protein_chains"] == ["A", "B"]
    assert orch._is_leg_done(contam_dir, is_apo=True) is False

    # 3) Single-chain PDB but summary explicitly stamped False -> fail closed
    bad_flag_dir = tmp_path / "bad_flag_apo_pH74_310K"
    bad_flag_dir.mkdir()
    _write_minimal_pdb(bad_flag_dir / f"{bad_flag_dir.name}_solvated.pdb", [("ATOM", "ALA", 1, "A")])
    (bad_flag_dir / f"{bad_flag_dir.name}_summary.json").write_text(
        json.dumps({"freesasa_status": "OK", "apo_monomer_verified": False}), encoding="utf-8"
    )
    ok3, status3, _ = orch.validate_apo_monomer_dir(bad_flag_dir)
    assert ok3 is False
    assert status3 == "INVALID_APO_HOLO_CONTAMINATED"


def test_real_artifact_apo_monomer_validator_on_work(monkeypatch):
    import pytest

    leg = Path("<DATA_ROOT>/peptide_tag/runs/wave12a_pilot_v2_2026-12-21/stage2_md/L106_100_w12a_1_apo_pH74_350K")
    contam = Path(
        "<DATA_ROOT>/peptide_tag/runs/wave12a_e2e_v311_2026-12-21/stage2_md/"
        "out_L108_gpu2_b24_inference_samples_w10_backfill_L108_428_generated_prep_w12a_5_apo_pH74_350K"
    )
    if not (leg.is_dir() and contam.is_dir()):
        pytest.skip("Real work artifacts not present on this host")

    orch = _load_orchestrator(monkeypatch)
    ok_leg, st_leg, det_leg = orch.validate_apo_monomer_dir(leg)
    assert ok_leg is True and st_leg == "OK" and det_leg["protein_chains"] == ["A"]

    ok_c, st_c, det_c = orch.validate_apo_monomer_dir(contam)
    assert ok_c is False and st_c == "INVALID_APO_HOLO_CONTAMINATED"
    assert det_c["protein_chains"] == ["A", "B"]




