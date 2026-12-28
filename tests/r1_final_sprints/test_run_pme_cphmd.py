"""Unit tests for run_pme_cphmd.py (100% mocked, no GROMACS/GPU)."""
from __future__ import annotations

from pathlib import Path
import sys

import numpy as np
import pytest

SCRIPTS_DIR = Path(__file__).resolve().parents[2] / "scripts" / "r1_final_sprints"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from run_pme_cphmd import (  # noqa: E402
    block_bootstrap_pka_se,
    compute_active_triad_fraction,
    deprot_fraction,
    fit_henderson_hasselbalch,
    parse_cphmd_xvg,
    parse_lambdareference_dat,
    run_single_ph,
    write_focused_lambda_types,
)


def test_deprot_fraction_and_hh_fit() -> None:
    phs = [5.5, 6.5, 7.4, 8.5, 9.5]
    true_pka = 7.6
    fracs = [1.0 / (1.0 + 10.0 ** (true_pka - p)) for p in phs]
    fit = fit_henderson_hasselbalch(phs, fracs)
    assert abs(fit["pka_hh_n1"] - true_pka) < 0.05
    assert abs(fit["hill_n"] - 1.0) < 0.05

    lam_by_ph = []
    rng = np.random.default_rng(0)
    for f in fracs:
        n_d = int(round(f * 200))
        arr = np.concatenate([np.full(n_d, 0.95), np.full(200 - n_d, 0.05)])
        rng.shuffle(arr)
        lam_by_ph.append(arr)
    se = block_bootstrap_pka_se(phs, lam_by_ph, n_blocks=4, n_boot=100)
    assert 0.0 <= se < 0.5


def test_active_triad_fraction_and_polarity() -> None:
    # 4 frames, 3 sites: col0=LYS (deprot >0.8), col1=ASX (prot <0.2), col2=GLU (prot <0.2)
    mat = np.array([
        [0.95, 0.05, 0.05],  # active
        [0.95, 0.05, 0.95],  # glu deprot -> inactive
        [0.05, 0.05, 0.05],  # lys prot -> inactive
        [0.95, 0.95, 0.05],  # asx deprot -> inactive
    ])
    assert compute_active_triad_fraction(mat, lys_col=0, glu_col=2, asx_col=1) == pytest.approx(0.25)
    assert compute_active_triad_fraction(mat, lys_col=0, glu_col=2, asx_col=None) == pytest.approx(0.50)
    assert deprot_fraction(np.array([0.92, 0.95, 0.88, 0.05])) == pytest.approx(0.75)


def test_parse_xvg_numeric_sort_lamref_and_focused_lambda_types(tmp_path: Path) -> None:
    xvg2 = tmp_path / "cphmd_2.xvg"
    xvg10 = tmp_path / "cphmd_10.xvg"
    xvg2.write_text("# comment\n@ xaxis\n0.0 0.05\n2.0 0.90\n", encoding="utf-8")
    xvg10.write_text("# comment\n@ xaxis\n0.0 0.95\n2.0 0.10\n", encoding="utf-8")
    t, mat = parse_cphmd_xvg([xvg10, xvg2])
    assert list(t) == [0.0, 2.0]
    assert mat.shape == (2, 2)
    assert mat[0, 0] == pytest.approx(0.05)  # cphmd_2 comes before cphmd_10
    assert mat[0, 1] == pytest.approx(0.95)

    rec = tmp_path / "lambdareference.dat"
    rec.write_text("resname state# resid chain coordinateFile\nLYST 1 34 A ph.pdb\nGLHT 1 80 A ph.pdb\n", encoding="utf-8")
    rows = parse_lambdareference_dat(rec)
    assert rows == [
        {"resname": "LYST", "state": "1", "resid": "34", "chain": "A"},
        {"resname": "GLHT", "state": "1", "resid": "80", "chain": "A"},
    ]

    base = tmp_path / "base.dat"
    base.write_text("[ ASHT ]\nincl   = ASHT ASPT ASH ASP ASPH\n[ GLHT ]\nincl   = GLHT GLUT GLU\n", encoding="utf-8")
    out = write_focused_lambda_types(base, tmp_path / "focused.dat")
    txt = out.read_text(encoding="utf-8")
    assert "incl   = ASHT\n" in txt
    assert "incl   = GLHT\n" in txt


def test_ntomp_validation(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="1..64"):
        run_single_ph(
            ph=7.4,
            focused_pdb=tmp_path / "f.pdb",
            lambda_types_dat=tmp_path / "l.dat",
            sites=[],
            lys=("A", "34"),
            glu=("A", "80"),
            work_dir=tmp_path / "w",
            ntomp=65,
        )
