"""Unit tests for 2-chain PBC re-imaging before periodic min-image distance checks."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from unittest.mock import MagicMock

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "scripts" / "r2_calibration"))

try:
    import openmm  # noqa: F401
    import pdbfixer  # noqa: F401
except ModuleNotFoundError:
    for _mod in ("openmm", "openmm.app", "openmm.unit", "pdbfixer", "build_ti_openmm"):
        sys.modules.setdefault(_mod, MagicMock())

from run_cloud_md_r2 import (  # noqa: E402
    compute_min_periodic_image_dist_nm,
    reimage_solute_chains_nm,
)


def _dodecahedron_box_nm(d: float) -> np.ndarray:
    return np.array(
        [
            [d, 0.0, 0.0],
            [0.0, d, 0.0],
            [0.5 * d, 0.5 * d, d / math.sqrt(2.0)],
        ],
        dtype=float,
    )


def test_straddling_bound_complex_restores_true_min_img() -> None:
    """A bound 2-chain complex split across a dodecahedron face must not false-fail."""
    box = _dodecahedron_box_nm(7.8)
    # Chain A: compact 1.8 nm cluster; Chain B: compact 0.8 nm cluster with 0.26 nm H-bond to Chain A.
    chain_a = np.array(
        [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.5, 0.8, 0.5],
        ],
        dtype=float,
    )
    chain_b = np.array(
        [
            [1.76, 0.8, 0.5],  # 0.26 nm from Chain A[3]
            [2.1, 1.1, 0.7],
            [2.3, 0.9, 0.8],
        ],
        dtype=float,
    )
    intact = np.vstack([chain_a, chain_b])
    expected_min_img = compute_min_periodic_image_dist_nm(intact, box)
    assert expected_min_img > 2.0

    # Simulate OpenMM enforcePeriodicBox=True wrapping Chain B by +1 lattice vector along bv[0] + bv[2]
    wrapped_b = chain_b - (box[0] + box[2])
    split_coords = np.vstack([chain_a, wrapped_b])
    raw_false_min_img = compute_min_periodic_image_dist_nm(split_coords, box)
    assert raw_false_min_img < 0.30, f"Expected false ~0.26 nm clash, got {raw_false_min_img}"

    groups = [np.arange(0, len(chain_a)), np.arange(len(chain_a), len(intact))]
    split_snapshot = split_coords.copy()
    reimaged = reimage_solute_chains_nm(split_coords, box, groups)
    assert np.array_equal(split_coords, split_snapshot), "Input coordinates must not be mutated"

    fixed_min_img = compute_min_periodic_image_dist_nm(reimaged, box)
    assert math.isclose(fixed_min_img, expected_min_img, rel_tol=1e-9, abs_tol=1e-9)
    assert fixed_min_img > 2.0


def test_genuinely_too_small_box_still_fails_gate() -> None:
    """A genuinely undersized box (< 1.8 nm gap) must still fail even after chain re-imaging."""
    box = _dodecahedron_box_nm(4.0)
    chain_a = np.array(
        [
            [0.0, 0.0, 0.0],
            [2.4, 0.0, 0.0],
            [0.0, 1.2, 0.0],
        ],
        dtype=float,
    )
    chain_b = np.array(
        [
            [2.65, 0.0, 0.0],
            [2.85, 0.2, 0.1],
        ],
        dtype=float,
    )
    wrapped_b = chain_b - box[0]
    coords = np.vstack([chain_a, wrapped_b])
    groups = [np.arange(0, len(chain_a)), np.arange(len(chain_a), len(coords))]
    reimaged = reimage_solute_chains_nm(coords, box, groups)
    min_img = compute_min_periodic_image_dist_nm(reimaged, box)
    assert min_img < 1.8, f"Expected BOX_VIOLATION (<1.8 nm), got {min_img}"


def test_single_chain_noop() -> None:
    """Single-chain solute coordinates pass through unchanged."""
    box = _dodecahedron_box_nm(6.5)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.5, 0.2]], dtype=float)
    reimaged = reimage_solute_chains_nm(coords, box, [np.array([0, 1])])
    assert np.allclose(reimaged, coords)
