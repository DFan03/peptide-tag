#!/usr/bin/env python3
"""Custom RFD4-Proteina inline Metric for Extrinsic Beam Search (Track 10B).

Scores denoised clean predictions (steps 30, 45) and final samples (step 60) on:
  1. triad_geom_score (0..1, w=3.0)
  2. burial_score (0..1, w=3.0) via atomworks calculate_atomwise_rasa
  3. roof_score (0..1, w=2.0) via non-triad Catcher CA within 8.0 A of triad tip atoms
  4. exit_cone_score (0..1, w=1.0) via 26-ray outward cone * (min_term_dist >= 6.0)
  5. novelty_score (0..1, w=1.0) via max approx_tm_score against 11 Catcher refs (.npz)
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from filter_wave10_buried import DEFAULT_REF_CIFS, approx_tm_score, load_reference_cas

try:
    from rfproteina.metrics.metric import Metric
except ImportError:
    class Metric:  # type: ignore[no-redef]
        """Fallback base class for offline unit testing without rfproteina."""

        def __init__(self, *args: Any, **kwargs: Any) -> None:
            pass


_RAY_DIRS_26 = np.array(
    [
        [dx, dy, dz]
        for dx in (-1.0, 0.0, 1.0)
        for dy in (-1.0, 0.0, 1.0)
        for dz in (-1.0, 0.0, 1.0)
        if not (dx == 0.0 and dy == 0.0 and dz == 0.0)
    ],
    dtype=float,
)
_RAY_DIRS_26 /= np.linalg.norm(_RAY_DIRS_26, axis=1, keepdims=True)


def build_11ref_ca_npz(out_npz: Path, ref_cifs: list[Path] | None = None) -> Path:
    """Pre-extract CA coordinates for the 11 Catcher refs into a fast .npz cache."""
    cas = load_reference_cas(list(ref_cifs) if ref_cifs else list(DEFAULT_REF_CIFS))
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    np.savez(str(out_npz), **{f"ref_{i}_{name}": ca for i, (name, ca) in enumerate(cas)})
    return out_npz


def _load_ref_cas_from_npz(npz_path: Path) -> list[np.ndarray]:
    if not npz_path.exists():
        return []
    data = np.load(str(npz_path))
    return [np.asarray(data[k], dtype=float) for k in data.files]


def _kabsch_align(src: np.ndarray, dst: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sm, dm = src.mean(axis=0), dst.mean(axis=0)
    h = (src - sm).T @ (dst - dm)
    u, _, vt = np.linalg.svd(h)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1
        r = vt.T @ u.T
    return r, sm, dm


def _load_ref_triad_coords(ref_cif: Path, asp_idx1: int) -> dict[str, Any]:
    import gemmi

    m = gemmi.read_structure(str(ref_cif))[0]
    tag_ch = m["A"]
    bb = np.array(
        [[r[an][0].pos.x, r[an][0].pos.y, r[an][0].pos.z] for r in tag_ch for an in ("N", "CA", "C", "O")],
        dtype=float,
    )
    asp = m["A"][str(asp_idx1)][0]
    lys = m["B"]["1"][0]
    glu = m["B"]["2"][0]
    return {
        "bb": bb,
        "cg": np.array(asp["CG"][0].pos.tolist(), dtype=float),
        "od1": np.array(asp["OD1"][0].pos.tolist(), dtype=float),
        "od2": np.array(asp["OD2"][0].pos.tolist(), dtype=float),
        "ce": np.array(lys["CE"][0].pos.tolist(), dtype=float),
        "nz": np.array(lys["NZ"][0].pos.tolist(), dtype=float),
        "cd": np.array(glu["CD"][0].pos.tolist(), dtype=float),
        "oe1": np.array(glu["OE1"][0].pos.tolist(), dtype=float),
        "oe2": np.array(glu["OE2"][0].pos.tolist(), dtype=float),
    }


def _exit_cone_deg(cat_heavy: np.ndarray, term_pt: np.ndarray, cat_center: np.ndarray) -> float:
    axis = term_pt - cat_center
    norm = float(np.linalg.norm(axis))
    if norm < 1e-6 or len(cat_heavy) == 0:
        return 0.0
    axis /= norm
    clear = 0
    rel = cat_heavy - term_pt[None, :]
    for ray in _RAY_DIRS_26:
        if float(np.dot(ray, axis)) <= 0.0:
            continue
        proj = rel @ ray
        fwd = proj > 3.5
        if not np.any(fwd):
            clear += 1
            continue
        perp = np.linalg.norm(rel[fwd] - proj[fwd, None] * ray[None, :], axis=1)
        if not np.any(perp < 2.5):
            clear += 1
    n_out = max(1, int(np.sum((_RAY_DIRS_26 @ axis) > 0.0)))
    return float(180.0 * clear / n_out)


class PeptideTagTriadBurialMetric(Metric):
    """Inline RFD4 metric for extrinsic beam search on buried covalent-triad Catchers."""

    def __init__(
        self,
        ref_npz: str = "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave10/inputs/ref11_cas.npz",
        ref_linear_cif: str = "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave10/inputs/spy003_triad_polyala14.cif",
        ref_hp16_cif: str = "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave10/inputs/bb08_triad_polyala16.cif",
        **kwargs: Any,
    ) -> None:
        super().__init__(**kwargs)
        self.ref_cas = _load_ref_cas_from_npz(Path(ref_npz))
        self.ref_triads: dict[int, dict[str, Any]] = {}
        if Path(ref_linear_cif).exists():
            self.ref_triads[14] = _load_ref_triad_coords(Path(ref_linear_cif), 8)
        if Path(ref_hp16_cif).exists():
            self.ref_triads[16] = _load_ref_triad_coords(Path(ref_hp16_cif), 13)

    @property
    def kwargs_to_compute_args(self) -> dict[str, Any]:
        return {"atom_array_or_stack": ("predicted_atom_array",)}

    def compute(self, atom_array_or_stack: Any) -> dict[str, float]:
        from atomworks.ml.transforms.sasa import calculate_atomwise_rasa

        aa = atom_array_or_stack[0] if hasattr(atom_array_or_stack, "stack_depth") else atom_array_or_stack
        if isinstance(aa, list):
            aa = aa[0]
        chains = []
        for ch in dict.fromkeys(aa.chain_id.tolist()):
            mask = aa.chain_id == ch
            res_ids = sorted(set(aa.res_id[mask].tolist()))
            chains.append((ch, len(res_ids), res_ids))

        tag_info = next((c for c in chains if c[1] in (14, 16)), None)
        cat_info = next((c for c in chains if c[1] not in (14, 16)), None)
        if tag_info is None or cat_info is None or tag_info[1] not in self.ref_triads:
            return {
                "triad_geom_score": 0.0,
                "burial_score": 0.0,
                "roof_score": 0.0,
                "exit_cone_score": 0.0,
                "novelty_score": 0.0,
            }

        tag_ch, tag_len, tag_rids = tag_info
        cat_ch, _, cat_rids = cat_info
        asp_idx1 = 8 if tag_len == 14 else 13
        asp_rid = tag_rids[asp_idx1 - 1]
        ref_t = self.ref_triads[tag_len]

        # Extract tag backbone in reference order
        tag_bb = []
        for rid in tag_rids:
            for an in ("N", "CA", "C", "O"):
                idx = np.flatnonzero((aa.chain_id == tag_ch) & (aa.res_id == rid) & (aa.atom_name == an))
                if len(idx) == 0:
                    return {"triad_geom_score": 0.0, "burial_score": 0.0, "roof_score": 0.0, "exit_cone_score": 0.0, "novelty_score": 0.0}
                tag_bb.append(aa.coord[idx[0]])
        tag_bb_arr = np.asarray(tag_bb, dtype=float)
        r_mat, sm, dm = _kabsch_align(tag_bb_arr, ref_t["bb"])

        def _xform(pt: np.ndarray) -> np.ndarray:
            return (pt - sm) @ r_mat.T + dm

        def _get_atom(ch: str, rid: int, an: str) -> np.ndarray | None:
            idx = np.flatnonzero((aa.chain_id == ch) & (aa.res_id == rid) & (aa.atom_name == an))
            return np.asarray(aa.coord[idx[0]], dtype=float) if len(idx) > 0 else None

        # Locate best LYS and GLU in Catcher
        best_k = (99.0, -1)
        best_e = (99.0, -1)
        for rid in cat_rids:
            rmask = (aa.chain_id == cat_ch) & (aa.res_id == rid)
            rname = str(aa.res_name[rmask][0])
            if rname == "LYS":
                pt = _get_atom(cat_ch, rid, "NZ")
                if pt is not None:
                    d = float(np.linalg.norm(_xform(pt) - ref_t["nz"]))
                    if d < best_k[0]:
                        best_k = (d, rid)
            elif rname == "GLU":
                pt = _get_atom(cat_ch, rid, "CD")
                if pt is not None:
                    d = float(np.linalg.norm(_xform(pt) - ref_t["cd"]))
                    if d < best_e[0]:
                        best_e = (d, rid)

        if best_k[1] < 0 or best_e[1] < 0:
            return {"triad_geom_score": 0.0, "burial_score": 0.0, "roof_score": 0.0, "exit_cone_score": 0.0, "novelty_score": 0.0}

        k_rid, e_rid = best_k[1], best_e[1]
        pts = {
            "cg": _get_atom(tag_ch, asp_rid, "CG"),
            "od1": _get_atom(tag_ch, asp_rid, "OD1"),
            "od2": _get_atom(tag_ch, asp_rid, "OD2"),
            "ce": _get_atom(cat_ch, k_rid, "CE"),
            "nz": _get_atom(cat_ch, k_rid, "NZ"),
            "cd": _get_atom(cat_ch, e_rid, "CD"),
            "oe1": _get_atom(cat_ch, e_rid, "OE1"),
            "oe2": _get_atom(cat_ch, e_rid, "OE2"),
        }
        if any(v is None for v in pts.values()):
            return {"triad_geom_score": 0.0, "burial_score": 0.0, "roof_score": 0.0, "exit_cone_score": 0.0, "novelty_score": 0.0}

        xp = {k: _xform(v) for k, v in pts.items() if v is not None}
        sq = [
            float(np.sum((xp["cg"] - ref_t["cg"]) ** 2)),
            float(np.sum((xp["cd"] - ref_t["cd"]) ** 2)),
            float(np.sum((xp["ce"] - ref_t["ce"]) ** 2)),
            float(np.sum((xp["nz"] - ref_t["nz"]) ** 2)),
        ]
        od_p1 = float(np.sum((xp["od1"] - ref_t["od1"]) ** 2) + np.sum((xp["od2"] - ref_t["od2"]) ** 2))
        od_p2 = float(np.sum((xp["od1"] - ref_t["od2"]) ** 2) + np.sum((xp["od2"] - ref_t["od1"]) ** 2))
        oe_p1 = float(np.sum((xp["oe1"] - ref_t["oe1"]) ** 2) + np.sum((xp["oe2"] - ref_t["oe2"]) ** 2))
        oe_p2 = float(np.sum((xp["oe1"] - ref_t["oe2"]) ** 2) + np.sum((xp["oe2"] - ref_t["oe1"]) ** 2))
        tip_rmsd = float(np.sqrt((sum(sq) + min(od_p1, od_p2) + min(oe_p1, oe_p2)) / 8.0))

        d_k_cg = float(np.linalg.norm(xp["nz"] - xp["cg"]))
        d_e_d = float(min(np.linalg.norm(xp[o1] - xp[o2]) for o1 in ("oe1", "oe2") for o2 in ("od1", "od2")))
        d_e_k = float(min(np.linalg.norm(xp[o1] - xp["nz"]) for o1 in ("oe1", "oe2")))

        bb_cat_mask = (aa.chain_id == cat_ch) & np.isin(aa.atom_name, ["N", "CA", "C", "O"])
        bb_cat = np.asarray(aa.coord[bb_cat_mask], dtype=float)
        n_clash = int(np.sum(np.linalg.norm(tag_bb_arr[:, None, :] - bb_cat[None, :, :], axis=-1) < 2.2))

        if tip_rmsd <= 0.8 and d_k_cg <= 3.5 and d_e_d <= 3.2 and d_e_k >= 3.2 and n_clash == 0:
            triad_geom_score = 1.0
        else:
            rmsd_s = float(np.clip((2.5 - tip_rmsd) / (2.5 - 0.8), 0.0, 1.0))
            dist_s = float(np.clip((5.5 - d_k_cg) / 2.0, 0.0, 1.0)) * float(np.clip((5.0 - d_e_d) / 1.8, 0.0, 1.0))
            clash_pen = 1.0 if n_clash == 0 else 0.2
            triad_geom_score = float(0.6 * rmsd_s + 0.4 * dist_s) * clash_pen

        # 2. burial_score via atomworks calculate_atomwise_rasa on triad sidechain tip atoms
        atom_rasa = calculate_atomwise_rasa(aa, probe_radius=1.4, atom_radii="element", point_number=100)
        k_mask = (aa.chain_id == cat_ch) & (aa.res_id == k_rid) & np.isin(aa.atom_name, ["CE", "NZ"])
        e_mask = (aa.chain_id == cat_ch) & (aa.res_id == e_rid) & np.isin(aa.atom_name, ["CD", "OE1", "OE2"])
        d_mask = (aa.chain_id == tag_ch) & (aa.res_id == asp_rid) & np.isin(aa.atom_name, ["CG", "OD1", "OD2"])
        k_rasa = float(np.nanmean(atom_rasa[k_mask])) if np.any(k_mask) else 1.0
        e_rasa = float(np.nanmean(atom_rasa[e_mask])) if np.any(e_mask) else 1.0
        d_rasa = float(np.nanmean(atom_rasa[d_mask])) if np.any(d_mask) else 1.0
        mean_triad_rasa = (k_rasa + e_rasa + d_rasa) / 3.0
        burial_score = float(
            0.6 * np.clip((0.16 - mean_triad_rasa) / 0.14, 0.0, 1.0)
            + 0.4 * np.clip((0.12 - k_rasa) / 0.10, 0.0, 1.0)
        )

        # 3. roof_score (non-triad Catcher CA within 8.0 A of triad tip atoms)
        tip8 = np.asarray([pts[k] for k in ("ce", "nz", "cd", "oe1", "oe2", "cg", "od1", "od2")], dtype=float)
        nt_ca_mask = (aa.chain_id == cat_ch) & (aa.atom_name == "CA") & (~np.isin(aa.res_id, [k_rid, e_rid]))
        nt_cas = np.asarray(aa.coord[nt_ca_mask], dtype=float)
        if len(nt_cas) > 0:
            ca_min8 = int(np.sum(np.min(np.linalg.norm(nt_cas[:, None, :] - tip8[None, :, :], axis=-1), axis=1) <= 8.0))
        else:
            ca_min8 = 0
        roof_score = float(np.clip((ca_min8 - 6.0) / 10.0, 0.0, 1.0))

        # 4. exit_cone_score (max outward cone from Tag N/C termini * termini clearance >= 6.0 A)
        tip_raw = np.asarray([pts[k] for k in ("nz", "oe1", "oe2", "od1", "od2")], dtype=float)
        term_pts = [
            _get_atom(cat_ch, cat_rids[0], "CA"),
            _get_atom(cat_ch, cat_rids[-1], "CA"),
            _get_atom(tag_ch, tag_rids[0], "CA"),
            _get_atom(tag_ch, tag_rids[-1], "CA"),
        ]
        term_arr = np.asarray([p for p in term_pts if p is not None], dtype=float)
        min_term_dist = float(np.min(np.linalg.norm(tip_raw[:, None, :] - term_arr[None, :, :], axis=-1))) if len(term_arr) else 0.0
        cat_heavy = np.asarray(aa.coord[aa.chain_id == cat_ch], dtype=float)
        cat_heavy = cat_heavy[np.isfinite(cat_heavy).all(axis=1)]
        cat_center = cat_heavy.mean(axis=0)
        tag_n = _get_atom(tag_ch, tag_rids[0], "CA")
        tag_c = _get_atom(tag_ch, tag_rids[-1], "CA")
        cone_n = _exit_cone_deg(cat_heavy, tag_n, cat_center) if tag_n is not None else 0.0
        cone_c = _exit_cone_deg(cat_heavy, tag_c, cat_center) if tag_c is not None else 0.0
        cone_deg = max(cone_n, cone_c)
        exit_cone_score = float(np.clip((cone_deg - 30.0) / 45.0, 0.0, 1.0)) * float(min_term_dist >= 6.0)

        # 5. novelty_score
        cat_ca_mask = (aa.chain_id == cat_ch) & (aa.atom_name == "CA")
        cat_ca = np.asarray(aa.coord[cat_ca_mask], dtype=float)
        max_tm = max((approx_tm_score(cat_ca, rca) for rca in self.ref_cas), default=0.0)
        novelty_score = float(np.clip((0.65 - max_tm) / 0.15, 0.0, 1.0))

        return {
            "triad_geom_score": round(triad_geom_score, 4),
            "burial_score": round(burial_score, 4),
            "roof_score": round(roof_score, 4),
            "exit_cone_score": round(exit_cone_score, 4),
            "novelty_score": round(novelty_score, 4),
        }
