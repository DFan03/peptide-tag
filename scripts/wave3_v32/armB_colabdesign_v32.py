#!/usr/bin/env python3
"""Wave-3 v3.2 Track 3B: Dual-Pass ColabDesign (AF2-Multimer Holo + AF2-Monomer Apo1x).

Implements ALL Round 6B/6C patches over Wave-2B v3.1:
  1. Shared-logit dual forward pass: AF2-Multimer-v3 (holo) + AF2-Monomer_ptm (apo1x)
     with jax.lax.stop_gradient(R) Kabsch alignment in L_apo_holo_rmsd + distance-matrix Huber.
  2. Explicit holo_ptm = 2.0, 10x L_Glu (w=4.5, scale=1.0) + CA(E, cat) <= 8.5 A funnel,
     and 3x L_U_close (w=4.0) / L_halfspace (w=3.0).
  3. Per-chain unit-L2 gradient normalization (g_holo_A, g_apo_A, g_holo_B) + PCGrad
     projection whenever dot(u_holo_A, u_apo_A) < 0.
  4. Joint L_holo + L_apo scored inside semigreedy Stage-2 discrete refinement.
  5. Anti-2-helix-hairpin guard: CA inertia anisotropy lambda_1 / lambda_3 <= 3.2
     plus >= 3-segment long-range intra-Catcher contacts (|i-j| >= 18).
"""

from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

COLABDESIGN_DIR = "<DATA_ROOT>/pd/tools/ColabDesign"
if COLABDESIGN_DIR not in sys.path:
    sys.path.insert(0, COLABDESIGN_DIR)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE2B_DIR = REPO_ROOT / "scripts" / "wave2B_v31"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE2B_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from armB_colabdesign_v31 import (  # noqa: E402
    A37_CA,
    A37_CG,
    A37_N,
    A37_NZ,
    A37_OD1,
    A37_OD2,
    A37_OE1,
    A37_OE2,
    AA_IDX,
    AA_ORDER,
    AF2_DATA_DIR,
    AG_IDXS,
    DERSTNQ_IDXS,
    MPNN_PYTHON,
    VILFY_IDXS,
    VILMFWY_IDXS,
    _clean_colabdesign_pdb,
    _kabsch_ca_rmsd,
    _measure_trajectory_geometry,
    build_sequence_bias,
    run_af2_monomer_prescreen,
)

# 12 diverse Wave-3B trajectories (cfg[0] = dry-test target: L_c=96, MC_4H_inv, gluFirst)
WAVE3_ARMB_SPECS = [
    ("gluFirst", 96, (20, 64), "MC_4H_inv"),
    ("gluFirst", 96, (28, 72), "MC_4H_std"),
    ("gluFirst", 104, (24, 68), "MC_4H_inv"),
    ("gluFirst", 104, (22, 74), "MC_4H_std"),
    ("gluFirst", 96, (24, 68), "MC_4H_std"),
    ("gluFirst", 88, (20, 58), "MC_4H_inv"),
    ("catFirst", 96, (22, 66), "MC_4H_std"),
    ("catFirst", 96, (26, 70), "MC_4H_inv"),
    ("catFirst", 104, (16, 72), "MC_4H_std"),
    ("catFirst", 104, (26, 74), "MC_4H_inv"),
    ("catFirst", 88, (18, 56), "MC_4H_std"),
    ("catFirst", 96, (18, 62), "MC_4H_inv"),
]


def build_armb_v32_configs() -> List[Dict[str, Any]]:
    configs: List[Dict[str, Any]] = []
    for idx, (topo_tag, lc, (i1, i2), chem) in enumerate(WAVE3_ARMB_SPECS, 1):
        i_cat, i_glu = (i1, i2) if topo_tag == "catFirst" else (i2, i1)
        configs.append({
            "traj_id": f"armB32_{idx:02d}_{topo_tag}_{chem}_L{lc}",
            "seed": 2000 + idx * 37,
            "L_c": lc,
            "L_t": 14,
            "chemistry": chem,
            "topo_order": topo_tag,
            "i_cat_0": i_cat,
            "i_glu_0": i_glu,
            "tag_cat_0": 5 if chem == "MC_4H_std" else 4,
        })
    return configs


def _compute_ca_anisotropy_np(ca_a: np.ndarray) -> float:
    x = ca_a - ca_a.mean(axis=0, keepdims=True)
    cov = (x.T @ x) / max(1, len(x))
    evals = np.linalg.eigvalsh(cov)
    return float(evals[-1] / max(1e-6, evals[0]))


def make_holo_loss_callback_v32(cfg: Dict[str, Any]):
    """Pure-JAX holo loss with explicit holo_ptm=2.0, 10x L_Glu, 3x L_U_close/halfspace, and anisotropy guard."""
    import jax
    import jax.numpy as jnp
    from colabdesign.af.loss import get_con_loss, get_pae_loss

    L_c = int(cfg["L_c"])
    L_t = int(cfg["L_t"])
    L_tot = L_c + L_t
    chem = str(cfg["chemistry"])
    i_cat = int(cfg["i_cat_0"])
    i_glu = int(cfg["i_glu_0"])
    tag_cat_abs = L_c + int(cfg["tag_cat_0"])
    idx_K, idx_E, idx_D = (i_cat, i_glu, tag_cat_abs) if chem == "MC_4H_std" else (tag_cat_abs, i_glu, i_cat)

    catcher_mask = jnp.asarray(np.concatenate([np.ones(L_c), np.zeros(L_t)]).astype(np.float32))
    all_mask = jnp.ones(L_tot, dtype=jnp.float32)
    c2d = np.zeros((L_tot, L_tot), dtype=np.float32)
    c2d[:L_c, :L_c] = 1.0
    catcher_2d = jnp.asarray(c2d)
    i2d = np.zeros((L_tot, L_tot), dtype=np.float32)
    i2d[:L_c, L_c:] = 1.0
    i2d[L_c:, :L_c] = 1.0
    inter_2d = jnp.asarray(i2d)

    oxy_valid_np = np.ones(L_c, dtype=bool)
    oxy_valid_np[i_glu] = False
    if chem == "MC_4H_std":
        oxy_valid_np[i_cat] = False
    else:
        for d_off in range(-2, 3):
            if 0 <= i_cat + d_off < L_c:
                oxy_valid_np[i_cat + d_off] = False
    oxy_valid = jnp.asarray(oxy_valid_np)

    water_res_mask_np = np.ones(L_tot, dtype=bool)
    water_res_mask_np[idx_D] = False
    water_res_mask_np[idx_K] = False
    water_res_mask = jnp.asarray(water_res_mask_np)
    eye_tot = jnp.asarray(np.eye(L_tot, dtype=bool))

    idx_c = np.arange(L_c)
    lr_mask = jnp.asarray((np.abs(idx_c[:, None] - idx_c[None, :]) >= 18).astype(np.float32))
    eig_jitter = jnp.diag(jnp.asarray([1e-4, 2e-4, 3e-4], dtype=jnp.float32))

    ag_idxs = jnp.asarray(AG_IDXS)
    vilmfwy_idxs = jnp.asarray(VILMFWY_IDXS)
    vilfy_idxs = jnp.asarray(VILFY_IDXS)
    derstnq_idxs = jnp.asarray(DERSTNQ_IDXS)

    def _safe_norm(v):
        return v / jnp.sqrt(jnp.sum(v * v, axis=-1, keepdims=True) + 1e-8)

    def _safe_dist(a, b):
        return jnp.sqrt(jnp.sum((a - b) ** 2, axis=-1) + 1e-8)

    def _softmin(vals, tau=0.15):
        return -tau * jax.nn.logsumexp(-vals / tau)

    def _huber_sq(err, delta=3.0, scale=1.0):
        e = err / scale
        d = delta / scale
        return jnp.where(e <= d, e * e, 2.0 * d * e - d * d)

    def _det3_pure(m):
        return (
            m[0, 0] * (m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1])
            - m[0, 1] * (m[1, 0] * m[2, 2] - m[1, 2] * m[2, 0])
            + m[0, 2] * (m[1, 0] * m[2, 1] - m[1, 1] * m[2, 0])
        )

    def _eigvals_3x3_pure(c):
        q = jnp.trace(c) / 3.0
        c_dev = c - q * jnp.eye(3, dtype=c.dtype)
        p2 = jnp.sum(c_dev * c_dev) / 6.0
        p = jnp.sqrt(jnp.maximum(p2, 1e-12))
        b = c_dev / p
        r = jnp.clip(0.5 * _det3_pure(b), -1.0 + 1e-6, 1.0 - 1e-6)
        phi = jnp.arccos(r) / 3.0
        e1 = q + 2.0 * p * jnp.cos(phi)
        e3 = q + 2.0 * p * jnp.cos(phi + 2.0 * jnp.pi / 3.0)
        e2 = 3.0 * q - e1 - e3
        return jnp.stack([e3, e2, e1])

    def loss_callback(inputs, outputs, aux):
        opt = inputs["opt"]
        pos = outputs["structure_module"]["final_atom_positions"]

        con_c = get_con_loss(inputs, outputs, opt["con"], mask_1d=catcher_mask, mask_1b=catcher_mask, mask_2d=catcher_2d)
        i_con = get_con_loss(inputs, outputs, opt["i_con"], mask_1d=all_mask, mask_1b=all_mask, mask_2d=inter_2d)
        i_pae = get_pae_loss(outputs, mask_1d=all_mask, mask_1b=all_mask, mask_2d=inter_2d)
        i_ptm_loss = 1.0 - aux["i_ptm"]
        holo_ptm_loss = 1.0 - aux["ptm"]

        K_NZ = pos[idx_K, A37_NZ]
        D_CG = pos[idx_D, A37_CG]
        D_OD1 = pos[idx_D, A37_OD1]
        D_OD2 = pos[idx_D, A37_OD2]
        E_OE1 = pos[idx_E, A37_OE1]
        E_OE2 = pos[idx_E, A37_OE2]
        CA_all = pos[:, A37_CA]

        d_KA = _safe_dist(K_NZ, D_CG)
        L_KA = _huber_sq(jax.nn.relu(d_KA - 3.0), delta=3.0, scale=1.0) + 4.0 * _huber_sq(jax.nn.relu(2.6 - d_KA), delta=1.5, scale=0.5)

        v_K = _safe_norm(K_NZ - D_CG)
        n_sp2 = _safe_norm(jnp.cross(D_OD1 - D_CG, D_OD2 - D_CG))
        min_NZ_OD = _softmin(jnp.stack([_safe_dist(K_NZ, D_OD1), _safe_dist(K_NZ, D_OD2)]), tau=0.15)
        gate_kd = jax.nn.sigmoid((9.0 - d_KA) / 1.5)
        L_oop = gate_kd * (16.0 * (jax.nn.relu(0.88 - jnp.abs(jnp.dot(v_K, n_sp2))) ** 2)) + 4.0 * _huber_sq(jax.nn.relu(2.65 - min_NZ_OD), delta=1.5, scale=0.5)

        # 10x tighter L_Glu + CA(E, cat) <= 8.5 A funnel
        d_E_K = _softmin(jnp.stack([_safe_dist(E_OE1, K_NZ), _safe_dist(E_OE2, K_NZ)]), tau=0.15)
        d_E_OD2 = _softmin(jnp.stack([_safe_dist(E_OE1, D_OD2), _safe_dist(E_OE2, D_OD2)]), tau=0.15)
        L_Glu = _huber_sq(jax.nn.relu(d_E_K - 2.9), delta=3.0, scale=1.0) + _huber_sq(jax.nn.relu(d_E_OD2 - 2.9), delta=3.0, scale=1.0)
        d_CA_E_K = _safe_dist(CA_all[idx_E], CA_all[idx_K])
        d_CA_E_D = _safe_dist(CA_all[idx_E], CA_all[idx_D])
        L_CA_E_cat = _huber_sq(jax.nn.relu(d_CA_E_K - 8.5), delta=4.0, scale=1.5) + _huber_sq(jax.nn.relu(d_CA_E_D - 8.5), delta=4.0, scale=1.5)

        N_A = pos[:L_c, A37_N]
        d_N_OD1_masked = jnp.where(oxy_valid, _safe_dist(N_A, D_OD1[None, :]), 100.0)
        d_oxy = _softmin(d_N_OD1_masked, tau=0.15)
        L_oxy = _huber_sq(jax.nn.relu(d_oxy - 3.10) + jax.nn.relu(2.65 - d_oxy), delta=3.0, scale=1.0)

        d_ca_all = jnp.sqrt(jnp.sum((CA_all[:, None, :] - CA_all[None, :, :]) ** 2, axis=-1) + 1e-8)
        sig_nbr = jnp.where(eye_tot, 0.0, jax.nn.sigmoid((10.0 - d_ca_all) / 0.5))
        n_ca10_cat = jnp.sum(sig_nbr[i_cat])
        n_ca10_glu = jnp.sum(sig_nbr[i_glu])
        L_burial = (
            _huber_sq(jax.nn.relu(13.0 - n_ca10_cat) + jax.nn.relu(n_ca10_cat - 19.0), delta=5.0, scale=3.0)
            + _huber_sq(jax.nn.relu(13.0 - n_ca10_glu) + jax.nn.relu(n_ca10_glu - 19.0), delta=5.0, scale=3.0)
        )

        u_od2 = _safe_norm(D_OD2 - D_CG)
        ray_pts = D_OD2[None, :] + jnp.asarray([3.0, 5.0, 7.0])[:, None] * u_od2[None, :]
        bb_cb_pts = pos[water_res_mask][:, :5, :].reshape(-1, 3)
        d_ray = jnp.sqrt(jnp.sum((ray_pts[:, None, :] - bb_cb_pts[None, :, :]) ** 2, axis=-1) + 1e-8)
        L_water_exit = jnp.mean(jax.nn.relu(2.8 - d_ray) ** 2) * 2.0

        cat_geom = 0.25 * (4.0 * L_KA + 4.5 * L_Glu + 1.5 * L_CA_E_cat + 2.0 * L_oop + 1.5 * L_oxy + 0.6 * L_burial + 0.6 * L_water_exit)

        CA_A = CA_all[:L_c]
        CA_B = CA_all[L_c:]
        d_NC = _safe_dist(CA_B[0], CA_B[-1])
        L_U_close = _huber_sq(jax.nn.relu(d_NC - 6.5) + jax.nn.relu(4.5 - d_NC), delta=3.0, scale=1.0)

        u_N = _safe_norm(CA_B[0] - CA_B[3])
        u_C = _safe_norm(CA_B[-1] - CA_B[-4])
        L_co_dir = 2.0 * (jax.nn.relu(0.50 - jnp.dot(u_N, u_C)) ** 2)

        u_host = _safe_norm(u_N + u_C)
        p_base = 0.5 * (CA_B[0] + CA_B[-1])
        COM_A = jnp.mean(CA_A, axis=0)
        COM_B = jnp.mean(CA_B, axis=0)
        u_AB = _safe_norm(COM_A - COM_B)
        L_halfspace = (
            jnp.mean(_huber_sq(jax.nn.relu(jnp.sum((CA_A - p_base[None, :]) * u_host[None, :], axis=-1) - 0.5), delta=3.0, scale=1.5))
            + 2.0 * (jax.nn.relu(0.45 + jnp.dot(u_AB, u_host)) ** 2)
        )

        t_cone = jnp.asarray([4.0, 8.0, 12.0, 16.0])[:, None]
        cone_pts = jnp.concatenate([CA_B[0][None, :] + t_cone * u_N[None, :], CA_B[-1][None, :] + t_cone * u_C[None, :]], axis=0)
        d_cone = jnp.sqrt(jnp.sum((cone_pts[:, None, :] - CA_A[None, :, :]) ** 2, axis=-1) + 1e-8)
        L_cone = jnp.mean(jax.nn.relu(6.5 - d_cone) ** 2)

        loop_geom = 0.25 * (4.0 * L_U_close + 2.0 * L_co_dir + 3.0 * L_halfspace + 1.5 * L_cone)

        # Globularity + anti-2-helix-hairpin inertia anisotropy (lambda1/lambda3 <= 3.2) + long-range contacts
        x_centered = CA_A - COM_A[None, :]
        rg_A = jnp.sqrt(jnp.mean(jnp.sum(x_centered ** 2, axis=-1)) + 1e-8)
        L_Rg = _huber_sq(jax.nn.relu(rg_A - 13.0), delta=3.0, scale=1.2)

        cov = (x_centered.T @ x_centered) / float(L_c) + eig_jitter
        evals = _eigvals_3x3_pure(cov)
        aniso = evals[2] / jnp.maximum(evals[0], 1e-3)
        L_aniso = _huber_sq(jax.nn.relu(aniso - 3.2), delta=3.0, scale=1.0)

        d_ca_a = jnp.sqrt(jnp.sum((CA_A[:, None, :] - CA_A[None, :, :]) ** 2, axis=-1) + 1e-8)
        n_lr = 0.5 * jnp.sum(jax.nn.sigmoid((8.0 - d_ca_a) / 0.5) * lr_mask)
        L_lr = _huber_sq(jax.nn.relu(18.0 - n_lr), delta=6.0, scale=4.0)

        d_AB = jnp.sqrt(jnp.sum((CA_A[:, None, :] - CA_B[None, :, :]) ** 2, axis=-1) + 1e-8)
        tag_nbr_A = jnp.sum(jax.nn.sigmoid((8.0 - jnp.min(d_AB, axis=1)) / 0.5))
        L_no_swallow = _huber_sq(jax.nn.relu(tag_nbr_A - 22.0), delta=6.0, scale=4.0)

        dir_AB = _safe_norm(COM_B - COM_A)
        cos_back = _softmin(jnp.stack([jnp.dot(_safe_norm(CA_A[0] - COM_A), dir_AB), jnp.dot(_safe_norm(CA_A[-1] - COM_A), dir_AB)]), tau=0.10)
        L_backside = jax.nn.relu(cos_back - (-0.3502)) ** 2

        seq_p = aux["seq"]["pseudo"][0]
        f_AG = jnp.mean(jnp.sum(seq_p[:L_c, ag_idxs], axis=-1))
        f_VILMFWY = jnp.mean(jnp.sum(seq_p[:L_c, vilmfwy_idxs], axis=-1))
        L_comp = 2.0 * (jax.nn.relu(f_AG - 0.20) ** 2 + jax.nn.relu(0.30 - f_VILMFWY) ** 2)

        f_VILFY_B = jnp.mean(jnp.sum(seq_p[L_c:, vilfy_idxs], axis=-1))
        f_DERSTNQ_B = jnp.mean(jnp.sum(seq_p[L_c + 2 : L_c + 12, derstnq_idxs], axis=-1))
        L_tag_comp = 2.0 * (jax.nn.relu(f_VILFY_B - 0.36) ** 2 + jax.nn.relu(0.28 - f_DERSTNQ_B) ** 2)

        core_geom = 0.50 * (L_Rg + 1.5 * L_aniso + 0.8 * L_lr + 0.5 * L_no_swallow + L_backside + L_comp + L_tag_comp)

        return {
            "con_c": con_c,
            "i_con": i_con,
            "i_pae": i_pae,
            "i_ptm": i_ptm_loss,
            "holo_ptm": holo_ptm_loss,
            "cat_geom": cat_geom,
            "loop_geom": loop_geom,
            "core_geom": core_geom,
        }

    return loss_callback


def make_apo_loss_callback_v32(L_c: int):
    """Pure-JAX apo1x monomer loss with stop_gradient(R) Kabsch RMSD + distance-matrix Huber + Rg <= 13 A."""
    import jax
    import jax.numpy as jnp

    def _huber_sq(err, delta=3.0, scale=1.0):
        e = err / scale
        d = delta / scale
        return jnp.where(e <= d, e * e, 2.0 * d * e - d * d)

    def _det3_pure(m):
        return (
            m[0, 0] * (m[1, 1] * m[2, 2] - m[1, 2] * m[2, 1])
            - m[0, 1] * (m[1, 0] * m[2, 2] - m[1, 2] * m[2, 0])
            + m[0, 2] * (m[1, 0] * m[2, 1] - m[1, 1] * m[2, 0])
        )

    def _eigvals_3x3_pure(c):
        q = jnp.trace(c) / 3.0
        c_dev = c - q * jnp.eye(3, dtype=c.dtype)
        p2 = jnp.sum(c_dev * c_dev) / 6.0
        p = jnp.sqrt(jnp.maximum(p2, 1e-12))
        b = c_dev / p
        r = jnp.clip(0.5 * _det3_pure(b), -1.0 + 1e-6, 1.0 - 1e-6)
        phi = jnp.arccos(r) / 3.0
        e1 = q + 2.0 * p * jnp.cos(phi)
        e3 = q + 2.0 * p * jnp.cos(phi + 2.0 * jnp.pi / 3.0)
        e2 = 3.0 * q - e1 - e3
        return jnp.stack([e3, e2, e1])

    def apo_loss_callback(inputs, outputs, aux):
        pos = outputs["structure_module"]["final_atom_positions"]
        ca_apo = pos[:L_c, A37_CA]
        ca_holo_ref = jnp.asarray(inputs["holo_ca_ref"], dtype=jnp.float32)

        com_apo = jnp.mean(ca_apo, axis=0, keepdims=True)
        com_holo = jnp.mean(ca_holo_ref, axis=0, keepdims=True)
        p = ca_apo - com_apo
        q = ca_holo_ref - com_holo

        # Pure-JAX Horn 4x4 quaternion Kabsch rotation wrapped in stop_gradient (zero cuSolver, zero SVD NaNs)
        def _kabsch_rot(p_mat, q_mat):
            h = p_mat.T @ q_mat
            sxx, sxy, sxz = h[0, 0], h[0, 1], h[0, 2]
            syx, syy, syz = h[1, 0], h[1, 1], h[1, 2]
            szx, szy, szz = h[2, 0], h[2, 1], h[2, 2]
            n_mat = jnp.array([
                [sxx + syy + szz, syz - szy, szx - sxz, sxy - syx],
                [syz - szy, sxx - syy - szz, sxy + syx, szx + sxz],
                [szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy],
                [sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz],
            ], dtype=p_mat.dtype)
            v_mat = jnp.eye(4, dtype=p_mat.dtype)
            a_mat = n_mat
            for _ in range(8):
                for p_i, q_i in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                    app, aqq, apq = a_mat[p_i, p_i], a_mat[q_i, q_i], a_mat[p_i, q_i]
                    tau = (aqq - app) / (2.0 * jnp.where(jnp.abs(apq) > 1e-12, apq, 1e-12))
                    t = jnp.where(
                        jnp.abs(apq) <= 1e-12,
                        0.0,
                        jnp.sign(tau) / (jnp.abs(tau) + jnp.sqrt(1.0 + tau * tau)),
                    )
                    c = 1.0 / jnp.sqrt(1.0 + t * t)
                    s = t * c
                    rp, rq = a_mat[p_i], a_mat[q_i]
                    a_mat = a_mat.at[p_i].set(c * rp - s * rq).at[q_i].set(s * rp + c * rq)
                    cp, cq = a_mat[:, p_i], a_mat[:, q_i]
                    a_mat = a_mat.at[:, p_i].set(c * cp - s * cq).at[:, q_i].set(s * cp + c * cq)
                    vp, vq = v_mat[:, p_i], v_mat[:, q_i]
                    v_mat = v_mat.at[:, p_i].set(c * vp - s * vq).at[:, q_i].set(s * vp + c * vq)
            quat = v_mat[:, jnp.argmax(jnp.diag(a_mat))]
            w, x, y, z = quat[0], quat[1], quat[2], quat[3]
            return jnp.array([
                [1.0 - 2.0 * (y * y + z * z), 2.0 * (x * y - w * z), 2.0 * (x * z + w * y)],
                [2.0 * (x * y + w * z), 1.0 - 2.0 * (x * x + z * z), 2.0 * (y * z - w * x)],
                [2.0 * (x * z - w * y), 2.0 * (y * z + w * x), 1.0 - 2.0 * (x * x + y * y)],
            ], dtype=p_mat.dtype)

        rot_sg = jax.lax.stop_gradient(_kabsch_rot(p, q))
        rmsd = jnp.sqrt(jnp.mean(jnp.sum((p @ rot_sg.T - q) ** 2, axis=-1)) + 1e-8)

        # Clipped CA-CA distance-matrix Huber loss for smooth gradient flow
        d_apo_mat = jnp.sqrt(jnp.sum((ca_apo[:, None, :] - ca_apo[None, :, :]) ** 2, axis=-1) + 1e-6)
        d_holo_mat = jnp.sqrt(jnp.sum((ca_holo_ref[:, None, :] - ca_holo_ref[None, :, :]) ** 2, axis=-1) + 1e-6)
        dmat_err = jnp.mean(_huber_sq(jnp.abs(d_apo_mat - d_holo_mat), delta=3.0, scale=1.5))

        L_apo_holo_rmsd = _huber_sq(rmsd, delta=3.0, scale=1.0) + 0.5 * dmat_err
        rg_apo = jnp.sqrt(jnp.mean(jnp.sum(p ** 2, axis=-1)) + 1e-8)
        L_apo_rg = _huber_sq(jax.nn.relu(rg_apo - 13.0), delta=3.0, scale=1.2)
        L_apo_ptm = 1.0 - aux["ptm"]

        return {
            "apo_ptm": L_apo_ptm,
            "apo_holo_rmsd": L_apo_holo_rmsd,
            "apo_rg": L_apo_rg,
        }

    return apo_loss_callback


def _combine_grads_pcgrad(
    g_holo: np.ndarray,
    g_apo_A: np.ndarray,
    L_c: int,
    fix_pos_arr: np.ndarray,
    w_holo_A: float = 1.0,
    w_apo_A: float = 1.0,
    w_holo_B: float = 1.0,
) -> np.ndarray:
    """Independent per-chain unit-L2 normalization + PCGrad projection when dot(u_holo_A, u_apo_A) < 0."""
    g_h_A = np.array(g_holo[:, :L_c, :], dtype=np.float32, copy=True)
    g_h_B = np.array(g_holo[:, L_c:, :], dtype=np.float32, copy=True)
    g_a_A = np.array(g_apo_A, dtype=np.float32, copy=True)

    # Zero fixed catalytic positions & Cys channel
    g_h_A[:, :, AA_IDX["C"]] = 0.0
    g_a_A[:, :, AA_IDX["C"]] = 0.0
    g_h_B[:, :, AA_IDX["C"]] = 0.0
    for p_idx in fix_pos_arr:
        if p_idx < L_c:
            g_h_A[:, p_idx, :] = 0.0
            g_a_A[:, p_idx, :] = 0.0
        else:
            g_h_B[:, p_idx - L_c, :] = 0.0

    # Replace any non-finite grads safely (should be 0 under stop_gradient)
    g_h_A = np.nan_to_num(g_h_A, nan=0.0, posinf=0.0, neginf=0.0)
    g_a_A = np.nan_to_num(g_a_A, nan=0.0, posinf=0.0, neginf=0.0)
    g_h_B = np.nan_to_num(g_h_B, nan=0.0, posinf=0.0, neginf=0.0)

    u_hA = g_h_A / max(1e-8, float(np.linalg.norm(g_h_A)))
    u_aA = g_a_A / max(1e-8, float(np.linalg.norm(g_a_A)))
    u_hB = g_h_B / max(1e-8, float(np.linalg.norm(g_h_B)))

    dot_ha = float(np.sum(u_hA * u_aA))
    if dot_ha < 0.0:
        u_aA_proj = u_aA - (dot_ha / max(1e-8, float(np.sum(u_hA * u_hA)))) * u_hA
        u_hA_proj = u_hA - (dot_ha / max(1e-8, float(np.sum(u_aA * u_aA)))) * u_aA
    else:
        u_aA_proj, u_hA_proj = u_aA, u_hA

    g_comb_A = w_holo_A * u_hA_proj + w_apo_A * u_aA_proj
    g_comb_B = w_holo_B * u_hB
    return np.concatenate([g_comb_A, g_comb_B], axis=1)


def run_one_trajectory_v32(
    cfg: Dict[str, Any],
    out_dir: Path,
    dry_test: bool = False,
) -> Dict[str, Any]:
    """Run one coupled dual-pass Holo+Apo ColabDesign v3.2 trajectory."""
    import jax
    from colabdesign import mk_afdesign_model
    from colabdesign.af.prep import get_multi_id

    t_traj0 = time.time()
    traj_dir = out_dir / "trajs" / cfg["traj_id"]
    traj_dir.mkdir(parents=True, exist_ok=True)
    raw_pdb = traj_dir / "raw.pdb"
    clean_pdb = traj_dir / "holo_clean.pdb"
    meta_json = traj_dir / "meta.json"
    traj_summary_json = traj_dir / "traj_summary.json"

    if clean_pdb.exists() and meta_json.exists() and traj_summary_json.exists() and not dry_test:
        return json.loads(traj_summary_json.read_text())

    L_c = int(cfg["L_c"])
    L_t = int(cfg["L_t"])
    L_tot = L_c + L_t
    chem = str(cfg["chemistry"])
    i_cat = int(cfg["i_cat_0"])
    i_glu = int(cfg["i_glu_0"])
    tag_cat_0 = int(cfg["tag_cat_0"])
    idx_K = i_cat if chem == "MC_4H_std" else (L_c + tag_cat_0)
    idx_E = i_glu
    idx_D = (L_c + tag_cat_0) if chem == "MC_4H_std" else i_cat

    bias_arr = build_sequence_bias(cfg)
    wt_aa = np.full(L_tot, -1, dtype=int)
    wt_aa[idx_K] = AA_IDX["K"]
    wt_aa[idx_E] = AA_IDX["E"]
    wt_aa[idx_D] = AA_IDX["D"]
    fix_pos_arr = np.array(sorted([idx_K, idx_E, idx_D]), dtype=int)

    # 1. Build Holo AF2-Multimer-v3 model
    holo_weights = {
        "con": 0.0,
        "helix": 0.0,
        "exp_res": 0.0,
        "plddt": 2.0,
        "pae": 1.0,
        "con_c": 2.5,
        "i_con": 2.0,
        "i_pae": 2.0,
        "i_ptm": 2.5,
        "holo_ptm": 2.0,
        "cat_geom": 1.4,
        "loop_geom": 1.2,
        "core_geom": 1.2,
    }
    holo_model = mk_afdesign_model(
        protocol="hallucination",
        use_multimer=True,
        data_dir=AF2_DATA_DIR,
        loss_callback=make_holo_loss_callback_v32(cfg),
    )
    holo_model.prep_inputs(length=L_tot)
    holo_model._opt["weights"].update(holo_weights)
    holo_model.opt["weights"].update(holo_weights)
    holo_model._wt_aatype = wt_aa
    holo_model._opt["fix_pos"] = fix_pos_arr
    holo_model.opt["fix_pos"] = fix_pos_arr
    holo_model.restart(
        seed=int(cfg["seed"]),
        opt={"num_recycles": 1, "norm_seq_grad": False, "learning_rate": 0.1},
        weights=holo_weights,
        bias=bias_arr,
    )
    holo_model._lengths = [L_c, L_t]
    holo_model._inputs["residue_index"] = np.concatenate([np.arange(L_c), np.arange(L_t)])
    holo_model._inputs.update(get_multi_id([L_c, L_t], homooligomer=False))
    holo_model._inputs["bias"] = bias_arr

    # 2. Build Apo AF2-Monomer model
    apo_weights = {
        "con": 0.0,
        "helix": 0.0,
        "exp_res": 0.0,
        "plddt": 2.0,
        "pae": 1.5,
        "apo_ptm": 2.5,
        "apo_holo_rmsd": 2.0,
        "apo_rg": 2.5,
    }
    apo_model = mk_afdesign_model(
        protocol="hallucination",
        use_multimer=False,
        use_templates=False,
        data_dir=AF2_DATA_DIR,
        model_names=["model_1_ptm", "model_2_ptm"],
        loss_callback=make_apo_loss_callback_v32(L_c),
    )
    apo_model.prep_inputs(length=L_c)
    apo_model._opt["weights"].update(apo_weights)
    apo_model.opt["weights"].update(apo_weights)
    apo_model._wt_aatype = wt_aa[:L_c]
    apo_fix = np.array([p for p in fix_pos_arr if p < L_c], dtype=int)
    apo_model._opt["fix_pos"] = apo_fix
    apo_model.opt["fix_pos"] = apo_fix
    apo_model.restart(
        seed=int(cfg["seed"]) + 1,
        opt={"num_recycles": 1, "norm_seq_grad": False},
        weights=apo_weights,
        bias=bias_arr[:L_c],
    )
    apo_model._inputs["bias"] = bias_arr[:L_c]
    apo_model._inputs["holo_ca_ref"] = np.zeros((L_c, 3), dtype=np.float32)

    # Step-0 verification
    aux0_h = holo_model.run(num_models=1, models=[0], backprop=True, return_aux=True)
    loss0_h = float(aux0_h["log"]["loss"])
    mask0 = np.asarray(aux0_h["atom_mask"])
    assert int(mask0[idx_K, A37_NZ]) == 1, f"Step-0 mask[K={idx_K}, NZ] != 1"
    assert int(mask0[idx_E, A37_OE1]) == 1, f"Step-0 mask[E={idx_E}, OE1] != 1"
    assert int(mask0[idx_D, A37_OD1]) == 1, f"Step-0 mask[D={idx_D}, OD1] != 1"

    def _dual_step(soft: float, hard: float, temp: float, num_recycles: int, n_holo_models: int, lr_scale: float = 1.0, save_best: bool = False) -> Tuple[float, float]:
        holo_model.opt["soft"] = soft
        holo_model.opt["hard"] = hard
        holo_model.opt["temp"] = temp
        holo_model.opt["num_recycles"] = num_recycles
        apo_model.opt["soft"] = soft
        apo_model.opt["hard"] = hard
        apo_model.opt["temp"] = temp
        apo_model.opt["num_recycles"] = num_recycles

        aux_h = holo_model.run(num_models=n_holo_models, sample_models=True, models=[0, 1, 2, 3, 4], backprop=True, return_aux=True)
        holo_ca = np.asarray(aux_h["atom_positions"][:L_c, A37_CA], dtype=np.float32)
        apo_model._inputs["holo_ca_ref"] = holo_ca
        apo_model._params["seq"] = np.array(holo_model._params["seq"][:, :L_c, :], copy=True)

        aux_a = apo_model.run(num_models=1, sample_models=True, models=[0, 1], backprop=True, return_aux=True)
        l_h = float(aux_h["log"]["loss"])
        l_a = float(aux_a["log"]["loss"])
        if not (math.isfinite(l_h) and math.isfinite(l_a)):
            raise RuntimeError(f"Non-finite dual loss: holo={l_h}, apo={l_a}")

        g_comb = _combine_grads_pcgrad(
            np.asarray(aux_h["grad"]["seq"]),
            np.asarray(aux_a["grad"]["seq"]),
            L_c=L_c,
            fix_pos_arr=fix_pos_arr,
        )
        holo_model._state, upd = holo_model._optimizer(holo_model._state, {"seq": g_comb}, holo_model._params)
        lr = holo_model.opt["learning_rate"] * lr_scale
        holo_model._params = jax.tree_util.tree_map(lambda x, g: x - lr * g, holo_model._params, upd)

        joint_loss = l_h + 0.7 * l_a
        if save_best:
            best_m = holo_model._tmp["best"].get("joint_metric", 1e18)
            if joint_loss < best_m:
                holo_model._tmp["best"]["joint_metric"] = joint_loss
                holo_model._tmp["best"]["aux"] = dict(aux_h)
                holo_model._tmp["best"]["apo_aux"] = dict(aux_a)
                holo_model._tmp["best"]["seq_logits"] = np.array(holo_model._params["seq"], copy=True)
        holo_model._k += 1
        return l_h, l_a

    # Two-Phase Curriculum (150 total steps: 60 logit + 74 annealed soft + 16 joint semigreedy)
    phase1_steps = 60
    phase2_steps = 74
    semi_steps = 16
    semi_tries = 4

    print(f"[{cfg['traj_id']}] Phase 1 ({phase1_steps} logit steps, recycles=1)...", flush=True)
    for k in range(phase1_steps):
        soft_val = float(k + 1) / float(phase1_steps)
        lh, la = _dual_step(soft=soft_val, hard=0.0, temp=1.0, num_recycles=1, n_holo_models=1, lr_scale=1.0, save_best=False)
        if (k + 1) % 20 == 0:
            print(f"  P1 step {k+1}/{phase1_steps}: L_holo={lh:.3f} L_apo={la:.3f} apo_ptm={float(apo_model.aux['log'].get('ptm',0)):.3f}", flush=True)

    print(f"[{cfg['traj_id']}] Phase 2 ({phase2_steps} annealed soft steps, recycles=2)...", flush=True)
    for k in range(phase2_steps):
        frac = float(k) / max(1, phase2_steps - 1)
        temp_val = 1.0 - 0.8 * frac  # 1.0 -> 0.2
        lh, la = _dual_step(soft=1.0, hard=0.0, temp=temp_val, num_recycles=2, n_holo_models=1, lr_scale=1.0, save_best=True)
        if (k + 1) % 25 == 0 or (k + 1) == phase2_steps:
            print(f"  P2 step {k+1}/{phase2_steps}: T={temp_val:.2f} L_holo={lh:.3f} L_apo={la:.3f} apo_ptm={float(apo_model.aux['log'].get('ptm',0)):.3f}", flush=True)

    # Restore best soft sequence for Stage-2 joint (holo + apo) semigreedy
    if "seq_logits" in holo_model._tmp["best"]:
        holo_model._params["seq"] = holo_model._tmp["best"]["seq_logits"]
    best_aux_h = holo_model._tmp["best"].get("aux", holo_model.aux)
    seq = np.asarray(best_aux_h["seq"]["logits"].argmax(-1))
    seq_logits_ref = np.asarray(best_aux_h["seq"]["logits"])
    plddt_vec = np.asarray(best_aux_h["plddt"])
    holo_model.opt["num_recycles"] = 2
    apo_model.opt["num_recycles"] = 2

    print(f"[{cfg['traj_id']}] Phase 3 ({semi_steps} joint holo+apo semigreedy steps)...", flush=True)
    best_joint = float(holo_model._tmp["best"].get("joint_metric", 1e18))
    best_seq = seq.copy()
    for sg_i in range(semi_steps):
        trials = []
        for _ in range(semi_tries):
            mut_seq = np.asarray(holo_model._mutate(seq=seq, plddt=plddt_vec, logits=seq_logits_ref + bias_arr))
            aux_th = holo_model.predict(seq=mut_seq, return_aux=True, num_models=2, models=[0, 1], verbose=False)
            apo_model._inputs["holo_ca_ref"] = np.asarray(aux_th["atom_positions"][:L_c, A37_CA], dtype=np.float32)
            aux_ta = apo_model.predict(seq=mut_seq[..., :L_c], return_aux=True, num_models=1, models=[0], verbose=False)
            jl = float(aux_th["loss"]) + 0.7 * float(aux_ta["loss"])
            trials.append((jl, mut_seq, aux_th, aux_ta))
        trials.sort(key=lambda x: x[0])
        jl_top, seq_top, aux_ht, aux_at = trials[0]
        if jl_top <= best_joint or sg_i == 0:
            seq = seq_top
            plddt_vec = np.asarray(aux_ht["plddt"])
            if jl_top < best_joint:
                best_joint = jl_top
                best_seq = seq_top.copy()
                best_aux_h = aux_ht

    # Final 5-model holo + 2-model apo evaluation on best_seq
    holo_model.set_seq(seq=best_seq, bias=bias_arr)
    aux_end = holo_model.predict(seq=best_seq, return_aux=True, num_models=3 if dry_test else 5, num_recycles=3, verbose=False)
    holo_model.aux = aux_end
    loss_end = float(aux_end["loss"])
    if not math.isfinite(loss_end):
        raise RuntimeError(f"Non-finite final loss in {cfg['traj_id']}")

    holo_model.save_pdb(str(raw_pdb))
    _clean_colabdesign_pdb(raw_pdb, clean_pdb, L_c, L_t)

    full_seq = "".join(AA_ORDER[int(i)] for i in best_seq.reshape(-1))
    seq_a, seq_b = full_seq[:L_c], full_seq[L_c:]
    assert "C" not in full_seq, f"Cys appeared in {cfg['traj_id']}"
    if chem == "MC_4H_std":
        assert "K" not in seq_b and seq_a[i_cat] == "K" and seq_a[i_glu] == "E" and seq_b[tag_cat_0] == "D"
    else:
        assert seq_a[i_cat] == "D" and seq_a[i_glu] == "E" and seq_b[tag_cat_0] == "K"

    # Immediate apo1x check using apo_model
    apo_pdb = traj_dir / "apo1x_af2_mono.pdb"
    apo_model._inputs["holo_ca_ref"] = np.asarray(aux_end["atom_positions"][:L_c, A37_CA], dtype=np.float32)
    aux_apo_end = apo_model.predict(seq=best_seq[..., :L_c], return_aux=True, num_models=2, num_recycles=3, verbose=False)
    apo_model.save_pdb(str(apo_pdb))
    ca_holo_end = np.asarray(aux_end["atom_positions"][:L_c, A37_CA], dtype=np.float64)
    ca_apo_end = np.asarray(aux_apo_end["atom_positions"][:L_c, A37_CA], dtype=np.float64)
    apo_holo_rmsd = _kabsch_ca_rmsd(ca_apo_end, ca_holo_end)
    apo_ptm = float(aux_apo_end["log"].get("ptm", 0.0))
    apo_plddt = float(aux_apo_end["log"].get("plddt", 0.0))
    rg_apo = float(np.sqrt(np.mean(np.sum((ca_apo_end - ca_apo_end.mean(axis=0)) ** 2, axis=-1))))

    pos_end = np.asarray(aux_end["atom_positions"], dtype=np.float64)
    geom = _measure_trajectory_geometry(pos_end, cfg)
    aniso = _compute_ca_anisotropy_np(ca_holo_end)

    cat_aa = "D" if chem == "MC_4H_inv" else "K"
    tag_cat_aa = "K" if chem == "MC_4H_inv" else "D"
    meta = {
        "subtrack": "armB_colabdesign_v32",
        "chemistry": chem,
        "mode": "templated_2chain",
        "generator": "colabdesign_v32",
        "target_catcher_len": L_c,
        "n_turn_cut": 0,
        "tag_len": L_t,
        "triad_catcher_res": [i_cat + 1, i_glu + 1],
        "oxy_catcher_res": None,
        "s_adj_catcher_res": [],
        "expected_catcher_aa": {str(i_cat + 1): cat_aa, str(i_glu + 1): "E"},
        "cat_tag_res": tag_cat_0 + 1,
        "expected_tag_aa": {str(tag_cat_0 + 1): tag_cat_aa},
        "self_lock_ban_aa": "K" if chem == "MC_4H_inv" else "D",
    }
    meta_json.write_text(json.dumps(meta, indent=2) + "\n")

    wall_s = time.time() - t_traj0
    summary = {
        **cfg,
        "raw_pdb": str(raw_pdb),
        "clean_pdb": str(clean_pdb),
        "meta_json": str(meta_json),
        "apo1x_af2_pdb": str(apo_pdb),
        "catcher_seq": seq_a,
        "tag_seq": seq_b,
        "loss_step0": round(loss0_h, 4),
        "loss_end": round(loss_end, 4),
        "af2_ptm": round(float(aux_end["log"].get("ptm", 0.0)), 4),
        "af2_i_ptm": round(float(aux_end["log"].get("i_ptm", 0.0)), 4),
        "af2_plddt": round(float(aux_end["log"].get("plddt", 0.0)), 4),
        "apo1x_af2_ptm": round(apo_ptm, 4),
        "apo1x_af2_plddt": round(apo_plddt, 4),
        "apo1x_af2_rmsd": round(apo_holo_rmsd, 3),
        "rg_apo_A": round(rg_apo, 2),
        "ca_anisotropy": round(aniso, 3),
        "step0_mask_K_NZ": int(mask0[idx_K, A37_NZ]),
        "step0_mask_E_OE1": int(mask0[idx_E, A37_OE1]),
        "step0_mask_D_OD1": int(mask0[idx_D, A37_OD1]),
        "apo1x_prescreen_pass": bool(apo_ptm >= 0.70 and apo_holo_rmsd <= 1.8 and aniso <= 3.2),
        "wall_sec": round(wall_s, 1),
        **geom,
    }
    traj_summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def run_armb_v32_pipeline(
    out_root: Path,
    ref_pdb_dir: Path,
    sfgfp_pdb: Path,
    halotag_pdb: Path,
    dry_test: bool = False,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    if not dry_test and (out_root / "armB_top12.json").exists():
        print(f"[Arm B v3.2] Resume-skip: {out_root / 'armB_top12.json'} exists", flush=True)
        return 0

    cfgs = build_armb_v32_configs()
    if dry_test:
        r = run_one_trajectory_v32(cfgs[0], out_root, dry_test=True)
        print("[Arm B v3.2 Dry Test Result]", json.dumps(r, indent=2), flush=True)
        assert math.isfinite(r["loss_end"]) and math.isfinite(r["apo1x_af2_ptm"]), "Non-finite metrics!"
        assert r["step0_mask_K_NZ"] == 1 and r["step0_mask_E_OE1"] == 1 and r["step0_mask_D_OD1"] == 1, "Step-0 mask failed"
        assert r["apo1x_af2_ptm"] >= 0.65, f"apo1x_ptm={r['apo1x_af2_ptm']} < 0.65"
        assert r["apo1x_af2_rmsd"] <= 1.8, f"apo_holo_rmsd={r['apo1x_af2_rmsd']} > 1.8"
        assert r["dKA"] <= 3.5, f"dKA={r['dKA']} > 3.5"
        assert r["d_glu_k"] <= 3.5 and r["d_glu_od2"] <= 3.8, f"Glu reach failed: d_glu_k={r['d_glu_k']}, d_glu_od2={r['d_glu_od2']}"
        assert r["d_NC"] <= 7.5, f"d_NC={r['d_NC']} > 7.5"
        assert r["ca_anisotropy"] <= 3.2, f"ca_anisotropy={r['ca_anisotropy']} > 3.2"
        assert r["halfspace_max_A"] <= 1.5 and r["rg_apo_A"] <= 13.5, f"hs={r['halfspace_max_A']} rg_apo={r['rg_apo_A']}"
        assert r["wall_sec"] <= 600.0, f"wall_sec={r['wall_sec']} > 600s"
        print("ARMB_V32_DRY_TEST_PASS", flush=True)
        return 0

    print(f"[Arm B v3.2] Running {len(cfgs)} coupled dual-pass trajectories...", flush=True)
    trajs: List[Dict[str, Any]] = []
    for c in cfgs:
        try:
            trajs.append(run_one_trajectory_v32(c, out_root, dry_test=False))
        except Exception as exc:
            print(f"[WARN] Arm B v3.2 trajectory {c['traj_id']} failed: {exc}", flush=True)
    if not trajs:
        raise RuntimeError("[Arm B v3.2] 0 trajectories succeeded")

    trajs.sort(
        key=lambda r: (
            int(r["apo1x_af2_ptm"] >= 0.65 and r["dKA"] <= 3.8 and r["d_glu_k"] <= 4.0),
            r["apo1x_af2_ptm"] + r["af2_i_ptm"] - 0.1 * r["apo1x_af2_rmsd"] - 0.15 * max(0.0, r["d_glu_k"] - 3.2),
        ),
        reverse=True,
    )
    (out_root / "armB_v32_trajectories_screened.json").write_text(json.dumps(trajs, indent=2) + "\n")

    mpnn_script = str(WAVE2B_DIR / "multistate_mpnn_v31.py")
    all_candidates: List[Dict[str, Any]] = []
    for bb in trajs:
        tid = bb["traj_id"]
        clean_pdb = Path(bb["clean_pdb"])
        meta_json = Path(bb["meta_json"])
        for branch, polish_only, ns1, ns2 in (
            ("B-MPNN", False, 8, 2),
            ("B-Polished", True, 1, 2),
        ):
            bdir = out_root / "mpnn_branches" / tid / branch
            mjson = bdir / "multistate_designs.json"
            try:
                if not mjson.exists():
                    cmd = [
                        MPNN_PYTHON, mpnn_script,
                        "--pdb", str(clean_pdb),
                        "--meta-json", str(meta_json),
                        "--out-dir", str(bdir),
                        "--num-s1-seqs", str(ns1),
                        "--num-s2-seqs", str(ns2),
                        "--seed", str(bb["seed"]),
                    ]
                    if polish_only:
                        cmd.append("--polish-only")
                    subprocess.run(cmd, check=True)
                recs = json.loads(mjson.read_text())
            except Exception as exc:
                print(f"[WARN] Arm B v3.2 MPNN {tid}/{branch} failed: {exc}", flush=True)
                continue
            for k, rec in enumerate(recs[:3], 1):
                all_candidates.append({
                    "design_id": f"{tid}__{branch}__s{k:02d}",
                    "arm": "ArmB_v32",
                    "branch": branch,
                    "backbone_id": tid,
                    "subtrack": f"armB_{bb['topo_order']}",
                    "chemistry": bb["chemistry"],
                    "mode": "templated_2chain",
                    "generator": "colabdesign_v32",
                    "meta_json": str(meta_json),
                    "pdb_path": rec["pdb_path"],
                    "catcher_seq": rec["catcher_seq"],
                    "tag_seq": rec["tag_seq"],
                    "apo1x_af2_ptm": bb["apo1x_af2_ptm"],
                    "apo1x_af2_rmsd": bb["apo1x_af2_rmsd"],
                    "af2_i_ptm": bb["af2_i_ptm"],
                    "d_glu_k_bb": bb["d_glu_k"],
                    "ca_anisotropy": bb["ca_anisotropy"],
                })

    from score_wave2_v31 import score_complex_v31

    scored_rows: List[Dict[str, Any]] = []
    for c in all_candidates:
        try:
            sc = score_complex_v31(
                Path(c["pdb_path"]),
                subtrack=c["subtrack"],
                ref_pdb_dir=ref_pdb_dir,
                sfgfp_pdb=sfgfp_pdb,
                halotag_pdb=halotag_pdb,
            )
            scored_rows.append({**c, **sc})
        except Exception as exc:
            print(f"[WARN] Arm B v3.2 scoring failed for {c['design_id']}: {exc}", flush=True)

    scored_rows.sort(
        key=lambda r: (
            int(r["PASS_ALL"]),
            int(r["triad_found"] and float(r["d_ka_design_A"]) <= 3.8 and float(r["d_glu_k_bb"]) <= 4.0),
            int(r["fto_pass"]),
            int(r["halfspace_pass"]),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]) + int(r["geom_pass"]),
            round(float(r["apo1x_af2_ptm"]) + float(r["af2_i_ptm"]) - 0.5 * float(r["catcher_max_sym_tm"]), 4),
        ),
        reverse=True,
    )
    (out_root / "armB_v32_all_scored.json").write_text(json.dumps(scored_rows, indent=2) + "\n")

    eligible = [r for r in scored_rows if r["triad_found"] and int(r["cys_catcher"]) == 0 and r["tag_seq"].count("C") == 0]
    if len(eligible) < 12:
        eligible = list(scored_rows)

    selected: List[Dict[str, Any]] = []
    used_ids: set[str] = set()
    bb_cnt: Dict[str, int] = defaultdict(int)
    for branch, quota in (("B-MPNN", 9), ("B-Polished", 3)):
        pool = [r for r in eligible if r["branch"] == branch]
        added = 0
        for cap_bb in (1, 2, 99):
            for r in pool:
                if added >= quota:
                    break
                if r["design_id"] in used_ids or bb_cnt[r["backbone_id"]] >= cap_bb:
                    continue
                selected.append(r)
                used_ids.add(r["design_id"])
                bb_cnt[r["backbone_id"]] += 1
                added += 1
    for r in eligible:
        if len(selected) >= 12:
            break
        if r["design_id"] not in used_ids:
            selected.append(r)
            used_ids.add(r["design_id"])

    top12_p = out_root / "armB_top12.json"
    top12_p.write_text(json.dumps(selected[:12], indent=2) + "\n")
    print(f"[Arm B v3.2] COMPLETE in {time.time() - t0:.1f}s -> {len(selected[:12])} designs ({top12_p})", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave3_v32/armB_v32"))
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_armb_v32_pipeline(args.out_root, args.ref_pdb_dir, args.sfgfp_pdb, args.halotag_pdb, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
