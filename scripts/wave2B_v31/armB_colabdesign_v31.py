#!/usr/bin/env python3
"""Wave-2B v3.1 Arm B: ColabDesign AF2-Multimer-v3 Co-Hallucination (Fixes B1-B5 + Carbon Guards 1-2).

Run under `<DATA_ROOT>/miniforge3/envs/af2/bin/python` on `work:0` A100.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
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
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for p in (str(SCRIPT_DIR), str(WAVE2_V30_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

AF2_DATA_DIR = "<DATA_ROOT>/pd/weights/af2"
AF2_PYTHON = "<DATA_ROOT>/miniforge3/envs/af2/bin/python"
MPNN_PYTHON = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"

# Verified atom37 indices (ColabDesign residue_constants.atom_order)
A37_N = 0
A37_CA = 1
A37_C = 2
A37_CB = 3
A37_O = 4
A37_CG = 5
A37_CD = 11
A37_OD1 = 16
A37_OD2 = 17
A37_CE = 19
A37_OE1 = 26
A37_OE2 = 27
A37_NZ = 35

AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {aa: i for i, aa in enumerate(AA_ORDER)}
AG_IDXS = [AA_IDX["A"], AA_IDX["G"]]
VILMFWY_IDXS = [AA_IDX[a] for a in "VILMFWY"]
VILFY_IDXS = [AA_IDX[a] for a in "VILFY"]
DERSTNQ_IDXS = [AA_IDX[a] for a in "DERSTNQ"]


def build_armb_trajectory_configs() -> List[Dict[str, Any]]:
    """20 trajectories: 50% std (i_cat < i_E) / 50% inv (i_E < i_cat); 75% MC_4H_std / 25% MC_4H_inv."""
    configs: List[Dict[str, Any]] = []
    # 10 standard topology (i_cat < i_E): 7 MC_4H_std + 3 MC_4H_inv
    std_specs = [
        (96, (22, 66), "MC_4H_std"),
        (96, (26, 70), "MC_4H_std"),
        (88, (18, 56), "MC_4H_std"),
        (104, (16, 72), "MC_4H_std"),
        (104, (30, 74), "MC_4H_std"),
        (96, (18, 62), "MC_4H_std"),
        (88, (22, 60), "MC_4H_std"),
        (96, (22, 66), "MC_4H_inv"),
        (88, (18, 56), "MC_4H_inv"),
        (104, (26, 74), "MC_4H_inv"),
    ]
    # 10 FTO-immune inverted topology (i_E < i_cat): 8 MC_4H_std + 2 MC_4H_inv
    inv_specs = [
        (96, (20, 64), "MC_4H_std"),
        (96, (28, 72), "MC_4H_std"),
        (88, (18, 60), "MC_4H_std"),
        (104, (24, 68), "MC_4H_std"),
        (104, (22, 74), "MC_4H_std"),
        (96, (24, 68), "MC_4H_std"),
        (88, (20, 58), "MC_4H_std"),
        (104, (28, 76), "MC_4H_std"),
        (96, (20, 64), "MC_4H_inv"),
        (96, (28, 72), "MC_4H_inv"),
    ]
    idx = 0
    for topo_tag, specs in (("catFirst", std_specs), ("gluFirst", inv_specs)):
        for lc, (i1, i2), chem in specs:
            idx += 1
            if topo_tag == "catFirst":
                i_cat, i_glu = i1, i2
            else:
                i_glu, i_cat = i1, i2
            configs.append({
                "traj_id": f"armB_{idx:02d}_{topo_tag}_{chem}_L{lc}",
                "seed": 1000 + idx * 37,
                "L_c": lc,
                "L_t": 14,
                "chemistry": chem,
                "topo_order": topo_tag,
                "i_cat_0": i_cat,
                "i_glu_0": i_glu,
                "tag_cat_0": 5 if chem == "MC_4H_std" else 4,
            })
    return configs


def build_sequence_bias(cfg: Dict[str, Any]) -> np.ndarray:
    """Build Step-0 +1e8 catalytic clamps, 0-Cys global ban, and Tag composition/PTM constraints (Fix B1)."""
    L_c = int(cfg["L_c"])
    L_t = int(cfg["L_t"])
    L_tot = L_c + L_t
    chem = str(cfg["chemistry"])
    i_cat = int(cfg["i_cat_0"])
    i_glu = int(cfg["i_glu_0"])
    tag_cat_0 = int(cfg["tag_cat_0"])

    bias = np.zeros((L_tot, 20), dtype=np.float32)
    # 0-Cys globally
    bias[:, AA_IDX["C"]] = -1e6

    # Clamp catalytic Catcher residues (+1e8 on target, -1e8 on others -> step-0 atom_mask == 1!)
    cat_aa = "D" if chem == "MC_4H_inv" else "K"
    bias[i_cat, :] = -1e8
    bias[i_cat, AA_IDX[cat_aa]] = +1e8
    bias[i_glu, :] = -1e8
    bias[i_glu, AA_IDX["E"]] = +1e8

    # Tag constraints
    tag_cat_aa = "K" if chem == "MC_4H_inv" else "D"
    if chem == "MC_4H_std":
        # Ban K, C, M, W on entire Tag (0-Lys NHS/PFA orthogonality)
        for j in range(L_c, L_tot):
            for aa in ("K", "C", "M", "W"):
                bias[j, AA_IDX[aa]] = -1e6
        # Ban G, S, N, P on B[6] (isoAsp PTM immunity)
        for aa in ("G", "S", "N", "P"):
            bias[L_c + 6, AA_IDX[aa]] = -1e6
    else:
        for j in range(L_c, L_tot):
            if j == L_c + tag_cat_0:
                continue
            for aa in ("C", "M", "W", "K", "R"):
                bias[j, AA_IDX[aa]] = -1e6
        for adj in (L_c + 3, L_c + 5):
            for aa in ("H", "D", "K", "G"):
                bias[adj, AA_IDX[aa]] = -1e6

    # Clamp catalytic Tag residue AFTER general Tag bans
    bias[L_c + tag_cat_0, :] = -1e8
    bias[L_c + tag_cat_0, AA_IDX[tag_cat_aa]] = +1e8

    # Bias Tag terminal caps B[0,1,12,13] toward flexible polar G,S,T,D,E
    for t_off in (0, 1, 12, 13):
        if t_off != tag_cat_0:
            for aa in ("G", "S", "T", "D", "E"):
                bias[L_c + t_off, AA_IDX[aa]] += 1.5

    return bias


def make_loss_callback(cfg: Dict[str, Any]):
    """Build pure-JAX loss_callback implementing Fixes B1-B4 and Carbon Guards 1-2."""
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

    if chem == "MC_4H_std":
        idx_K, idx_E, idx_D = i_cat, i_glu, tag_cat_abs
    else:
        idx_K, idx_E, idx_D = tag_cat_abs, i_glu, i_cat

    # Masks (computed once outside JIT)
    catcher_mask_np = np.zeros(L_tot, dtype=np.float32)
    catcher_mask_np[:L_c] = 1.0
    all_mask_np = np.ones(L_tot, dtype=np.float32)
    catcher_2d_np = np.zeros((L_tot, L_tot), dtype=np.float32)
    catcher_2d_np[:L_c, :L_c] = 1.0
    inter_2d_np = np.zeros((L_tot, L_tot), dtype=np.float32)
    inter_2d_np[:L_c, L_c:] = 1.0
    inter_2d_np[L_c:, :L_c] = 1.0

    # Guard 1: Exclude i_glu, and exclude |i - i_D| <= 2 on MC_4H_inv (and i_K on MC_4H_std)
    oxy_valid_np = np.ones(L_c, dtype=bool)
    oxy_valid_np[i_glu] = False
    if chem == "MC_4H_std":
        oxy_valid_np[i_cat] = False
    else:
        for d_off in range(-2, 3):
            if 0 <= i_cat + d_off < L_c:
                oxy_valid_np[i_cat + d_off] = False

    # Exclusion mask for OD2 water-exit ray clearance (exclude idx_D and idx_K)
    water_res_mask_np = np.ones(L_tot, dtype=bool)
    water_res_mask_np[idx_D] = False
    water_res_mask_np[idx_K] = False

    # Neighbor exclusion for triad burial (exclude self on A)
    eye_tot_np = np.eye(L_tot, dtype=bool)

    catcher_mask = jnp.asarray(catcher_mask_np)
    all_mask = jnp.asarray(all_mask_np)
    catcher_2d = jnp.asarray(catcher_2d_np)
    inter_2d = jnp.asarray(inter_2d_np)
    oxy_valid = jnp.asarray(oxy_valid_np)
    water_res_mask = jnp.asarray(water_res_mask_np)
    eye_tot = jnp.asarray(eye_tot_np)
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
        # Pure quadratic inside delta (strong local convergence!), linear outside (bounded gradient!)
        e = err / scale
        d = delta / scale
        return jnp.where(e <= d, e * e, 2.0 * d * e - d * d)

    def loss_callback(inputs, outputs, aux):
        opt = inputs["opt"]
        pos = outputs["structure_module"]["final_atom_positions"]  # [L_tot, 37, 3]

        # 1. Orthogonal Multimer Interface + Intra-Catcher-ONLY Contacts (Fix B4)
        con_c = get_con_loss(inputs, outputs, opt["con"], mask_1d=catcher_mask, mask_1b=catcher_mask, mask_2d=catcher_2d)
        i_con = get_con_loss(inputs, outputs, opt["i_con"], mask_1d=all_mask, mask_1b=all_mask, mask_2d=inter_2d)
        i_pae = get_pae_loss(outputs, mask_1d=all_mask, mask_1b=all_mask, mask_2d=inter_2d)
        i_ptm_loss = 1.0 - aux["i_ptm"]

        # 2. Catalytic Triad Heavy-Atom Geometry + Out-of-Plane pi* Attack (Fixes B1, B3 + Guard 1)
        K_NZ = pos[idx_K, A37_NZ]
        D_CG = pos[idx_D, A37_CG]
        D_OD1 = pos[idx_D, A37_OD1]
        D_OD2 = pos[idx_D, A37_OD2]
        E_OE1 = pos[idx_E, A37_OE1]
        E_OE2 = pos[idx_E, A37_OE2]

        d_KA = _safe_dist(K_NZ, D_CG)
        L_KA = _huber_sq(jax.nn.relu(d_KA - 3.0), delta=3.0, scale=1.0) + 4.0 * _huber_sq(jax.nn.relu(2.6 - d_KA), delta=1.5, scale=0.5)

        v_K = _safe_norm(K_NZ - D_CG)
        n_sp2 = _safe_norm(jnp.cross(D_OD1 - D_CG, D_OD2 - D_CG))
        d_NZ_OD1 = _safe_dist(K_NZ, D_OD1)
        d_NZ_OD2 = _safe_dist(K_NZ, D_OD2)
        min_NZ_OD = _softmin(jnp.stack([d_NZ_OD1, d_NZ_OD2]), tau=0.15)
        gate_kd = jax.nn.sigmoid((9.0 - d_KA) / 1.5)
        L_oop = gate_kd * (16.0 * (jax.nn.relu(0.88 - jnp.abs(jnp.dot(v_K, n_sp2))) ** 2)) + 4.0 * _huber_sq(jax.nn.relu(2.65 - min_NZ_OD), delta=1.5, scale=0.5)

        d_E_K = _softmin(jnp.stack([_safe_dist(E_OE1, K_NZ), _safe_dist(E_OE2, K_NZ)]), tau=0.15)
        d_E_OD2 = _softmin(jnp.stack([_safe_dist(E_OE1, D_OD2), _safe_dist(E_OE2, D_OD2)]), tau=0.15)
        L_Glu = _huber_sq(jax.nn.relu(d_E_K - 2.9), delta=3.0, scale=1.5) + _huber_sq(jax.nn.relu(d_E_OD2 - 2.9), delta=3.0, scale=1.5)

        # Oxyanion NH -> OD1 (2.65 - 3.10 A) with Guard 1 on MC_4H_inv
        N_A = pos[:L_c, A37_N]
        d_N_OD1 = _safe_dist(N_A, D_OD1[None, :])
        d_N_OD1_masked = jnp.where(oxy_valid, d_N_OD1, 100.0)
        d_oxy = _softmin(d_N_OD1_masked, tau=0.15)
        L_oxy = _huber_sq(jax.nn.relu(d_oxy - 3.10) + jax.nn.relu(2.65 - d_oxy), delta=3.0, scale=1.5)

        # Triad burial banded [13.0, 19.0]
        CA_all = pos[:, A37_CA]
        d_ca_all = jnp.sqrt(jnp.sum((CA_all[:, None, :] - CA_all[None, :, :]) ** 2, axis=-1) + 1e-8)
        sig_nbr = jax.nn.sigmoid((10.0 - d_ca_all) / 0.5)
        sig_nbr = jnp.where(eye_tot, 0.0, sig_nbr)
        n_ca10_cat = jnp.sum(sig_nbr[i_cat])
        n_ca10_glu = jnp.sum(sig_nbr[i_glu])
        L_burial = (
            _huber_sq(jax.nn.relu(13.0 - n_ca10_cat) + jax.nn.relu(n_ca10_cat - 19.0), delta=5.0, scale=3.0)
            + _huber_sq(jax.nn.relu(13.0 - n_ca10_glu) + jax.nn.relu(n_ca10_glu - 19.0), delta=5.0, scale=3.0)
        )

        # OD2 water-exit ray (t in {3, 5, 7} A, clearance >= 2.8 A vs N/CA/C/O/CB of other residues)
        u_od2 = _safe_norm(D_OD2 - D_CG)
        ray_pts = D_OD2[None, :] + jnp.asarray([3.0, 5.0, 7.0])[:, None] * u_od2[None, :]
        bb_cb_pts = pos[water_res_mask][:, :5, :].reshape(-1, 3)  # [N_res*5, 3]
        d_ray = jnp.sqrt(jnp.sum((ray_pts[:, None, :] - bb_cb_pts[None, :, :]) ** 2, axis=-1) + 1e-8)
        L_water_exit = jnp.mean(jax.nn.relu(2.8 - d_ray) ** 2) * 2.0

        cat_geom = 0.25 * (5.0 * L_KA + 1.5 * L_oop + 0.5 * L_Glu + 0.35 * L_oxy + 0.25 * L_burial + 0.3 * L_water_exit)

        # 3. Universal Loop Closure + Guard 2 Host Half-Space Tangent-Plane Barrier (Fix B2)
        CA_A = pos[:L_c, A37_CA]
        CA_B = pos[L_c:, A37_CA]
        d_NC = _safe_dist(CA_B[0], CA_B[-1])
        L_U_close = _huber_sq(jax.nn.relu(d_NC - 6.5) + jax.nn.relu(4.0 - d_NC), delta=3.0, scale=1.0)

        u_N = _safe_norm(CA_B[0] - CA_B[3])
        u_C = _safe_norm(CA_B[-1] - CA_B[-4])
        L_co_dir = 2.0 * (jax.nn.relu(0.50 - jnp.dot(u_N, u_C)) ** 2)

        u_host = _safe_norm(u_N + u_C)
        p_base = 0.5 * (CA_B[0] + CA_B[-1])
        COM_A = jnp.mean(CA_A, axis=0)
        COM_B = jnp.mean(CA_B, axis=0)
        u_AB = _safe_norm(COM_A - COM_B)
        L_halfspace = (
            jnp.mean(_huber_sq(jax.nn.relu(jnp.sum((CA_A - p_base[None, :]) * u_host[None, :], axis=-1) - 1.0), delta=3.0, scale=2.0))
            + 2.0 * (jax.nn.relu(0.45 + jnp.dot(u_AB, u_host)) ** 2)
        )

        # Exit-cone clearance along u_N and u_C
        t_cone = jnp.asarray([4.0, 8.0, 12.0, 16.0])[:, None]
        cone_pts_n = CA_B[0][None, :] + t_cone * u_N[None, :]
        cone_pts_c = CA_B[-1][None, :] + t_cone * u_C[None, :]
        cone_pts = jnp.concatenate([cone_pts_n, cone_pts_c], axis=0)
        d_cone = jnp.sqrt(jnp.sum((cone_pts[:, None, :] - CA_A[None, :, :]) ** 2, axis=-1) + 1e-8)
        L_cone = jnp.mean(jax.nn.relu(6.5 - d_cone) ** 2)

        loop_geom = 0.25 * (2.5 * L_U_close + L_co_dir + L_halfspace + 0.5 * L_cone)

        # 4. Globularity, Apo Core Independence, Backside Terminus, & Composition (Fixes B3, B4)
        rg_A = jnp.sqrt(jnp.mean(jnp.sum((CA_A - COM_A[None, :]) ** 2, axis=-1)) + 1e-8)
        L_Rg = _huber_sq(jax.nn.relu(rg_A - 13.5), delta=3.0, scale=1.5)

        d_AB = jnp.sqrt(jnp.sum((CA_A[:, None, :] - CA_B[None, :, :]) ** 2, axis=-1) + 1e-8)
        min_d_AB = jnp.min(d_AB, axis=1)
        tag_nbr_A = jnp.sum(jax.nn.sigmoid((8.0 - min_d_AB) / 0.5))
        L_no_swallow = _huber_sq(jax.nn.relu(tag_nbr_A - 22.0), delta=6.0, scale=4.0)

        dir_AB = _safe_norm(COM_B - COM_A)
        cos_n_term = jnp.dot(_safe_norm(CA_A[0] - COM_A), dir_AB)
        cos_c_term = jnp.dot(_safe_norm(CA_A[-1] - COM_A), dir_AB)
        cos_back = _softmin(jnp.stack([cos_n_term, cos_c_term]), tau=0.10)
        L_backside = jax.nn.relu(cos_back - (-0.3502)) ** 2  # >= 110.5 deg

        seq_p = aux["seq"]["pseudo"][0]  # [L_tot, 20]
        f_AG = jnp.mean(jnp.sum(seq_p[:L_c, ag_idxs], axis=-1))
        f_VILMFWY = jnp.mean(jnp.sum(seq_p[:L_c, vilmfwy_idxs], axis=-1))
        L_comp = 2.0 * (jax.nn.relu(f_AG - 0.20) ** 2 + jax.nn.relu(0.28 - f_VILMFWY) ** 2)

        f_VILFY_B = jnp.mean(jnp.sum(seq_p[L_c:, vilfy_idxs], axis=-1))
        f_DERSTNQ_B = jnp.mean(jnp.sum(seq_p[L_c + 2 : L_c + 12, derstnq_idxs], axis=-1))
        L_tag_comp = 2.0 * (jax.nn.relu(f_VILFY_B - 0.36) ** 2 + jax.nn.relu(0.28 - f_DERSTNQ_B) ** 2)

        core_geom = 0.50 * (L_Rg + 0.5 * L_no_swallow + L_backside + L_comp + L_tag_comp)

        return {
            "con_c": con_c,
            "i_con": i_con,
            "i_pae": i_pae,
            "i_ptm": i_ptm_loss,
            "cat_geom": cat_geom,
            "loop_geom": loop_geom,
            "core_geom": core_geom,
        }

    return loss_callback


def _measure_trajectory_geometry(pos: np.ndarray, cfg: Dict[str, Any]) -> Dict[str, float]:
    """Compute exact physical geometry metrics from final_atom_positions [L_tot, 37, 3]."""
    L_c = int(cfg["L_c"])
    chem = str(cfg["chemistry"])
    i_cat = int(cfg["i_cat_0"])
    i_glu = int(cfg["i_glu_0"])
    tag_cat_abs = L_c + int(cfg["tag_cat_0"])

    if chem == "MC_4H_std":
        idx_K, idx_E, idx_D = i_cat, i_glu, tag_cat_abs
    else:
        idx_K, idx_E, idx_D = tag_cat_abs, i_glu, i_cat

    K_NZ = pos[idx_K, A37_NZ]
    D_CG = pos[idx_D, A37_CG]
    D_OD1 = pos[idx_D, A37_OD1]
    D_OD2 = pos[idx_D, A37_OD2]
    E_OE1 = pos[idx_E, A37_OE1]
    E_OE2 = pos[idx_E, A37_OE2]

    v_K = K_NZ - D_CG
    d_KA = float(np.linalg.norm(v_K))
    n_sp2 = np.cross(D_OD1 - D_CG, D_OD2 - D_CG)
    n_sp2 /= max(1e-8, float(np.linalg.norm(n_sp2)))
    pi_star = float(abs(np.dot(v_K / max(1e-8, d_KA), n_sp2)))
    d_glu_k = float(min(np.linalg.norm(E_OE1 - K_NZ), np.linalg.norm(E_OE2 - K_NZ)))
    d_glu_od2 = float(min(np.linalg.norm(E_OE1 - D_OD2), np.linalg.norm(E_OE2 - D_OD2)))

    CA_A = pos[:L_c, A37_CA]
    CA_B = pos[L_c:, A37_CA]
    d_NC = float(np.linalg.norm(CA_B[0] - CA_B[-1]))
    rg_A = float(np.sqrt(np.mean(np.sum((CA_A - CA_A.mean(axis=0)) ** 2, axis=-1))))

    u_N = (CA_B[0] - CA_B[3])
    u_N /= max(1e-8, float(np.linalg.norm(u_N)))
    u_C = (CA_B[-1] - CA_B[-4])
    u_C /= max(1e-8, float(np.linalg.norm(u_C)))
    u_host = u_N + u_C
    u_host /= max(1e-8, float(np.linalg.norm(u_host)))
    p_base = 0.5 * (CA_B[0] + CA_B[-1])
    halfspace_max = float(np.max((CA_A - p_base[None, :]) @ u_host))
    com_ab = CA_A.mean(axis=0) - CA_B.mean(axis=0)
    com_dot = float(np.dot(com_ab / max(1e-8, float(np.linalg.norm(com_ab))), u_host))

    return {
        "dKA": round(d_KA, 3),
        "pi_star_abs_dot": round(pi_star, 3),
        "d_glu_k": round(d_glu_k, 3),
        "d_glu_od2": round(d_glu_od2, 3),
        "d_NC": round(d_NC, 2),
        "rg_A": round(rg_A, 2),
        "halfspace_max_A": round(halfspace_max, 2),
        "com_dot_host": round(com_dot, 3),
    }


def _clean_colabdesign_pdb(raw_pdb: Path, clean_pdb: Path, L_c: int, L_t: int) -> None:
    """Ensure clean 2-chain A (1..L_c) and B (1..L_t) PDB with standard residue numbering."""
    from Bio.PDB import PDBIO, PDBParser
    from Bio.PDB.Chain import Chain
    from Bio.PDB.Model import Model
    from Bio.PDB.Structure import Structure

    st = PDBParser(QUIET=True).get_structure("raw", str(raw_pdb))[0]
    all_res = [r for ch in st for r in ch.get_residues() if r.id[0] == " "]
    if len(all_res) != L_c + L_t:
        raise ValueError(f"Expected {L_c + L_t} residues in {raw_pdb}, got {len(all_res)}")

    new_s = Structure("clean")
    new_m = Model(0)
    new_s.add(new_m)
    ch_a = Chain("A")
    ch_b = Chain("B")
    for i, r in enumerate(all_res[:L_c], 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)
    for i, r in enumerate(all_res[L_c:], 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_b.add(rc)
    new_m.add(ch_a)
    new_m.add(ch_b)
    clean_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(new_s)
    io.save(str(clean_pdb))


def _kabsch_ca_rmsd(a: np.ndarray, b: np.ndarray) -> float:
    p = a - a.mean(axis=0)
    q = b - b.mean(axis=0)
    u, _, vt = np.linalg.svd(p.T @ q)
    r = vt.T @ u.T
    if np.linalg.det(r) < 0:
        vt[-1, :] *= -1.0
        r = vt.T @ u.T
    return float(np.sqrt(np.mean(np.sum((p @ r.T - q) ** 2, axis=1))))


def run_one_trajectory(
    cfg: Dict[str, Any],
    out_dir: Path,
    dry_test: bool = False,
) -> Dict[str, Any]:
    """Run one ColabDesign AF2-Multimer-v3 hallucination trajectory + save PDB & metadata."""
    from colabdesign import mk_afdesign_model
    from colabdesign.af.prep import get_multi_id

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

    loss_fn = make_loss_callback(cfg)
    model = mk_afdesign_model(
        protocol="hallucination",
        use_multimer=True,
        data_dir=AF2_DATA_DIR,
        loss_callback=loss_fn,
    )
    model.prep_inputs(length=L_tot)

    # Register custom loss weight keys before restart() so set_weights() accepts them cleanly
    base_weights = {
        "con": 0.0,
        "helix": 0.0,
        "exp_res": 0.0,
        "plddt": 2.5,
        "pae": 1.0,
        "con_c": 2.5,
        "i_con": 2.0,
        "i_pae": 2.0,
        "i_ptm": 2.5,
        "cat_geom": 1.2,
        "loop_geom": 1.2,
        "core_geom": 1.2,
    }
    model._opt["weights"].update(base_weights)
    model.opt["weights"].update(base_weights)

    # Hard-lock catalytic triad in _wt_aatype + fix_pos so Step-0 atom_mask == 1 even at soft=0
    wt_aa = np.full(L_tot, -1, dtype=int)
    wt_aa[idx_K] = AA_IDX["K"]
    wt_aa[idx_E] = AA_IDX["E"]
    wt_aa[idx_D] = AA_IDX["D"]
    model._wt_aatype = wt_aa
    fix_pos_arr = np.array(sorted([idx_K, idx_E, idx_D]), dtype=int)
    model._opt["fix_pos"] = fix_pos_arr
    model.opt["fix_pos"] = fix_pos_arr

    bias_arr = build_sequence_bias(cfg)
    model.restart(
        seed=int(cfg["seed"]),
        opt={"num_recycles": 1},
        weights=base_weights,
        bias=bias_arr,
    )
    model._lengths = [L_c, L_t]
    model._inputs["residue_index"] = np.concatenate([np.arange(L_c), np.arange(L_t)])
    model._inputs.update(get_multi_id([L_c, L_t], homooligomer=False))
    model._inputs["bias"] = bias_arr

    # Step-0 verification (Fix B1): run 1 step-0 forward check and assert atom masks
    aux0 = model.run(num_models=1, models=[0], backprop=True, return_aux=True)
    loss0 = float(aux0["log"]["loss"])
    mask0 = np.asarray(aux0["atom_mask"])
    assert int(mask0[idx_K, A37_NZ]) == 1, f"Step-0 mask[K={idx_K}, NZ=35] != 1"
    assert int(mask0[idx_E, A37_OE1]) == 1, f"Step-0 mask[E={idx_E}, OE1=26] != 1"
    assert int(mask0[idx_D, A37_OD1]) == 1, f"Step-0 mask[D={idx_D}, OD1=16] != 1"

    if dry_test:
        logits_iters, soft_iters, semi_iters, semi_tries = 55, 45, 8, 4
        semi_models = [0, 1, 2]
    else:
        logits_iters, soft_iters, semi_iters, semi_tries = 65, 50, 12, 5
        semi_models = [0, 1, 2, 3, 4]

    # Stage 1A: smooth logits -> simplex (preserves simplex geometry & apo fold fidelity)
    model.design_logits(logits_iters, e_soft=1.0, num_models=2, sample_models=True, models=[0, 1, 2, 3, 4], verbose=10)

    # Stage 1B: temperature-annealed soft refinement (constant weights, no mid-run loss jump)
    model.design_soft(soft_iters, temp=1.0, e_temp=0.2, num_models=2, sample_models=True, models=[0, 1, 2, 3, 4], save_best=True, verbose=10)

    # Stage 2: discrete semigreedy polish across multimer models
    model.design_pssm_semigreedy(
        soft_iters=0,
        hard_iters=semi_iters,
        tries=semi_tries,
        ramp_recycles=True,
        ramp_models=True,
        models=semi_models,
        verbose=5,
    )

    aux_end = model._tmp["best"].get("aux", model.aux)
    model.aux = aux_end
    loss_end = float(aux_end["log"]["loss"])
    if not math.isfinite(loss_end):
        raise RuntimeError(f"Non-finite loss in {cfg['traj_id']}: loss_end={loss_end}")

    model.save_pdb(str(raw_pdb))
    _clean_colabdesign_pdb(raw_pdb, clean_pdb, L_c, L_t)

    seqs = model.get_seqs()
    full_seq = seqs[0].replace("/", "")
    seq_a = full_seq[:L_c]
    seq_b = full_seq[L_c:]

    # Assert catalytic + hygiene invariants
    assert "C" not in full_seq, f"Cys appeared in {cfg['traj_id']}: {full_seq}"
    if chem == "MC_4H_std":
        assert "K" not in seq_b, f"Lys appeared on MC_4H_std Tag: {seq_b}"
        assert seq_a[i_cat] == "K" and seq_a[i_glu] == "E" and seq_b[tag_cat_0] == "D"
    else:
        assert seq_a[i_cat] == "D" and seq_a[i_glu] == "E" and seq_b[tag_cat_0] == "K"

    pos_end = np.asarray(aux_end["atom_positions"], dtype=np.float64)
    geom = _measure_trajectory_geometry(pos_end, cfg)

    cat_aa = "D" if chem == "MC_4H_inv" else "K"
    tag_cat_aa = "K" if chem == "MC_4H_inv" else "D"
    meta = {
        "subtrack": "armB_colabdesign",
        "chemistry": chem,
        "mode": "templated_2chain",
        "generator": "colabdesign",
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

    summary = {
        **cfg,
        "raw_pdb": str(raw_pdb),
        "clean_pdb": str(clean_pdb),
        "meta_json": str(meta_json),
        "catcher_seq": seq_a,
        "tag_seq": seq_b,
        "loss_step0": round(loss0, 4),
        "loss_end": round(loss_end, 4),
        "af2_ptm": round(float(aux_end["log"].get("ptm", 0.0)), 4),
        "af2_i_ptm": round(float(aux_end["log"].get("i_ptm", 0.0)), 4),
        "af2_plddt": round(float(aux_end["log"].get("plddt", 0.0)), 4),
        "step0_mask_K_NZ": int(mask0[idx_K, A37_NZ]),
        "step0_mask_E_OE1": int(mask0[idx_E, A37_OE1]),
        "step0_mask_D_OD1": int(mask0[idx_D, A37_OD1]),
        **geom,
    }
    traj_summary_json.write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def run_af2_monomer_prescreen(trajs: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Fast AF2-Monomer apo1x pre-screen on Chain A alone + secondary-structure check (Fix B4)."""
    from Bio.PDB import PDBParser
    from colabdesign import mk_afdesign_model
    from score_wave2_v30 import compute_secondary_structure_summary
    from score_bakeoff_filters import parse_structure_atoms

    by_len: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for t in trajs:
        by_len[int(t["L_c"])].append(t)

    out_rows: List[Dict[str, Any]] = []
    for L_c, group in sorted(by_len.items()):
        pending: List[Dict[str, Any]] = []
        for t in group:
            apo_pdb = Path(t["clean_pdb"]).parent / "apo1x_af2_mono.pdb"
            if apo_pdb.exists() and "apo1x_prescreen_pass" in t:
                out_rows.append(t)
            else:
                pending.append(t)
        if not pending:
            continue

        mono = mk_afdesign_model(
            protocol="hallucination",
            use_multimer=False,
            use_templates=False,
            data_dir=AF2_DATA_DIR,
            model_names=["model_1_ptm", "model_2_ptm"],
        )
        mono.prep_inputs(length=L_c)

        for t in pending:
            try:
                apo_pdb = Path(t["clean_pdb"]).parent / "apo1x_af2_mono.pdb"
                aux = mono.predict(seq=t["catcher_seq"], num_models=2, num_recycles=3, return_aux=True, verbose=False)
                mono.save_pdb(str(apo_pdb))

                # Design Catcher CA coords
                st_d = PDBParser(QUIET=True).get_structure("d", str(t["clean_pdb"]))[0]["A"]
                ca_d = np.asarray([r["CA"].get_coord() for r in st_d.get_residues() if r.id[0] == " "], dtype=np.float64)
                ca_m = np.asarray(aux["atom_positions"][:, A37_CA], dtype=np.float64)
                apo_rmsd = _kabsch_ca_rmsd(ca_m, ca_d)
                apo_ptm = float(aux["log"].get("ptm", 0.0))
                apo_plddt = float(aux["log"].get("plddt", 0.0))

                atoms_m = parse_structure_atoms(apo_pdb)
                ss_m = compute_secondary_structure_summary(atoms_m, "A")
                ss_tot = float(ss_m["helix_frac"]) + float(ss_m["sheet_frac"])
                prescreen_pass = bool(apo_ptm >= 0.70 and apo_rmsd <= 1.8 and ss_tot >= 0.50)

                row = {
                    **t,
                    "apo1x_af2_pdb": str(apo_pdb),
                    "apo1x_af2_ptm": round(apo_ptm, 4),
                    "apo1x_af2_plddt": round(apo_plddt, 4),
                    "apo1x_af2_rmsd": round(apo_rmsd, 3),
                    "apo1x_ss_total": round(ss_tot, 3),
                    "apo1x_prescreen_pass": prescreen_pass,
                }
                Path(t["clean_pdb"]).parent.joinpath("traj_summary.json").write_text(json.dumps(row, indent=2) + "\n")
                out_rows.append(row)
            except Exception as exc:
                print(f"[WARN] Arm B apo1x prescreen failed for {t.get('traj_id', '?')}: {exc}", flush=True)
    return out_rows


def _run_mpnn_worker(cmd: List[str]) -> None:
    subprocess.run(cmd, check=True)


def run_armb_pipeline(
    out_root: Path,
    ref_pdb_dir: Path,
    sfgfp_pdb: Path,
    halotag_pdb: Path,
    dry_test: bool = False,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    cfgs = build_armb_trajectory_configs()
    if dry_test:
        # 1 trajectory dry test: L_c=96, MC_4H_std, (22, 66)
        cfgs = [cfgs[0]]

    print(f"[Arm B] Running {len(cfgs)} AF2-Multimer-v3 hallucination trajectories (dry_test={dry_test})...", flush=True)
    trajs: List[Dict[str, Any]] = []
    for c in cfgs:
        try:
            trajs.append(run_one_trajectory(c, out_root, dry_test=dry_test))
        except Exception as exc:
            if dry_test:
                raise
            print(f"[WARN] Arm B trajectory {c['traj_id']} failed: {exc}", flush=True)
    if not trajs:
        raise RuntimeError("[Arm B] 0 trajectories succeeded")
    print(f"[Arm B] Running AF2-Monomer apo1x pre-screen on {len(trajs)} trajectories...", flush=True)
    screened = run_af2_monomer_prescreen(trajs)

    if dry_test:
        r = screened[0]
        print("[Arm B Dry Test Result]", json.dumps({
            "traj_id": r["traj_id"],
            "loss_step0": r["loss_step0"],
            "loss_end": r["loss_end"],
            "step0_masks": [r["step0_mask_K_NZ"], r["step0_mask_E_OE1"], r["step0_mask_D_OD1"]],
            "dKA": r["dKA"],
            "pi_star_abs_dot": r["pi_star_abs_dot"],
            "d_NC": r["d_NC"],
            "rg_A": r["rg_A"],
            "halfspace_max_A": r["halfspace_max_A"],
            "com_dot_host": r["com_dot_host"],
            "apo1x_af2_ptm": r["apo1x_af2_ptm"],
            "apo1x_af2_rmsd": r["apo1x_af2_rmsd"],
            "apo1x_ss_total": r["apo1x_ss_total"],
        }, indent=2), flush=True)
        assert r["step0_mask_K_NZ"] == 1 and r["step0_mask_E_OE1"] == 1 and r["step0_mask_D_OD1"] == 1
        assert r["loss_end"] < r["loss_step0"], f"Loss did not decrease: {r['loss_step0']} -> {r['loss_end']}"
        assert r["dKA"] <= 3.5, f"dKA={r['dKA']} > 3.5"
        assert r["pi_star_abs_dot"] >= 0.70, f"pi_star={r['pi_star_abs_dot']} < 0.70"
        assert r["d_NC"] <= 7.0, f"d_NC={r['d_NC']} > 7.0"
        return 0

    # Rank trajectories for MPNN dual-branch expansion (prefer prescreen_pass + catalytic geometry + FTO-inverted diversity)
    screened.sort(
        key=lambda r: (
            int(r["apo1x_prescreen_pass"]),
            int(r["dKA"] <= 3.5 and r["pi_star_abs_dot"] >= 0.70 and r["d_NC"] <= 7.0),
            r["apo1x_af2_ptm"] + r["af2_i_ptm"] - 0.1 * r["apo1x_af2_rmsd"] - 0.2 * abs(r["dKA"] - 2.8),
        ),
        reverse=True,
    )
    (out_root / "armB_trajectories_screened.json").write_text(json.dumps(screened, indent=2) + "\n")

    # Select up to 12 best backbones (keeping both catFirst and gluFirst) for B-MPNN + B-Polished
    passing = [r for r in screened if r["apo1x_prescreen_pass"]]
    chosen_bbs = passing[:12] if len(passing) >= 8 else screened[:12]

    mpnn_script = str(SCRIPT_DIR / "multistate_mpnn_v31.py")
    score_script = str(SCRIPT_DIR / "score_wave2_v31.py")
    all_candidates: List[Dict[str, Any]] = []

    for bb in chosen_bbs:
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
                    _run_mpnn_worker(cmd)
                recs = json.loads(mjson.read_text())
            except Exception as exc:
                print(f"[WARN] Arm B MPNN {tid}/{branch} failed: {exc}", flush=True)
                continue
            for k, rec in enumerate(recs[:4], 1):
                all_candidates.append({
                    "design_id": f"{tid}__{branch}__s{k:02d}",
                    "arm": "ArmB",
                    "branch": branch,
                    "backbone_id": tid,
                    "subtrack": f"armB_{bb['topo_order']}",
                    "chemistry": bb["chemistry"],
                    "mode": "templated_2chain",
                    "generator": "colabdesign",
                    "meta_json": str(meta_json),
                    "pdb_path": rec["pdb_path"],
                    "catcher_seq": rec["catcher_seq"],
                    "tag_seq": rec["tag_seq"],
                    "apo1x_af2_ptm": bb["apo1x_af2_ptm"],
                    "apo1x_af2_rmsd": bb["apo1x_af2_rmsd"],
                    "af2_i_ptm": bb["af2_i_ptm"],
                })

    # Score all candidates with score_wave2_v31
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
            print(f"[WARN] Arm B scoring failed for {c['design_id']}: {exc}", flush=True)

    def _rank_key(r: Dict[str, Any]) -> Tuple[Any, ...]:
        return (
            int(r["PASS_ALL"]),
            int(r["triad_found"] and float(r["d_ka_design_A"]) <= 3.8),
            int(r["fto_pass"]),
            int(r["halfspace_pass"]),
            int(r["sol_fold_pass"]) + int(r["iface_pass"]) + int(r["geom_pass"]),
            round(float(r["apo1x_af2_ptm"]) + float(r["af2_i_ptm"]) - 0.5 * float(r["catcher_max_sym_tm"]), 4),
        )

    scored_rows.sort(key=_rank_key, reverse=True)
    (out_root / "armB_all_scored.json").write_text(json.dumps(scored_rows, indent=2) + "\n")

    # Select Top 12 weighted 3:1 (9 B-MPNN + 3 B-Polished), max 2/bb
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

    if len(selected) < 12:
        for r in eligible:
            if len(selected) >= 12:
                break
            if r["design_id"] not in used_ids:
                selected.append(r)
                used_ids.add(r["design_id"])

    selected = selected[:12]
    top12_json = out_root / "armB_top12.json"
    top12_json.write_text(json.dumps(selected, indent=2) + "\n")
    print(f"[Arm B] COMPLETE in {time.time() - t0:.1f}s -> {len(selected)} designs ({top12_json})", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave2B_v31/armB"))
    ap.add_argument("--ref-pdb-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs"))
    ap.add_argument("--sfgfp-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb"))
    ap.add_argument("--halotag-pdb", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures/5UY1.pdb"))
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_armb_pipeline(args.out_root, args.ref_pdb_dir, args.sfgfp_pdb, args.halotag_pdb, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
