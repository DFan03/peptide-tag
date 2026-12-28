#!/usr/bin/env python3
"""Stage (ii) 2D MBAR PMF Reconstruction, MFEP Saddle, Basin Integration & Hysteresis Gate (Option 1 Part D).

Uses pymbar 4.0.3 on bidirectional (fwd + rev) 40-window corridor REUS trajectories,
computes binless basin-integrated DeltaG_open, 2D PMF W(d_wall, n_HB), minimax Dijkstra
2D MFEP barrier DeltaG_dagger_open, 200-block bootstrap uncertainties, Fwd vs Rev
hysteresis (<= 1.0 kcal/mol gate), and Green/Yellow/Red decision calls.
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pymbar
from scipy.special import logsumexp

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from cv_common import KJ_PER_KCAL, RT_KCAL_310K, SYSTEM_SPECS

KB_KJ_MOL_K = 0.00831446261815324


def load_reus_half_samples(
    half_dir: Path,
    windows: list[dict[str, Any]],
    equil_ns: float = 2.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, list[np.ndarray]]:
    """Load per-window TSV samples discarding equil_ns; return concatenated arrays and per-window counts."""
    d_list, n_list, clash_list = [], [], []
    N_k = []
    win_ids = []
    for w in windows:
        wid = w["win"]
        p = half_dir / f"reus_cv_win{wid:02d}.tsv"
        if not p.exists():
            raise FileNotFoundError(f"Missing REUS TSV: {p}")
        data = np.loadtxt(p, delimiter="\t", skiprows=1)
        if data.ndim == 1:
            data = data[None, :]
        time_ns = data[:, 1] / 1000.0
        keep = time_ns > equil_ns
        if not np.any(keep):
            keep = np.ones(len(time_ns), dtype=bool)
        sub = data[keep]
        d_list.append(sub[:, 3])       # d_wall_A
        n_list.append(sub[:, 4])       # n_HB_cross
        clash_list.append(sub[:, 10])  # rigid_tag_bb_clashes
        N_k.append(len(sub))
        win_ids.append(np.full(len(sub), wid, dtype=int))
    return (
        np.concatenate(d_list),
        np.concatenate(n_list),
        np.concatenate(clash_list),
        np.array(N_k, dtype=int),
        win_ids,
    )


def solve_mbar_unbiased_weights(
    d_A: np.ndarray,
    n_hb: np.ndarray,
    N_k: np.ndarray,
    windows: list[dict[str, Any]],
    k_d: float,
    k_n: float,
    temp_k: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Solve MBAR with pymbar 4.0.3 and return (unbiased_weights_w_n, f_k)."""
    beta = 1.0 / (KB_KJ_MOL_K * temp_k)
    d_nm = d_A / 10.0
    d0_nm = np.array([w["d0_nm"] for w in windows], dtype=float)[:, None]
    n0 = np.array([w["n0"] for w in windows], dtype=float)[:, None]
    u_kn = beta * (0.5 * k_d * (d_nm[None, :] - d0_nm) ** 2 + 0.5 * k_n * (n_hb[None, :] - n0) ** 2)
    mbar = pymbar.MBAR(u_kn, N_k)
    log_denom = logsumexp(mbar.f_k[:, None] - u_kn + np.log(N_k)[:, None], axis=0)
    log_w = -log_denom
    w_n = np.exp(log_w - logsumexp(log_w))
    return w_n, mbar.f_k


def find_minimax_mfep_saddle(
    W_grid: np.ndarray,
    pop_mask: np.ndarray,
    closed_mask: np.ndarray,
    open_mask: np.ndarray,
) -> tuple[float, float, float]:
    """Find W_min(Closed) and minimax MFEP saddle W_saddle from Closed min to Open basin."""
    c_valid = pop_mask & closed_mask
    o_valid = pop_mask & open_mask
    if not np.any(c_valid) or not np.any(o_valid):
        return float("nan"), float("nan"), float("nan")

    # Closed minimum bin
    W_c_only = np.where(c_valid, W_grid, np.inf)
    start = tuple(int(x) for x in np.unravel_index(np.argmin(W_c_only), W_grid.shape))
    w_min_closed = float(W_grid[start])

    # Dijkstra minimax path on 8-connected populated grid
    nrows, ncols = W_grid.shape
    best_max = np.full_like(W_grid, np.inf, dtype=float)
    best_max[start] = W_grid[start]
    pq: list[tuple[float, int, int]] = [(float(W_grid[start]), start[0], start[1])]
    w_saddle = float("inf")

    while pq:
        cur_max, r, c = heapq.heappop(pq)
        if cur_max > best_max[r, c]:
            continue
        if o_valid[r, c]:
            w_saddle = cur_max
            break
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                if dr == 0 and dc == 0:
                    continue
                nr, nc = r + dr, c + dc
                if 0 <= nr < nrows and 0 <= nc < ncols and pop_mask[nr, nc]:
                    cand = max(cur_max, float(W_grid[nr, nc]))
                    if cand < best_max[nr, nc]:
                        best_max[nr, nc] = cand
                        heapq.heappush(pq, (cand, nr, nc))

    dg_dag = float(w_saddle - w_min_closed) if math.isfinite(w_saddle) else float("nan")
    return w_min_closed, float(w_saddle), dg_dag


def compute_pmf_observables(
    d_A: np.ndarray,
    n_hb: np.ndarray,
    clashes: np.ndarray,
    w_n: np.ndarray,
    d_open_thresh_A: float,
    temp_k: float = 310.0,
    dd_A: float = 0.5,
    dn_hb: float = 0.35,
    min_bin_count: int = 3,
    max_bin_clashes: float = 10.0,
) -> dict[str, Any]:
    """Compute basin-integrated DeltaG_open, 2D PMF grid, and MFEP DeltaG_dagger_open."""
    rt = 0.00198720425864083 * temp_k
    d_min = max(4.0, float(np.floor(np.min(d_A) * 2.0) / 2.0) - dd_A)
    d_max = float(np.ceil(np.max(d_A) * 2.0) / 2.0) + dd_A
    n_min = -0.35
    n_max = float(np.ceil(np.max(n_hb) * 2.0) / 2.0) + dn_hb

    d_edges = np.arange(d_min, d_max + dd_A * 0.5, dd_A)
    n_edges = np.arange(n_min, n_max + dn_hb * 0.5, dn_hb)
    d_centers = 0.5 * (d_edges[:-1] + d_edges[1:])
    n_centers = 0.5 * (n_edges[:-1] + n_edges[1:])

    H_w, _, _ = np.histogram2d(d_A, n_hb, bins=[d_edges, n_edges], weights=w_n)
    H_cnt, _, _ = np.histogram2d(d_A, n_hb, bins=[d_edges, n_edges])
    valid_cl = np.isfinite(clashes)
    H_cl_sum, _, _ = np.histogram2d(d_A[valid_cl], n_hb[valid_cl], bins=[d_edges, n_edges], weights=clashes[valid_cl])
    H_cl_cnt, _, _ = np.histogram2d(d_A[valid_cl], n_hb[valid_cl], bins=[d_edges, n_edges])
    mean_clashes = np.where(H_cl_cnt > 0, H_cl_sum / np.maximum(1, H_cl_cnt), 0.0)

    pop_mask = (H_cnt >= min_bin_count) & (H_w > 0.0)
    W_grid = np.full_like(H_w, np.nan, dtype=float)
    W_grid[pop_mask] = -rt * np.log(H_w[pop_mask])
    W_grid[pop_mask] -= np.nanmin(W_grid[pop_mask])

    # Bin clash check for open basin
    d_bin_idx = np.clip(np.digitize(d_A, d_edges) - 1, 0, len(d_centers) - 1)
    n_bin_idx = np.clip(np.digitize(n_hb, n_edges) - 1, 0, len(n_centers) - 1)
    sample_bin_clash_ok = mean_clashes[d_bin_idx, n_bin_idx] <= max_bin_clashes

    in_open = (d_A >= d_open_thresh_A) & (n_hb <= 0.5) & sample_bin_clash_ok
    p_open = float(np.sum(w_n[in_open]))
    p_open_clipped = min(max(p_open, 1e-15), 1.0 - 1e-15)
    dg_open = float(-rt * math.log(p_open_clipped / (1.0 - p_open_clipped)))

    D_grid, N_grid = np.meshgrid(d_centers, n_centers, indexing="ij")
    closed_mask = (D_grid <= 8.5) & (N_grid >= 2.0)
    open_mask = (D_grid >= d_open_thresh_A) & (N_grid <= 0.5) & (mean_clashes <= max_bin_clashes)
    w_min_c, w_sad, dg_dag = find_minimax_mfep_saddle(W_grid, pop_mask, closed_mask, open_mask)

    return {
        "p_open": p_open,
        "delta_g_open_kcal": dg_open,
        "w_min_closed_kcal": w_min_c,
        "w_saddle_kcal": w_sad,
        "delta_g_dagger_open_kcal": dg_dag,
        "d_centers": d_centers,
        "n_centers": n_centers,
        "W_grid": W_grid,
        "pop_mask": pop_mask,
    }


def block_bootstrap_mbar(
    d_A: np.ndarray,
    n_hb: np.ndarray,
    clashes: np.ndarray,
    N_k: np.ndarray,
    windows: list[dict[str, Any]],
    k_d: float,
    k_n: float,
    d_open_thresh_A: float,
    temp_k: float = 310.0,
    n_boot: int = 200,
    block_size: int = 20,
    seed: int = 42,
) -> dict[str, float]:
    """200-block bootstrap over contiguous window blocks."""
    rng = np.random.default_rng(seed)
    offsets = np.concatenate([[0], np.cumsum(N_k)])
    win_blocks: list[list[np.ndarray]] = []
    for k in range(len(N_k)):
        s, e = int(offsets[k]), int(offsets[k + 1])
        idx_k = np.arange(s, e)
        n_b = max(1, len(idx_k) // block_size)
        blocks = np.array_split(idx_k, n_b)
        win_blocks.append(blocks)

    dg_opens, dg_dags = [], []
    for _ in range(n_boot):
        sel_idx = []
        N_k_b = []
        for blocks in win_blocks:
            chosen = rng.integers(0, len(blocks), size=len(blocks))
            arr = np.concatenate([blocks[c] for c in chosen])
            sel_idx.append(arr)
            N_k_b.append(len(arr))
        cat = np.concatenate(sel_idx)
        N_k_arr = np.array(N_k_b, dtype=int)
        w_n, _ = solve_mbar_unbiased_weights(d_A[cat], n_hb[cat], N_k_arr, windows, k_d, k_n, temp_k)
        obs = compute_pmf_observables(d_A[cat], n_hb[cat], clashes[cat], w_n, d_open_thresh_A, temp_k)
        dg_opens.append(obs["delta_g_open_kcal"])
        if math.isfinite(obs["delta_g_dagger_open_kcal"]):
            dg_dags.append(obs["delta_g_dagger_open_kcal"])

    return {
        "dg_open_std_kcal": float(np.std(dg_opens)),
        "dg_dagger_std_kcal": float(np.std(dg_dags)) if dg_dags else float("nan"),
    }


def classify_decision(dg_open: float, dg_dag: float, hyst_kcal: float) -> str:
    """Apply Section D.4 Go / No-Go Decision Gates."""
    if hyst_kcal > 1.0:
        return "EXTEND_REUS_HYSTERESIS"
    if dg_open <= 1.5 and dg_dag <= 7.0:
        return "GREEN_GO"
    if 1.5 < dg_open <= 3.0 and dg_dag <= 9.5:
        return "YELLOW_CONDITIONAL"
    if dg_open > 3.5 or dg_dag > 11.0:
        return "RED_NO_GO"
    return "YELLOW_BORDERLINE"


def analyze_reus_workdir(
    workdir: Path,
    equil_ns: float = 2.0,
    n_boot: int = 200,
) -> dict[str, Any]:
    """Run full Fwd, Rev, and Combined MBAR analysis on a Stage (ii) REUS workdir."""
    meta = json.loads((workdir / "corridor_grid.json").read_text())
    sys_key = meta["sys_key"]
    k_d = float(meta["k_d"])
    k_n = float(meta["k_n"])
    temp_k = float(meta["temp_k"])
    windows = meta["windows"]
    d_open_thresh = SYSTEM_SPECS[sys_key]["d_open_thresh_A"]

    d_f, n_f, c_f, Nk_f, _ = load_reus_half_samples(workdir / "reus_fwd", windows, equil_ns=equil_ns)
    d_r, n_r, c_r, Nk_r, _ = load_reus_half_samples(workdir / "reus_rev", windows, equil_ns=equil_ns)

    wf, _ = solve_mbar_unbiased_weights(d_f, n_f, Nk_f, windows, k_d, k_n, temp_k)
    wr, _ = solve_mbar_unbiased_weights(d_r, n_r, Nk_r, windows, k_d, k_n, temp_k)
    obs_f = compute_pmf_observables(d_f, n_f, c_f, wf, d_open_thresh, temp_k)
    obs_r = compute_pmf_observables(d_r, n_r, c_r, wr, d_open_thresh, temp_k)

    # Combined samples ordered by window k = 0..K-1
    off_f = np.concatenate([[0], np.cumsum(Nk_f)])
    off_r = np.concatenate([[0], np.cumsum(Nk_r)])
    d_comb, n_comb, c_comb, Nk_comb = [], [], [], []
    for k in range(len(windows)):
        d_comb.append(np.concatenate([d_f[off_f[k]:off_f[k + 1]], d_r[off_r[k]:off_r[k + 1]]]))
        n_comb.append(np.concatenate([n_f[off_f[k]:off_f[k + 1]], n_r[off_r[k]:off_r[k + 1]]]))
        c_comb.append(np.concatenate([c_f[off_f[k]:off_f[k + 1]], c_r[off_r[k]:off_r[k + 1]]]))
        Nk_comb.append(int(Nk_f[k] + Nk_r[k]))
    d_all = np.concatenate(d_comb)
    n_all = np.concatenate(n_comb)
    c_all = np.concatenate(c_comb)
    Nk_all = np.array(Nk_comb, dtype=int)

    w_all, _ = solve_mbar_unbiased_weights(d_all, n_all, Nk_all, windows, k_d, k_n, temp_k)
    obs_all = compute_pmf_observables(d_all, n_all, c_all, w_all, d_open_thresh, temp_k)
    boot = block_bootstrap_mbar(d_all, n_all, c_all, Nk_all, windows, k_d, k_n, d_open_thresh, temp_k, n_boot=n_boot)

    hyst = abs(obs_f["delta_g_open_kcal"] - obs_r["delta_g_open_kcal"])
    decision = classify_decision(obs_all["delta_g_open_kcal"], obs_all["delta_g_dagger_open_kcal"], hyst)

    # Save 2D PMF grid TSV
    pmf_tsv = workdir / "pmf_2d_mbar.tsv"
    lines = ["d_wall_A\tn_HB_cross\tW_kcal_mol"]
    W = obs_all["W_grid"]
    for i, dv in enumerate(obs_all["d_centers"]):
        for j, nv in enumerate(obs_all["n_centers"]):
            if math.isfinite(W[i, j]):
                lines.append(f"{dv:.3f}\t{nv:.3f}\t{W[i, j]:.4f}")
    pmf_tsv.write_text("\n".join(lines) + "\n")

    summary = {
        "sys_key": sys_key,
        "n_windows": len(windows),
        "n_samples_total": int(len(d_all)),
        "p_open": obs_all["p_open"],
        "delta_g_open_kcal": obs_all["delta_g_open_kcal"],
        "delta_g_open_err_kcal": boot["dg_open_std_kcal"],
        "delta_g_dagger_open_kcal": obs_all["delta_g_dagger_open_kcal"],
        "delta_g_dagger_err_kcal": boot["dg_dagger_std_kcal"],
        "delta_g_open_fwd_kcal": obs_f["delta_g_open_kcal"],
        "delta_g_open_rev_kcal": obs_r["delta_g_open_kcal"],
        "hysteresis_kcal": hyst,
        "hysteresis_pass": bool(hyst <= 1.0),
        "decision": decision,
        "pmf_2d_tsv": str(pmf_tsv),
    }
    (workdir / "pmf_mbar_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


def run_synthetic_known_pmf_test(
    target_dg_open: float = 2.20,
    target_dg_dagger: float = 7.50,
    n_per_win: int = 2500,
    seed: int = 2026,
) -> dict[str, Any]:
    """Dry Test #4: Generate Boltzmann samples from exact double-well W_true(d, n) across
    the 40-window corridor grid, calibrate analytical double-well to exact target
    (DeltaG_open=+2.20, DeltaG_dagger=7.50 kcal/mol), and verify MBAR + basin recovery.
    """
    from run_corridor_2d_reus_pmf import build_corridor_grid

    temp_k = 310.0
    rt = 0.00198720425864083 * temp_k
    beta = 1.0 / (KB_KJ_MOL_K * temp_k)
    k_d, k_n = 1500.0, 25.0
    windows = build_corridor_grid("bb08_s1_mpnn3")
    d_open_thresh = SYSTEM_SPECS["bb08_s1_mpnn3"]["d_open_thresh_A"]

    # Analytical corridor potential W_true(d, n) with closed min at (6.0, 4.8),
    # saddle at d=10.8, and open basin d >= 12.21, n <= 0.5.
    # Let f_1d(d) be a double-well constructed via log-sum-exp of two Gaussians + barrier:
    # Actually simplest exact smooth double-well along a curved corridor n_path(d):
    def n_path(d: np.ndarray) -> np.ndarray:
        return 5.0 / (1.0 + np.exp((d - 9.0) / 1.4))

    def build_w_true(e_open_base: float, e_barr: float):
        def w_fn(d: np.ndarray, n: np.ndarray) -> np.ndarray:
            # Closed well centered at d=6.0 A, Open well centered at d=15.8 A, saddle at d=10.8 A
            # Closed harmonic + barrier Gaussian + Open well blended via smooth switch
            w_closed = 0.55 * (d - 6.0) ** 2
            w_open = e_open_base + 0.14 * (d - 15.8) ** 2
            # Smooth two-state envelope + explicit saddle peak at d=10.8
            w_env = -rt * np.logaddexp(-w_closed / rt, -w_open / rt)
            w_sad = e_barr * np.exp(-0.5 * ((d - 10.8) / 1.5) ** 2)
            # Transverse corridor confinement in n_HB around n_path(d)
            w_perp = 1.8 * (n - n_path(d)) ** 2
            return w_env + w_sad + w_perp
        return w_fn

    # Calibrate (e_open_base, e_barr) numerically on ultra-dense continuum grid so exact
    # continuum W_true has EXACT DeltaG_open == +2.20 kcal/mol and DeltaG_dagger == 7.50 kcal/mol
    dg_grid_d = np.linspace(4.0, 20.0, 321)
    dg_grid_n = np.linspace(0.0, 7.0, 141)
    DD, NN = np.meshgrid(dg_grid_d, dg_grid_n, indexing="ij")
    dd_step = dg_grid_d[1] - dg_grid_d[0]
    dn_step = dg_grid_n[1] - dg_grid_n[0]
    open_mask_c = (DD >= d_open_thresh) & (NN <= 0.5)
    closed_mask_c = (DD <= 8.5) & (NN >= 2.0)

    # First tune e_barr and e_open_base iteratively (converges in ~8 iterations)
    e_open_base = 1.8
    e_barr = 6.2
    for _ in range(15):
        w_fn = build_w_true(e_open_base, e_barr)
        W_c = w_fn(DD, NN)
        W_c -= np.min(W_c)
        # Continuum basin-integrated DeltaG_open
        boltz = np.exp(-W_c / rt)
        p_o_true = float(np.sum(boltz[open_mask_c]) / np.sum(boltz))
        dg_o_true = float(-rt * math.log(p_o_true / (1.0 - p_o_true)))
        e_open_base += (target_dg_open - dg_o_true)

        w_fn = build_w_true(e_open_base, e_barr)
        W_c = w_fn(DD, NN)
        W_c -= np.min(W_c)
        _, _, dg_dag_true = find_minimax_mfep_saddle(W_c, np.ones_like(W_c, dtype=bool), closed_mask_c, open_mask_c)
        e_barr += (target_dg_dagger - dg_dag_true)

    w_true_fn = build_w_true(e_open_base, e_barr)
    W_c = w_true_fn(DD, NN)
    W_c -= np.min(W_c)
    boltz = np.exp(-W_c / rt)
    p_o_true = float(np.sum(boltz[open_mask_c]) / np.sum(boltz))
    dg_o_true = float(-rt * math.log(p_o_true / (1.0 - p_o_true)))
    _, _, dg_dag_true = find_minimax_mfep_saddle(W_c, np.ones_like(W_c, dtype=bool), closed_mask_c, open_mask_c)

    # Sample each of the 40 umbrella windows via vectorized Metropolis MCMC from W_true + U_umb_k
    rng = np.random.default_rng(seed)
    d_samples, n_samples, N_k = [], [], []
    for w in windows:
        d0_a, n0 = w["d0_A"], w["n0"]
        d_cur = np.full(16, d0_a, dtype=float)
        n_cur = np.full(16, n0, dtype=float)

        def u_tot(da: np.ndarray, na: np.ndarray) -> np.ndarray:
            u_phys = w_true_fn(da, na)
            u_umb = (0.5 * k_d * ((da / 10.0) - d0_a / 10.0) ** 2 + 0.5 * k_n * (na - n0) ** 2) / KJ_PER_KCAL
            return u_phys + u_umb

        e_cur = u_tot(d_cur, n_cur)
        kept_d, kept_n = [], []
        n_steps_mc = 300 + int(math.ceil(n_per_win / 16)) * 6
        for step in range(n_steps_mc):
            d_prop = d_cur + rng.normal(0.0, 0.30, size=16)
            n_prop = n_cur + rng.normal(0.0, 0.28, size=16)
            # Respect domain bounds (n_HB >= 0, d >= 4.0)
            valid = (n_prop >= 0.0) & (d_prop >= 4.0) & (d_prop <= 20.0)
            e_prop = u_tot(d_prop, n_prop)
            acc = valid & (np.log(rng.random(16)) < -(e_prop - e_cur) / rt)
            d_cur = np.where(acc, d_prop, d_cur)
            n_cur = np.where(acc, n_prop, n_cur)
            e_cur = np.where(acc, e_prop, e_cur)
            if step >= 300 and (step - 300) % 6 == 0:
                kept_d.append(d_cur.copy())
                kept_n.append(n_cur.copy())
        kd = np.concatenate(kept_d)[:n_per_win]
        kn = np.concatenate(kept_n)[:n_per_win]
        d_samples.append(kd)
        n_samples.append(kn)
        N_k.append(len(kd))

    d_all = np.concatenate(d_samples)
    n_all = np.concatenate(n_samples)
    c_all = np.zeros_like(d_all)
    N_k_arr = np.array(N_k, dtype=int)

    w_n, _ = solve_mbar_unbiased_weights(d_all, n_all, N_k_arr, windows, k_d, k_n, temp_k)
    obs = compute_pmf_observables(d_all, n_all, c_all, w_n, d_open_thresh, temp_k, dd_A=0.5, dn_hb=0.35, min_bin_count=5)

    return {
        "true_dg_open_kcal": dg_o_true,
        "true_dg_dagger_kcal": dg_dag_true,
        "recovered_dg_open_kcal": obs["delta_g_open_kcal"],
        "recovered_dg_dagger_kcal": obs["delta_g_dagger_open_kcal"],
        "err_dg_open_kcal": abs(obs["delta_g_open_kcal"] - dg_o_true),
        "err_dg_dagger_kcal": abs(obs["delta_g_dagger_open_kcal"] - dg_dag_true),
        "n_windows": len(windows),
        "n_samples": int(len(d_all)),
        "p_open_true": p_o_true,
        "p_open_recovered": obs["p_open"],
    }


def main() -> None:
    p = argparse.ArgumentParser(description="Option 1 Part D: 2D MBAR PMF & Hysteresis Analyzer")
    p.add_argument("--workdir", type=Path, default=None)
    p.add_argument("--equil-ns", type=float, default=2.0)
    p.add_argument("--n-boot", type=int, default=200)
    p.add_argument("--synthetic-test", action="store_true")
    args = p.parse_args()

    if args.synthetic_test:
        res = run_synthetic_known_pmf_test()
        print(json.dumps(res, indent=2))
        return

    assert args.workdir is not None
    res = analyze_reus_workdir(args.workdir, equil_ns=args.equil_ns, n_boot=args.n_boot)
    print(json.dumps(res, indent=2))


if __name__ == "__main__":
    main()
