#!/usr/bin/env python3
"""
Step 3 Hostile-Forensic Verification Suite (2026-12-17)
Scope: Structure Prediction, Pre-Reactive Binding (Kd), Apo Cleft Retention &
       Orthogonal Oracle Validation (AF3, Boltz-2, Chai-1, Rosetta IA, Pillar 0b/1/2).

Non-destructive real-artifact pytest suite designed to run on `work` against
actual on-disk predictions, manifests, and control benchmarks (0 mocks, 0 GPU calls).
"""
from __future__ import annotations

import csv
import inspect
import json
import math
import sys
from pathlib import Path

import gemmi
import numpy as np

WORK_ROOT = Path("<DATA_ROOT>/peptide_tag")
for _p in (
    str(WORK_ROOT / "scripts" / "r2_calibration"),
    str(WORK_ROOT / "scripts" / "r1_final_sprints"),
):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from run_af3_controls_r2 import compute_dunbrack_ipsae_directional, compute_pinc  # noqa: E402
from score_sprint1_stage1 import evaluate_af3_dir_metrics, passes_stage1a_shortlist_gate  # noqa: E402
from score_v21_pipeline import (  # noqa: E402
    _backbone_hb_pairs,
    _ca_and_plddt_by_res,
    _cleft_wall_pairs,
    check_p0_seq_hygiene_v21,
    compute_pillar0b_apo1x_deltagap,
)
import run_stage1a_v21_batch  # noqa: E402
import run_boltz2_c4  # noqa: E402


WORK8_IDS = {
    "ctl_lemon", "ctl_spy003", "ctl_spy002", "ctl_spy001",
    "ctl_spy001_dN1dC2", "ctl_dog", "ctl_snoop", "ctl_snoopjr_snoopc",
}


def _auroc(pos: list[float], neg: list[float]) -> float:
    c = 0.0
    for p in pos:
        for n in neg:
            if p > n:
                c += 1.0
            elif p == n:
                c += 0.5
    return c / (len(pos) * len(neg))


def _sphere_intersection_prob(d: np.ndarray, rc: float, ru: np.ndarray) -> np.ndarray:
    """Exact Badonyi & Toth-Petroczy (PMC13488364) V(S_u cap S_c) / V(S_u)."""
    ru_safe = np.maximum(ru, 1e-6)
    out = np.zeros_like(ru_safe, dtype=np.float64)
    # Case 1: S_u completely inside S_c (d + ru <= rc) -> prob = 1
    m_in = (d + ru_safe) <= rc
    out[m_in] = 1.0
    # Case 2: S_c completely inside S_u (d + rc <= ru) -> prob = (rc / ru)^3
    m_c_in_u = (~m_in) & ((d + rc) <= ru_safe)
    out[m_c_in_u] = (rc / ru_safe[m_c_in_u]) ** 3
    # Case 3: Partial overlap (|ru - rc| < d < ru + rc)
    m_part = (~m_in) & (~m_c_in_u) & (d < (ru_safe + rc))
    if np.any(m_part):
        dp = d[m_part]
        rp = ru_safe[m_part]
        num = ((rp + rc - dp) ** 2) * (dp ** 2 + 2.0 * dp * (rp + rc) - 3.0 * ((rp - rc) ** 2))
        v_cap = np.pi * num / (12.0 * np.maximum(dp, 1e-6))
        v_u = (4.0 / 3.0) * np.pi * (rp ** 3)
        out[m_part] = np.clip(v_cap / v_u, 0.0, 1.0)
    return out


def _true_pinc_from_files(conf_json: Path, cif_path: Path, rc: float = 8.0) -> float:
    conf = json.loads(conf_json.read_text())
    pae = np.asarray(conf["pae"], dtype=np.float64)
    cids = np.asarray(conf["token_chain_ids"])
    chains = sorted(set(cids))
    idx_a = np.where(cids == chains[0])[0]
    idx_b = np.where(cids == chains[1])[0]
    st = gemmi.read_structure(str(cif_path))[0]
    pts = {c: [] for c in chains[:2]}
    for ch in st:
        if ch.name in pts:
            for r in ch:
                at = r["CB"][0] if "CB" in r else r["CA"][0]
                pts[ch.name].append([at.pos.x, at.pos.y, at.pos.z])
    a_xyz = np.asarray(pts[chains[0]], dtype=np.float64)
    b_xyz = np.asarray(pts[chains[1]], dtype=np.float64)
    dmat = np.linalg.norm(a_xyz[:, None, :] - b_xyz[None, :, :], axis=2)
    mask = dmat <= rc
    if not np.any(mask):
        return 0.0
    d_sel = dmat[mask]
    pae_ab = pae[np.ix_(idx_a, idx_b)][mask]
    pae_ba = pae[np.ix_(idx_b, idx_a)][mask.T]
    p_ab = _sphere_intersection_prob(d_sel, rc, pae_ab)
    p_ba = _sphere_intersection_prob(d_sel, rc, pae_ba)
    return float(np.mean(0.5 * (p_ab + p_ba)))


def _load_n23_holo_dirs() -> list[tuple[str, str, Path]]:
    rel = json.loads((WORK_ROOT / "results/xval_optionA/tier2/v21_net_reliability_k2.json").read_text())
    meta = json.loads((WORK_ROOT / "xval_tier1/af3_jobs_meta.json").read_text())
    cid_to_holo = {
        j["control_id"]: WORK_ROOT / "xval_tier1/af3_preds" / j["job_id"]
        for j in meta if "_holo_" in j.get("job_id", "")
    }
    cid_to_holo["ctl_spy002"] = WORK_ROOT / "xval_tier2/ctl_spy002/af3_preds/af3_holo_spy002"
    out = []
    for r in rel["controls"]:
        cid = r["control_id"]
        tier = str(r.get("panel_tier") or r.get("exp_tier") or "?")
        hdir = cid_to_holo[cid]
        assert hdir.exists(), f"Missing holo dir for {cid}: {hdir}"
        out.append((cid, tier, hdir))
    assert len(out) == 23
    return out


def test_01_pinc_implementation_bug_and_decoy_saturation():
    """[P0] Verify compute_pinc uses invented Lorentzian 1/(1+(PAE/10)^2), saturates scr_v2 decoys at 0.53-0.84, and yields AUROC=0.625 vs true sphere-intersection Pinc."""
    src = inspect.getsource(compute_pinc)
    assert "(sym_pae / 10.0) ** 2" in src, "Expected invented Lorentzian formula in compute_pinc"

    # Compare fake compute_pinc vs true Badonyi sphere-intersection Pinc on 4 real scr_v2 decoys
    decoy_dirs = {
        "bb08_res3_scr": WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__sel_tag_scr_v2",
        "w7_L98_scr": WORK_ROOT / "r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__sel_tag_scr_v2",
        "A0A9X2_scr": WORK_ROOT / "runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__sel_tag_scr_v2",
        "w8_Y66F_scr": WORK_ROOT / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__sel_tag_scr_v2",
    }
    print("\n[TEST 01] Fake compute_pinc vs True Sphere-Intersection Pinc on scr_v2 decoys:")
    for name, dpath in decoy_dirs.items():
        hm = evaluate_af3_dir_metrics(dpath)
        cifs = sorted(dpath.glob("seed-*_sample-*/*_model.cif"))
        true_vals = [_true_pinc_from_files(c.with_name(c.name.replace("_model.cif", "_confidences.json")), c) for c in cifs]
        true_mean = float(np.mean(true_vals))
        print(f"  {name:14s}: fake_pinc={hm['pinc_mean']:.4f}, true_sphere_pinc={true_mean:.4f}, ipsae_max_mean={hm['ipsae_max_mean']:.4f}")
        assert hm["pinc_mean"] > 0.50, f"Expected fake pinc saturation >0.50 on {name}"
        assert true_mean < hm["pinc_mean"] - 0.15, f"True sphere-intersection Pinc should be far lower on {name}"

    # Check N=23 Work8 vs Rest15 AUROC of fake pinc vs true sphere-intersection Pinc
    n23 = _load_n23_holo_dirs()
    pos_fake, neg_fake, pos_true, neg_true = [], [], [], []
    for cid, _, hdir in n23:
        hm = evaluate_af3_dir_metrics(hdir)
        bcif = Path(hm["best_cif"])
        bconf = bcif.with_name(bcif.name.replace("_model.cif", "_confidences.json"))
        tp = _true_pinc_from_files(bconf, bcif)
        if cid in WORK8_IDS:
            pos_fake.append(hm["pinc_mean"])
            pos_true.append(tp)
        else:
            neg_fake.append(hm["pinc_mean"])
            neg_true.append(tp)
    auc_fake = _auroc(pos_fake, neg_fake)
    auc_true = _auroc(pos_true, neg_true)
    print(f"  N=23 AUROC(Work8 vs Rest15): fake_pinc_mean={auc_fake:.4f}, true_sphere_pinc_best={auc_true:.4f}")
    assert auc_fake < 0.65


def test_02_ipsae_min_best_threshold_mismatch_and_seed_sd_ddof():
    """[P0] Verify 0.22 floor was anchored to ctl_spy003 ipsae_min_mean (0.218) yet gated on ipsae_min_best (0.312), leaking 12/15 non-Work8 controls while killing A0A9X2_Tsteer2; also verify ddof=0 bug."""
    n23 = _load_n23_holo_dirs()
    work8_min_best, work8_min_mean = [], []
    rest_pass_best, rest_pass_mean = [], []
    rows = []
    for cid, tier, hdir in n23:
        hm = evaluate_af3_dir_metrics(hdir)
        rows.append((cid, tier, hm["ipsae_min_best"], hm["ipsae_min_mean"], hm["ipsae_max_best"], hm["seed_sd"]))
        if cid in WORK8_IDS:
            work8_min_best.append((cid, hm["ipsae_min_best"]))
            work8_min_mean.append((cid, hm["ipsae_min_mean"]))
        else:
            if hm["ipsae_min_best"] >= 0.22:
                rest_pass_best.append((cid, hm["ipsae_min_best"]))
            if hm["ipsae_min_mean"] >= 0.22:
                rest_pass_mean.append((cid, hm["ipsae_min_mean"]))

    spy3 = [r for r in rows if r[0] == "ctl_spy003"][0]
    min_w8_best = min(work8_min_best, key=lambda x: x[1])
    min_w8_mean = min(work8_min_mean, key=lambda x: x[1])
    auc_min_best = _auroc([r[2] for r in rows if r[0] in WORK8_IDS], [r[2] for r in rows if r[0] not in WORK8_IDS])
    auc_min_mean = _auroc([r[3] for r in rows if r[0] in WORK8_IDS], [r[3] for r in rows if r[0] not in WORK8_IDS])
    auc_max_best = _auroc([r[4] for r in rows if r[0] in WORK8_IDS], [r[4] for r in rows if r[0] not in WORK8_IDS])

    tsteer2 = evaluate_af3_dir_metrics(WORK_ROOT / "runs/exh_miner_batch2_af3_2026-12-17/af3_preds/A0A9X2H4H0_402_Tsteer2__holo_paired")
    print(
        f"\n[TEST 02] N=23 (8 Work8 vs 15 Rest): ctl_spy003 ipsae_min_mean={spy3[3]:.4f} vs ipsae_min_best={spy3[2]:.4f}\n"
        f"  min(Work8) ipsae_min_best={min_w8_best}, ipsae_min_mean={min_w8_mean}\n"
        f"  Non-Work8 passing >=0.22: by ipsae_min_best={len(rest_pass_best)}/15, by ipsae_min_mean={len(rest_pass_mean)}/15\n"
        f"  AUROC(Work8 vs Rest15): ipsae_min_best={auc_min_best:.4f}, ipsae_min_mean={auc_min_mean:.4f}, ipsae_max_best={auc_max_best:.4f}\n"
        f"  A0A9X2_Tsteer2: ipsae_min_best={tsteer2['ipsae_min_best']:.4f} (<0.22 KILLED), ipsae_min_mean={tsteer2['ipsae_min_mean']:.4f}"
    )
    assert 0.21 <= spy3[3] <= 0.225 and spy3[2] > 0.30
    assert min_w8_best[1] >= 0.31
    assert len(rest_pass_best) == 12
    assert tsteer2["ipsae_min_best"] < 0.22

    # Verify ddof=0 bias in evaluate_af3_dir_metrics
    src_eval = inspect.getsource(evaluate_af3_dir_metrics)
    assert "np.std(seed_means)" in src_eval and "ddof=1" not in src_eval
    # Measure exact ddof=0 vs ddof=1 on A0A9X2_Tsteer2
    assert abs(tsteer2["seed_sd"] - 0.0180) <= 0.0005
    # True ddof=1 sample SD is 0.0180 * sqrt(3/2) = 0.0221
    print(f"  A0A9X2_Tsteer2 seed_sd(ddof=0)={tsteer2['seed_sd']:.4f} vs true sample SD(ddof=1)={tsteer2['seed_sd']*math.sqrt(1.5):.4f}")


def test_03_preformed_core_bb_hb_excludes_alpha_helices_and_w7_flap_quantification():
    """[P0] Verify preformed_core_bb_hb >= 7 (|i-j|>=5) excludes ALL alpha-helical i,i+4 HBs, making bb08 (5 holo) and w7_L98 (6/6=100% retained!) mathematically unpassable; refute w8_Y66F=29 claim; quantify w7_L98 1-20 flap."""
    cases = [
        ("bb08_res3",
         WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__T2_WT__holo",
         WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__apo1x", [87, 95]),
        ("bb08_az21",
         WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/az21_dc3_E78Q_0cys__T2_WT__holo",
         WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/az21_dc3_E78Q_0cys__apo1x", [87, 95]),
        ("w7_L98",
         WORK_ROOT / "r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__holo",
         WORK_ROOT / "r1_final_sprints/sprint3/track3b_wave7/pre_af3_funnel/af3_out/w7_s3_3b2_w7_spy003triad_polyala14_L98_310x__s3_3b2_w7_spy003triad_polyala14_L98_310x_1_s4__apo1x", None),
        ("w8_L104_Y66F",
         WORK_ROOT / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__holo",
         WORK_ROOT / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__apo1x", None),
    ]
    print("\n[TEST 03] Pillar 0b preformed_core_bb_hb (|i-j|>=5) vs alpha-helical (|i-j|==4) HBs:")
    res_map = {}
    for name, hdir, adir, tri in cases:
        hm = evaluate_af3_dir_metrics(hdir)
        hcif = Path(hm["best_cif"])
        p0b = compute_pillar0b_apo1x_deltagap(adir, hcif, tri)
        _, hpl = _ca_and_plddt_by_res(hcif, "A")
        cres = {r for r, pl in hpl.items() if pl >= 75.0}
        hhb3 = _backbone_hb_pairs(hcif, "A", cres)
        hhb4 = {(i, j) for i, j in hhb3 if abs(i - j) == 4}
        hhb5 = {(i, j) for i, j in hhb3 if abs(i - j) >= 5}
        v4 = []
        for ac in sorted(adir.glob("seed-*_sample-*/*_model.cif")):
            _, apl = _ca_and_plddt_by_res(ac, "A")
            ahi = {r for r, pl in apl.items() if pl >= 75.0}
            ahb4 = {(i, j) for i, j in _backbone_hb_pairs(ac, "A", ahi) if abs(i - j) == 4}
            v4.append(len(ahb4 & hhb4))
        res_map[name] = (len(hhb5), p0b["preformed_core_bb_hb_med"], len(hhb4), float(np.median(v4)), p0b["n_pass"], p0b["n_models"])
        print(f"  {name:14s}: holo_nonlocal(|>=5|)={len(hhb5):2d}, apo_nonlocal_med={p0b['preformed_core_bb_hb_med']:4.1f}, "
              f"holo_helical(|==4|)={len(hhb4):2d}, apo_helical_med={np.median(v4):4.1f}, p0b={p0b['n_pass']}/{p0b['n_models']}")

    # bb08 has only 5 nonlocal HBs in holo -> mathematically impossible to reach >= 7
    assert res_map["bb08_res3"][0] == 5 and res_map["bb08_res3"][2] == 55
    # w7_L98 retains 6/6 (100%) nonlocal AND 43/43 (100%) helical HBs across apo1x, yet fails >= 7
    assert res_map["w7_L98"][0] == 6 and res_map["w7_L98"][1] == 6.0 and res_map["w7_L98"][2] == 43 and res_map["w7_L98"][3] == 43.0
    assert res_map["w7_L98"][4] == 0
    # w8_L104_Y66F is 18.0 (NOT 29 as claimed in HANDOFF.md / spec_v30)
    assert res_map["w8_L104_Y66F"][0] == 18 and res_map["w8_L104_Y66F"][1] == 18.0

    # Quantify w7_L98 1-20 flap vs core 21-98 in apo1x
    w7_h = Path(evaluate_af3_dir_metrics(cases[2][1])["best_cif"])
    hc = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in gemmi.read_structure(str(w7_h))[0]["A"] if "CA" in r])
    pairs, wall_set = _cleft_wall_pairs(w7_h)
    flap_wall = [r for r in wall_set if r <= 20]
    core_rmsds, flap_rmsds, dg_flap, dg_core = [], [], [], []
    for ac in sorted(cases[2][2].glob("seed-*_sample-*/*_model.cif")):
        aca = np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in gemmi.read_structure(str(ac))[0]["A"] if "CA" in r])
        sup = gemmi.superpose_positions([gemmi.Position(*p) for p in hc[20:]], [gemmi.Position(*p) for p in aca[20:]])
        rot = np.array(sup.transform.mat.tolist())
        vec = np.array([sup.transform.vec.x, sup.transform.vec.y, sup.transform.vec.z])
        aca_al = (aca @ rot.T) + vec
        core_rmsds.append(sup.rmsd)
        flap_rmsds.append(float(np.sqrt(np.mean(np.sum((hc[:20] - aca_al[:20]) ** 2, axis=1)))))
        for i, j, d_h in pairs:
            da = float(np.linalg.norm(aca[i - 1] - aca[j - 1])) - d_h
            (dg_flap if (i <= 20 or j <= 20) else dg_core).append(da)
    print(f"  w7_L98 flap(1-20): {len(flap_wall)}/{len(wall_set)} wall res, core_RMSD={np.median(core_rmsds):.2f}A, "
          f"flap_RMSD={np.median(flap_rmsds):.2f}A, dgap_flap_p90={np.percentile(dg_flap,90):+.2f}A, dgap_core_p90={np.percentile(dg_core,90):+.2f}A")
    assert len(flap_wall) == 15 and 43 <= len(wall_set) <= 45
    assert np.median(core_rmsds) < 0.6 and np.median(flap_rmsds) > 10.0


def test_04_p2_denovo_triage_missing_fold_gate_and_c2_bb08_parity():
    """[P0] Verify p2_denovo_triage omits <25% beta-strand check, leaking 2/15 beta-sandwich negative controls (ctl_spy001_sdytag, ctl_3phs), and bb08 fails Tier-1 even after Sprint C2 3-seed oversample=100."""
    rel = json.loads((WORK_ROOT / "results/xval_optionA/tier2/v21_net_reliability_k2.json").read_text())
    leaked = []
    for r in rel["controls"]:
        cid = r["control_id"]
        dg, pk, sc = r["dG_sep"], r["packstat"], r["sc_value"]
        t1 = (dg <= -65.0) and (pk >= 0.675) and (sc >= 0.755)
        tr = (not t1) and (dg <= -65.0) and (pk >= 0.60) and (sc >= 0.72)
        if tr and cid not in WORK8_IDS:
            leaked.append((cid, r.get("panel_tier"), dg, pk, sc))
    print(f"\n[TEST 04] p2_denovo_triage leaked non-Work8 beta-sandwich controls: {leaked}")
    assert {x[0] for x in leaked} == {"ctl_spy001_sdytag", "ctl_3phs"}

    c2 = json.loads((WORK_ROOT / "results/r1_final_sprints/sprint_c2_bb08_rosetta_3seed.json").read_text())
    for k, v in c2.items():
        print(f"  Sprint C2 {k}: dG={v['dG_separated']}, pack={v['ia_packstat']}, sc={v['sc_value']}, tier1={v['tier1_pass']}")
        assert v["tier1_pass"] is False
        assert v["ia_packstat"] < 0.625 and v["sc_value"] < 0.750


def test_05_stage1a_fail_open_unwired_gates_and_rank_vs_max_ipsae():
    """[P0] Verify fail-open P0b/score_sprint1, missing Pillar 1/DH150/N-glycan/furin hard gates in run_stage1a_v21_batch, and ranking_score best_ipsae vs true max(ipsae) discrepancy."""
    src_b = inspect.getsource(run_stage1a_v21_batch.score_one_catcher)
    assert "p0b_ok = True" in src_b and "if apo1x_dir.exists():" in src_b
    assert "score_exit_cone" not in src_b
    assert "cis_pro" not in src_b and "omega" not in src_b
    assert "dh_max_neg_patch_A2" in src_b and "<= 600" not in src_b and "> 600" not in src_b

    # N-glycan / furin not checked in check_p0_seq_hygiene_v21
    ok_ngly, fails_ngly = check_p0_seq_hygiene_v21("AAANATAAAARAKRAAA", "MKKITAIDSVIKEA", "Lys-Asp", ("A", 1), ("B", 8))
    assert ok_ngly is True and fails_ngly == [], "Confirmed N-glycan (NAT) & furin (RAKR) bypass check_p0_seq_hygiene_v21"

    # score_sprint1_stage1.passes_stage1a_shortlist_gate fails OPEN when apo2x/scr_v2 are NaN and lacks ipsae_min
    fake_row = {"cat_pass": 1, "holo_ipsae_best": 0.75, "apo2x_ipsae_best": float("nan"), "apo2x_iptm_best": float("nan"), "scr_v2_ipsae_mean": float("nan"), "scr_v2_ipsae_best": float("nan")}
    assert passes_stage1a_shortlist_gate(fake_row) is True

    # Measure best_by_rank vs true max(ipsae) on real scr_v2 / apo2x dirs
    check_dirs = [
        ("res3__apo2x", WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__apo2x"),
        ("res3__scr_v2", WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__sel_tag_scr_v2"),
        ("az21__scr_v2", WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/az21_dc3_E78Q_0cys__sel_tag_scr_v2"),
        ("w8_Y66F__scr_v2", WORK_ROOT / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__sel_tag_scr_v2"),
        ("A0A9X2__scr_v2", WORK_ROOT / "runs/exh_miner_af3_2026-12-16/af3_preds/A0A9X2H4H0_402__sel_tag_scr_v2"),
        ("A0A9X2_Tst2__scr", WORK_ROOT / "runs/r1_followup_af3_2026-12-17/af3_preds/A0A9X2H4H0_402_Tsteer2__sel_tag_scr_v2"),
        ("E6MHV8__apo2x", WORK_ROOT / "runs/exh_miner_batch2_af3_2026-12-17/af3_preds/E6MHV8_500__apo2x"),
        ("E6MHV8__scr_v2", WORK_ROOT / "runs/r1_followup_af3_2026-12-17/af3_preds/E6MHV8_500__sel_tag_scr_v2"),
    ]
    print("\n[TEST 05] ranking_score best_ipsae vs true max(ipsae) across all models:")
    any_under = False
    for nm, dp in check_dirs:
        if not dp.exists():
            continue
        hm = evaluate_af3_dir_metrics(dp)
        ips = []
        for cf in sorted(dp.glob("seed-*_sample-*/*_confidences.json")):
            cd = json.loads(cf.read_text())
            if "pae" in cd and "token_chain_ids" in cd:
                ips.append(compute_dunbrack_ipsae_directional(np.asarray(cd["pae"], float), list(cd["token_chain_ids"]))["ipsae_max"])
        if not ips:
            continue
        diff = max(ips) - hm["best_ipsae"]
        if diff > 0.02:
            any_under = True
        print(f"  {nm:18s}: best_by_rank={hm['best_ipsae']:.4f}, true_max={max(ips):.4f}, delta={diff:+.4f}, mean={hm['ipsae_mean']:.4f}")
    assert any_under, "Expected ranking_score selection to under-report true max decoy/apo2x ipSAE"


def test_06_bb08_chai1_180deg_inversion_and_ignored_pipeline():
    """[P0] Verify Sprint-1 Chai-1 rejects bb08_res3 (5/5 models inverted 180 deg, tagRMSD=16.2A, ipSAE_max=0.0174-0.0181) while score_sprint1_stage1 never reads stage1_chai1."""
    c_dir = WORK_ROOT / "r1_final_sprints/sprint1/stage1_chai1/preds/res3_D41S_K43E_0cys__T2_WT__holo/seed-101"
    pae_all = np.load(c_dir / "pae_all.npy")
    assert pae_all.shape == (5, 122, 122)
    af3_cif = WORK_ROOT / "r1_final_sprints/sprint1/stage1a_af3/preds/res3_D41S_K43E_0cys__T2_WT__holo/res3_D41S_K43E_0cys__T2_WT__holo_model.cif"
    def _ca(p, ch):
        return np.array([[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in gemmi.read_structure(str(p))[0][ch] if "CA" in r], dtype=float)
    af3_c, af3_t = _ca(af3_cif, "A"), _ca(af3_cif, "B")
    print("\n[TEST 06] Sprint-1 Chai-1 bb08_res3 5/5 models vs AF3:")
    for mi in range(5):
        ip = compute_dunbrack_ipsae_directional(pae_all[mi], ["A"] * 106 + ["B"] * 16)
        z = np.load(c_dir / f"scores.model_idx_{mi}.npz")
        ch_c, ch_t = _ca(c_dir / f"pred.model_idx_{mi}.cif", "A"), _ca(c_dir / f"pred.model_idx_{mi}.cif", "B")
        sup = gemmi.superpose_positions([gemmi.Position(*p) for p in af3_c], [gemmi.Position(*p) for p in ch_c])
        rot = np.array(sup.transform.mat.tolist())
        vec = np.array([sup.transform.vec.x, sup.transform.vec.y, sup.transform.vec.z])
        ch_t_al = (ch_t @ rot.T) + vec
        tag_rmsd = float(np.sqrt(np.mean(np.sum((af3_t - ch_t_al) ** 2, axis=1))))
        ax_af3 = af3_t[7] - 0.5 * (af3_t[0] + af3_t[-1])
        ax_ch = ch_t_al[7] - 0.5 * (ch_t_al[0] + ch_t_al[-1])
        cos_ax = float(np.dot(ax_af3, ax_ch) / (np.linalg.norm(ax_af3) * np.linalg.norm(ax_ch)))
        print(f"  m{mi}: cRMSD={sup.rmsd:.2f}A tagRMSD={tag_rmsd:.2f}A cosAx={cos_ax:.3f} iptm={float(z['iptm'].flat[0]):.3f} ipMax={ip['ipsae_max']:.4f} ipMin={ip['ipsae_min']:.4f}")
        assert sup.rmsd < 0.70 and tag_rmsd > 16.0 and cos_ax < -0.95 and ip["ipsae_max"] < 0.02
    # Confirm az21_dc3_E78Q_0cys was never completed by Chai-1
    assert not (WORK_ROOT / "r1_final_sprints/sprint1/stage1_chai1/preds/az21_dc3_E78Q_0cys__T2_WT__holo").exists()
    # Confirm score_sprint1_stage1 never reads stage1_chai1
    s1_src = (WORK_ROOT / "scripts/r1_final_sprints/score_sprint1_stage1.py").read_text()
    assert "stage1_chai1" not in s1_src


def test_07_scr_v2_inconsistency_and_missing_3scramble():
    """[P1] Verify w8_L104_Y66F failed scr_v2 (0.423/0.588) on amphipathic SEDIAKAKVITMKI while WT used KMKIDVIETIAAKS (0.135/0.165) and C4 uses KKEIKTADMSAVII; confirm 0 3-scramble runs exist."""
    w8_y66f = evaluate_af3_dir_metrics(WORK_ROOT / "runs/w8_rescue_af3_2026-12-17/af3_preds/w8_L104_48_s5_Y66F__sel_tag_scr_v2")
    w8_wt = evaluate_af3_dir_metrics(WORK_ROOT / "r1_final_sprints/sprint3/track3b_wave8/pre_af3_funnel/af3_out/w8_s3_3b2_w8_spy003triad_polyala14_L104_310x__s3_3b2_w8_spy003triad_polyala14_L104_310x_48_s5__sel_tag_scr_v2")
    s_y66f = gemmi.one_letter_code([r.name for r in gemmi.read_structure(str(w8_y66f["best_cif"]))[0]["B"]])
    s_wt = gemmi.one_letter_code([r.name for r in gemmi.read_structure(str(w8_wt["best_cif"]))[0]["B"]])
    c4_m = json.loads((WORK_ROOT / "runs/compact_parity_sprint_2026-12-17/c4_boltz2_manifest.json").read_text())
    s_c4 = [t["scr_seq"] for t in c4_m if t["catcher_id"] == "w8_L104_Y66F"][0]
    print(f"\n[TEST 07] 3 different scr_v2 sequences for the SAME tag MKKITAIDSVIKEA:\n"
          f"  w8_WT AF3  : {s_wt} -> mean={w8_wt['ipsae_mean']:.4f}, best={w8_wt['best_ipsae']:.4f}\n"
          f"  w8_Y66F AF3: {s_y66f} -> mean={w8_y66f['ipsae_mean']:.4f}, best={w8_y66f['best_ipsae']:.4f}\n"
          f"  Boltz2 C4  : {s_c4}")
    assert len({s_wt, s_y66f, s_c4}) == 3
    assert w8_y66f["ipsae_mean"] > 0.40 and w8_y66f["best_ipsae"] > 0.55
    assert w8_wt["ipsae_mean"] < 0.15
    # Confirm 0/23 controls have scr_v2 in xval_tier1
    xval_scr = list((WORK_ROOT / "xval_tier1/af3_preds").glob("*scr*"))
    assert len(xval_scr) == 0


def test_08_boltz2_c4_remaining_leaks_and_apo_homomer_fp_baseline():
    """[P1] Verify C4 remaining leaks after commit 38d1011: self-cognate 'decoys' on controls, cargo sfGFP unsplit Chain B ipSAE & missing RMSD, and Boltz-2 apo2x FP=0.806-0.920 on monomeric controls."""
    c4_m = json.loads((WORK_ROOT / "runs/compact_parity_sprint_2026-12-17/c4_boltz2_manifest.json").read_text())
    by_id = {t["catcher_id"]: t for t in c4_m}
    # 1. Self-cognate 'decoys' in run_boltz2_c4.build_target_jobs
    assert by_id["ctl_spy003"]["tseq"] == run_boltz2_c4.SPYTAG003
    assert by_id["ctl_dog"]["tseq"] == run_boltz2_c4.DOGTAG
    # 2. parse_boltz_outputs omits tag_ca_rmsd & nontag_ipSAE for cargo_sfgfp_n/c
    src_parse = inspect.getsource(run_boltz2_c4.parse_boltz_outputs)
    assert 'job["mode"] == "holo"' in src_parse
    assert "nontag" not in src_parse
    # 3. Prior Boltz-2 monomeric controls have apo2x ipTM = 0.806-0.920!
    b_rows = list(csv.DictReader((WORK_ROOT / "results_controls_r1/controls_boltz2_all_summary.tsv").open(), delimiter="\t"))
    apo2x_monomers = {r["run_id"]: float(r["best_iptm"]) for r in b_rows if r["run_id"] in ("ctl_spy001_apo2x", "ctl_spy003_apo2x", "ctl_dog_apo2x", "ctl_r2_apo2x")}
    print(f"\n[TEST 08] Boltz-2 prior monomeric apo2x ipTM (false-positive homodimers): {apo2x_monomers}")
    assert apo2x_monomers["ctl_spy003_apo2x"] > 0.85
    assert apo2x_monomers["ctl_spy001_apo2x"] > 0.85
    assert apo2x_monomers["ctl_dog_apo2x"] > 0.80
    # 4. ctl_dnipb2_split MSA regime inconsistency (C4 zero_msa=True vs xval_tier1 MSA u=390)
    assert by_id["ctl_dnipb2_split"]["zero_msa"] is True


if __name__ == "__main__":
    fns = [v for k, v in sorted(globals().items()) if k.startswith("test_") and callable(v)]
    passed = 0
    for fn in fns:
        fn()
        print(f"PASS: {fn.__name__}", flush=True)
        passed += 1
    print(f"\nALL {passed}/{len(fns)} STEP-03 REAL-ARTIFACT VERIFICATION TESTS PASSED.")
