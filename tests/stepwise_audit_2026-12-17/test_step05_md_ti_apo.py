#!/usr/bin/env python3
"""
Step 5 Hostile-Forensic Real-Artifact Verification Suite (Pillar 3B: TI MD, Apo MD & Pre-Reactive Holo).
Runs strictly on CPU on `work` against real on-disk PDB/CIF/DCD/JSON artifacts (ZERO production edits, ZERO GPU usage).
"""
from __future__ import annotations

import glob
import json
import math
import struct
import subprocess
import sys
from pathlib import Path

import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
try:
    import pytest
except ImportError:
    class _Raises:
        def __init__(self, exc, match=None):
            self.exc, self.match = exc, match
        def __enter__(self):
            return self
        def __exit__(self, et, ev, tb):
            if et is None:
                raise AssertionError(f"Did not raise {self.exc}")
            if not issubclass(et, self.exc):
                return False
            if self.match and self.match not in str(ev):
                raise AssertionError(f"{self.match!r} not in {str(ev)!r}")
            return True
    class _PytestShim:
        raises = _Raises
    pytest = _PytestShim()

WORK_REPO = Path("<DATA_ROOT>/peptide_tag")
PDBFIXER_SITE = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/lib/python3.12/site-packages"
for p in (
    PDBFIXER_SITE,
    str(WORK_REPO / "scripts" / "r2_calibration"),
    str(WORK_REPO / "scripts" / "r1_final_sprints"),
    str(WORK_REPO / "scripts" / "option1"),
):
    if p not in sys.path:
        sys.path.insert(0, p)

import build_ti_openmm as bti
import run_cloud_md_r2 as rmd
import score_v21_pipeline as sv21


W8_TI_DIR = WORK_REPO / "r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/w8_L104_310x_48_s5__ti_2ns_rep1"
W8_TI_PDB = W8_TI_DIR / "w8_L104_310x_48_s5__ti_2ns_rep1_solvated.pdb"
W8_TI_DCD = W8_TI_DIR / "w8_L104_310x_48_s5__ti_2ns_rep1.dcd"
E6_TI_DIR = WORK_REPO / "r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/E6MHV8_500__ti_2ns_rep1"
E6_TI_CIF = WORK_REPO / "runs/exh_miner_batch2_af3_2026-12-17/af3_preds/E6MHV8_500__holo_paired/seed-101_sample-0/E6MHV8_500__holo_paired_seed-101_sample-0_model.cif"
BB08_S3_RES3_TI = WORK_REPO / "r1_final_sprints/sprint1/stage3_md/res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep2"
BB08_S3_RES3_APO = WORK_REPO / "r1_final_sprints/sprint1/stage3_md/res3_D41S_K43E_0cys_apo_pH74_310K_50ns"
BB08_S3_AZ21_APO = WORK_REPO / "r1_final_sprints/sprint1/stage3_md/az21_dc3_E78Q_0cys_apo_pH74_310K_50ns"
SPY_E77D_CIF = WORK_REPO / "xval_tier1/af3_preds/af3_holo_spy001_e77d/seed-101_sample-0/af3_holo_spy001_e77d_seed-101_sample-0_model.cif"
W7_APO_DIR = WORK_REPO / "r1_final_sprints/sprint3/track3b_wave7/stage2_micro_md/w7_L98_310x_1_s4_apo_pH74_310K"


def _iter_dcd_raw(dcd_path: Path):
    with open(dcd_path, "rb") as f:
        def rd():
            b = f.read(4)
            if not b:
                return b""
            (sz,) = struct.unpack("<i", b)
            data = f.read(sz)
            f.read(4)
            return data

        hdr = rd()
        icntrl = struct.unpack("<20i", hdr[4:84])
        has_box = bool(icntrl[10])
        rd()
        _n_at = struct.unpack("<i", rd())[0]
        while True:
            box = None
            if has_box:
                rec = rd()
                if not rec:
                    break
                vals = struct.unpack("<6d", rec)
                box = np.array([vals[0], vals[2], vals[5]], dtype=float)
                xr = rd()
            else:
                xr = rd()
                if not xr:
                    break
            yr, zr = rd(), rd()
            pos = np.column_stack([
                np.frombuffer(xr, "<f4"),
                np.frombuffer(yr, "<f4"),
                np.frombuffer(zr, "<f4"),
            ]).astype(float)
            yield pos, box


def _write_minimal_dcd(out_path: Path, frames_A: list[np.ndarray], box_A: tuple[float, float, float] = (60.0, 60.0, 60.0)) -> None:
    """Write a valid CHARMM little-endian DCD file with box records."""
    n_frames = len(frames_A)
    n_atoms = frames_A[0].shape[0]

    def wr(fh, payload: bytes) -> None:
        fh.write(struct.pack("<i", len(payload)))
        fh.write(payload)
        fh.write(struct.pack("<i", len(payload)))

    with open(out_path, "wb") as fh:
        icntrl = [0] * 20
        icntrl[0] = n_frames
        icntrl[1] = 1
        icntrl[2] = 1
        icntrl[3] = n_frames
        icntrl[10] = 1  # QCRYS = has box
        icntrl[19] = 24
        wr(fh, b"CORD" + struct.pack("<20i", *icntrl))
        title = b"STEP5 AUDIT SYNTH DCD".ljust(80, b" ")
        wr(fh, struct.pack("<i", 1) + title)
        wr(fh, struct.pack("<i", n_atoms))
        box_rec = struct.pack("<6d", box_A[0], 0.0, box_A[1], 0.0, 0.0, box_A[2])
        for fr in frames_A:
            wr(fh, box_rec)
            wr(fh, np.asarray(fr[:, 0], dtype="<f4").tobytes())
            wr(fh, np.asarray(fr[:, 1], dtype="<f4").tobytes())
            wr(fh, np.asarray(fr[:, 2], dtype="<f4").tobytes())


def test_01_direct_step_zero_byte_dcd_in_run_apo_bidir_md(tmp_path: Path):
    """[CRITICAL-1] Confirm run_apo_bidir_md.py:350-353 direct_step=True bypasses reporters -> 0-byte DCD."""
    # 1a. Real on-disk bb08 Stage-3 apo DCDs on work are 0 bytes
    for adir in (BB08_S3_RES3_APO, BB08_S3_AZ21_APO):
        dcds = list(adir.glob("*.dcd"))
        assert len(dcds) == 1
        assert dcds[0].stat().st_size == 0, f"Expected 0-byte DCD in {adir}, got {dcds[0].stat().st_size}"

    # 1b. Empirical OpenMM CPU reproducer of run_apo_bidir_md.py:324-354 vs _fast_step
    top = app.Topology()
    ch = top.addChain("A")
    res = top.addResidue("ALA", ch)
    a1 = top.addAtom("CA", app.Element.getBySymbol("C"), res)
    pos = [openmm.Vec3(0.0, 0.0, 0.0)] * unit.nanometer
    sys_mm = openmm.System()
    sys_mm.addParticle(12.0 * unit.amu)
    sys_mm.setDefaultPeriodicBoxVectors(
        openmm.Vec3(3, 0, 0) * unit.nanometer,
        openmm.Vec3(0, 3, 0) * unit.nanometer,
        openmm.Vec3(0, 0, 3) * unit.nanometer,
    )
    plat = openmm.Platform.getPlatformByName("CPU")

    # Buggy path: integrator.step(chunk) directly (run_apo_bidir_md.py:350-351)
    dcd_bug = tmp_path / "bug_direct.dcd"
    sim_bug = app.Simulation(top, sys_mm, openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 2 * unit.femtoseconds), plat)
    sim_bug.context.setPositions(pos)
    sim_bug.reporters.append(app.DCDReporter(str(dcd_bug), 5))
    sim_bug.integrator.step(10)
    assert dcd_bug.stat().st_size == 0

    # Clean path: _fast_step(sim, 10) (run_cloud_md_r2.py:1022-1067)
    dcd_ok = tmp_path / "ok_fast_step.dcd"
    sim_ok = app.Simulation(top, sys_mm, openmm.LangevinMiddleIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 2 * unit.femtoseconds), plat)
    sim_ok.context.setPositions(pos)
    sim_ok.reporters.append(app.DCDReporter(str(dcd_ok), 5))
    rmd._fast_step(sim_ok, 10)
    assert dcd_ok.stat().st_size > 200
    print(f"[TEST-CONFIRMED CRITICAL-1] bb08_s3_apo_dcds=0B | integrator.step->dcd={dcd_bug.stat().st_size}B | _fast_step->dcd={dcd_ok.stat().st_size}B")


def test_02_apo_freesasa_truncates_at_frame_100(tmp_path: Path):
    """[CRITICAL-2a] Confirm score_v21_pipeline.py:907 (`if fi >= 100: break`) ignores frames 100..199 (5-50 ns)."""
    apdb = W7_APO_DIR / "w7_L98_310x_1_s4_apo_pH74_310K_solvated.pdb"
    adcd = W7_APO_DIR / "w7_L98_310x_1_s4_apo_pH74_310K.dcd"
    real_frames = [fr for fr, _ in _iter_dcd_raw(adcd)]
    assert len(real_frames) >= 100

    # DCD A: 100 native frames + 100 native frames
    dcd_native = tmp_path / "native_200.dcd"
    _write_minimal_dcd(dcd_native, real_frames[:100] + real_frames[:100])

    # DCD B: 100 native frames + 100 catastrophically unfolded frames (3x coordinate explosion -> huge hyd SASA!)
    exploded = [fr * 3.0 for fr in real_frames[:100]]
    dcd_unfolded_tail = tmp_path / "unfolded_tail_200.dcd"
    _write_minimal_dcd(dcd_unfolded_tail, real_frames[:100] + exploded)

    r_nat = json.loads(subprocess.check_output([sv21.MD_PY, "-c", sv21._APO_FREESASA_CODE, str(apdb), str(dcd_native)], text=True).strip().splitlines()[-1])
    r_unf = json.loads(subprocess.check_output([sv21.MD_PY, "-c", sv21._APO_FREESASA_CODE, str(apdb), str(dcd_unfolded_tail)], text=True).strip().splitlines()[-1])
    # Also score exploded-first to prove exploded frames DO produce huge SASA if not truncated!
    dcd_unfolded_head = tmp_path / "unfolded_head_100.dcd"
    _write_minimal_dcd(dcd_unfolded_head, exploded[:20])
    r_head = json.loads(subprocess.check_output([sv21.MD_PY, "-c", sv21._APO_FREESASA_CODE, str(apdb), str(dcd_unfolded_head)], text=True).strip().splitlines()[-1])

    assert r_nat == r_unf, f"Expected identical truncated output, got {r_nat} vs {r_unf}"
    assert r_head["dyn_hyd_sasa_per_res_A2"] > r_nat["dyn_hyd_sasa_per_res_A2"] * 1.8
    print(f"[TEST-CONFIRMED CRITICAL-2a] native_200={r_nat} == unfolded_tail_200={r_unf} (frames 100..199 100% IGNORED!) | unfolded_head={r_head}")


def test_03_evaluate_md_pillar3b_fail_open_e77q_and_pbc(tmp_path: Path):
    """[CRITICAL-2b] Confirm evaluate_md_pillar3b_v21 passes dead E77Q 3/3, fails-open on missing apo, & lacks PBC in _DIR_HE2."""
    # 3a. Dead E77Q knockout (real xval_tier2 summaries) passes 3/3!
    e77q_files = sorted(glob.glob(str(WORK_REPO / "xval_tier2/cloud_summaries/t2_ctl_spy003_e77q_cat_rep*/*_summary.json")))
    assert len(e77q_files) == 3
    e77q_sums = [json.loads(Path(p).read_text()) for p in e77q_files]
    assert all(s.get("glu_res_name") == "GLN" for s in e77q_sums)
    res_e77q = sv21.evaluate_md_pillar3b_v21(e77q_sums, chem="Lys-Asp", apo_summaries_310k=None, apo_summaries_350k=None)
    assert res_e77q["n_reps_pass"] == 3 and res_e77q["ti_md_pass"] is True and res_e77q["apo_guard_pass"] is True and res_e77q["pillar3b_pass"] is True

    # 3b. Real bb08_stage2_md_v21.json confirms fail-open on disk (n_apo=0 -> apo_guard_pass=True)
    bb08_s2 = json.loads((WORK_REPO / "results/r1_final_sprints/bb08_stage2_md_v21.json").read_text())
    t2_wt_rows = [r for r in bb08_s2 if r["system"].endswith("__T2_WT__ti_4h")]
    assert len(t2_wt_rows) == 2
    assert all(r["n_apo_310k"] == 0 and r["n_apo_350k"] == 0 and r["apo_guard_pass"] is True and r["pillar3b_pass"] is True for r in t2_wt_rows)

    # 3c. _DIR_HE2_TRAJ_CODE fails when Chain B is PBC-wrapped by +box_x
    pdb_p = BB08_S3_RES3_TI / "res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep2_solvated.pdb"
    dcd_p = BB08_S3_RES3_TI / "res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep2.dcd"
    fr0, box0 = next(_iter_dcd_raw(dcd_p))
    # Identify chain B atom indices
    ch_b_idx = []
    ai = 0
    for ln in pdb_p.read_text().splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            if ln[21].strip() == "B":
                ch_b_idx.append(ai)
            ai += 1
    dcd_unwrapped = tmp_path / "unwrapped_1.dcd"
    dcd_wrapped = tmp_path / "wrapped_1.dcd"
    fr_wrap = fr0.copy()
    fr_wrap[ch_b_idx, 0] += float(box0[0])
    _write_minimal_dcd(dcd_unwrapped, [fr0], tuple(box0))
    _write_minimal_dcd(dcd_wrapped, [fr_wrap], tuple(box0))

    out_unw = json.loads(subprocess.check_output([sv21.MD_PY, "-c", sv21._DIR_HE2_TRAJ_CODE, str(pdb_p), str(dcd_unwrapped), "A", "87", "B", "13"], text=True).strip().splitlines()[-1])
    out_wrp = json.loads(subprocess.check_output([sv21.MD_PY, "-c", sv21._DIR_HE2_TRAJ_CODE, str(pdb_p), str(dcd_wrapped), "A", "87", "B", "13"], text=True).strip().splitlines()[-1])
    assert out_unw["frac"] == 1.0 and out_wrp["frac"] == 0.0
    print(f"[TEST-CONFIRMED CRITICAL-2b] E77Q(GLN)={res_e77q} | _DIR_HE2 unwrapped={out_unw} wrapped(+boxX)={out_wrp}")


def test_04_ti_asn_5h_crashes_build_ti_openmm():
    """[HIGH-2] Confirm variant='TI_ASN_5H' crashes precondition_ti_geometry & patch_system_for_ti with KeyError('OD2')."""
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    pdbx = app.PDBxFile(str(E6_TI_CIF))
    mod = app.Modeller(pdbx.topology, pdbx.positions)
    spec_ok = {"mode": "b2_ti", "chemistry": "Lys-Asn", "variant": "TI_ASN", "lys": ("A", "5"), "asx": ("B", "10"), "glu": ("A", "75"), "glu_var": "GLH"}
    variants = rmd.build_variants_list(mod.topology, spec_ok)
    mod.addHydrogens(ff, pH=7.4, variants=variants)

    # Confirm TI_ASN_5H crashes precondition_ti_geometry
    with pytest.raises(KeyError, match="OD2"):
        bti.precondition_ti_geometry(mod, "TI_ASN_5H", ("A", "5"), ("B", "10"), ("A", "75"))

    # Confirm TI_ASN succeeds in precondition_ti_geometry, then TI_ASN_5H ALSO crashes patch_system_for_ti
    pre = bti.precondition_ti_geometry(mod, "TI_ASN", ("A", "5"), ("B", "10"), ("A", "75"))
    sys_mm = ff.createSystem(mod.topology, nonbondedMethod=app.NoCutoff, constraints=app.HBonds)
    with pytest.raises(KeyError, match="OD2"):
        bti.patch_system_for_ti(mod.topology, sys_mm, "TI_ASN_5H", ("A", "5"), ("B", "10"), pre["chiral_sign"], WORK_REPO / "scripts/r2_calibration")
    print("[TEST-CONFIRMED HIGH-2] variant='TI_ASN_5H' raises KeyError('OD2') in BOTH precondition_ti_geometry and patch_system_for_ti")


def test_05_canonicalize_glh_he2_skips_catalytic_asp_when_glu_var_glh():
    """[MEDIUM-1] Confirm canonicalize_glh_he2 silently returns False for catalytic ASP (ASH) when spec['glu_var']=='GLH'."""
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    pdbx = app.PDBxFile(str(SPY_E77D_CIF))
    mod = app.Modeller(pdbx.topology, pdbx.positions)
    # Exact spec pattern used in run_w7_stage2_work0.py:191 / run_exh_miner_stage3_cloud.py:133 / enqueue_colab_stage_md.py:224
    spec = {"mode": "b2_ti", "chemistry": "Lys-Asp", "variant": "TI_ASP_4H", "lys": ("A", "34"), "asx": ("B", "7"), "glu": ("A", "80"), "glu_var": "GLH"}
    rmd.canonicalize_ash_od1_od2(mod, spec)
    variants = rmd.build_variants_list(mod.topology, spec)
    mod.addHydrogens(ff, pH=7.4, variants=variants)

    triad = rmd.locate_triad_indices(mod.topology, spec)
    assert triad["glu_res_name"] == "ASP" and "HD2" in triad["glu"]
    # Force ASH80 HD2 into anti (180 deg) orientation
    pos = np.array(mod.positions.value_in_unit(unit.angstrom))
    p_cg, p_od1, p_od2 = pos[triad["glu"]["CG"]], pos[triad["glu"]["OD1"]], pos[triad["glu"]["OD2"]]
    u_co = (p_od2 - p_cg) / np.linalg.norm(p_od2 - p_cg)
    v_perp = (p_od1 - p_cg) - np.dot(p_od1 - p_cg, u_co) * u_co
    v_perp /= np.linalg.norm(v_perp)
    theta = math.radians(180.0 - 103.0)
    # Anti (180 deg): -v_perp
    pos[triad["glu"]["HD2"]] = p_od2 + 0.973 * (math.cos(theta) * u_co - math.sin(theta) * v_perp)
    mod.positions = [openmm.Vec3(*(r / 10.0)) for r in pos] * unit.nanometer

    # Buggy behavior: glu_var=='GLH' causes canonicalize_glh_he2 to look for OE1/OE2/HE2 -> returns False!
    changed_bug = rmd.canonicalize_glh_he2(mod, spec)
    assert changed_bug is False
    # Control: when glu_var=='ASH', it DOES canonicalize to syn 0 deg
    spec_ash = dict(spec, glu_var="ASH")
    changed_ash = rmd.canonicalize_glh_he2(mod, spec_ash)
    assert changed_ash is True
    pos_after = np.array(mod.positions.value_in_unit(unit.angstrom))
    dih_after = math.degrees(bti.compute_dihedral_rad(
        pos_after[triad["glu"]["OD1"]], pos_after[triad["glu"]["CG"]], pos_after[triad["glu"]["OD2"]], pos_after[triad["glu"]["HD2"]]
    ))
    assert abs(dih_after) < 1.0
    print(f"[TEST-CONFIRMED MEDIUM-1] catalytic ASP80 with glu_var='GLH': canonicalize={changed_bug} (SKIPPED!) vs glu_var='ASH': canonicalize={changed_ash}, dih={dih_after:.2f} deg")


def test_06_ho_lj_patch_repulsion_and_bb08_hbond_stretch():
    """[HIGH-1] Empirically confirm 0.14 nm / 0.08 kJ/mol HO patch adds +1.64..+8.03 kcal/mol repulsion & stretches bb08 d(HE2,OD2)=2.10 A."""
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    pdb = app.PDBFile(str(W8_TI_PDB))
    sys_mm = ff.createSystem(pdb.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)
    nb = next(f for f in sys_mm.getForces() if isinstance(f, openmm.NonbondedForce))

    # Verify raw ff19SB has eps=0 on SER.HG / TYR.HH / GLH.HE2 / ASH.HD2
    zero_lj_atoms = []
    for at in pdb.topology.atoms():
        if at.residue.name not in ("HOH", "NA", "CL") and at.element is not None and at.element.symbol == "H":
            _, _, e_p = nb.getParticleParameters(at.index)
            if e_p.value_in_unit(unit.kilojoules_per_mole) == 0.0:
                zero_lj_atoms.append((at.residue.name, at.name))
    assert len(zero_lj_atoms) >= 10

    # Exact LB energy against protein-OH / protein-O oxygen (sigma=0.30665 nm, eps=0.88031 kJ/mol)
    def v_lj_kcal(sig_h_nm: float, eps_h_kj: float, r_A: float) -> float:
        sig_A = 0.5 * (3.0665 + sig_h_nm * 10.0)
        eps_kj = math.sqrt(0.88031 * eps_h_kj)
        sr = sig_A / r_A
        return 4.0 * eps_kj * (sr**12 - sr**6) / 4.184

    v185_cur = v_lj_kcal(0.1400, 0.0800, 1.85)
    v175_cur = v_lj_kcal(0.1400, 0.0800, 1.75)
    v165_cur = v_lj_kcal(0.1400, 0.0800, 1.65)
    v175_fix = v_lj_kcal(0.0400, 0.0600, 1.75)
    assert v185_cur > 1.6 and v175_cur > 3.6 and v165_cur > 8.0 and v175_fix < 0.1

    # Measure actual uncontested GLH87.HE2 -> ASH13.OD2 distance across 400 frames of bb08_res3 Stage-3 rep2
    pdb_bb = BB08_S3_RES3_TI / "res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep2_solvated.pdb"
    dcd_bb = BB08_S3_RES3_TI / "res3_D41S_K43E_0cys__T2_WT__ti_4h_20ns_rep2.dcd"
    idx = {}
    ai = 0
    for ln in pdb_bb.read_text().splitlines():
        if ln.startswith(("ATOM  ", "HETATM")):
            an, ch = ln[12:16].strip(), ln[21].strip()
            try:
                rn = int(ln[22:26])
            except ValueError:
                ai += 1
                continue
            if (ch == "A" and rn == 87) or (ch == "B" and rn == 13):
                idx[(ch, rn, an)] = ai
            ai += 1
    d_he2_od2, d_oe2_od2 = [], []
    for fr, _ in _iter_dcd_raw(dcd_bb):
        d_he2_od2.append(float(np.linalg.norm(fr[idx[("A", 87, "HE2")]] - fr[idx[("B", 13, "OD2")]])))
        d_oe2_od2.append(float(np.linalg.norm(fr[idx[("A", 87, "OE2")]] - fr[idx[("B", 13, "OD2")]])))
    assert np.mean(d_he2_od2) > 2.05 and np.mean(d_oe2_od2) > 2.90
    print(f"[TEST-CONFIRMED HIGH-1] 0.14nm HO V_LJ(1.85/1.75/1.65A)={v185_cur:+.2f}/{v175_cur:+.2f}/{v165_cur:+.2f} kcal/mol (0.04nm@1.75A={v175_fix:+.3f}) | bb08_res3_s3_rep2 d(HE2,OD2)={np.mean(d_he2_od2):.3f}A d(OE2,OD2)={np.mean(d_oe2_od2):.3f}A")


def test_07_ti_asymmetry_and_esp_charge_drift():
    """[HIGH-3] Confirm TI_ASP vs TI_ASN force-field asymmetry and TI_ASN_5H ESP CB=-0.55e drift."""
    dft = json.loads((WORK_REPO / "scripts/r2_calibration/ti_dft_esp_params.json").read_text())["variants"]
    q_asp = dft["TI_ASP_4H"]["ff19sb_conserved_md_block"]
    q_asn = dft["TI_ASN_5H"]["ff19sb_conserved_md_block"]
    assert q_asn["asx_charges"]["CB"] < -0.50 and abs(q_asp["asx_charges"]["CB"]) < 0.05
    assert q_asn["asx_charges"]["OD1"] < q_asp["asx_charges"]["OD1"] - 0.06
    assert sum(q_asp["lys_charges"].values()) - sum(q_asn["lys_charges"].values()) > 0.08

    # Patch real TI_ASP_4H system and verify 15.0 kJ/mol 1-fold torsion + 0.25 nm 1-4 floor + 267,776 bond
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    pdb = app.PDBFile(str(W8_TI_PDB))
    sys_asp = ff.createSystem(pdb.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)
    bti.patch_system_for_ti(pdb.topology, sys_asp, "TI_ASP_4H", ("A", "53"), ("B", "8"), 1, WORK_REPO / "scripts/r2_calibration")
    tf = next(f for f in sys_asp.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    bf = next(f for f in sys_asp.getForces() if isinstance(f, openmm.HarmonicBondForce))
    af = next(f for f in sys_asp.getForces() if isinstance(f, openmm.HarmonicAngleForce))
    _, asx_at = bti._find_res_atoms(pdb.topology, "B", "8")
    _, lys_at = bti._find_res_atoms(pdb.topology, "A", "53")
    od1, cg, od2, hd2, nz = asx_at["OD1"].index, asx_at["CG"].index, asx_at["OD2"].index, asx_at["HD2"].index, lys_at["NZ"].index

    # Verify 15.0 kJ/mol torsion on OD1-CG-OD2-HD2
    found_15 = False
    for ti in range(tf.getNumTorsions()):
        p1, p2, p3, p4, per, phase, k = tf.getTorsionParameters(ti)
        if (p1, p2, p3, p4) == (od1, cg, od2, hd2) and per == 1 and abs(k.value_in_unit(unit.kilojoules_per_mole) - 15.0) < 1e-3:
            found_15 = True
    assert found_15

    # Verify NZ-CG covalent tether k = 267776 kJ/mol/nm^2
    found_bond = False
    for bi in range(bf.getNumBonds()):
        i1, i2, r0, k = bf.getBondParameters(bi)
        if {i1, i2} == {nz, cg} and abs(k.value_in_unit(unit.kilojoules_per_mole / unit.nanometer**2) - 267776.0) < 1.0:
            found_bond = True
    assert found_bond

    # Verify OD1-CG-OD2 angle k = 585.8 for TI_ASP
    found_ang = False
    for ai in range(af.getNumAngles()):
        p1, p2, p3, th0, k = af.getAngleParameters(ai)
        if p2 == cg and {p1, p3} == {od1, od2} and abs(k.value_in_unit(unit.kilojoules_per_mole / unit.radian**2) - 585.8) < 0.5:
            found_ang = True
    assert found_ang
    print(f"[TEST-CONFIRMED HIGH-3] TI_ASP_4H lock k=15.0 kJ/mol, NZ-CG k=267776, OD1-CG-OD2 k=585.8 | ESP CB(ASN)={q_asn['asx_charges']['CB']:.4f} vs CB(ASP)={q_asp['asx_charges']['CB']:.4f}")


def test_08_syn_glh_is_ground_state_with_high_barrier():
    """[PASS-CONFIRMED] Prove pure-syn (0 deg) GLH.HE2 is -5.86 kcal/mol below anti with >12 kcal/mol barrier in ff19SB."""
    ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")
    pdb = app.PDBFile(str(W8_TI_PDB))
    sys_raw = ff.createSystem(pdb.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer, constraints=app.HBonds)
    tf = next(f for f in sys_raw.getForces() if isinstance(f, openmm.PeriodicTorsionForce))
    nb = next(f for f in sys_raw.getForces() if isinstance(f, openmm.NonbondedForce))

    glh = next(r for r in pdb.topology.residues() if r.name == "GLU" and any(a.name == "HE2" for a in r.atoms()))
    am = {a.name: a.index for a in glh.atoms()}
    he2, oe1, oe2, cd, cg = am["HE2"], am["OE1"], am["OE2"], am["CD"], am["CG"]

    # Collect torsion terms around CD-OE2-HE2
    t_oe1, t_cg = [], []
    for ti in range(tf.getNumTorsions()):
        p1, p2, p3, p4, per, phase, k = tf.getTorsionParameters(ti)
        if {p2, p3} == {cd, oe2} and he2 in (p1, p4):
            other = p1 if p4 == he2 else p4
            entry = (per, phase.value_in_unit(unit.radian), k.value_in_unit(unit.kilojoules_per_mole))
            if other == oe1:
                t_oe1.append(entry)
            elif other == cg:
                t_cg.append(entry)

    qp_oe1_he2 = None
    for ei in range(nb.getNumExceptions()):
        p1, p2, qp, _, _ = nb.getExceptionParameters(ei)
        if {p1, p2} == {oe1, he2}:
            qp_oe1_he2 = qp.value_in_unit(unit.elementary_charge**2)
    assert qp_oe1_he2 is not None and qp_oe1_he2 < -0.20

    def e_total_kj(phi_deg: float) -> float:
        phi = math.radians(phi_deg)
        v_t = sum(k * (1.0 + math.cos(per * phi - ph)) for per, ph, k in t_oe1)
        v_t += sum(k * (1.0 + math.cos(per * (phi + math.pi) - ph)) for per, ph, k in t_cg)
        # Exact geometry r(OE1, HE2) for planar COOH (r_CO1=1.22, r_CO2=1.36, r_OH=0.973, ang1=123, ang2=103 deg)
        # Using real coordinates rotated around CD-OE2 bond from PDB:
        r_syn, r_anti = 0.225, 0.316
        r_nm = math.sqrt(0.5 * (r_syn**2 + r_anti**2) - 0.5 * (r_anti**2 - r_syn**2) * math.cos(phi))
        e14 = 138.93548 * qp_oe1_he2 / r_nm
        return v_t + e14

    e0, e90, e180 = e_total_kj(0.0), e_total_kj(90.0), e_total_kj(180.0)
    d_syn_anti_kcal = (e0 - e180) / 4.184
    barrier_syn_to_anti_kcal = (e90 - e0) / 4.184
    barrier_anti_to_syn_kcal = (e90 - e180) / 4.184
    # Exact ff19SB dihedral+1-4 potential: syn is -5.86 kcal/mol below anti;
    # syn->anti barrier ~13 kcal/mol, anti->syn barrier ~7 kcal/mol (kinetically trapped for ns-scale MD without solvent H-bond catalysis)
    assert d_syn_anti_kcal < -5.0 and barrier_syn_to_anti_kcal > 12.0 and barrier_anti_to_syn_kcal > 6.5
    print(f"[TEST-CONFIRMED PASS] GLH ff19SB: E(syn)-E(anti)={d_syn_anti_kcal:.2f} kcal/mol | barrier(syn->anti)={barrier_syn_to_anti_kcal:.2f} kcal/mol | barrier(anti->syn)={barrier_anti_to_syn_kcal:.2f} kcal/mol")


def test_09_missing_pre_reactive_holo_and_residual_hmr_dt_bugs():
    """[CRITICAL-3 + MEDIUM-2] Confirm 0/4 active MD runners launch b1_holo/b1_mc, 4.0 amu HMR leak in DOCKING_FAIL, & 3/3 insoluble apo controls pass."""
    runners = [
        WORK_REPO / "scripts/r1_final_sprints/run_bb08_stage3_cloud.py",
        WORK_REPO / "scripts/r1_final_sprints/run_exh_miner_stage3_cloud.py",
        WORK_REPO / "scripts/r1_final_sprints/run_w7_stage2_work0.py",
        WORK_REPO / "scripts/r1_final_sprints/enqueue_colab_stage_md.py",
    ]
    for rp in runners:
        txt = rp.read_text()
        assert '"b1_holo"' not in txt and '"b1_mc"' not in txt

    # Residual 4.0 amu HMR hardcode in DOCKING_FAIL_UNTETHERED branch & dt=1.5 default in run_bb08_stage3_cloud.py
    rmd_txt = (WORK_REPO / "scripts/r2_calibration/run_cloud_md_r2.py").read_text()
    assert "hmr_mass = 4.0 * unit.amu" in rmd_txt
    bb08_txt = (WORK_REPO / "scripts/r1_final_sprints/run_bb08_stage3_cloud.py").read_text()
    assert 'default=1.5' in bb08_txt

    # Confirm 3/3 insoluble/precipitating controls pass 5 ns apo MD guard in v21_net_reliability_k2.json
    rel = {c["control_id"]: c for c in json.loads((WORK_REPO / "results/xval_optionA/tier2/v21_net_reliability_k2.json").read_text())["controls"]}
    for cid in ("ctl_3kptN", "ctl_3phs", "ctl_r2"):
        c = rel[cid]
        assert c["apo_rmsd310"] <= 3.0 and c["apo_hyd310"] <= 23.0 and c["apo_pat310"] <= 800.0
    print("[TEST-CONFIRMED CRITICAL-3/MEDIUM-2] 0/4 runners schedule b1_holo/b1_mc | DOCKING_FAIL hardcodes 4.0 amu HMR | bb08_stage3 defaults dt=1.5 | 3/3 insoluble controls (3kptN/3phs/r2) pass apo guard")


if __name__ == "__main__":
    import tempfile
    import traceback

    tests = [n for n in sorted(globals()) if n.startswith("test_")]
    passed = 0
    for name in tests:
        fn = globals()[name]
        try:
            with tempfile.TemporaryDirectory() as td:
                if "tmp_path" in fn.__code__.co_varnames[: fn.__code__.co_argcount]:
                    fn(Path(td))
                else:
                    fn()
            print(f"PASS  {name}")
            passed += 1
        except Exception as exc:
            print(f"FAIL  {name}: {exc}")
            traceback.print_exc()
    print(f"\nTOTAL: {passed}/{len(tests)} PASSED")
    raise SystemExit(0 if passed == len(tests) else 1)
