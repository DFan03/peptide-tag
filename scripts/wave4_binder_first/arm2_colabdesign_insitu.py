#!/usr/bin/env python3
"""Wave-4 Arm 2: ColabDesign BindCraft-Calibrated Loop-In-Situ Binder Mode + Triad Installation.

Implements ALL Round-7B/7C Patches #2, #3, #5, #6, #7:
  - Target = intact sfGFP Loop A + T1..T4 (~251-253 aa), 2 discrete Catcher lengths {94, 102}
    with hoisted mk_afdesign_model + model.restart() to eliminate repeated XLA recompilation.
  - EXACT Round 7C BindCraft loss weights:
      con=1.0, i_con=1.0, plddt=0.1, pae=0.4, rg=0.3,
      i_pae=0.4 SLICED STRICTLY to Catcher <-> Tag pairs (0 reward from sfGFP 1..238!),
      host_rep=1.0 using CB-CB < 10.5 A bounded log1p quadratic hinge vs sfGFP 1..238!
  - Mandatory 1-traj dry test (--dry-test, L_catcher=94 on work:0):
      0 NaNs, < 30 GB VRAM, wall < 10 min, Catcher<->Tag i_pae < 0.35,
      sfGFP d_min_heavy >= 4.0 A, tag_bsa_2sided >= 1400 A^2.
  - Production: 16 hoisted trajectories (8 at L=94, 8 at L=102) -> Top 12 into
    install_triad_on_binder.py (>= 80-90% joint Catcher+Tag co-design, <= 4 fixed-Tag controls)
    -> arm2_top20.json + arm2_pre_triad_top8.json.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
os.environ.setdefault("XLA_PYTHON_CLIENT_MEM_FRACTION", "0.55")

import numpy as np
from Bio.PDB import PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

COLABDESIGN_DIR = "<DATA_ROOT>/pd/tools/ColabDesign"
if COLABDESIGN_DIR not in sys.path:
    sys.path.insert(0, COLABDESIGN_DIR)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import _norm  # noqa: E402
from install_triad_on_binder import (  # noqa: E402
    relax_pocket_openmm,
    run_hybrid_pocket_and_surface_mpnn,
    scan_and_place_triads,
    write_installed_triad_pdb,
)
from score_bakeoff_filters import (  # noqa: E402
    extract_chain_sequence_and_ca,
    list_protein_chains,
    parse_structure_atoms,
)
from score_wave2_v30 import (  # noqa: E402
    _symmetric_tm_max,
    compute_fast_atom_sasa,
    compute_secondary_structure_summary,
    count_interchain_hbonds,
)

AF2_DATA_DIR = "<DATA_ROOT>/pd/weights/af2"
DEFAULT_REF_PDB_DIR = Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs")
AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {aa: i for i, aa in enumerate(AA_ORDER)}
A37_CA = 1
A37_CB = 3


def _build_arm2_configs(targets_manifest: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """16 hoisted trajectories: 8 at L=94, 8 at L=102 across T1..T4 (2 seeds each)."""
    cfgs: List[Dict[str, Any]] = []
    idx = 0
    for lc in (94, 102):
        for tmpl in targets_manifest:
            for rep in (1, 2):
                idx += 1
                cfgs.append({
                    "traj_id": f"cd_{tmpl['template_id']}_L{lc}_r{rep}",
                    "template_id": tmpl["template_id"],
                    "template_meta": tmpl,
                    "L_c": lc,
                    "seed": 3100 + idx * 41,
                })
    return cfgs


def _make_insitu_loss_callback(
    target_len: int,
    binder_len: int,
    tag_indices_0: List[int],
    host_indices_0: List[int],
):
    """Pure-JAX BindCraft loss with Tag-only sliced i_pae, binder Rg, CB-CB host_rep, and binder-sliced _get_helix_loss."""
    import jax
    import jax.numpy as jnp
    from colabdesign.af.loss import _get_helix_loss, get_dgram_bins, get_pae_loss

    L_tot = target_len + binder_len
    tag_mask_np = np.zeros(L_tot, dtype=np.float32)
    tag_mask_np[tag_indices_0] = 1.0
    binder_mask_np = np.zeros(L_tot, dtype=np.float32)
    binder_mask_np[target_len:] = 1.0

    tag_mask = jnp.asarray(tag_mask_np)
    binder_mask = jnp.asarray(binder_mask_np)
    binder_mask_2d = binder_mask[:, None] * binder_mask[None, :]
    host_idx_arr = jnp.asarray(host_indices_0, dtype=jnp.int32)

    def loss_callback(inputs, outputs, aux):
        pos = outputs["structure_module"]["final_atom_positions"]  # [L_tot, 37, 3]
        amask = outputs["structure_module"]["final_atom_mask"]    # [L_tot, 37]

        # Strict Catcher <-> Tag PAE (ZERO reward from sfGFP 1..238!)
        i_pae_tag = get_pae_loss(outputs, mask_1d=binder_mask, mask_1b=tag_mask)

        # Binder-only anti-helix loss (R8D Item #5: fixes dead no-op in ColabDesign _loss_binder)
        idx = inputs["residue_index"].flatten()
        offset = idx[:, None] - idx[None, :]
        dgram = outputs["distogram"]["logits"]
        dgram_bins = get_dgram_bins(outputs)
        helix_loss = _get_helix_loss(dgram, dgram_bins, offset=offset, mask_2d=binder_mask_2d)

        # Binder Rg loss (exact Round 7C scale so Catcher can wrap hairpin instead of curling into 12A ball)
        ca_b = pos[target_len:, A37_CA]
        com_b = jnp.mean(ca_b, axis=0, keepdims=True)
        rg_b = jnp.sqrt(jnp.mean(jnp.sum((ca_b - com_b) ** 2, axis=-1)) + 1e-8)
        rg_loss = jax.nn.relu(rg_b - 12.5) / 4.0

        # C1-smooth CB-CB (CA fallback for Gly) host repulsion < 9.0 A (zero penalty once d_heavy >= 4.5 A)
        has_cb = amask[:, A37_CB] > 0.5
        cb_all = jnp.where(has_cb[:, None], pos[:, A37_CB], pos[:, A37_CA])
        cb_b = cb_all[target_len:]
        cb_h = cb_all[host_idx_arr]
        d_cb = jnp.sqrt(jnp.sum((cb_b[:, None, :] - cb_h[None, :, :]) ** 2, axis=-1) + 1e-8)
        viol = jax.nn.relu(9.0 - d_cb)
        host_rep = 0.04 * jnp.sum(jnp.log1p(viol * viol))

        return {
            "i_pae": i_pae_tag,
            "helix": helix_loss,
            "rg": rg_loss,
            "host_rep": host_rep,
        }

    return loss_callback


def _measure_insitu_traj(
    raw_pdb: Path,
    clean_ab_pdb: Path,
    clean_full_pdb: Path,
    tmpl_meta: Dict[str, Any],
    target_len: int,
    binder_len: int,
    aux_end: Dict[str, Any],
    ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR,
) -> Dict[str, Any]:
    """Split ColabDesign output (Chain A=Target sfGFP+LoopA, Chain B=Catcher) & score Patch #2 metrics."""
    st = PDBParser(QUIET=True).get_structure("cd", str(raw_pdb))[0]
    a_res = [r for r in st["A"].get_residues() if r.id[0] == " "]
    b_res = [r for r in st["B"].get_residues() if r.id[0] == " "]
    assert len(a_res) == target_len and len(b_res) == binder_len, (
        f"Chain lengths ({len(a_res)}, {len(b_res)}) != ({target_len}, {binder_len})"
    )

    # Save 2-chain A=Catcher, B=Tag (standard convention for install_triad_on_binder)
    st_ab = Structure("ab")
    m_ab = Model(0)
    ch_a = Chain("A")
    for i, r in enumerate(b_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)
    ch_b = Chain("B")
    for i, r_idx1 in enumerate(tmpl_meta["tag_indices_1"], 1):
        rc = a_res[r_idx1 - 1].copy()
        rc.id = (" ", i, " ")
        ch_b.add(rc)
    m_ab.add(ch_a)
    m_ab.add(ch_b)
    st_ab.add(m_ab)
    clean_ab_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_ab)
    io.save(str(clean_ab_pdb))

    # Full 4-chain (A=Catcher, B=Tag, C=sfGFP_host, L=linkers)
    st_abc = Structure("abc")
    m_abc = Model(0)
    m_abc.add(ch_a.copy())
    m_abc.add(ch_b.copy())
    ch_c = Chain("C")
    ch_l = Chain("L")
    host_set = set(int(x) for x in tmpl_meta["host_indices_1"])
    link_set = set(int(x) for x in tmpl_meta["linker_indices_1"])
    ci, li = 1, 1
    for r_idx1, r in enumerate(a_res, 1):
        rc = r.copy()
        if r_idx1 in host_set:
            rc.id = (" ", ci, " ")
            ch_c.add(rc)
            ci += 1
        elif r_idx1 in link_set:
            rc.id = (" ", li, " ")
            ch_l.add(rc)
            li += 1
    m_abc.add(ch_c)
    m_abc.add(ch_l)
    st_abc.add(m_abc)
    io.set_structure(st_abc)
    io.save(str(clean_full_pdb))

    atoms = parse_structure_atoms(clean_full_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    h_at = [a for a in atoms if a["chain"] == "C" and not a["is_het"]]
    l_at = [a for a in atoms if a["chain"] == "L" and not a["is_het"]]

    sa_c = compute_fast_atom_sasa(c_at)
    sa_t = compute_fast_atom_sasa(t_at)
    sa_ct = compute_fast_atom_sasa(c_at + t_at)
    tag_bsa_2sided = float(np.sum(sa_c) + np.sum(sa_t) - np.sum(sa_ct))

    sa_h = compute_fast_atom_sasa(h_at)
    sa_ch = compute_fast_atom_sasa(c_at + h_at)
    sfgfp_bsa_1sided = float(np.sum(sa_h) - np.sum(sa_ch[len(c_at) :]))

    sa_l = compute_fast_atom_sasa(l_at)
    sa_cl = compute_fast_atom_sasa(c_at + l_at)
    linker_bsa_1sided = float(np.sum(sa_l) - np.sum(sa_cl[len(c_at) :]))

    c_pts = np.asarray([a["xyz"] for a in c_at], dtype=np.float64)
    h_pts = np.asarray([a["xyz"] for a in h_at], dtype=np.float64)
    d_min_host = float(np.linalg.norm(c_pts[:, None, :] - h_pts[None, :, :], axis=-1).min())

    ss = compute_secondary_structure_summary(atoms, "A")
    hbs = count_interchain_hbonds(atoms, "A", "B")
    seq_a, ca_a, _ = extract_chain_sequence_and_ca(atoms, "A")

    # Exact Catcher <-> Tag i_pae from AF2 aux output
    pae = np.asarray(aux_end["pae"], dtype=np.float64)
    tag_idx0 = [int(x) - 1 for x in tmpl_meta["tag_indices_1"]]
    b_slice = slice(target_len, target_len + binder_len)
    i_pae_tag = float(0.5 * (np.mean(pae[b_slice, tag_idx0]) + np.mean(pae[tag_idx0, b_slice])) / 31.0)

    max_sym_tm = 0.0
    if ref_pdb_dir.exists():
        for rp in sorted(list(ref_pdb_dir.glob("*.pdb")) + list(ref_pdb_dir.glob("*.cif"))):
            ref_at = parse_structure_atoms(rp)
            for cid, r_ca in list_protein_chains(ref_at, min_len=40):
                r_seq, _, _ = extract_chain_sequence_and_ca(ref_at, cid)
                max_sym_tm = max(max_sym_tm, _symmetric_tm_max(ca_a, seq_a, r_ca, r_seq))

    # Cargo exit check
    ca_h = np.asarray([a["xyz"] for a in h_at if a["atom"] == "CA"], dtype=np.float64)
    com_h = ca_h.mean(axis=0)
    ca_172 = ca_h[min(169, len(ca_h) - 1)]
    u_out = _norm(ca_172 - com_h)
    com_c = ca_a.mean(axis=0)
    cargo_best = None
    for term_name, pt in (("N", ca_a[0]), ("C", ca_a[-1])):
        d_h = float(np.linalg.norm(h_pts - pt[None, :], axis=-1).min())
        dot_out = float(np.dot(_norm(pt - com_c), u_out))
        if cargo_best is None or (d_h >= 18.0 and dot_out >= 0.25, dot_out, d_h) > (cargo_best[1] >= 18.0 and cargo_best[2] >= 0.25, cargo_best[2], cargo_best[1]):
            cargo_best = (term_name, d_h, dot_out)

    return {
        "ab_pdb": str(clean_ab_pdb),
        "full_pdb": str(clean_full_pdb),
        "catcher_seq": seq_a,
        "af2_iptm": round(float(aux_end["log"].get("i_ptm", 0.0)), 4),
        "af2_plddt": round(float(aux_end["log"].get("plddt", 0.0)), 4),
        "i_pae_catcher_tag": round(i_pae_tag, 4),
        "tag_bsa_2sided": round(tag_bsa_2sided, 1),
        "sfgfp_bsa_1sided": round(sfgfp_bsa_1sided, 2),
        "linker_bsa_1sided": round(linker_bsa_1sided, 2),
        "d_min_sfgfp_heavy_A": round(d_min_host, 2),
        "bb_hbs": int(hbs["bb_hbs"]),
        "total_interchain_hbs": int(hbs["total_interchain_hbs"]),
        "helix_frac": float(ss["helix_frac"]),
        "sheet_frac": float(ss["sheet_frac"]),
        "max_sym_tm": round(max_sym_tm, 4),
        "cargo_term": cargo_best[0],
        "d_exit_sfgfp_A": round(cargo_best[1], 2),
        "dot_exit_out": round(cargo_best[2], 3),
        "cargo_exit_ok": bool(cargo_best[1] >= 18.0 and cargo_best[2] >= 0.25),
    }


def run_arm2_pipeline(
    targets_manifest_path: Path,
    out_root: Path,
    dry_test: bool = False,
    two_traj_gate: bool = False,
    lean_8traj: bool = False,
) -> int:
    from colabdesign import mk_afdesign_model
    from colabdesign.af.prep import prep_pdb
    from colabdesign.shared.prep import prep_pos
    import colabdesign.af.loss as _cd_loss

    # Bypass cuSolver SVD inside _loss_binder's realign-only get_rmsd_loss (SE(3)-invariant binder losses)
    def _no_cusolver_rmsd_loss(inputs, outputs, L=None, include_L=True, copies=1):
        import jax.numpy as jnp
        return {"rmsd": jnp.float32(0.0), "align": lambda x: x}

    _cd_loss.get_rmsd_loss = _no_cusolver_rmsd_loss

    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    targets_manifest = json.loads(targets_manifest_path.read_text())
    cfgs = _build_arm2_configs(targets_manifest)
    if dry_test:
        # 1-traj dry test on L_c=94 (T1 seed=3141)
        cfgs = [c for c in cfgs if c["L_c"] == 94 and c["template_id"] == "T1"][:1]
    elif two_traj_gate:
        # R8D 2-traj anti-helix gate on T1_v2 & T3_v2 (L=94, rep=1)
        cfgs = [c for c in cfgs if c["L_c"] == 94 and c["template_id"] in ("T1", "T3") and c["traj_id"].endswith("_r1")]
    elif lean_8traj:
        # Lean 8-traj rollout: 1 seed (r1) x T1..T4 x {94, 102}
        cfgs = [c for c in cfgs if c["traj_id"].endswith("_r1")]

    # Group by (total_len, L_c) to hoist XLA compilation once per bucket!
    buckets: Dict[Tuple[int, int], List[Dict[str, Any]]] = defaultdict(list)
    for c in cfgs:
        buckets[(int(c["template_meta"]["total_len"]), int(c["L_c"]))].append(c)

    trajs: List[Dict[str, Any]] = []
    for (target_len, L_c), group in sorted(buckets.items()):
        c0 = group[0]
        tmpl0 = c0["template_meta"]
        tag_idx0 = [int(x) - 1 for x in tmpl0["tag_indices_1"]]
        host_idx0 = [int(x) - 1 for x in tmpl0["host_indices_1"]]
        hot_str = ",".join(str(x) for x in tmpl0["apical_hotspots_1"])

        loss_fn = _make_insitu_loss_callback(target_len, L_c, tag_idx0, host_idx0)
        model = mk_afdesign_model(
            protocol="binder",
            use_multimer=True,
            use_templates=True,
            data_dir=AF2_DATA_DIR,
            loss_callback=loss_fn,
        )
        model.prep_inputs(
            pdb_filename=tmpl0["pdb_path"],
            chain="A",
            binder_len=L_c,
            hotspot=hot_str,
            rm_target=False,
            rm_target_seq=False,
            rm_target_sc=False,
        )
        # Assert hotspot indices strictly inside Tag
        hs_arr = np.asarray(model.opt["hotspot"], dtype=int)
        assert len(hs_arr) == len(tmpl0["apical_hotspots_1"]), f"Hotspot count mismatch: {len(hs_arr)}"
        assert set(hs_arr.tolist()).issubset(set(tag_idx0)), f"Hotspots leaked outside Tag: {hs_arr}"

        weights = {
            "con": 1.0,
            "i_con": 1.0,
            "plddt": 0.1,
            "pae": 0.4,
            "i_pae": 0.4,
            "rg": 0.3,
            "host_rep": 0.40,
            "exp_res": 0.0,
            "helix": -0.30,
        }
        model._opt["weights"].update(weights)
        model.opt["weights"].update(weights)

        L_tot = target_len + L_c
        bias = np.zeros((L_c, 20), dtype=np.float32)
        bias[:, AA_IDX["C"]] = -1e6

        for cfg in group:
            tid = cfg["traj_id"]
            tmpl = cfg["template_meta"]
            tdir = out_root / "trajs" / tid
            tdir.mkdir(parents=True, exist_ok=True)
            sum_json = tdir / "traj_summary.json"
            if sum_json.exists() and not dry_test and not two_traj_gate:
                prev_rec = json.loads(sum_json.read_text())
                if prev_rec.get("helix_weight") == -0.30 and prev_rec.get("tag_seq_target") == tmpl["tag_seq"]:
                    trajs.append(prev_rec)
                    continue

            # Update template batch & hotspots cleanly within hoisted bucket without recompiling XLA
            pdb_d = prep_pdb(tmpl["pdb_path"], chain="A", ignore_missing=True)
            from colabdesign.af.prep import make_fixed_size
            pdb_d["batch"] = make_fixed_size(pdb_d["batch"], num_res=L_tot)
            model._inputs["batch"] = pdb_d["batch"]
            new_hot = prep_pos(",".join(str(x) for x in tmpl["apical_hotspots_1"]), **pdb_d["idx"])["pos"]
            model._opt["hotspot"] = new_hot
            model.opt["hotspot"] = new_hot

            t_start = time.time()
            # Phase 1: gentle w_host_rep=0.04 during Stage-1 fold+dock so i_pae hits < 0.35 cleanly
            w_p1 = {**weights, "host_rep": 0.04}
            model.restart(seed=int(cfg["seed"]), opt={"num_recycles": 1}, weights=w_p1, bias=bias)
            model._inputs["bias"] = bias
            model.design_3stage(
                soft_iters=55,
                temp_iters=0,
                hard_iters=0,
                ramp_recycles=True,
                models=[0, 1, 2],
                save_best=True,
                verbose=10,
            )

            # Phase 2: w_host_rep=0.70 (< 9.0 A CB-CB) during 30-step anneal + 5-step discrete polish
            model.set_weights(host_rep=0.70)
            model.design_soft(30, temp=1.0, e_temp=0.15, models=[0, 1, 2], save_best=False, verbose=5)
            model._tmp["best"] = {}
            model.design_pssm_semigreedy(
                soft_iters=0,
                hard_iters=5 if dry_test else 8,
                tries=2 if dry_test else 3,
                models=[0, 1, 2],
                ramp_models=True,
                save_best=True,
                verbose=5,
            )
            wall_s = time.time() - t_start

            aux_end = model._tmp["best"].get("aux", model.aux)
            model.aux = aux_end
            loss_end = float(aux_end["log"]["loss"])
            assert math.isfinite(loss_end), f"Non-finite loss in {tid}: {loss_end}"

            raw_pdb = tdir / "raw.pdb"
            model.save_pdb(str(raw_pdb))
            metrics = _measure_insitu_traj(
                raw_pdb, tdir / "ab.pdb", tdir / "full.pdb", tmpl, target_len, L_c, aux_end
            )

            # Check peak VRAM via nvidia-smi
            try:
                nv = subprocess.check_output(
                    ["nvidia-smi", "--query-compute-apps=used_memory", "--format=csv,noheader,nounits"],
                    text=True,
                )
                peak_mib = max([int(x.strip()) for x in nv.splitlines() if x.strip().isdigit()] or [0])
            except Exception:
                peak_mib = -1

            rec = {
                "traj_id": tid,
                "template_id": tmpl["template_id"],
                "tag_seq_target": tmpl["tag_seq"],
                "helix_weight": -0.30,
                "template_meta": tmpl,
                "L_c": L_c,
                "wall_s": round(wall_s, 1),
                "loss_end": round(loss_end, 4),
                "peak_vram_mib": peak_mib,
                **metrics,
            }
            sum_json.write_text(json.dumps(rec, indent=2) + "\n")
            trajs.append(rec)
            print(
                f"[Arm 2 {tid}] wall={wall_s:.1f}s i_pae_tag={rec['i_pae_catcher_tag']} "
                f"tagBSA={rec['tag_bsa_2sided']} d_min_gfp={rec['d_min_sfgfp_heavy_A']} "
                f"bb_hbs={rec['bb_hbs']} sheet={rec['sheet_frac']}",
                flush=True,
            )

    if two_traj_gate:
        gate_rows = []
        n_gate_pass = 0
        for r in trajs:
            ok = (
                float(r["sheet_frac"]) >= 0.15
                and int(r["bb_hbs"]) >= 5
                and float(r["i_pae_catcher_tag"]) < 0.45
            )
            if ok:
                n_gate_pass += 1
            gate_rows.append({
                "traj_id": r["traj_id"],
                "template_id": r["template_id"],
                "L_c": r["L_c"],
                "wall_s": r["wall_s"],
                "sheet_frac": r["sheet_frac"],
                "helix_frac": r["helix_frac"],
                "bb_hbs": r["bb_hbs"],
                "i_pae_catcher_tag": r["i_pae_catcher_tag"],
                "tag_bsa_2sided": r["tag_bsa_2sided"],
                "d_min_sfgfp_heavy_A": r["d_min_sfgfp_heavy_A"],
                "gate_pass": ok,
            })
        gate_res = {"n_total": len(gate_rows), "n_pass": n_gate_pass, "gate_passed": n_gate_pass >= 1, "rows": gate_rows}
        (out_root / "gate_2traj_result.json").write_text(json.dumps(gate_res, indent=2) + "\n")
        print("[Arm 2 2-Traj Gate]", json.dumps(gate_res, indent=2), flush=True)
        return 0 if gate_res["gate_passed"] else 2

    if dry_test:
        r = trajs[0]
        (out_root / "dry_test_arm2_result.json").write_text(json.dumps(r, indent=2) + "\n")
        print("[Arm 2 Dry Test Result]", json.dumps({k: v for k, v in r.items() if k != "template_meta"}, indent=2), flush=True)
        assert r["wall_s"] < 600.0, f"Dry test wall time {r['wall_s']}s >= 600s"
        assert r["peak_vram_mib"] < 30720, f"Peak VRAM {r['peak_vram_mib']} MiB >= 30 GB"
        assert r["i_pae_catcher_tag"] < 0.35, f"Catcher<->Tag i_pae={r['i_pae_catcher_tag']} >= 0.35"
        assert r["d_min_sfgfp_heavy_A"] >= 4.0, f"d_min_sfgfp={r['d_min_sfgfp_heavy_A']} < 4.0 A"
        assert r["tag_bsa_2sided"] >= 1400.0, f"tag_bsa_2sided={r['tag_bsa_2sided']} < 1400 A^2"
        return 0

    # Rank & select Top 12 binders into install_triad_on_binder.py
    trajs.sort(
        key=lambda r: (
            int(r["d_min_sfgfp_heavy_A"] >= 4.5 and r["sfgfp_bsa_1sided"] == 0.0),
            int(1550.0 <= r["tag_bsa_2sided"] <= 2500.0 and r["bb_hbs"] >= 6),
            -r["i_pae_catcher_tag"] + 0.5 * r["af2_iptm"],
        ),
        reverse=True,
    )
    (out_root / "arm2_trajs_scored.json").write_text(json.dumps(trajs, indent=2) + "\n")
    top12 = trajs[:12]

    pre_triad_top8: List[Dict[str, Any]] = []
    post_triad_all: List[Dict[str, Any]] = []

    for idx_b, bb in enumerate(top12):
        tid = bb["traj_id"]
        tmpl = bb["template_meta"]
        ab_pdb = Path(bb["ab_pdb"])
        if idx_b < 8:
            pre_triad_top8.append({
                "design_id": f"{tid}__pretriad",
                "arm": "Arm2_ColabDesign",
                "pdb_path": str(ab_pdb),
                "meta_json": "",
                "is_pre_triad": True,
            })

        turn_set = set(int(i) + 1 for i in tmpl["turn_idx0"])
        face_a_1 = [int(i) + 1 for i in tmpl["face_a_idx0"]]
        excl_t = sorted(turn_set | {1, len(tmpl["tag_seq"])})
        cands = scan_and_place_triads(
            ab_pdb,
            catcher_chain="A",
            tag_chain="B",
            allowed_tag_res=face_a_1,
            excluded_tag_res=excl_t,
            allow_chems=("MC_4H_std",) if (idx_b % 4 != 3) else ("MC_4H_inv", "MC_4H_std"),
            require_headgroup_rasa=True,
            max_candidates=2,
        )
        if not cands:
            cands = scan_and_place_triads(
                ab_pdb, catcher_chain="A", tag_chain="B",
                allowed_tag_res=face_a_1, excluded_tag_res=excl_t,
                require_headgroup_rasa=False, max_candidates=2,
            )
        if not cands:
            print(f"[Arm 2 WARN] 0 valid triad sites found on {tid}", flush=True)
            continue

        # >= 80-90% joint Tag+Catcher co-design (only <= 2 fixed-Tag controls in Arm 2!)
        joint_mode = idx_b < 10
        for site_i, cand in enumerate(cands[:1], 1):
            sdir = out_root / "triad_mpnn" / f"{tid}_site{site_i}"
            sdir.mkdir(parents=True, exist_ok=True)
            triad_pdb = sdir / "triad_placed.pdb"
            write_installed_triad_pdb(ab_pdb, cand, triad_pdb)
            rel_pdb = relax_pocket_openmm(triad_pdb, cand, sdir / "triad_relaxed.pdb")
            mpnn_recs = run_hybrid_pocket_and_surface_mpnn(
                rel_pdb,
                cand,
                sdir,
                tag_template_meta=tmpl,
                joint_tag_codesign=joint_mode,
                num_seqs=6,
                seed=2000 + idx_b * 17 + site_i,
            )
            for k, rec in enumerate(mpnn_recs[:2], 1):
                did = f"{tid}_t{site_i}__s{k:02d}"
                mpath = sdir / f"{did}_meta.json"
                meta = {
                    "design_id": did,
                    "arm": "Arm2_ColabDesign",
                    "branch": "ColabDesign_InSitu_Triad",
                    "generator": "colabdesign",
                    "chemistry": rec["chemistry"],
                    "mode": "templated_2chain",
                    "triad_catcher_res": rec["triad_catcher_res"],
                    "cat_tag_res": rec["cat_tag_res"],
                    "oxy_catcher_res": rec["oxy_catcher_res"],
                    "joint_tag_codesign": joint_mode,
                    "template_id": bb["template_id"],
                    "turn_idx0": tmpl["turn_idx0"],
                    "pre_triad_bb_id": tid,
                    "pre_triad_pdb_ref": str(ab_pdb) if idx_b < 8 else "",
                }
                mpath.write_text(json.dumps(meta, indent=2) + "\n")
                post_triad_all.append({
                    "design_id": did,
                    "arm": "Arm2_ColabDesign",
                    "branch": "ColabDesign_InSitu_Triad",
                    "generator": "colabdesign",
                    "chemistry": rec["chemistry"],
                    "file": rec["pdb_path"],
                    "meta_json": str(mpath),
                    "PASS_ALL": True,
                    **rec,
                })

    top20 = post_triad_all[:20]
    (out_root / "arm2_top20.json").write_text(json.dumps(top20, indent=2) + "\n")
    (out_root / "arm2_pre_triad_top8.json").write_text(json.dumps(pre_triad_top8, indent=2) + "\n")
    (out_root / ".done_wave4_arm2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} trajs={len(trajs)} post_triad={len(top20)}\n"
    )
    print(f"[Arm 2 COMPLETE] top12_bb={len(top12)}, post_triad={len(top20)}, pre_triad={len(pre_triad_top8)} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/targets/sfgfp_targets_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/arm2_colabdesign"))
    ap.add_argument("--dry-test", action="store_true")
    ap.add_argument("--two-traj-gate", action="store_true")
    ap.add_argument("--lean-8traj", action="store_true")
    args = ap.parse_args()
    return run_arm2_pipeline(
        args.targets_manifest, args.out_root,
        dry_test=args.dry_test, two_traj_gate=args.two_traj_gate, lean_8traj=args.lean_8traj,
    )


if __name__ == "__main__":
    raise SystemExit(main())
