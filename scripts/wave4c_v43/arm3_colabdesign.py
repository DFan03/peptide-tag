#!/usr/bin/env python3
"""Wave-4C Stage 2 Arm 3: Fixed ColabDesign (P5: num_models=3 in design_hard, _tmp['best']={} post-restart reset, smooth host_rep 0.05->0.15->0.30, no Stage-4 wipe, post-Stage-3 SolubleMPNN)."""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

os.environ["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
os.environ["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.65"

import numpy as np
from Bio.PDB import PDBIO, PDBParser

COLABDESIGN_DIR = "<DATA_ROOT>/pd/tools/ColabDesign"
if COLABDESIGN_DIR not in sys.path:
    sys.path.insert(0, COLABDESIGN_DIR)

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    H2_TEMPLATE_META,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    deduplicate_ranked_candidates,
    run_wave4c_af3_funnel,
    score_split_complex_wave4c,
)
from score_bakeoff_filters import MAX_ASA, THREE_TO_ONE, compute_charge_and_pi, parse_structure_atoms  # noqa: E402
from score_wave2_v30 import compute_fast_atom_sasa  # noqa: E402
from trackC_colabdesign import AA_IDX, _make_wave4b_loss_callback, _split_colabdesign_pdb  # noqa: E402

AF2_DATA_DIR = "<DATA_ROOT>/pd/weights/af2"


def _build_arm3_configs(tmpl: Dict[str, Any]) -> List[Dict[str, Any]]:
    """4 trajectories: L96 (4101, 4183) + L102 (4201, 4242)."""
    cfgs: List[Dict[str, Any]] = []
    for lc, seeds in ((96, (4101, 4183)), (102, (4201, 4242))):
        for rep, sd in enumerate(seeds, 1):
            cfgs.append({
                "traj_id": f"cd_v43_{tmpl['template_id']}_L{lc}_s{sd}",
                "L_c": lc,
                "seed": sd,
                "rep": rep,
            })
    return cfgs


def _post_stage3_solublempnn(
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
) -> List[Dict[str, Any]]:
    """Run SolubleMPNN (0 Cys, 0 W on rim, temperature=0.10) on Stage-3 ColabDesign backbone keeping Tag fixed."""
    out_dir.mkdir(parents=True, exist_ok=True)
    atoms = parse_structure_atoms(ab_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    c_rnums = sorted({int(a["resseq"]) for a in c_at})
    t_rnums = sorted({int(a["resseq"]) for a in t_at})
    t_pts = np.asarray([a["xyz"] for a in t_at], dtype=np.float64)

    sa_apo = compute_fast_atom_sasa(c_at)
    tot_s: Dict[int, float] = {}
    aa_m: Dict[int, str] = {}
    for a, s in zip(c_at, sa_apo):
        rn = int(a["resseq"])
        tot_s[rn] = tot_s.get(rn, 0.0) + float(s)
        aa_m[rn] = THREE_TO_ONE.get(str(a["resname"]), "A")
    rasa_apo = {rn: tot_s[rn] / MAX_ASA.get(aa_m[rn], 170.0) for rn in tot_s}

    omit_per_res: Dict[str, str] = {}
    bias_per_res: Dict[str, Dict[str, float]] = {}
    for rn in c_rnums:
        pts = np.asarray([a["xyz"] for a in c_at if int(a["resseq"]) == rn], dtype=np.float64)
        d_tag = float(np.linalg.norm(pts[:, None, :] - t_pts[None, :, :], axis=-1).min())
        ra = rasa_apo.get(rn, 0.0)
        omit_per_res[f"A{rn}"] = "CW" if (d_tag <= 6.0 and ra >= 0.15) else "C"
        if ra >= 0.30 and d_tag > 6.0:
            bias_per_res[f"A{rn}"] = {"D": 0.40, "E": 0.40, "K": -0.30, "R": -0.30, "W": -0.50}

    omit_p = out_dir / "omit.json"
    bias_p = out_dir / "bias.json"
    omit_p.write_text(json.dumps(omit_per_res, indent=2) + "\n")
    bias_p.write_text(json.dumps(bias_per_res, indent=2) + "\n")

    fixed_pos = " ".join([f"B{r}" for r in t_rnums])
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(ab_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", fixed_pos,
        "--omit_AA", "C",
        "--omit_AA_per_residue", str(omit_p),
        "--bias_AA_per_residue", str(bias_p),
        "--temperature", "0.10",
        "--batch_size", "4",
        "--number_of_batches", "2",
        "--pack_side_chains", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(out_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    out_cands: List[Dict[str, Any]] = []
    seen = set()
    for idx_p, p in enumerate(sorted((out_dir / "packed").glob("*.pdb")), 1):
        st_p = PDBParser(QUIET=True).get_structure("mp", str(p))[0]
        c_seq = "".join(THREE_TO_ONE[r.resname.strip()] for r in st_p["A"].get_residues() if r.id[0] == " ")
        if "C" in c_seq or re.search(r"N[^P][ST]", c_seq) or c_seq in seen:
            continue
        seen.add(c_seq)

        st_full = PDBParser(QUIET=True).get_structure("f", str(full_pdb))
        m_f = st_full[0]
        m_f.detach_child("A")
        m_f.add(st_p["A"].copy())
        new_full = out_dir / f"full_{idx_p:02d}.pdb"
        io = PDBIO()
        io.set_structure(st_full)
        io.save(str(new_full))

        sc = score_split_complex_wave4c(p, new_full, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=5)
        _, pi_val = compute_charge_and_pi(sc["catcher_seq"])
        out_cands.append({"pI": round(pi_val, 2), **sc})
    return out_cands


def run_arm3(h_win_manifest_path: Path, out_root: Path, gpu_device: int = 0, dry_test: bool = False) -> int:
    from colabdesign import mk_afdesign_model
    import colabdesign.af.loss as _cd_loss

    def _no_cusolver_rmsd_loss(inputs, outputs, L=None, include_L=True, copies=1):
        import jax.numpy as jnp
        return {"rmsd": jnp.float32(0.0), "align": lambda x: x}

    _cd_loss.get_rmsd_loss = _no_cusolver_rmsd_loss

    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    target_len = int(tmpl["total_len"])
    tag_idx0 = [int(x) - 1 for x in tmpl["tag_indices_1"]]
    linker_idx0 = [int(x) - 1 for x in tmpl["linker_indices_1"]]
    host_idx0 = [int(x) - 1 for x in tmpl["host_indices_1"]]
    hot_str = ",".join(str(x) for x in tmpl["apical_hotspots_1"])

    cfgs = _build_arm3_configs(tmpl)
    if dry_test:
        cfgs = cfgs[:1]

    buckets: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for c in cfgs:
        buckets[int(c["L_c"])].append(c)

    trajs: List[Dict[str, Any]] = []
    for L_c, group in sorted(buckets.items()):
        loss_fn = _make_wave4b_loss_callback(target_len, L_c, tag_idx0, linker_idx0, host_idx0)
        model = mk_afdesign_model(
            protocol="binder",
            use_multimer=True,
            use_templates=True,
            data_dir=AF2_DATA_DIR,
            loss_callback=loss_fn,
        )
        model.prep_inputs(
            pdb_filename=tmpl["pdb_path"],
            chain="A",
            binder_len=L_c,
            hotspot=hot_str,
            rm_target=False,
            rm_target_seq=False,
            rm_target_sc=False,
            rm_aa="C",
        )
        weights = {
            "i_ptm": 0.0,
            "tag_i_ptm": 1.0,
            "i_pae": 1.0,
            "plddt": 0.5,
            "pae": 0.4,
            "con": 1.0,
            "i_con": 1.0,
            "rg": 0.3,
            "helix": -0.12,
            "host_rep": 0.05,
            "exp_res": 0.0,
        }
        model._opt["weights"].update(weights)
        model.opt["weights"].update(weights)

        bias = np.zeros((L_c, 20), dtype=np.float32)
        bias[:, AA_IDX["C"]] = -1e6

        for cfg in group:
            tid = cfg["traj_id"]
            tdir = out_root / "trajs" / tid
            tdir.mkdir(parents=True, exist_ok=True)
            sum_json = tdir / "traj_summary.json"
            if sum_json.exists() and not dry_test:
                trajs.append(json.loads(sum_json.read_text()))
                continue

            t_start = time.time()
            model.restart(seed=int(cfg["seed"]), opt={"num_recycles": 1}, weights=weights, bias=bias, rm_aa="C")
            model._tmp["best"] = {}
            model.set_weights(host_rep=0.05)
            model._inputs["bias"] = bias

            if dry_test:
                model.design_3stage(soft_iters=2, temp_iters=0, hard_iters=0, ramp_recycles=False, models=[0], save_best=False, verbose=1)
                model.set_weights(host_rep=0.15)
                model.design_soft(1, temp=1.0, e_temp=0.3, models=[0], save_best=False, verbose=1)
                model.set_weights(host_rep=0.30)
                model.design_hard(2, temp=0.01, dropout=False, models=[0, 1, 2], num_models=3, save_best=True, verbose=1)

                assert "aux" in model._tmp["best"], "Stage-3 design_hard(num_models=3) did not save _tmp['best']"
                aux_end = model._tmp["best"]["aux"]
                loss_end = float(aux_end["log"]["loss"])
                assert math.isfinite(loss_end), f"Non-finite loss in dry test: {loss_end}"
                assert os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION") == "0.65"
                for k, v in aux_end["losses"].items():
                    assert math.isfinite(float(v)), f"NaN/inf loss {k}={v}"

                rep = {
                    "dry_test": "DryTest3_P5_ColabDesign_Smoke",
                    "traj_id": tid,
                    "mem_fraction": os.environ.get("XLA_PYTHON_CLIENT_MEM_FRACTION"),
                    "loss_end": round(loss_end, 4),
                    "plddt": round(float(aux_end["log"].get("plddt", 0.0)), 4),
                    "tag_i_ptm": round(1.0 - float(aux_end["losses"].get("tag_i_ptm", 1.0)), 4),
                    "best_saved": True,
                    "wall_s": round(time.time() - t_start, 1),
                }
                (out_root / "dry_test_3_report.json").write_text(json.dumps(rep, indent=2) + "\n")
                print("[Dry Test 3 PASS]", json.dumps(rep, indent=2), flush=True)
                return 0

            # Stage 1: Soft (host_rep=0.05)
            model.design_3stage(
                soft_iters=65, temp_iters=0, hard_iters=0,
                ramp_recycles=True, models=[0, 1, 2], save_best=False, verbose=10,
            )
            # Stage 2: Smooth host_rep ramp 0.05 -> 0.15 -> 0.30
            model.set_weights(host_rep=0.15)
            model.design_soft(25, temp=1.0, e_temp=0.3, models=[0, 1, 2], save_best=False, verbose=10)
            model.set_weights(host_rep=0.30)
            model.design_soft(20, temp=0.3, e_temp=0.01, models=[0, 1, 2], save_best=False, verbose=10)

            # Stage 3: Hard 3-model selection (num_models=3, NO Stage-4 wipe!)
            model.design_hard(10, temp=0.01, dropout=False, models=[0, 1, 2], num_models=3, save_best=True, verbose=5)
            wall_s = time.time() - t_start
            aux_end = model._tmp["best"].get("aux", model.aux)
            model.aux = aux_end
            loss_end = float(aux_end["log"]["loss"])
            assert math.isfinite(loss_end), f"Non-finite loss in {tid}: {loss_end}"

            raw_pdb = tdir / "raw.pdb"
            model.save_pdb(str(raw_pdb))
            ab_pdb = tdir / "ab.pdb"
            full_pdb = tdir / "full.pdb"
            _split_colabdesign_pdb(raw_pdb, tmpl, target_len, L_c, ab_pdb, full_pdb)
            sc_raw = score_split_complex_wave4c(ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=5)
            _, pi_raw = compute_charge_and_pi(sc_raw["catcher_seq"])

            tag_i_ptm_val = 1.0 - float(aux_end["losses"].get("tag_i_ptm", 1.0))
            pae = np.asarray(aux_end["pae"], dtype=np.float64)
            b_slice = slice(target_len, target_len + L_c)
            i_pae_tag = float(0.5 * (np.mean(pae[b_slice, tag_idx0]) + np.mean(pae[tag_idx0, b_slice])) / 31.0)
            af2_plddt = round(float(aux_end["log"].get("plddt", 0.0)), 4)

            # Post-Stage-3 SolubleMPNN (0 Cys, 0 W rim) + P3 ranking
            mpnn_recs = _post_stage3_solublempnn(ab_pdb, full_pdb, tdir / "solublempnn", seed=int(cfg["seed"]) + 100)
            mpnn_recs.sort(
                key=lambda r: (
                    int(r["strict_pass"]),
                    int(r["hard_invariant_ok"]),
                    int(r["backside_exit_ok"]),
                    int(3.8 <= r["pI"] <= 5.5),
                    r["bb_hbs"],
                    r["core_np_total"],
                ),
                reverse=True,
            )
            best_m = mpnn_recs[0] if mpnn_recs else {"pI": round(pi_raw, 2), **sc_raw}

            rec = {
                "design_id": tid,
                "bb_id": tid,
                "track": "Arm3_ColabDesign",
                "variant": "cd_fixed_s3_mpnn" if mpnn_recs else "cd_fixed_s3_raw",
                "chemistry": "NONE",
                "L_c": L_c,
                "seed": cfg["seed"],
                "wall_s": round(wall_s, 1),
                "loss_end": round(loss_end, 4),
                "tag_i_ptm": round(tag_i_ptm_val, 4),
                "i_pae_tag": round(i_pae_tag, 4),
                "af2_plddt": af2_plddt,
                "tag_template_meta": H2_TEMPLATE_META,
                **best_m,
            }
            sum_json.write_text(json.dumps(rec, indent=2) + "\n")
            trajs.append(rec)
            print(
                f"[Arm 3 {tid}] wall={wall_s:.1f}s af2_plddt={af2_plddt} tag_i_ptm={rec['tag_i_ptm']} "
                f"pI={rec['pI']} core_np={rec['core_np_total']} exit={rec['max_theta_exit_deg']} bb_hbs={rec['bb_hbs']}",
                flush=True,
            )

    trajs.sort(
        key=lambda r: (
            int(r["strict_pass"]),
            int(r["hard_invariant_ok"]),
            r["tag_i_ptm"] - r["i_pae_tag"],
        ),
        reverse=True,
    )
    (out_root / "arm3_all_scored.json").write_text(json.dumps(trajs, indent=2) + "\n")
    eligible = [r for r in trajs if r["cys_count"] == 0 and r["bad_cn"] == 0 and r["fto_strict_ok"]]
    top_arm3 = deduplicate_ranked_candidates(eligible, k=4)
    (out_root / "arm3_top.json").write_text(json.dumps(top_arm3, indent=2) + "\n")

    _, design_rows, _ = run_wave4c_af3_funnel(
        top_arm3,
        out_root=out_root,
        arm_label="arm3",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=0,
        max_stage2=4,
        run_exit_cys=False,
    )
    n_pre15 = sum(r["pretriad_15_pass"] for r in design_rows)
    (out_root / ".done_wave4c_arm3").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} trajs={len(trajs)} af3={len(design_rows)} pre15={n_pre15} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Arm 3 COMPLETE] pre15={n_pre15}/{len(design_rows)} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm3"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_arm3(args.h_win_manifest, args.out_root, gpu_device=args.gpu_device, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
