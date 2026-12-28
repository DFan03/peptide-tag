#!/usr/bin/env python3
"""Wave-5 Track 2 (Conditional): Calibrated Backside-Exit Expansion (24 RFD4-PPI + 3 ColabDesign, surfMPNN_v2 ONLY)."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import yaml

os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
os.environ.setdefault("XLA_PYTHON_CLIENT_MEM_FRACTION", "0.65")

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4C_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

AF2_PY = "<DATA_ROOT>/miniforge3/envs/af2/bin/python"
AF2_DATA_DIR = "<DATA_ROOT>/pd/weights/af2"
COLABDESIGN_DIR = "<DATA_ROOT>/pd/tools/ColabDesign"


def _run_cd_worker(h_win_manifest_path: Path, cd_out_root: Path, gpu_device: int = 0) -> int:
    """Subprocess worker running under AF2_PY for capped N=3 ColabDesign trajectories (L96 x 2, L102 x 1)."""
    if COLABDESIGN_DIR not in sys.path:
        sys.path.insert(0, COLABDESIGN_DIR)
    from colabdesign import mk_afdesign_model
    import colabdesign.af.loss as _cd_loss
    from trackC_colabdesign import AA_IDX, _make_wave4b_loss_callback, _split_colabdesign_pdb

    def _no_cusolver_rmsd_loss(inputs, outputs, L=None, include_L=True, copies=1):
        import jax.numpy as jnp
        return {"rmsd": jnp.float32(0.0), "align": lambda x: x}

    _cd_loss.get_rmsd_loss = _no_cusolver_rmsd_loss

    cd_out_root.mkdir(parents=True, exist_ok=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    target_len = int(tmpl["total_len"])
    tag_idx0 = [int(x) - 1 for x in tmpl["tag_indices_1"]]
    linker_idx0 = [int(x) - 1 for x in tmpl["linker_indices_1"]]
    host_idx0 = [int(x) - 1 for x in tmpl["host_indices_1"]]
    hot_str = ",".join(str(x) for x in tmpl["apical_hotspots_1"])

    cfgs = [
        {"traj_id": f"cd_v5_{tmpl['template_id']}_L96_s4301", "L_c": 96, "seed": 4301},
        {"traj_id": f"cd_v5_{tmpl['template_id']}_L96_s4302", "L_c": 96, "seed": 4302},
        {"traj_id": f"cd_v5_{tmpl['template_id']}_L102_s4303", "L_c": 102, "seed": 4303},
    ]
    buckets: Dict[int, List[Dict[str, Any]]] = defaultdict(list)
    for c in cfgs:
        buckets[c["L_c"]].append(c)

    raw_list: List[Dict[str, Any]] = []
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
            tdir = cd_out_root / "trajs" / tid
            tdir.mkdir(parents=True, exist_ok=True)
            ab_pdb = tdir / "ab.pdb"
            full_pdb = tdir / "full.pdb"
            meta_p = tdir / "cd_raw.json"
            if meta_p.exists() and ab_pdb.exists() and full_pdb.exists():
                raw_list.append(json.loads(meta_p.read_text()))
                continue

            model.restart(seed=int(cfg["seed"]), opt={"num_recycles": 1}, weights=weights, bias=bias, rm_aa="C")
            model._tmp["best"] = {}
            model.set_weights(host_rep=0.05)
            model._inputs["bias"] = bias

            model.design_3stage(soft_iters=65, temp_iters=0, hard_iters=0, ramp_recycles=True, models=[0, 1, 2], save_best=False, verbose=10)
            model.set_weights(host_rep=0.15)
            model.design_soft(25, temp=1.0, e_temp=0.3, models=[0, 1, 2], save_best=False, verbose=10)
            model.set_weights(host_rep=0.30)
            model.design_soft(20, temp=0.3, e_temp=0.01, models=[0, 1, 2], save_best=False, verbose=10)
            model.design_hard(10, temp=0.01, dropout=False, models=[0, 1, 2], num_models=3, save_best=True, verbose=5)

            aux_end = model._tmp["best"].get("aux", model.aux)
            model.aux = aux_end
            raw_pdb = tdir / "raw.pdb"
            model.save_pdb(str(raw_pdb))
            _split_colabdesign_pdb(raw_pdb, tmpl, target_len, L_c, ab_pdb, full_pdb)
            tag_i_ptm = float(1.0 - float(aux_end["losses"].get("tag_i_ptm", 1.0)))
            rec = {
                "bb_id": tid,
                "L_c": L_c,
                "seed": cfg["seed"],
                "tag_i_ptm": round(tag_i_ptm, 4),
                "ab_pdb": str(ab_pdb),
                "full_pdb": str(full_pdb),
            }
            meta_p.write_text(json.dumps(rec, indent=2) + "\n")
            raw_list.append(rec)
    (cd_out_root / "cd_raw_manifest.json").write_text(json.dumps(raw_list, indent=2) + "\n")
    return 0


def run_track2(
    h_win_manifest_path: Path,
    track0_root: Path,
    out_root: Path,
    gpu_device: int = 0,
    force: bool = False,
) -> int:
    from common_wave4b import deduplicate_ranked_candidates
    from common_wave5 import (
        DEFAULT_CAL_JSON,
        DEFAULT_JAX_CACHE,
        DEFAULT_MSA_CACHE,
        DEFAULT_REF_PDB_DIR,
        H2_TEMPLATE_META,
        run_surfmpnn_v2,
        run_wave5_af3_funnel,
        score_split_complex_wave5,
    )
    from trackA_rfd4 import _build_c_hot_select, _run_rfd4_batch, _split_raw_rfd4_cif

    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    t0_win_p = track0_root / "track0_winners.json"
    n_backside = 0
    if t0_win_p.exists():
        t0_data = json.loads(t0_win_p.read_text())
        n_backside = int(t0_data.get("n_unique_backside_scaffolds", 0))

    if n_backside >= 3 and not force:
        msg = f"SKIPPED Track 0 already yielded {n_backside} >= 3 unique theta>=110 scaffolds"
        (out_root / "track2_winners.json").write_text(json.dumps({"skipped": True, "reason": msg, "winners": []}, indent=2) + "\n")
        (out_root / ".done_wave5_track2").write_text(
            f"SKIPPED {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} {msg}\n"
        )
        print(f"[Track 2] {msg}", flush=True)
        return 0

    print(f"[Track 2] Triggered (Track 0 backside scaffolds={n_backside} < 3). Running 24 RFD4-PPI + 3 ColabDesign...", flush=True)
    tmpl = json.loads(h_win_manifest_path.read_text())
    tot_len = int(tmpl["total_len"])
    c_hot_expr = _build_c_hot_select(tmpl)
    yaml_dir = out_root / "yamls"
    yaml_dir.mkdir(parents=True, exist_ok=True)

    # PATCH 7: 24 RFD4-PPI (L=102 3.40.x x8, L=106 3.40.x x8, L=98 3.30.x x8)
    raw_backbones: List[Dict[str, Any]] = []
    for lc, cath, n_rep, bsz in ((102, "3.40.x", 8, 4), (106, "3.40.x", 8, 4), (98, "3.30.x", 8, 4)):
        cath_tag = cath.replace(".", "")
        key = f"rfd4_v5_{tmpl['template_id']}_L{lc}_{cath_tag}"
        yobj = {
            key: {
                "input": tmpl["cif_path"],
                "input_as_annotated_cif": False,
                "contig": f"E1:{lc}-{lc}, /0, A1-{tot_len}",
                "conditions": {
                    "C_CRDGRP": {1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}]},
                    "C_SEQ": {True: [{"select": "sel('A/*/*/*')"}]},
                    "C_HOT": {True: [{"select": c_hot_expr}]},
                    "C_SEQ_PROB_CYS": {0.0: [{"select": "sel('*/E1')"}]},
                    "C_CATH": {cath: [{"select": "sel('*/E1')"}]},
                },
            }
        }
        yp = yaml_dir / f"{key}.yaml"
        yp.write_text(yaml.safe_dump(yobj, sort_keys=False))
        cifs = _run_rfd4_batch(yp, out_root / "rfd4" / key, n_rep=n_rep, batch_size=bsz, gpu_device=gpu_device)
        for i, cp in enumerate(cifs, 1):
            bid = f"{key}__bb{i:02d}"
            ab_pdb = out_root / "pdbs" / f"{bid}_ab.pdb"
            full_pdb = out_root / "pdbs" / f"{bid}_full.pdb"
            _split_raw_rfd4_cif(cp, tmpl, lc, ab_pdb, full_pdb)
            sc = score_split_complex_wave5(
                ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=6, pre_mpnn_raw_only=True, min_core_np=15
            )
            raw_backbones.append({"bb_id": bid, "source": "RFD4", "L_c": lc, **sc})

    # Capped N=3 ColabDesign under AF2_PY
    cd_root = out_root / "colabdesign"
    env_cd = os.environ.copy()
    env_cd["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    env_cd["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.65"
    subprocess.run(
        [
            AF2_PY, str(Path(__file__).resolve()),
            "--run-cd-worker",
            "--h-win-manifest", str(h_win_manifest_path),
            "--out-root", str(cd_root),
            "--gpu-device", str(gpu_device),
        ],
        env=env_cd,
        check=True,
    )
    cd_raw = json.loads((cd_root / "cd_raw_manifest.json").read_text())
    for item in cd_raw:
        sc = score_split_complex_wave5(
            Path(item["ab_pdb"]),
            Path(item["full_pdb"]),
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=5,
            pre_mpnn_raw_only=True,
            min_core_np=0,
        )
        raw_backbones.append({"bb_id": item["bb_id"], "source": "ColabDesign", "L_c": item["L_c"], **sc})

    (out_root / "track2_raw_scored.json").write_text(json.dumps(raw_backbones, indent=2) + "\n")

    # Calibrated pre-MPNN backside filter (no h_min >= -1.50)
    eligible_bb = [
        r for r in raw_backbones
        if r["cys_count"] == 0
        and r["bad_cn"] == 0
        and r["max_sym_tm"] < 0.45
        and r["bb_hbs"] >= (5 if r["source"] == "ColabDesign" else 6)
        and r["d_min_sfgfp_bbcb_A"] >= 3.0
        and r["sfgfp_bsa_1sided"] <= 130.0
        and r["backside_exit_ok"]
        and (r["source"] == "ColabDesign" or r["core_np_total"] >= 15)
    ]
    eligible_bb.sort(key=lambda r: (int(r["source"] == "ColabDesign"), r["bb_hbs"], r["max_theta_exit_deg"]), reverse=True)

    # Run surfMPNN_v2 ONLY (no fullCatcher, no joint2chain)
    mpnn_cands: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()
    for b_idx, base in enumerate(eligible_bb[:8], 1):
        res = run_surfmpnn_v2(
            ab_pdb=Path(base["ab_pdb"]),
            full_pdb=Path(base["full_pdb"]),
            out_dir=out_root / "surfmpnn_v2" / base["bb_id"],
            seed=2200 + b_idx * 17,
            orig_c_seq=base["catcher_seq"],
            num_batches=4,
            batch_size=4,
            temp=0.10,
        )
        valid_m = [
            c for c in res["candidates"]
            if c["cys_count"] == 0
            and c["bad_cn"] == 0
            and c["catcher_fto_ok"]
            and c["d_min_sfgfp_bbcb_A"] >= 3.0
            and c["sfgfp_bsa_1sided"] <= 130.0
            and c["holo_exposed_rim_w"] == 0
            and (c["max_holo_exposed_hyd_patch_A2"] <= 180.0 or c["max_apo_hyd_patch_A2"] <= 200.0)
        ]
        valid_m.sort(key=lambda r: (int(r["max_apo_hyd_patch_A2"] <= 180.0), -r["max_apo_hyd_patch_A2"], r["bb_hbs"]), reverse=True)
        for c in valid_m[:1]:
            if c["pair_sha1"] in seen_sha:
                continue
            seen_sha.add(c["pair_sha1"])
            mpnn_cands.append({
                "design_id": f"t2_{base['bb_id']}__surfMPNN_v2",
                "bb_id": base["bb_id"],
                "scaffold_id": base["bb_id"],
                "track": "Track2_Expansion",
                "variant": f"{base['source']}_surfMPNN_v2",
                "chemistry": "NONE",
                "L_c": base["L_c"],
                "tag_template_meta": H2_TEMPLATE_META,
                **c,
            })

    top_t2 = deduplicate_ranked_candidates(mpnn_cands, k=10)
    (out_root / "track2_manifest.json").write_text(json.dumps(top_t2, indent=2) + "\n")
    _, design_rows, _ = run_wave5_af3_funnel(
        top_t2,
        out_root=out_root,
        arm_label="track2",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=6,
        run_exit_cys=False,
    )
    winners = [r for r in design_rows if int(r.get("track0_promote", 0)) == 1]
    (out_root / "track2_winners.json").write_text(json.dumps({"skipped": False, "winners": winners, "all_rows": design_rows}, indent=2) + "\n")
    (out_root / ".done_wave5_track2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} raw={len(raw_backbones)} af3={len(design_rows)} promote={len(winners)} wall_s={round(time.time()-t0, 1)}\n"
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--track0-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track0"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track2"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--run-cd-worker", action="store_true")
    args = ap.parse_args()
    if args.run_cd_worker:
        return _run_cd_worker(args.h_win_manifest, args.out_root, gpu_device=args.gpu_device)
    return run_track2(args.h_win_manifest, args.track0_root, args.out_root, gpu_device=args.gpu_device, force=args.force)


if __name__ == "__main__":
    raise SystemExit(main())
