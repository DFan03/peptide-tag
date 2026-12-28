#!/usr/bin/env python3
"""Wave-4B Track C: Fixed ColabDesign (i_ptm=0, tag_i_ptm=1.0, helix=-0.12, host_rep 0.05->0.35, rm_aa='C', explicit seq_logits=pssm_logits)."""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List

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

from common_wave4b import (  # noqa: E402
    DEFAULT_REF_PDB_DIR,
    deduplicate_ranked_candidates,
    score_split_complex_wave4b,
)
from score_bakeoff_filters import compute_charge_and_pi  # noqa: E402

AF2_DATA_DIR = "<DATA_ROOT>/pd/weights/af2"
AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_IDX = {aa: i for i, aa in enumerate(AA_ORDER)}
A37_CA = 1
A37_CB = 3


def _build_trackC_configs(tmpl: Dict[str, Any]) -> List[Dict[str, Any]]:
    """6 trajectories: 3 seeds at L_c=96 (4101, 4142, 4183) + 3 seeds at L_c=102 (4201, 4242, 4283)."""
    cfgs: List[Dict[str, Any]] = []
    for lc, seeds in ((96, (4101, 4142, 4183)), (102, (4201, 4242, 4283))):
        for rep, sd in enumerate(seeds, 1):
            cfgs.append({
                "traj_id": f"cd_{tmpl['template_id']}_L{lc}_s{sd}",
                "L_c": lc,
                "seed": sd,
                "rep": rep,
            })
    return cfgs


def _make_wave4b_loss_callback(
    target_len: int,
    binder_len: int,
    tag_indices_0: List[int],
    linker_indices_0: List[int],
    host_indices_0: List[int],
):
    """Pure-JAX BindCraft loss with tag_i_ptm, Tag-only i_pae, binder-sliced helix, Rg, and CB-CB host_rep."""
    import jax
    import jax.numpy as jnp
    from colabdesign.af.alphafold.common import confidence
    from colabdesign.af.loss import _get_helix_loss, get_dgram_bins, get_pae_loss

    L_tot = target_len + binder_len
    tag_mask_np = np.zeros(L_tot, dtype=np.float32)
    tag_mask_np[tag_indices_0] = 1.0
    linker_mask_np = np.zeros(L_tot, dtype=np.float32)
    linker_mask_np[linker_indices_0] = 1.0
    binder_mask_np = np.zeros(L_tot, dtype=np.float32)
    binder_mask_np[target_len:] = 1.0

    tag_mask = jnp.asarray(tag_mask_np)
    linker_mask = jnp.asarray(linker_mask_np)
    binder_mask = jnp.asarray(binder_mask_np)
    binder_mask_2d = binder_mask[:, None] * binder_mask[None, :]
    tag_binder_mask = jnp.clip(tag_mask + linker_mask + binder_mask, 0.0, 1.0)
    host_idx_arr = jnp.asarray(host_indices_0, dtype=jnp.int32)

    def loss_callback(inputs, outputs, aux):
        pos = outputs["structure_module"]["final_atom_positions"]
        amask = outputs["structure_module"]["final_atom_mask"]

        # Override 5: Tag-sliced ipTM (1.0 on Tag + 2-aa GS/SG stems + Catcher; 0.0 on sfGFP barrel)
        tag_i_ptm_score = confidence.predicted_tm_score(
            logits=outputs["predicted_aligned_error"]["logits"],
            breaks=outputs["predicted_aligned_error"]["breaks"],
            residue_weights=tag_binder_mask,
            asym_id=inputs["asym_id"],
            use_jnp=True,
        )
        tag_i_ptm_loss = 1.0 - tag_i_ptm_score

        # Catcher <-> Tag sliced PAE
        i_pae_tag = get_pae_loss(outputs, mask_1d=binder_mask, mask_1b=tag_mask)

        # Binder-sliced anti-helix loss
        idx = inputs["residue_index"].flatten()
        offset = idx[:, None] - idx[None, :]
        dgram = outputs["distogram"]["logits"]
        dgram_bins = get_dgram_bins(outputs)
        helix_loss = _get_helix_loss(dgram, dgram_bins, offset=offset, mask_2d=binder_mask_2d)

        # Binder Rg loss
        ca_b = pos[target_len:, A37_CA]
        com_b = jnp.mean(ca_b, axis=0, keepdims=True)
        rg_b = jnp.sqrt(jnp.mean(jnp.sum((ca_b - com_b) ** 2, axis=-1)) + 1e-8)
        rg_loss = jax.nn.relu(rg_b - 12.5) / 4.0

        # C1-smooth CB-CB host repulsion < 9.0 A
        has_cb = amask[:, A37_CB] > 0.5
        cb_all = jnp.where(has_cb[:, None], pos[:, A37_CB], pos[:, A37_CA])
        cb_b = cb_all[target_len:]
        cb_h = cb_all[host_idx_arr]
        d_cb = jnp.sqrt(jnp.sum((cb_b[:, None, :] - cb_h[None, :, :]) ** 2, axis=-1) + 1e-8)
        viol = jax.nn.relu(9.0 - d_cb)
        host_rep = 0.04 * jnp.sum(jnp.log1p(viol * viol))

        return {
            "tag_i_ptm": tag_i_ptm_loss,
            "i_pae": i_pae_tag,
            "helix": helix_loss,
            "rg": rg_loss,
            "host_rep": host_rep,
        }

    return loss_callback


def _split_colabdesign_pdb(
    raw_pdb: Path,
    tmpl: Dict[str, Any],
    target_len: int,
    binder_len: int,
    ab_pdb: Path,
    full_pdb: Path,
) -> None:
    st = PDBParser(QUIET=True).get_structure("cd", str(raw_pdb))[0]
    a_res = [r for r in st["A"].get_residues() if r.id[0] == " "]
    b_res = [r for r in st["B"].get_residues() if r.id[0] == " "]
    assert len(a_res) == target_len and len(b_res) == binder_len

    st_ab = Structure("ab")
    m_ab = Model(0)
    ch_a = Chain("A")
    for i, r in enumerate(b_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)
    ch_b = Chain("B")
    for i, r_idx1 in enumerate(tmpl["tag_indices_1"], 1):
        rc = a_res[r_idx1 - 1].copy()
        rc.id = (" ", i, " ")
        ch_b.add(rc)
    m_ab.add(ch_a)
    m_ab.add(ch_b)
    st_ab.add(m_ab)
    ab_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_ab)
    io.save(str(ab_pdb))

    st_abc = Structure("abc")
    m_abc = Model(0)
    m_abc.add(ch_a.copy())
    m_abc.add(ch_b.copy())
    ch_c = Chain("C")
    ch_l = Chain("L")
    host_set = set(int(x) for x in tmpl["host_indices_1"])
    link_set = set(int(x) for x in tmpl["linker_indices_1"])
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
    io.save(str(full_pdb))


def run_trackC(h_win_manifest_path: Path, out_root: Path, dry_test: bool = False) -> int:
    from colabdesign import mk_afdesign_model
    import colabdesign.af.loss as _cd_loss
    import jax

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

    cfgs = _build_trackC_configs(tmpl)
    if dry_test:
        cfgs = cfgs[:1]  # L_c=96, seed=4101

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
        hs_arr = np.asarray(model.opt["hotspot"], dtype=int)
        assert set(hs_arr.tolist()) == set(int(x) - 1 for x in tmpl["apical_hotspots_1"]), (
            f"Hotspot mismatch: {hs_arr}"
        )

        # Override 5: Keep i_ptm=0.0, tag_i_ptm=1.0, helix=-0.12, host_rep 0.05->0.35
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
            model._inputs["bias"] = bias

            if dry_test:
                # 5-step JAX forward+backward smoke test + 2-step Stage-4 semigreedy with explicit seq_logits
                model.design_3stage(soft_iters=5, temp_iters=0, hard_iters=0, ramp_recycles=False, models=[0], save_best=False, verbose=1)
                losses_s1 = dict(model.aux["losses"])
                pssm_logits = np.array(model.aux["seq"]["logits"], dtype=np.float32)
                grad_seq = np.asarray(model.aux["grad"]["seq"], dtype=np.float32)
                assert model.opt["weights"]["i_ptm"] == 0.0, f"i_ptm not 0.0: {model.opt['weights']['i_ptm']}"
                assert math.isfinite(float(losses_s1["tag_i_ptm"])) and float(losses_s1["tag_i_ptm"]) != 0.0
                assert math.isfinite(float(losses_s1["helix"])) and float(losses_s1["helix"]) != 0.0
                assert math.isfinite(float(losses_s1["host_rep"]))
                assert np.all(np.isfinite(grad_seq)) and float(np.linalg.norm(grad_seq)) > 0.0

                model.set_weights(host_rep=0.35)
                model.design_soft(2, temp=1.0, e_temp=0.01, models=[0], save_best=False, verbose=1)
                model.design_hard(1, temp=0.01, dropout=False, models=[0], save_best=True, verbose=1)
                model._tmp["best"] = {}
                model.design_pssm_semigreedy(
                    soft_iters=0,
                    hard_iters=2,
                    tries=1,
                    e_tries=1,
                    seq_logits=pssm_logits,
                    models=[0],
                    ramp_models=False,
                    save_best=True,
                    verbose=1,
                )
                aux_end = model._tmp["best"].get("aux", model.aux)
                model.aux = aux_end
                raw_pdb = tdir / "raw.pdb"
                model.save_pdb(str(raw_pdb))
                _split_colabdesign_pdb(raw_pdb, tmpl, target_len, L_c, tdir / "ab.pdb", tdir / "full.pdb")
                sc_dry = score_split_complex_wave4b(tdir / "ab.pdb", tdir / "full.pdb", ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=5)
                assert sc_dry["cys_count"] == 0, f"Cys in dry test: {sc_dry['cys_count']}"
                dry_rep = {
                    "traj_id": tid,
                    "weight_i_ptm": float(model.opt["weights"]["i_ptm"]),
                    "weight_tag_i_ptm": float(model.opt["weights"]["tag_i_ptm"]),
                    "weight_helix": float(model.opt["weights"]["helix"]),
                    "stage1_losses": {k: round(float(v), 4) for k, v in losses_s1.items()},
                    "grad_seq_l2_norm": round(float(np.linalg.norm(grad_seq)), 4),
                    "pssm_logits_shape": list(pssm_logits.shape),
                    "cys_count": sc_dry["cys_count"],
                    "wall_s": round(time.time() - t_start, 1),
                }
                (out_root / "dry_test_trackC.json").write_text(json.dumps(dry_rep, indent=2) + "\n")
                print("[Track C Dry Test]", json.dumps(dry_rep, indent=2), flush=True)
                return 0

            # Stage 1: Soft (host_rep=0.05) -> save pssm_logits
            model.design_3stage(
                soft_iters=65, temp_iters=0, hard_iters=0,
                ramp_recycles=True, models=[0, 1, 2], save_best=False, verbose=10,
            )
            pssm_logits = np.array(model.aux["seq"]["logits"], dtype=np.float32)

            # Stage 2 + 3: Temp + Hard (host_rep=0.35)
            model.set_weights(host_rep=0.35)
            model.design_soft(45, temp=1.0, e_temp=0.01, models=[0, 1, 2], save_best=False, verbose=10)
            model.design_hard(10, temp=0.01, dropout=False, models=[0, 1, 2], save_best=True, verbose=5)

            # Stage 4: Official BindCraft PSSM Semigreedy with explicit seq_logits=pssm_logits
            model._tmp["best"] = {}
            model.design_pssm_semigreedy(
                soft_iters=0,
                hard_iters=32,
                tries=1,
                e_tries=1,
                seq_logits=pssm_logits,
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
            ab_pdb = tdir / "ab.pdb"
            full_pdb = tdir / "full.pdb"
            _split_colabdesign_pdb(raw_pdb, tmpl, target_len, L_c, ab_pdb, full_pdb)
            sc = score_split_complex_wave4b(ab_pdb, full_pdb, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=5)
            _, pi_val = compute_charge_and_pi(sc["catcher_seq"])

            tag_i_ptm_val = 1.0 - float(aux_end["losses"].get("tag_i_ptm", 1.0))
            pae = np.asarray(aux_end["pae"], dtype=np.float64)
            b_slice = slice(target_len, target_len + L_c)
            i_pae_tag = float(0.5 * (np.mean(pae[b_slice, tag_idx0]) + np.mean(pae[tag_idx0, b_slice])) / 31.0)

            rec = {
                "design_id": tid,
                "bb_id": tid,
                "track": "TrackC_ColabDesign",
                "variant": "colabdesign_tag_iptm",
                "L_c": L_c,
                "seed": cfg["seed"],
                "wall_s": round(wall_s, 1),
                "loss_end": round(loss_end, 4),
                "tag_i_ptm": round(tag_i_ptm_val, 4),
                "i_pae_tag": round(i_pae_tag, 4),
                "af2_plddt": round(float(aux_end["log"].get("plddt", 0.0)), 4),
                "pI": round(pi_val, 2),
                **sc,
            }
            sum_json.write_text(json.dumps(rec, indent=2) + "\n")
            trajs.append(rec)
            print(
                f"[Track C {tid}] wall={wall_s:.1f}s tag_i_ptm={rec['tag_i_ptm']} "
                f"i_pae_tag={rec['i_pae_tag']} tagBSA={rec['tag_bsa_2sided']} "
                f"d_min_gfp={rec['d_min_sfgfp_heavy_A']} cys={rec['cys_count']}",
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
    (out_root / "trackC_all_scored.json").write_text(json.dumps(trajs, indent=2) + "\n")

    eligible = [r for r in trajs if r["hard_invariant_ok"]]
    if len(eligible) < 5:
        eligible = [r for r in trajs if r["cys_count"] == 0 and r["bad_cn"] == 0 and r["fto_strict_ok"]]
    top5 = deduplicate_ranked_candidates(eligible, k=5)

    (out_root / "trackC_top5.json").write_text(json.dumps(top5, indent=2) + "\n")
    (out_root / ".done_wave4b_trackC").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} total={len(trajs)} top5={len(top5)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(f"[Track C COMPLETE] {len(top5)} unique candidates in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h-win-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/targets/h_win_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4b_v42/trackC_colabdesign"))
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()
    return run_trackC(args.h_win_manifest, args.out_root, dry_test=args.dry_test)


if __name__ == "__main__":
    raise SystemExit(main())
