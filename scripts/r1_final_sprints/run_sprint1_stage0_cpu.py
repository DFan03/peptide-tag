#!/usr/bin/env python3
"""
Sprint 1 Stage 0 CPU Triage Runner (CUDA_VISIBLE_DEVICES="" strictly enforced).

Runs our verified Stage 0 CPU funnel across all 11 upgraded De Novo Catchers (100% 0-Cys general Tag-Catcher
+ mpnn3_0cys_ctrl benchmark reference) & 6 +2/+3 T2_asym Tags:
  1. Sequence hygiene & FTO (<30% Catcher, <45% Tag, 0 Cys, 0 N-X-S/T & 0 furin across Tags & sfGFP/MBP junctions)
  2. CamSol_min7 + CamSol_intrinsic + CamSol_struct_SP + q7.4 + pI
  3. ThermoMPNN-D (Zone C {51..57, 66, 76..87, 95} masked) + mpnn3 apo/holo <= +0.5 kcal/mol verification
  4. 150 mM Debye-Huckel Patch (dh_max_neg_patch_A2, dh_tot_neg_patch_A2, dh_max_pos_patch_A2)
  5. ProDy GNM (gnm_cleft_core_ratio)

Outputs:
  - results/r1_final_sprints/sprint1_v2_stage0_catchers.tsv (11-Catcher + ctrl table)
  - results/r1_final_sprints/sprint1_v2_stage0_summary.tsv  (Catcher x Tag matrix)
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import sys
import tempfile
import time
from pathlib import Path
from typing import Any

os.environ["CUDA_VISIBLE_DEVICES"] = ""

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
XVAL_SOTA_DIR = REPO_ROOT / "scripts" / "xval_sota"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
for _p in (str(SCRIPT_DIR), str(XVAL_SOTA_DIR), str(BAKEOFF_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_sprint1_denovo import (  # noqa: E402
    DEFAULT_SPRINT1_ROOT,
    MPNN3_TM_SURFACE_POOL_1BASED,
    SEQ_AZ21_WT,
    SEQ_AZ32_WT,
    SEQ_MPNN3_WT,
    SEQ_RES3_WT,
    SPRINT1_BENCHMARK_CTRLS,
    SPRINT1_CATCHERS,
    SPRINT1_TAGS,
    TEMPLATE_BACKBONES,
    ZONE_C_MASK_1BASED,
    build_threaded_inputs,
    verify_sprint1_invariants,
)
from run_p2_ddg_xval import cif_to_pdb, collect_seed_cifs, run_thermompnn_worker  # noqa: E402
from run_p3_solpatch_xval import (  # noqa: E402
    _score_single_structure,
    compute_camsol_min7,
    compute_net_charge,
    compute_pi,
    get_cleft_resseqs,
)
from run_p5_conformational_xval import run_prody_worker  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    BLACKLIST_TAGS,
    needleman_wunsch_identity,
)

THERMOMPNN_PY = "<DATA_ROOT>/miniforge3/envs/thermompnn/bin/python"
MPNN_PY = "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python"
PDB2PQR_BIN = "<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/pdb2pqr"


def _pdb_to_cif(pdb_path: Path, cif_path: Path) -> Path:
    parser = Bio.PDB.PDBParser(QUIET=True)
    struct = parser.get_structure("s", str(pdb_path))
    io = Bio.PDB.MMCIFIO()
    io.set_structure(struct)
    io.save(str(cif_path))
    return cif_path


def non_zone_c_muts(wt_seq: str, mut_seq: str, zone_c_1based: set[int] = ZONE_C_MASK_1BASED) -> tuple[list[str], list[str]]:
    """Return (non_zone_c_muts, masked_zone_c_muts) in ThermoMPNN 'WT_AA + A + pos + MUT_AA' format."""
    assert len(wt_seq) == len(mut_seq)
    keep, masked = [], []
    for pos1, (w, m) in enumerate(zip(wt_seq, mut_seq), 1):
        if w == m:
            continue
        tok = f"{w}A{pos1}{m}"
        if pos1 in zone_c_1based:
            masked.append(tok)
        else:
            keep.append(tok)
    return keep, masked


def verify_mpnn3_single_muts_le_0p5(apo_pdb: str, holo_pdb: str, catchers: list[dict[str, Any]]) -> dict[str, Any]:
    """Verify every mutation in mpnn3_cb1/cb2/tm_cb_opt has ThermoMPNN single-mut ddG <= +0.5 kcal/mol on apo & holo."""
    import subprocess
    helper = r"""
import json, os, sys, numpy as np, torch
os.environ["CUDA_VISIBLE_DEVICES"] = ""
tdir = "<DATA_ROOT>/pd/tools/ThermoMPNN-D"
sys.path.insert(0, tdir)
from omegaconf import OmegaConf
from thermompnn.train_thermompnn import parse_cfg
from thermompnn.trainer.v2_trainer import TransferModelPLv2
from thermompnn.ssm_utils import load_pdb
from thermompnn.datasets.dataset_utils import Mutation
from thermompnn.datasets.v2_datasets import tied_featurize_mut
from thermompnn.model.v2_model import batched_index_select

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_IDX = {a: i for i, a in enumerate(ALPHABET)}
cfg_local = OmegaConf.load(os.path.join(tdir, "examples/configs/local.yaml"))
cfg_s = parse_cfg(OmegaConf.merge(cfg_local, OmegaConf.load(os.path.join(tdir, "examples/configs/single.yaml"))))
s_models = [TransferModelPLv2.load_from_checkpoint(os.path.join(tdir, f"model_weights/ThermoMPNN-ens{k}.ckpt"), cfg=cfg_s, map_location="cpu").model.eval() for k in (1, 2, 3)]

def smat(pdb_path, chains):
    pdata = load_pdb(pdb_path, chains)
    pdata["mutation"] = Mutation([0], ["A"], ["A"], [0.0], "")
    X, S, mask, lengths, chain_M, chain_encoding_all, residue_idx, *_ = tied_featurize_mut([pdata])
    X = torch.nan_to_num(X, nan=0.0); S_sq = torch.squeeze(S)
    ddgs = []
    with torch.no_grad():
        for m in s_models:
            all_hid, embed, _, _ = m.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_encoding_all)
            h = torch.squeeze(torch.cat([torch.cat(all_hid[:cfg_s.model.num_final_layers], -1), embed], -1), 0)
            out = m.ddg_out(m.light_attention(torch.unsqueeze(h, -1)))
            wt = batched_index_select(out, dim=-1, index=S_sq)
            ddgs.append((out - wt.expand(-1, 21)).numpy())
    return np.mean(ddgs, axis=0)

payload = json.loads(sys.stdin.read())
sa = smat(payload["apo_pdb"], ["A"])
sh = smat(payload["holo_pdb"], ["A", "B"])
wt_seq = payload["wt_seq"]
out = {}
for item in payload["targets"]:
    cid = item["catcher_id"]
    seq = item["seq"]
    mut_ddgs = []
    for pos1, (w, m) in enumerate(zip(wt_seq, seq), 1):
        if w == m:
            continue
        va = float(sa[pos1 - 1, AA_IDX[m]])
        vh = float(sh[pos1 - 1, AA_IDX[m]])
        mut_ddgs.append({"mut": f"{w}{pos1}{m}", "apo_ddg": round(va, 4), "holo_ddg": round(vh, 4), "max_ddg": round(max(va, vh), 4)})
    max_single = max((x["max_ddg"] for x in mut_ddgs), default=0.0)
    out[cid] = {"max_single_ddg": max_single, "all_le_0p5": max_single <= 0.5, "muts": mut_ddgs}
print("JSON_RESULT:" + json.dumps(out))
"""
    mpnn3_targets = [c for c in catchers if c["template_key"] == "mpnn3" and c["catcher_id"] != "mpnn3_0cys_ctrl"]
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [THERMOMPNN_PY, "-c", helper],
        input=json.dumps({"apo_pdb": apo_pdb, "holo_pdb": holo_pdb, "wt_seq": SEQ_MPNN3_WT, "targets": mpnn3_targets}),
        text=True, capture_output=True, env=env, cwd="<DATA_ROOT>/pd/tools/ThermoMPNN-D", check=True,
    )
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("JSON_RESULT:"):
            return json.loads(ln[len("JSON_RESULT:"):])
    raise RuntimeError(f"Missing JSON_RESULT in ThermoMPNN single-mut check:\n{proc.stdout}\n{proc.stderr}")


def evaluate_stage0_catchers(
    out_root: Path,
    results_dir: Path,
    n_af3_seeds_thermompnn: int = 5,
    include_ctrls: bool = True,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    t_start = time.perf_counter()
    verify_sprint1_invariants()
    threaded = build_threaded_inputs(out_root, include_ctrls=include_ctrls)

    all_catchers = list(SPRINT1_CATCHERS) + (list(SPRINT1_BENCHMARK_CTRLS) if include_ctrls else [])

    # Convert threaded apo/holo PDBs to mmCIFs so exact xval_sota functions run unmodified
    cif_map: dict[str, dict[str, Path]] = {}
    for cid, paths in threaded.items():
        apo_pdb = Path(paths["apo_pdb"])
        holo_pdb = Path(paths["holo_pdb"])
        apo_cif = apo_pdb.with_suffix(".cif")
        holo_cif = holo_pdb.with_suffix(".cif")
        if not apo_cif.exists():
            _pdb_to_cif(apo_pdb, apo_cif)
        if not holo_cif.exists():
            _pdb_to_cif(holo_pdb, holo_cif)
        cif_map[cid] = {"apo_cif": apo_cif, "holo_cif": holo_cif}

    # Prepare ThermoMPNN-D tasks (Zone C masked) on real AF3 res3/az32/az21/mpnn3 apo1x CIFs
    with tempfile.TemporaryDirectory(prefix="s1_s0_", dir="<DATA_ROOT>/tmp") as td_str:
        td = Path(td_str)
        tmpl_apo_pdbs: dict[str, list[tuple[str, str]]] = {}
        tmpl_wt = {"res3": SEQ_RES3_WT, "az32": SEQ_AZ32_WT, "az21": SEQ_AZ21_WT, "mpnn3": SEQ_MPNN3_WT}
        for tkey, wt_seq in tmpl_wt.items():
            pred_dir = TEMPLATE_BACKBONES[tkey]["apo"].parents[1]
            cifs = collect_seed_cifs(pred_dir, max_models=n_af3_seeds_thermompnn)
            pdbs = []
            for mlabel, cpath in cifs:
                pout = td / f"{tkey}__{mlabel}__apo.pdb"
                seq_obs = cif_to_pdb(cpath, pout, ("A",))
                assert seq_obs == wt_seq, f"{tkey} seq mismatch in {cpath}"
                pdbs.append((mlabel, str(pout)))
            tmpl_apo_pdbs[tkey] = pdbs

        mpnn3_holo_pdb = td / "mpnn3_holo_s0.pdb"
        cif_to_pdb(TEMPLATE_BACKBONES["mpnn3"]["holo"], mpnn3_holo_pdb, ("A", "B"))
        mpnn3_single_check = verify_mpnn3_single_muts_le_0p5(tmpl_apo_pdbs["mpnn3"][0][1], str(mpnn3_holo_pdb), all_catchers)
        for cid, chk in mpnn3_single_check.items():
            assert chk["all_le_0p5"], f"{cid}: mutation exceeded +0.5 kcal/mol: {chk}"

        ladder_tasks: list[dict[str, Any]] = []
        mut_meta: dict[str, dict[str, Any]] = {}

        for c in all_catchers:
            cid = c["catcher_id"]
            cseq = c["seq"]
            tkey = c["template_key"]

            keep_res3, mask_res3 = non_zone_c_muts(SEQ_RES3_WT, cseq)
            keep_tmpl, mask_tmpl = non_zone_c_muts(tmpl_wt[tkey], cseq)
            mut_meta[cid] = {
                "non_zonec_from_res3": keep_res3,
                "masked_zonec_from_res3": mask_res3,
                "non_zonec_from_tmpl": keep_tmpl,
                "masked_zonec_from_tmpl": mask_tmpl,
            }
            if keep_res3:
                ladder_tasks.append({
                    "ladder_id": f"{cid}__from_res3",
                    "muts_apo": keep_res3,
                    "apo_pdbs": tmpl_apo_pdbs["res3"],
                })
            if keep_tmpl:
                ladder_tasks.append({
                    "ladder_id": f"{cid}__from_tmpl",
                    "muts_apo": keep_tmpl,
                    "apo_pdbs": tmpl_apo_pdbs[tkey],
                })

        tmpnn_out = run_thermompnn_worker(ladder_tasks, THERMOMPNN_PY)
        tmpnn_res = tmpnn_out["results"]
        tmpnn_rt = float(tmpnn_out["elapsed_sec"]) / max(1, int(tmpnn_out["n_calls"]))

    # Run Stage 0 DH150mM + CamSol_struct_SP + q7.4/pI on threaded apo CIFs
    p3_tasks = []
    for c in all_catchers:
        cid = c["catcher_id"]
        cleft = get_cleft_resseqs(cif_map[cid]["holo_cif"]) | ZONE_C_MASK_1BASED
        p3_tasks.append({
            "group": "SPRINT1",
            "item_id": cid,
            "model_label": "threaded",
            "cif_path": str(cif_map[cid]["apo_cif"]),
            "cleft_res": sorted(cleft),
            "mpnn_info": None,
            "pdb2pqr_bin": PDB2PQR_BIN,
            "apbs_bin": "/nonexistent",
            "use_apbs": False,
        })
    p3_by_cid = {r["item_id"]: r for r in (_score_single_structure(t) for t in p3_tasks)}

    # Run ProDy GNM on threaded apo/holo CIFs
    prody_tasks = [
        {
            "group": "SPRINT1",
            "item_id": c["catcher_id"],
            "model_label": "threaded",
            "apo_cif": str(cif_map[c["catcher_id"]]["apo_cif"]),
            "holo_cif": str(cif_map[c["catcher_id"]]["holo_cif"]),
        }
        for c in all_catchers
    ]
    prody_out = run_prody_worker(prody_tasks, MPNN_PY)
    prody_by_cid = {r["item_id"]: r for r in prody_out["results"]}

    catcher_rows: list[dict[str, Any]] = []
    for c in all_catchers:
        cid = c["catcher_id"]
        cseq = c["seq"]
        p3 = p3_by_cid[cid]
        gnm = prody_by_cid[cid]
        mm = mut_meta[cid]

        r_res3 = tmpnn_res.get(f"{cid}__from_res3", {})
        add_r3 = float(np.mean(r_res3["thermompnn_add_ddg"])) if r_res3.get("thermompnn_add_ddg") else 0.0
        epi_r3 = float(np.mean(r_res3["thermompnn_d_epi_ddg"])) if r_res3.get("thermompnn_d_epi_ddg") else add_r3

        r_tmpl = tmpnn_res.get(f"{cid}__from_tmpl", {})
        add_tm = float(np.mean(r_tmpl["thermompnn_add_ddg"])) if r_tmpl.get("thermompnn_add_ddg") else 0.0
        epi_tm = float(np.mean(r_tmpl["thermompnn_d_epi_ddg"])) if r_tmpl.get("thermompnn_d_epi_ddg") else add_tm

        fto_max_id = max(needleman_wunsch_identity(cseq, b) for b in BLACKLIST_CATCHERS.values())
        nglyc = len(re.findall(r"N[^P][ST]", cseq))

        q74 = float(p3["q7_4"])
        pi_v = float(p3["pI"])
        cm7 = float(p3["CamSol_min7"])
        cint = float(p3["CamSol_intrinsic"])
        csp = float(p3["CamSol_struct_SP"])
        dh_max_neg = float(p3["dh_max_neg_patch_A2"])
        dh_tot_neg = float(p3["dh_tot_neg_patch_A2"])
        dh_max_pos = float(p3["dh_max_pos_patch_A2"])
        gnm_ratio = float(gnm["gnm_cleft_core_ratio"])

        hygiene_pass = (len(cseq) == 106 and cseq.count("C") == 0 and cseq[60] == "E" and nglyc == 0 and fto_max_id <= 0.30)
        camsol_pass = (cm7 >= -0.40 and cint >= 0.25)
        charge_pass = (-18.5 <= q74 <= -2.5 and pi_v <= 5.68)
        thermompnn_pass = (epi_tm <= 0.50)
        dh_pass = (dh_max_neg <= 580.0 and dh_tot_neg <= 1200.0)
        dh_500_pass = (dh_max_neg <= 500.0)
        gnm_pass = (gnm_ratio <= 1.25)
        is_ctrl = cid in ("res3_0cys", "mpnn3_0cys_ctrl")

        if cid == "mpnn3_0cys_ctrl":
            stage0_status = "BENCHMARK_CTRL"
        elif hygiene_pass and camsol_pass and thermompnn_pass and dh_500_pass and gnm_pass:
            stage0_status = "PASS_500"
        elif hygiene_pass and camsol_pass and thermompnn_pass and dh_pass and gnm_pass:
            stage0_status = "PASS_580"
        elif is_ctrl:
            stage0_status = "BASELINE_CTRL"
        else:
            stage0_status = "DROP_STAGE0_DH"

        mpnn3_max_single = mpnn3_single_check.get(cid, {}).get("max_single_ddg", float("nan"))
        row = {
            "catcher_id": cid,
            "template_key": c["template_key"],
            "muts_spec": c["muts_spec"],
            "L_c": len(cseq),
            "n_cys": cseq.count("C"),
            "n_nglycan": nglyc,
            "fto_max_id": f"{fto_max_id:.4f}",
            "C_b2_51_57": cseq[50:57],
            "b3_76_80": cseq[75:80],
            "b4_81_87": cseq[80:87],
            "q7_4": f"{q74:.3f}",
            "pI": f"{pi_v:.3f}",
            "CamSol_min7": f"{cm7:.4f}",
            "CamSol_intrinsic": f"{cint:.4f}",
            "CamSol_struct_SP": f"{csp:.4f}",
            "thermompnn_add_res3": f"{add_r3:.4f}",
            "thermompnn_d_epi_res3": f"{epi_r3:.4f}",
            "thermompnn_add_tmpl": f"{add_tm:.4f}",
            "thermompnn_d_epi_tmpl": f"{epi_tm:.4f}",
            "mpnn3_max_single_ddg": f"{mpnn3_max_single:.4f}" if not math.isnan(mpnn3_max_single) else "NA",
            "thermompnn_sec_per_struct": f"{tmpnn_rt:.4f}",
            "n_non_zonec_muts_tmpl": len(mm["non_zonec_from_tmpl"]),
            "n_masked_zonec_muts_tmpl": len(mm["masked_zonec_from_tmpl"]),
            "dh_max_neg_patch_A2": f"{dh_max_neg:.2f}",
            "dh_tot_neg_patch_A2": f"{dh_tot_neg:.2f}",
            "dh_max_pos_patch_A2": f"{dh_max_pos:.2f}",
            "gnm_cleft_core_ratio": f"{gnm_ratio:.4f}",
            "hygiene_pass": int(hygiene_pass),
            "camsol_pass": int(camsol_pass),
            "charge_pass": int(charge_pass),
            "thermompnn_pass": int(thermompnn_pass),
            "dh_580_pass": int(dh_pass),
            "gnm_pass": int(gnm_pass),
            "stage0_status": stage0_status,
        }
        assert not any("buns" in k.lower() for k in row), "Banned BUNS metric detected!"
        catcher_rows.append(row)

    # Build Catcher x Tag Stage 0 summary matrix
    pair_rows: list[dict[str, Any]] = []
    for cr in catcher_rows:
        cid = cr["catcher_id"]
        cseq = next(c["seq"] for c in all_catchers if c["catcher_id"] == cid)
        b4_charge = sum(-1 if aa in ("D", "E") else (1 if aa in ("K", "R") else 0) for aa in cseq[80:87])
        for t in SPRINT1_TAGS:
            tid = t["tag_id"]
            tseq = t["seq"]
            t_q74 = compute_net_charge(tseq, 7.4)
            t_pi = compute_pi(tseq)
            t_cint, t_cm7, _ = compute_camsol_min7(tseq)
            t_fto = max(needleman_wunsch_identity(tseq, bt) for bt in BLACKLIST_TAGS.values())
            arm2_q = sum(-1 if aa in ("D", "E") else (1 if aa in ("K", "R") else 0) for aa in tseq[8:])
            arm1_q = sum(-1 if aa in ("D", "E") else (1 if aa in ("K", "R") else 0) for aa in tseq[:8])
            dh_val = float(cr["dh_max_neg_patch_A2"])
            dh_pen = max(0.0, (dh_val - 580.0) / 100.0)
            q_pen = 0.0 if cr["charge_pass"] == 1 else 2.0
            steering_score = (-b4_charge * arm2_q) * 0.25 - dh_pen - q_pen
            pair_rows.append({
                "catcher_id": cid,
                "tag_id": tid,
                "tag_seq": tseq,
                "tag_L": len(tseq),
                "tag_cys": tseq.count("C"),
                "tag_fto_max_id": f"{t_fto:.4f}",
                "tag_q7_4": f"{t_q74:.3f}",
                "tag_pI": f"{t_pi:.3f}",
                "tag_CamSol_min7": f"{t_cm7:.4f}",
                "tag_CamSol_intrinsic": f"{t_cint:.4f}",
                "tag_arm1_q": arm1_q,
                "tag_arm2_q": arm2_q,
                "catcher_b4_q": b4_charge,
                "catcher_q7_4": cr["q7_4"],
                "catcher_pI": cr["pI"],
                "catcher_CamSol_min7": cr["CamSol_min7"],
                "catcher_CamSol_struct_SP": cr["CamSol_struct_SP"],
                "thermompnn_d_epi_tmpl": cr["thermompnn_d_epi_tmpl"],
                "thermompnn_add_tmpl": cr["thermompnn_add_tmpl"],
                "dh_max_neg_patch_A2": cr["dh_max_neg_patch_A2"],
                "dh_tot_neg_patch_A2": cr["dh_tot_neg_patch_A2"],
                "gnm_cleft_core_ratio": cr["gnm_cleft_core_ratio"],
                "stage0_catcher_status": cr["stage0_status"],
                "stage0_pair_score": f"{steering_score:.3f}",
            })

    results_dir.mkdir(parents=True, exist_ok=True)
    catchers_tsv = results_dir / "sprint1_v2_stage0_catchers.tsv"
    summary_tsv = results_dir / "sprint1_v2_stage0_summary.tsv"

    with catchers_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(catcher_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(catcher_rows)

    with summary_tsv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pair_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(pair_rows)

    elapsed = time.perf_counter() - t_start
    print(f"[Sprint1 Stage0 CPU] Scored {len(all_catchers)} Catchers x {len(SPRINT1_TAGS)} Tags in {elapsed:.2f}s -> {catchers_tsv}", flush=True)
    return catcher_rows, pair_rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_SPRINT1_ROOT)
    ap.add_argument("--results-dir", type=Path, default=REPO_ROOT / "results" / "r1_final_sprints")
    ap.add_argument("--thermompnn-seeds", type=int, default=5)
    args = ap.parse_args()

    c_rows, _ = evaluate_stage0_catchers(args.out_root, args.results_dir, n_af3_seeds_thermompnn=args.thermompnn_seeds)
    print("\n=== Sprint 1 v2 Stage 0 Catcher Table ===")
    cols = [
        "catcher_id", "q7_4", "pI", "CamSol_min7", "CamSol_intrinsic",
        "thermompnn_d_epi_tmpl", "thermompnn_add_tmpl", "mpnn3_max_single_ddg",
        "dh_max_neg_patch_A2", "dh_tot_neg_patch_A2", "gnm_cleft_core_ratio", "stage0_status",
    ]
    print("\t".join(cols))
    for r in c_rows:
        print("\t".join(str(r[c]) for c in cols))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
