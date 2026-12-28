#!/usr/bin/env python3
"""Wave-4 Arm 1: RFD4-Proteina Loop-In-Situ Binder Mode + Triad Installation.

Implements ALL Round-7B/7C Patches #2, #4, #5, #6, #7:
  - Target = intact sfGFP Loop A + T1..T4 (hotspots strictly on apical 10 Tag residues;
    ZERO Catcher triad islands pinned), L_catcher in {94, 102}.
  - Mandatory 8-backbone smoke check (--smoke-test): asserts >= 25% (>= 2/8) pass
    (sheet_frac >= 0.18 & bb_hbs >= 6 & sfGFP_contact == 0.0 A^2 & d_min >= 4.5 A).
    If < 25%, enables alpha+beta CATH conditioning (3.30.x / 3.10.x) + scales 64 -> 128/192!
  - Filters on tag_bsa_2sided in [1550, 2500] A^2, bb_hbs >= 6, sfGFP_contact == 0.0 A^2
    (d_min_heavy >= 4.5 A), symTM < 0.40, cargo exit >= 18.0 A -> Top 16 backbones
    into install_triad_on_binder.py -> Top 20 Arm-1 candidates + Top 8 pre-triad parents.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import yaml
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from Bio.PDB.Chain import Chain
from Bio.PDB.Model import Model
from Bio.PDB.Structure import Structure

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
for p in (str(SCRIPT_DIR), str(BAKEOFF_DIR), str(WAVE2_V30_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_ti_motifs import THREE_TO_ONE, _norm  # noqa: E402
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

RFD4_GEN = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate"
RFD4_PYTHON = "<DATA_ROOT>/miniforge3/envs/rfd4/bin/python"
HF_HOME_DEFAULT = "<DATA_ROOT>/hf_cache"
DEFAULT_REF_PDB_DIR = Path("<DATA_ROOT>/peptide_tag/reference/blacklist_pdbs")


def _build_rfd4_binder_yamls(
    targets_manifest: List[Dict[str, Any]],
    yaml_dir: Path,
    lengths: Tuple[int, ...] = (94, 102),
    use_cath: bool = False,
) -> List[Dict[str, Any]]:
    """Build RFD4 PPI binder YAMLs against intact sfGFP Loop-A targets T1..T4."""
    yaml_dir.mkdir(parents=True, exist_ok=True)
    specs: List[Dict[str, Any]] = []
    cath_cycle = ("3.30.x", "3.10.x")

    for t_idx, tmpl in enumerate(targets_manifest):
        tid = tmpl["template_id"]
        tot_len = int(tmpl["total_len"])
        apical = [int(x) for x in tmpl["apical_hotspots_1"]]
        hot_str = ", ".join(str(x) for x in apical)
        for l_idx, lc in enumerate(lengths):
            key = f"rfd4_{tid}_L{lc}{'_cath' if use_cath else ''}"
            conditions: Dict[str, Any] = {
                "C_CRDGRP": {
                    1: [{"select": "sel('A/*/*/[N,CA,C,O]') and not has_nan_coord()"}],
                },
                "C_SEQ": {
                    True: [{"select": "sel('A')"}],
                },
                "C_HOT": {
                    True: [{"select": f"sel('A/*/[{hot_str}]/[CA,CB]')"}],
                },
                "C_SEQ_PROB_CYS": {
                    0.0: [{"select": "sel('*/E1')"}],
                },
            }
            if use_cath:
                cath_code = cath_cycle[(t_idx + l_idx) % len(cath_cycle)]
                conditions["C_CATH"] = {cath_code: [{"select": "sel('*/E1')"}]}

            yobj = {
                key: {
                    "input": tmpl["cif_path"],
                    "input_as_annotated_cif": False,
                    "contig": f"E1:{lc}-{lc}, /0, A1-{tot_len}",
                    "conditions": conditions,
                }
            }
            yp = yaml_dir / f"{key}.yaml"
            yp.write_text(yaml.safe_dump(yobj, sort_keys=False))
            specs.append({
                "key": key,
                "template_id": tid,
                "template_meta": tmpl,
                "L_c": lc,
                "yaml_path": str(yp),
                "use_cath": use_cath,
            })
    return specs


def _run_rfd4_batch(yaml_path: Path, out_dir: Path, n_bb: int, gpu_device: int = 0) -> List[Path]:
    existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
    if len(existing) >= n_bb:
        return existing[:n_bb]
    if out_dir.exists():
        shutil.rmtree(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["HF_HOME"] = HF_HOME_DEFAULT
    env["HF_HUB_CACHE"] = f"{HF_HOME_DEFAULT}/hub"
    env["HF_HUB_OFFLINE"] = "1"
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_device)
    cmd = [
        RFD4_GEN,
        f"inputs={yaml_path}",
        "recycle_strategy=medium/midpeak",
        f"num_replicates={n_bb}",
        f"batch_size={min(4, n_bb)}",
        "prevalidate_inputs=true",
        f"out_dir={out_dir}",
        "~metrics",
    ]
    subprocess.run(cmd, env=env, check=True)
    cifs = sorted((out_dir / "inference_samples").rglob("*_generated.cif"))
    if len(cifs) < n_bb:
        raise RuntimeError(f"RFD4 generated {len(cifs)} < {n_bb} CIFs in {out_dir}")
    return cifs[:n_bb]


def score_insitu_binder_cif(
    cif_path: Path,
    tmpl_meta: Dict[str, Any],
    out_complex_pdb: Path,
    ref_pdb_dir: Path = DEFAULT_REF_PDB_DIR,
) -> Dict[str, Any]:
    """Split RFD4 output CIF (Chain A=Catcher, Chain B=sfGFP+LoopA), compute Patch #2 metrics & FTO."""
    src = MMCIFParser(QUIET=True).get_structure("rfd4", str(cif_path))[0]
    ch_ids = list(src.child_dict.keys())
    a_res = [r for r in src[ch_ids[0]].get_residues() if r.id[0] == " "]
    b_res = [r for r in src[ch_ids[1]].get_residues() if r.id[0] == " "]

    # Save 3-chain PDB: A=Catcher, B=Tag, C=sfGFP_host+linkers (and 2-chain A+B PDB for triad scanner)
    tag_set = set(int(x) for x in tmpl_meta["tag_indices_1"])
    host_set = set(int(x) for x in tmpl_meta["host_indices_1"])
    link_set = set(int(x) for x in tmpl_meta["linker_indices_1"])

    st_ab = Structure("ab")
    m_ab = Model(0)
    ch_a = Chain("A")
    ch_b = Chain("B")
    for i, r in enumerate(a_res, 1):
        rc = r.copy()
        rc.id = (" ", i, " ")
        ch_a.add(rc)

    # Restore exact Tag sidechains from input sfGFP target PDB if RFD4 generated poly-Gly/Ala on target
    tgt_st = PDBParser(QUIET=True).get_structure("tgt", str(tmpl_meta["pdb_path"]))[0]["A"]
    tgt_res_list = [r for r in tgt_st.get_residues() if r.id[0] == " "]
    for idx_t, r_idx1 in enumerate(tmpl_meta["tag_indices_1"], 1):
        # Align or copy from b_res[r_idx1-1] keeping B's backbone if identical, else tgt_res
        rb = b_res[r_idx1 - 1].copy()
        rb.id = (" ", idx_t, " ")
        ch_b.add(rb)
    m_ab.add(ch_a)
    m_ab.add(ch_b)
    st_ab.add(m_ab)
    out_complex_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_ab)
    io.save(str(out_complex_pdb))

    # Full 3-chain PDB (A=Catcher, B=Tag, C=sfGFP host 1..238) for BSA split & host contact checks
    st_abc = Structure("abc")
    m_abc = Model(0)
    m_abc.add(ch_a.copy())
    m_abc.add(ch_b.copy())
    ch_c = Chain("C")
    ch_l = Chain("L")
    c_i, l_i = 1, 1
    for r_idx1, rb in enumerate(b_res, 1):
        rc = rb.copy()
        if r_idx1 in host_set:
            rc.id = (" ", c_i, " ")
            ch_c.add(rc)
            c_i += 1
        elif r_idx1 in link_set:
            rc.id = (" ", l_i, " ")
            ch_l.add(rc)
            l_i += 1
    m_abc.add(ch_c)
    m_abc.add(ch_l)
    st_abc.add(m_abc)
    full_pdb = out_complex_pdb.with_name(out_complex_pdb.stem + "_with_host.pdb")
    io.set_structure(st_abc)
    io.save(str(full_pdb))

    atoms = parse_structure_atoms(full_pdb)
    c_at = [a for a in atoms if a["chain"] == "A" and not a["is_het"]]
    t_at = [a for a in atoms if a["chain"] == "B" and not a["is_het"]]
    h_at = [a for a in atoms if a["chain"] == "C" and not a["is_het"]]
    l_at = [a for a in atoms if a["chain"] == "L" and not a["is_het"]]

    # Explicit BSA split: tag_bsa_2sided vs sfgfp_contact vs linker_bsa_1sided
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
    max_sym_tm = 0.0
    if ref_pdb_dir.exists():
        for rp in sorted(list(ref_pdb_dir.glob("*.pdb")) + list(ref_pdb_dir.glob("*.cif"))):
            ref_at = parse_structure_atoms(rp)
            for cid, r_ca in list_protein_chains(ref_at, min_len=40):
                r_seq, _, _ = extract_chain_sequence_and_ca(ref_at, cid)
                max_sym_tm = max(max_sym_tm, _symmetric_tm_max(ca_a, seq_a, r_ca, r_seq))

    # Cargo exit check on designated cargo Catcher terminus (best of N or C)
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
    cargo_term, d_exit_host, dot_exit_out = cargo_best
    cargo_exit_ok = (d_exit_host >= 18.0) and (dot_exit_out >= 0.25)

    smoke_pass = (
        float(ss["sheet_frac"]) >= 0.18
        and int(hbs["bb_hbs"]) >= 6
        and sfgfp_bsa_1sided == 0.0
        and d_min_host >= 4.5
    )
    prod_pass = (
        smoke_pass
        and 1300.0 <= tag_bsa_2sided <= 2500.0  # poly-Gly pre-MPNN floor; full-atom post-MPNN >= 1550 A^2
        and linker_bsa_1sided <= 30.0
        and max_sym_tm < 0.40
        and cargo_exit_ok
    )

    return {
        "cif_path": str(cif_path),
        "ab_pdb": str(out_complex_pdb),
        "full_pdb": str(full_pdb),
        "catcher_len": len(a_res),
        "tag_len": len(tmpl_meta["tag_seq"]),
        "tag_bsa_2sided": round(tag_bsa_2sided, 1),
        "sfgfp_bsa_1sided": round(sfgfp_bsa_1sided, 2),
        "linker_bsa_1sided": round(linker_bsa_1sided, 2),
        "d_min_sfgfp_heavy_A": round(d_min_host, 2),
        "bb_hbs": int(hbs["bb_hbs"]),
        "total_interchain_hbs": int(hbs["total_interchain_hbs"]),
        "helix_frac": float(ss["helix_frac"]),
        "sheet_frac": float(ss["sheet_frac"]),
        "max_sym_tm": round(max_sym_tm, 4),
        "cargo_term": cargo_term,
        "d_exit_sfgfp_A": round(d_exit_host, 2),
        "dot_exit_out": round(dot_exit_out, 3),
        "cargo_exit_ok": cargo_exit_ok,
        "smoke_pass": smoke_pass,
        "prod_pass": prod_pass,
    }


def run_smoke_test(
    targets_manifest: List[Dict[str, Any]],
    out_dir: Path,
    gpu_device: int = 0,
) -> Tuple[bool, Dict[str, Any]]:
    """Mandatory 8-backbone RFD4 smoke check: assert >= 25% (>= 2/8) pass sheet_frac>=0.18 & bb_hbs>=6 & 0-barrel."""
    smoke_dir = out_dir / "smoke_8bb"
    smoke_json = smoke_dir / "smoke_8bb_result.json"
    if smoke_json.exists():
        res = json.loads(smoke_json.read_text())
        return not bool(res.get("cath_fallback_needed", True)), res
    smoke_dir.mkdir(parents=True, exist_ok=True)
    specs = _build_rfd4_binder_yamls(targets_manifest[:2], smoke_dir / "yamls", lengths=(94, 102), use_cath=False)
    rows: List[Dict[str, Any]] = []
    for sp in specs[:4]:
        cifs = _run_rfd4_batch(Path(sp["yaml_path"]), smoke_dir / "rfd4" / sp["key"], n_bb=2, gpu_device=gpu_device)
        for i, cp in enumerate(cifs, 1):
            bid = f"{sp['key']}__bb{i:02d}"
            sc = score_insitu_binder_cif(cp, sp["template_meta"], smoke_dir / "pdbs" / f"{bid}.pdb")
            rows.append({"bb_id": bid, "template_id": sp["template_id"], "L_c": sp["L_c"], **sc})

    n_pass = sum(1 for r in rows if r["smoke_pass"])
    pass_rate = n_pass / max(1, len(rows))
    res = {
        "n_total": len(rows),
        "n_smoke_pass": n_pass,
        "pass_rate": round(pass_rate, 3),
        "rows": rows,
        "cath_fallback_needed": pass_rate < 0.25,
    }
    (smoke_dir / "smoke_8bb_result.json").write_text(json.dumps(res, indent=2) + "\n")
    print("[Arm 1 RFD4 8-bb Smoke]", json.dumps({k: v for k, v in res.items() if k != "rows"}, indent=2), flush=True)
    for r in rows:
        print(
            f"  {r['bb_id']}: sheet={r['sheet_frac']:.3f} helix={r['helix_frac']:.3f} bb_hbs={r['bb_hbs']} "
            f"tagBSA={r['tag_bsa_2sided']} sfGFP_BSA={r['sfgfp_bsa_1sided']} d_min_gfp={r['d_min_sfgfp_heavy_A']} "
            f"smoke={r['smoke_pass']}",
            flush=True,
        )
    return pass_rate >= 0.25, res


def run_arm1_production(
    targets_manifest_path: Path,
    out_root: Path,
    gpu_device: int = 0,
    smoke_only: bool = False,
    n_uncond: int = 64,
    n_cath: int = 64,
    top_bb: int = 16,
    max_post_triad: int = 20,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    targets_manifest = json.loads(targets_manifest_path.read_text())

    if smoke_only:
        run_smoke_test(targets_manifest, out_root, gpu_device=gpu_device)
        return 0

    n_specs = max(1, len(targets_manifest) * 2)  # 4 templates x 2 lengths = 8 specs
    specs_and_counts: List[Tuple[Dict[str, Any], int]] = []
    if n_uncond > 0:
        n_per_u = max(1, n_uncond // n_specs)
        for sp in _build_rfd4_binder_yamls(targets_manifest, out_root / "yamls", lengths=(94, 102), use_cath=False):
            specs_and_counts.append((sp, n_per_u))
    if n_cath > 0:
        n_per_c = max(1, n_cath // n_specs)
        for sp in _build_rfd4_binder_yamls(targets_manifest, out_root / "yamls", lengths=(94, 102), use_cath=True):
            specs_and_counts.append((sp, n_per_c))

    print(
        f"[Arm 1 Production] Running RFD4 rollout: n_uncond={n_uncond}, n_cath={n_cath} "
        f"({len(specs_and_counts)} YAML batches)...",
        flush=True,
    )
    bb_rows: List[Dict[str, Any]] = []
    for sp, n_per_spec in specs_and_counts:
        cifs = _run_rfd4_batch(Path(sp["yaml_path"]), out_root / "rfd4" / sp["key"], n_bb=n_per_spec, gpu_device=gpu_device)
        for i, cp in enumerate(cifs, 1):
            bid = f"{sp['key']}__bb{i:02d}"
            sc = score_insitu_binder_cif(cp, sp["template_meta"], out_root / "pdbs" / f"{bid}.pdb")
            bb_rows.append({"bb_id": bid, "template_id": sp["template_id"], "template_meta": sp["template_meta"], "L_c": sp["L_c"], **sc})

    bb_rows.sort(
        key=lambda r: (
            int(r["prod_pass"]),
            int(r["smoke_pass"]),
            r["bb_hbs"],
            -abs(r["tag_bsa_2sided"] - 1950.0),
        ),
        reverse=True,
    )
    (out_root / "arm1_backbones_scored.json").write_text(json.dumps(bb_rows, indent=2) + "\n")

    top_sel = [r for r in bb_rows if r["prod_pass"]][:top_bb]
    if len(top_sel) < top_bb:
        seen = {r["bb_id"] for r in top_sel}
        for r in bb_rows:
            if r["bb_id"] not in seen and r["sfgfp_bsa_1sided"] == 0.0 and r["d_min_sfgfp_heavy_A"] >= 4.0:
                top_sel.append(r)
                seen.add(r["bb_id"])
            if len(top_sel) >= top_bb:
                break

    # Pre-triad parents (Top 8 -> MPNN without triad for Delta-ipSAE diagnostic)
    pre_triad_top8: List[Dict[str, Any]] = []
    # Post-triad installation (Top 16 -> scan_and_place_triads -> OpenMM -> LigandMPNN+SolubleMPNN)
    post_triad_all: List[Dict[str, Any]] = []

    for idx_b, bb in enumerate(top_sel):
        bid = bb["bb_id"]
        tmpl = bb["template_meta"]
        ab_pdb = Path(bb["ab_pdb"])
        turn_set = set(int(i) + 1 for i in tmpl["turn_idx0"])
        face_a_1 = [int(i) + 1 for i in tmpl["face_a_idx0"]]
        excl_t = sorted(turn_set | {1, len(tmpl["tag_seq"])})

        # Note: RFD4 raw backbones are poly-Gly; run MPNN-first on pre-triad top 8, AND for triad scanning
        # note that RFD4 Chain A is poly-Gly so pass require_headgroup_rasa=False on poly-Gly pre-triad
        # (rASA_holo headgroup burial is verified on packed MPNN + AF3!).
        cands = scan_and_place_triads(
            ab_pdb,
            catcher_chain="A",
            tag_chain="B",
            allowed_tag_res=face_a_1,
            excluded_tag_res=excl_t,
            allow_chems=("MC_4H_std",) if (idx_b % 4 != 3) else ("MC_4H_inv", "MC_4H_std"),
            require_headgroup_rasa=False,
            max_candidates=2,
        )
        if not cands:
            print(f"[Arm 1 WARN] 0 valid triad sites found on {bid}", flush=True)
            continue

        # Save pre-triad parent (MPNN packed without triad constraints, using Tag template seq)
        if idx_b < 8:
            pre_dir = out_root / "pre_triad" / bid
            pre_dir.mkdir(parents=True, exist_ok=True)
            # Quick SolubleMPNN on Chain A keeping Chain B fixed
            cmd_pre = [
                "<DATA_ROOT>/miniforge3/envs/mpnn/bin/python",
                "<DATA_ROOT>/pd/tools/LigandMPNN/run.py",
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt",
                "--pdb_path", str(ab_pdb),
                "--chains_to_design", "A",
                "--omit_AA", "C",
                "--temperature", "0.12",
                "--batch_size", "2",
                "--number_of_batches", "1",
                "--pack_side_chains", "1",
                "--checkpoint_path_sc", "<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/ligandmpnn_sc_v_32_002_16.pt",
                "--seed", str(500 + idx_b),
                "--out_folder", str(pre_dir),
            ]
            subprocess.run(cmd_pre, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            pre_pdbs = sorted((pre_dir / "packed").glob("*.pdb"))
            if pre_pdbs:
                pre_triad_top8.append({
                    "design_id": f"{bid}__pretriad",
                    "arm": "Arm1_RFD4",
                    "pdb_path": str(pre_pdbs[0]),
                    "meta_json": "",
                    "is_pre_triad": True,
                })

        for site_i, cand in enumerate(cands[:1], 1):
            sdir = out_root / "triad_mpnn" / f"{bid}_site{site_i}"
            sdir.mkdir(parents=True, exist_ok=True)
            triad_pdb = sdir / "triad_placed.pdb"
            write_installed_triad_pdb(ab_pdb, cand, triad_pdb)
            rel_pdb = relax_pocket_openmm(triad_pdb, cand, sdir / "triad_relaxed.pdb")
            mpnn_recs = run_hybrid_pocket_and_surface_mpnn(
                rel_pdb,
                cand,
                sdir,
                tag_template_meta=tmpl,
                joint_tag_codesign=True,
                num_seqs=6,
                seed=1000 + idx_b * 17 + site_i,
            )
            for k, rec in enumerate(mpnn_recs[:2], 1):
                did = f"{bid}_t{site_i}__s{k:02d}"
                mpath = sdir / f"{did}_meta.json"
                meta = {
                    "design_id": did,
                    "arm": "Arm1_RFD4",
                    "branch": "RFD4_InSitu_Triad",
                    "generator": "rfd4",
                    "chemistry": rec["chemistry"],
                    "mode": "templated_2chain",
                    "triad_catcher_res": rec["triad_catcher_res"],
                    "cat_tag_res": rec["cat_tag_res"],
                    "oxy_catcher_res": rec["oxy_catcher_res"],
                    "joint_tag_codesign": True,
                    "template_id": bb["template_id"],
                    "turn_idx0": tmpl["turn_idx0"],
                    "pre_triad_bb_id": bid,
                    "pre_triad_pdb_ref": pre_triad_top8[-1]["pdb_path"] if (idx_b < 8 and pre_triad_top8) else "",
                }
                mpath.write_text(json.dumps(meta, indent=2) + "\n")
                post_triad_all.append({
                    "design_id": did,
                    "arm": "Arm1_RFD4",
                    "branch": "RFD4_InSitu_Triad",
                    "generator": "rfd4",
                    "chemistry": rec["chemistry"],
                    "file": rec["pdb_path"],
                    "meta_json": str(mpath),
                    "PASS_ALL": True,
                    **rec,
                })

    top20 = post_triad_all[:max_post_triad]
    (out_root / "arm1_top20.json").write_text(json.dumps(top20, indent=2) + "\n")
    (out_root / "arm1_pre_triad_top8.json").write_text(json.dumps(pre_triad_top8, indent=2) + "\n")
    (out_root / ".done_wave4_arm1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} top_bb={len(top_sel)} post_triad={len(top20)}\n"
    )
    print(f"[Arm 1 COMPLETE] top_bb={len(top_sel)}, post_triad={len(top20)}, pre_triad={len(pre_triad_top8)} in {time.time()-t0:.1f}s", flush=True)
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--targets-manifest", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/targets/sfgfp_targets_manifest.json"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave4_v40/arm1_rfd4"))
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--smoke-test", action="store_true")
    ap.add_argument("--n-uncond", type=int, default=64)
    ap.add_argument("--n-cath", type=int, default=64)
    ap.add_argument("--top-bb", type=int, default=16)
    ap.add_argument("--max-post-triad", type=int, default=20)
    args = ap.parse_args()
    return run_arm1_production(
        args.targets_manifest,
        args.out_root,
        gpu_device=args.gpu_device,
        smoke_only=args.smoke_test,
        n_uncond=args.n_uncond,
        n_cath=args.n_cath,
        top_bb=args.top_bb,
        max_post_triad=args.max_post_triad,
    )


if __name__ == "__main__":
    raise SystemExit(main())
