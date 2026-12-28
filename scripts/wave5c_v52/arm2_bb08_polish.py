#!/usr/bin/env python3
"""Wave-5C Arm 2: Surgical bb08 Catalytic Polish (8 Arm 2A + 8 Arm 2B = 16 variants)."""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
from Bio.PDB import PDBIO, PDBParser

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4C_DIR = REPO_ROOT / "scripts" / "wave4c_v43"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE2_V30_DIR = REPO_ROOT / "scripts" / "wave2_v30"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (
    str(SCRIPT_DIR),
    str(WAVE5_DIR),
    str(WAVE4C_DIR),
    str(WAVE4B_DIR),
    str(WAVE4_DIR),
    str(WAVE2_V30_DIR),
    str(BAKEOFF_DIR),
):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import DEFAULT_REF_PDB_DIR, deduplicate_ranked_candidates, pair_sha1  # noqa: E402
from common_wave4c import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    H2_TEMPLATE_META,
    LIGANDMPNN_RUN,
    MPNN_PYTHON,
    PACKER_CKPT,
    SOLUBLEMPNN_CKPT,
    check_tag_fto_and_dev,
)
from common_wave5 import (  # noqa: E402
    DETERMINISTIC_TAG_PANEL,
    cif_to_ab_pdb,
    score_split_complex_wave5,
)
from common_wave5c import (  # noqa: E402
    WAVE5C_MSA_CACHE,
    run_surfmpnn_v2_outer_only_v5c,
    run_wave5c_af3_funnel,
)
from install_triad_on_binder import _mutate_tag_residue_in_pdb  # noqa: E402
from score_bakeoff_filters import (  # noqa: E402
    BLACKLIST_CATCHERS,
    THREE_TO_ONE,
    compute_charge_and_pi,
    extract_chain_sequence_and_ca,
    max_sliding_window_id,
    needleman_wunsch_identity,
    parse_structure_atoms,
)
from score_wave2_v30 import evaluate_two_tier_fto  # noqa: E402

BB08_S2_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/"
    "tA2_v43_L106_340x__bb08_s2_T_std_2__holo/seed-101_sample-3/"
    "tA2_v43_L106_340x__bb08_s2_T_std_2__holo_seed-101_sample-3_model.cif"
)
BB08_S1_HOLO_CIF = Path(
    "<DATA_ROOT>/peptide_tag/wave5b_v51/trackA/stepA2/af3_stage1/preds/"
    "tA2_v43_L106_340x__bb08_s1_T_std_2__holo/seed-101_sample-2/"
    "tA2_v43_L106_340x__bb08_s1_T_std_2__holo_seed-101_sample-2_model.cif"
)

T_STD_2_SEQ = DETERMINISTIC_TAG_PANEL[("MC_4H_std", 13)][1]  # RVSYRVSEGTYSDQVQ
T_STD_3_SEQ = DETERMINISTIC_TAG_PANEL[("MC_4H_std", 13)][2]  # RVSYQVREGTYTDQVQ
T_STD_2_TO_3_MUTS: Dict[int, str] = {5: "Q", 7: "R", 12: "T"}


def _verify_catcher_fto(c_seq: str, ca_c: np.ndarray, t_seq: str, cat_tag_idx0: int = 12) -> Tuple[bool, Dict[str, Any]]:
    ubq_seq = BLACKLIST_CATCHERS["1UBQ_Ubiquitin"]
    ubq_gid = needleman_wunsch_identity(c_seq, ubq_seq)
    ubq_w30 = max_sliding_window_id(c_seq, ubq_seq, 30)
    blk_gid = max(needleman_wunsch_identity(c_seq, b) for b in BLACKLIST_CATCHERS.values())
    fto = evaluate_two_tier_fto(
        c_seq, ca_c, t_seq, ref_pdb_dir=DEFAULT_REF_PDB_DIR, tm_cap=0.45, cat_tag_idx0=cat_tag_idx0
    )
    ok = bool(
        fto["catcher_fto_pass"]
        and ubq_gid < 0.25
        and ubq_w30 < 0.35
        and blk_gid < 0.30
    )
    return ok, {
        "catcher_fto_pass": ok,
        "catcher_max_sym_tm": float(fto["catcher_max_sym_tm"]),
        "catcher_max_exact_run": int(fto["catcher_max_exact_run"]),
        "ubq_global_id": round(ubq_gid, 4),
        "ubq_win30_id": round(ubq_w30, 4),
        "blk_global_id": round(blk_gid, 4),
    }


def _mutate_and_pack_ab(
    src_ab_pdb: Path,
    out_pdb: Path,
    work_dir: Path,
    muts_a: Dict[int, str],
    muts_b: Dict[int, str],
    locked_triad_a: Sequence[int],
    locked_triad_b: Sequence[int] = (13,),
    seed: int = 7101,
) -> Path:
    """Mutate specified Catcher/Tag residues, repack sidechains via LigandMPNN sc, and preserve exact triad coords."""
    work_dir.mkdir(parents=True, exist_ok=True)
    mut_pdb = work_dir / "mutated_raw.pdb"
    shutil.copyfile(src_ab_pdb, mut_pdb)
    for rn, aa1 in sorted(muts_a.items()):
        _mutate_tag_residue_in_pdb(mut_pdb, "A", int(rn), aa1)
    for rn, aa1 in sorted(muts_b.items()):
        _mutate_tag_residue_in_pdb(mut_pdb, "B", int(rn), aa1)

    atoms0 = parse_structure_atoms(mut_pdb)
    c_rnums = sorted({int(a["resseq"]) for a in atoms0 if a["chain"] == "A" and not a["is_het"]})
    t_rnums = sorted({int(a["resseq"]) for a in atoms0 if a["chain"] == "B" and not a["is_het"]})
    fixed_all = [f"A{r}" for r in c_rnums] + [f"B{r}" for r in t_rnums]

    pack_dir = work_dir / "sc_pack"
    pack_dir.mkdir(parents=True, exist_ok=True)
    cmd = [
        MPNN_PYTHON, LIGANDMPNN_RUN,
        "--model_type", "soluble_mpnn",
        "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT,
        "--pdb_path", str(mut_pdb),
        "--chains_to_design", "A",
        "--fixed_residues", " ".join(fixed_all),
        "--pack_side_chains", "1",
        "--repack_everything", "1",
        "--number_of_packs_per_design", "1",
        "--batch_size", "1",
        "--number_of_batches", "1",
        "--checkpoint_path_sc", PACKER_CKPT,
        "--seed", str(seed),
        "--out_folder", str(pack_dir),
    ]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    packed_pdbs = sorted((pack_dir / "packed").glob("*.pdb"))
    assert packed_pdbs, f"No packed PDB produced in {pack_dir}"

    # Restore exact catalytic triad sidechains IN-PLACE (never detach/append residues out of order!)
    st_src = PDBParser(QUIET=True).get_structure("src", str(src_ab_pdb))[0]
    st_dst = PDBParser(QUIET=True).get_structure("dst", str(packed_pdbs[0]))
    m_dst = st_dst[0]
    for cid, rlist in (("A", locked_triad_a), ("B", locked_triad_b)):
        for rn in rlist:
            key = (" ", int(rn), " ")
            dst_res = m_dst[cid][key]
            src_res = st_src[cid][key]
            if dst_res.resname == src_res.resname:
                for an in [a.get_id() for a in list(dst_res.get_atoms())]:
                    dst_res.detach_child(an)
                for a in src_res.get_atoms():
                    dst_res.add(a.copy())

    out_pdb.parent.mkdir(parents=True, exist_ok=True)
    io = PDBIO()
    io.set_structure(st_dst)
    io.save(str(out_pdb))
    return out_pdb


def generate_arm2_designs(
    out_root: Path,
    s2_holo_cif: Path = BB08_S2_HOLO_CIF,
    s1_holo_cif: Path = BB08_S1_HOLO_CIF,
) -> Dict[str, Any]:
    """Build all 16 surgical bb08 polish variants (8 Arm 2A + 8 Arm 2B) honoring BCO-5 & BCO-6."""
    prep_dir = out_root / "prep"
    prep_dir.mkdir(parents=True, exist_ok=True)

    s2_base_ab = cif_to_ab_pdb(s2_holo_cif, prep_dir / "bb08_s2_base_ab.pdb")
    s1_base_ab = cif_to_ab_pdb(s1_holo_cif, prep_dir / "bb08_s1_base_ab.pdb")

    designs: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()

    def _register(
        did: str,
        subarm: str,
        ab_pdb: Path,
        triad_c: List[int],
        oxy_c: int,
        tag_label: str,
        notes: str,
    ) -> None:
        at = parse_structure_atoms(ab_pdb)
        c_seq, ca_c, _ = extract_chain_sequence_and_ca(at, "A")
        t_seq, _, _ = extract_chain_sequence_and_ca(at, "B")
        assert "C" not in c_seq and "C" not in t_seq, f"{did} contains Cys!"
        assert not re.search(r"N[^P][STC]", c_seq), f"{did} contains N-X-S/T/C sequon!"
        ok_t, _ = check_tag_fto_and_dev(t_seq, cat_tag_idx0=12, allow_catalytic_lys=False, post_triad=True)
        assert ok_t, f"{did} tag {t_seq} failed check_tag_fto_and_dev"
        fto_ok, fto_info = _verify_catcher_fto(c_seq, ca_c, t_seq, cat_tag_idx0=12)
        assert fto_ok, f"{did} failed catcher_fto_pass: {fto_info}"
        sha = pair_sha1(c_seq, t_seq)
        assert sha not in seen_sha, f"Duplicate pair_sha1 for {did}"
        seen_sha.add(sha)

        sc = score_split_complex_wave5(
            ab_pdb, None, ref_pdb_dir=DEFAULT_REF_PDB_DIR, bb_hbs_min=5, min_core_np=0, cat_tag_idx0=12
        )
        _, pi_val = compute_charge_and_pi(c_seq)

        mpath = ab_pdb.parent / f"{did}_meta.json"
        meta = {
            "design_id": did,
            "scaffold_id": "v43_L106_340x__bb08",
            "chemistry": "MC_4H_std",
            "triad_catcher_res": triad_c,
            "cat_tag_res": 13,
            "oxy_catcher_res": oxy_c,
            "tag_label": tag_label,
            "subarm": subarm,
            "notes": notes,
        }
        mpath.write_text(json.dumps(meta, indent=2) + "\n")
        designs.append({
            "design_id": did,
            "scaffold_id": "v43_L106_340x__bb08",
            "track": f"Wave5C_{subarm}",
            "variant": f"{subarm}_{tag_label}",
            "chemistry": "MC_4H_std",
            "triad_catcher_res": triad_c,
            "cat_tag_res": 13,
            "oxy_catcher_res": oxy_c,
            "L_c": len(c_seq),
            "file": str(ab_pdb),
            "ab_pdb": str(ab_pdb),
            "meta_json": str(mpath),
            "pair_sha1": sha,
            "strict_pass": True,
            "tag_template_meta": H2_TEMPLATE_META,
            "pI": round(pi_val, 2),
            "catcher_fto_pass": True,
            "max_apo_hyd_patch_A2": sc["max_apo_hyd_patch_A2"],
            "catcher_seq": c_seq,
            "tag_seq": t_seq,
            **fto_info,
        })

    # ---- Arm 2A: bb08_s2 (K95 / E70 + T:D13, oxyanion Y98, D86T/Q91E locked) ----
    # 4 verified FTO-clean rational revertants (NEVER raw I67K/A68E/M71E/K75E)
    arm2a_rational = [
        ("w5c_arm2A_s2_rev1_T2", {67: "K", 68: "E", 71: "Q", 75: "Q"}, {}, "T_std_2", "I67K/A68E/M71Q/K75Q"),
        ("w5c_arm2A_s2_rev2_T2", {67: "E", 68: "D", 71: "Q", 75: "E"}, {}, "T_std_2", "I67E/A68D/M71Q/K75E"),
        ("w5c_arm2A_s2_rev3_F66_T2", {66: "F", 67: "K", 68: "D", 71: "E", 75: "Q"}, {}, "T_std_2", "I66F/I67K/A68D/M71E/K75Q"),
        ("w5c_arm2A_s2_rev4_F66_T3", {66: "F", 67: "K", 68: "D", 71: "Q", 75: "Q"}, T_STD_2_TO_3_MUTS, "T_std_3", "I66F/I67K/A68D/M71Q/K75Q+T_std_3"),
    ]
    for idx_r, (did, muts_a, muts_b, tlbl, note) in enumerate(arm2a_rational, 1):
        rdir = prep_dir / did
        out_ab = _mutate_and_pack_ab(
            s2_base_ab, rdir / f"{did}_ab.pdb", rdir, muts_a, muts_b, locked_triad_a=(95, 70, 98), seed=7200 + idx_r
        )
        _register(did, "Arm2A_rational", out_ab, [95, 70], 98, tlbl, note)

    # 4 Arm 2A surfMPNN_v2_outer_only (apo_weight=0.65) variants after pre-mutating I67 -> K67 / E67
    arm2a_mpnn_specs = [
        ("w5c_arm2A_s2_mpnn1_K67_T2", {67: "K"}, {}, [67, 70, 86, 91, 95, 98], "T_std_2", "pre_I67K+outerMPNN"),
        ("w5c_arm2A_s2_mpnn2_E67_F66_T2", {66: "F", 67: "E"}, {}, [66, 67, 70, 86, 91, 95, 98], "T_std_2", "pre_I66F_I67E+outerMPNN"),
        ("w5c_arm2A_s2_mpnn3_K67_F66_T3", {66: "F", 67: "K"}, T_STD_2_TO_3_MUTS, [66, 67, 70, 86, 91, 95, 98], "T_std_3", "pre_I66F_I67K+outerMPNN+T_std_3"),
        ("w5c_arm2A_s2_mpnn4_E67_T3", {67: "E"}, T_STD_2_TO_3_MUTS, [67, 70, 86, 91, 95, 98], "T_std_3", "pre_I67E+outerMPNN+T_std_3"),
    ]
    for idx_m, (did, muts_a, muts_b, fix_a, tlbl, note) in enumerate(arm2a_mpnn_specs, 1):
        mdir = prep_dir / did
        pre_ab = _mutate_and_pack_ab(
            s2_base_ab, mdir / f"{did}_pre_ab.pdb", mdir / "prepack", muts_a, muts_b, locked_triad_a=(95, 70, 98), seed=7300 + idx_m
        )
        orig_c, _, _ = extract_chain_sequence_and_ca(parse_structure_atoms(pre_ab), "A")
        chosen = None
        for step_i, temp_try in enumerate((0.15, 0.25)):
            mp_res = run_surfmpnn_v2_outer_only_v5c(
                ab_pdb=pre_ab,
                out_dir=mdir / f"mpnn_s{step_i}",
                seed=7400 + idx_m * 31 + step_i,
                orig_c_seq=orig_c,
                num_batches=2,
                batch_size=4,
                temp=temp_try,
                apo_weight=0.65,
                extra_fixed_res=fix_a,
                cat_tag_idx0=12,
            )
            cands = [
                c for c in mp_res["candidates"]
                if c["catcher_fto_ok"] and c["pair_sha1"] not in seen_sha and c["max_apo_hyd_patch_A2"] <= 220.0
            ]
            if cands:
                cands.sort(key=lambda r: (r["pI"] <= 5.4, -r["max_apo_hyd_patch_A2"], r["bb_hbs"]), reverse=True)
                chosen = cands[0]
                break
        assert chosen is not None, f"Failed to find FTO-passing surfMPNN candidate for {did}"
        _register(did, "Arm2A_surfMPNN", Path(chosen["ab_pdb"]), [95, 70], 98, tlbl, note)

    # ---- Arm 2B: bb08_s1 (K95 / E87 + T:D13, oxyanion Y66, V86T/D/E + A91E/Q) ----
    arm2b_rational = [
        ("w5c_arm2B_s1_res1_T86_E91_T2", {86: "T", 91: "E"}, {}, "T_std_2", "V86T/A91E"),
        ("w5c_arm2B_s1_res2_D86_E91_T2", {86: "D", 91: "E"}, {}, "T_std_2", "V86D/A91E"),
        ("w5c_arm2B_s1_res3_E86_Q91_T2", {86: "E", 91: "Q"}, {}, "T_std_2", "V86E/A91Q"),
        ("w5c_arm2B_s1_res4_T86_E91_T3", {86: "T", 91: "E"}, T_STD_2_TO_3_MUTS, "T_std_3", "V86T/A91E+T_std_3"),
    ]
    for idx_r, (did, muts_a, muts_b, tlbl, note) in enumerate(arm2b_rational, 1):
        rdir = prep_dir / did
        out_ab = _mutate_and_pack_ab(
            s1_base_ab, rdir / f"{did}_ab.pdb", rdir, muts_a, muts_b, locked_triad_a=(95, 87, 66), seed=7500 + idx_r
        )
        _register(did, "Arm2B_rational", out_ab, [95, 87], 66, tlbl, note)

    arm2b_mpnn_specs = [
        ("w5c_arm2B_s1_mpnn1_T86_E91_T2", {86: "T", 91: "E"}, {}, [66, 86, 87, 91, 95], "T_std_2", "pre_V86T_A91E+outerMPNN"),
        ("w5c_arm2B_s1_mpnn2_D86_E91_T2", {86: "D", 91: "E"}, {}, [66, 86, 87, 91, 95], "T_std_2", "pre_V86D_A91E+outerMPNN"),
        ("w5c_arm2B_s1_mpnn3_E86_Q91_T2", {86: "E", 91: "Q"}, {}, [66, 86, 87, 91, 95], "T_std_2", "pre_V86E_A91Q+outerMPNN"),
        ("w5c_arm2B_s1_mpnn4_T86_E91_T3", {86: "T", 91: "E"}, T_STD_2_TO_3_MUTS, [66, 86, 87, 91, 95], "T_std_3", "pre_V86T_A91E+outerMPNN+T_std_3"),
    ]
    for idx_m, (did, muts_a, muts_b, fix_a, tlbl, note) in enumerate(arm2b_mpnn_specs, 1):
        mdir = prep_dir / did
        pre_ab = _mutate_and_pack_ab(
            s1_base_ab, mdir / f"{did}_pre_ab.pdb", mdir / "prepack", muts_a, muts_b, locked_triad_a=(95, 87, 66), seed=7600 + idx_m
        )
        orig_c, _, _ = extract_chain_sequence_and_ca(parse_structure_atoms(pre_ab), "A")
        chosen = None
        for step_i, temp_try in enumerate((0.15, 0.25)):
            mp_res = run_surfmpnn_v2_outer_only_v5c(
                ab_pdb=pre_ab,
                out_dir=mdir / f"mpnn_s{step_i}",
                seed=7700 + idx_m * 31 + step_i,
                orig_c_seq=orig_c,
                num_batches=2,
                batch_size=4,
                temp=temp_try,
                apo_weight=0.65,
                extra_fixed_res=fix_a,
                cat_tag_idx0=12,
            )
            cands = [
                c for c in mp_res["candidates"]
                if c["catcher_fto_ok"] and c["pair_sha1"] not in seen_sha and c["max_apo_hyd_patch_A2"] <= 220.0
            ]
            if cands:
                cands.sort(key=lambda r: (r["pI"] <= 5.4, -r["max_apo_hyd_patch_A2"], r["bb_hbs"]), reverse=True)
                chosen = cands[0]
                break
        assert chosen is not None, f"Failed to find FTO-passing surfMPNN candidate for {did}"
        _register(did, "Arm2B_surfMPNN", Path(chosen["ab_pdb"]), [95, 87], 66, tlbl, note)

    assert len(designs) == 16, f"Expected 16 Arm 2 variants, got {len(designs)}"
    return {"designs": designs}


def run_arm2(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    gen = generate_arm2_designs(out_root)
    designs = gen["designs"]
    (out_root / "arm2_manifest.json").write_text(json.dumps(designs, indent=2) + "\n")

    _, design_rows, _ = run_wave5c_af3_funnel(
        designs,
        out_root=out_root,
        arm_label="arm2",
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=8,
        max_stage2=16,
        run_exit_cys=True,
        max_rigid_graze_nch=2,
        write_msa_dir=WAVE5C_MSA_CACHE,
    )

    winners = [r for r in design_rows if int(r.get("full_pass", 0)) == 1]
    winners.sort(
        key=lambda r: (
            int(r.get("cloud_md_ready", 0)),
            float(r.get("holo_max_ipsae", 0.0)),
            -abs(float(r.get("holo_bd_med_deg", 0.0)) - 105.0) if str(r.get("holo_bd_med_deg")) != "nan" else -999.0,
        ),
        reverse=True,
    )
    (out_root / "arm2_winners.json").write_text(json.dumps(winners, indent=2) + "\n")
    n_loop = sum(int(r.get("universal_loop_pass", 0)) for r in design_rows)
    n_full = len(winners)
    n_md = sum(int(r.get("cloud_md_ready", 0)) for r in design_rows)
    (out_root / ".done_wave5c_arm2").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"total={len(design_rows)} universal_loop_pass={n_loop} full_pass={n_full} "
        f"cloud_md_ready={n_md} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(
        f"[Wave-5C Arm 2 COMPLETE] total={len(design_rows)} loop_pass={n_loop} full_pass={n_full} "
        f"cloud_md_ready={n_md} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5c_v52/arm2"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_arm2(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
