#!/usr/bin/env python3
"""Wave-5B Track A: Step A1 (Direct Stage-2 + Track-2 Disk Rescue) & Step A2 (MC_4H_std Triad Grafting)."""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE5_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import deduplicate_ranked_candidates, pair_sha1  # noqa: E402
from common_wave5b import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    H2_TEMPLATE_META,
    cif_to_ab_pdb,
    run_surfmpnn_v2_outer_only,
    run_wave5b_af3_funnel,
)
from install_triad_on_binder_v5 import prescreen_deterministic_tags, scan_triads_union  # noqa: E402
from install_triad_on_binder_v5b import run_minimal_perturbation_triad_mpnn_v5b  # noqa: E402
from score_bakeoff_filters import extract_chain_sequence_and_ca, parse_structure_atoms  # noqa: E402

WAVE5_TRACK0_DIR = Path("<DATA_ROOT>/peptide_tag/wave5_v50/track0")
WAVE5_TRACK2_PDBS = Path("<DATA_ROOT>/peptide_tag/wave5_v50/track2/pdbs")

DIRECT_S2_IDS = (
    "t0_v43_L102_340x__bb07__surfMPNN_v2_s01",
    "t0_v43_L106_340x__bb08__surfMPNN_v2_s01",
    "t0_s4183_rescue_s01",
    "t0_s4183_rescue_s02",
)


def rescue_track2_backbone_outer_only(
    bb_id: str,
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
    k_pick: int = 2,
) -> List[Dict[str, Any]]:
    """OVERRIDE 1: Outer-only surfMPNN_v2 rescue (min_core_np=0, no rim_wf==0 kill, patch<=220 A^2)."""
    atoms0 = parse_structure_atoms(ab_pdb)
    orig_c_seq, _, _ = extract_chain_sequence_and_ca(atoms0, "A")
    eligible: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()
    for step_idx, (temp_try, apo_w, n_bat, b_sz) in enumerate(
        ((0.10, 0.45, 2, 8), (0.25, 0.15, 4, 8), (0.35, 0.05, 4, 8))
    ):
        res = run_surfmpnn_v2_outer_only(
            ab_pdb=ab_pdb,
            full_pdb=full_pdb,
            out_dir=out_dir / f"step_{step_idx}",
            seed=seed + step_idx * 101,
            orig_c_seq=orig_c_seq,
            num_batches=n_bat,
            batch_size=b_sz,
            temp=temp_try,
            apo_weight=apo_w,
            min_core_np=0,
        )
        assert res["unlocked_inside_5p5"] == []
        for c in res["candidates"]:
            if not (
                c["cys_count"] == 0
                and c["bad_cn"] == 0
                and c["catcher_fto_ok"]
                and c["holo_exposed_rim_w"] == 0
                and c["d_min_sfgfp_bbcb_A"] >= 3.0
                and c["sfgfp_bsa_1sided"] <= 130.0
                and c["max_apo_hyd_patch_A2"] <= 220.0
            ):
                continue
            if c["pair_sha1"] in seen_sha:
                continue
            seen_sha.add(c["pair_sha1"])
            eligible.append(c)
        if len(eligible) >= max(k_pick * 2, 4):
            break

    eligible.sort(
        key=lambda r: (
            int(r["rim_wf"] == 0),
            int(r["max_apo_hyd_patch_A2"] <= 180.0),
            int(4.0 <= r["pI"] <= 5.4),
            -r["max_apo_hyd_patch_A2"],
            r["bb_hbs"],
        ),
        reverse=True,
    )
    picked = deduplicate_ranked_candidates(eligible, k=k_pick)
    out: List[Dict[str, Any]] = []
    for i, c in enumerate(picked, 1):
        out.append({
            "design_id": f"tA_{bb_id}__outerMPNN_s{i:02d}",
            "bb_id": bb_id,
            "scaffold_id": bb_id,
            "track": "TrackA_StepA1",
            "variant": "outerMPNN_rescue",
            "chemistry": "NONE",
            "L_c": c["catcher_len"],
            "tag_template_meta": H2_TEMPLATE_META,
            **c,
        })
    return out


def _symlink_existing_stage1_preds(design_ids: Sequence[str], src_preds: Path, dst_preds: Path) -> None:
    dst_preds.mkdir(parents=True, exist_ok=True)
    for did in design_ids:
        for mode in ("apo1x", "holo", "free_2x"):
            src = src_preds / f"{did}__{mode}"
            dst = dst_preds / f"{did}__{mode}"
            if src.exists() and not dst.exists():
                os.symlink(src, dst)


def run_step_a1(out_root: Path, gpu_device: int = 0) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Step A1: Direct Stage-2 on Wave-5 backside leads + Track-2 disk rescue (no bb03 polish)."""
    step1_root = out_root / "stepA1"
    step1_root.mkdir(parents=True, exist_ok=True)

    candidates: List[Dict[str, Any]] = []
    t0_man = json.loads((WAVE5_TRACK0_DIR / "track0_manifest.json").read_text())
    by_did = {str(x["design_id"]): x for x in t0_man}
    for did in DIRECT_S2_IDS:
        assert did in by_did, f"Missing {did} in {WAVE5_TRACK0_DIR / 'track0_manifest.json'}"
        rec = dict(by_did[did])
        rec["track"] = "TrackA_StepA1_DirectS2"
        candidates.append(rec)

    _symlink_existing_stage1_preds(
        DIRECT_S2_IDS,
        WAVE5_TRACK0_DIR / "af3_stage1" / "preds",
        step1_root / "af3_stage1" / "preds",
    )

    mpnn_root = step1_root / "mpnn_rescue"
    for idx_r, bb_id in enumerate(
        ("rfd4_v5_H2_Ip_EG_v2_L106_340x__bb07", "rfd4_v5_H2_Ip_EG_v2_L102_340x__bb02"),
        1,
    ):
        short_id = bb_id.replace("rfd4_v5_H2_Ip_EG_v2_", "v5_")
        candidates.extend(
            rescue_track2_backbone_outer_only(
                bb_id=short_id,
                ab_pdb=WAVE5_TRACK2_PDBS / f"{bb_id}_ab.pdb",
                full_pdb=WAVE5_TRACK2_PDBS / f"{bb_id}_full.pdb",
                out_dir=mpnn_root / short_id,
                seed=5100 + idx_r * 19,
                k_pick=2,
            )
        )

    (step1_root / "stepA1_manifest.json").write_text(json.dumps(candidates, indent=2) + "\n")
    print(f"[Track A Step A1] Built {len(candidates)} designs (4 direct Stage-2 + Track-2 disk rescue)", flush=True)

    _, design_rows, _ = run_wave5b_af3_funnel(
        candidates,
        out_root=step1_root,
        arm_label="stepA1",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=8,
        run_exit_cys=False,
        direct_stage2_ids=DIRECT_S2_IDS,
    )

    winners = [r for r in design_rows if int(r.get("track0_backside_pass", 0)) == 1]
    (step1_root / "stepA1_winners.json").write_text(json.dumps({"winners": winners, "all_rows": design_rows}, indent=2) + "\n")
    return candidates, design_rows


def select_step_a2_scaffolds(step1_rows: List[Dict[str, Any]], max_scaffolds: int = 3) -> List[Dict[str, Any]]:
    """Select top 2-3 unique backside-exit (theta >= 110) scaffolds from Step A1 for triad grafting."""
    best_by_scaf: Dict[str, Dict[str, Any]] = {}
    for r in step1_rows:
        if float(r.get("max_theta_exit_deg", 0.0)) < 110.0 or not r.get("best_holo_cif"):
            continue
        scaf = str(r.get("scaffold_id", ""))
        key_new = (
            int(r.get("track0_backside_pass", 0)),
            int(r.get("track0_promote", 0)),
            int(r.get("stage1_gate_pass", 0)),
            float(r.get("loop_halo_max_ipsae_tag", 0.0)) + float(r.get("loop_gfp_max_ipsae_tag", 0.0)),
            float(r.get("holo_max_ipsae", 0.0)),
        )
        prev = best_by_scaf.get(scaf)
        if prev is None:
            best_by_scaf[scaf] = r
        else:
            key_prev = (
                int(prev.get("track0_backside_pass", 0)),
                int(prev.get("track0_promote", 0)),
                int(prev.get("stage1_gate_pass", 0)),
                float(prev.get("loop_halo_max_ipsae_tag", 0.0)) + float(prev.get("loop_gfp_max_ipsae_tag", 0.0)),
                float(prev.get("holo_max_ipsae", 0.0)),
            )
            if key_new > key_prev:
                best_by_scaf[scaf] = r

    ranked = sorted(
        best_by_scaf.values(),
        key=lambda r: (
            int(r.get("track0_backside_pass", 0)),
            int(r.get("track0_promote", 0)),
            int(r.get("stage1_gate_pass", 0)),
            float(r.get("loop_halo_max_ipsae_tag", 0.0)) + float(r.get("loop_gfp_max_ipsae_tag", 0.0)),
            float(r.get("holo_max_ipsae", 0.0)),
        ),
        reverse=True,
    )
    return ranked[:max_scaffolds]


def run_step_a2(out_root: Path, step1_rows: List[Dict[str, Any]], gpu_device: int = 0) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """Step A2: MC_4H_std(T:13=D) primary triad grafting onto top 2-3 Step A1 backside-exit winners."""
    step2_root = out_root / "stepA2"
    prep_dir = step2_root / "prep"
    triad_root = step2_root / "triad_mpnn"
    prep_dir.mkdir(parents=True, exist_ok=True)

    top_scaffolds = select_step_a2_scaffolds(step1_rows, max_scaffolds=3)
    all_designs: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()

    for idx_s, srow in enumerate(top_scaffolds, 1):
        scaf_id = str(srow["scaffold_id"])
        ab_pdb = cif_to_ab_pdb(Path(srow["best_holo_cif"]), prep_dir / f"{scaf_id}_holo_ab.pdb")
        raw_slots = scan_triads_union(ab_pdb, prep_dir / f"{scaf_id}_scan", allowed_tag_res=(4, 11, 13))

        # OVERRIDE 2: Prefer MC_4H_std(T:13=D) primary; MC_4H_inv secondary ONLY if 0 MC_4H_std(13) pass
        std13_slots = [c for c in raw_slots if c["chemistry"] == "MC_4H_std" and int(c["tag_cat_resseq"]) == 13]
        other_slots = [c for c in raw_slots if not (c["chemistry"] == "MC_4H_std" and int(c["tag_cat_resseq"]) == 13)]

        def _sort_slot_key(c: Dict[str, Any]) -> Tuple[int, float, float]:
            return (
                int(float(c["max_head_rasa_holo"]) <= 0.05),
                -abs(float(c["burgi_dunitz_deg"]) - 107.0),
                float(c["score"]),
            )

        std13_slots.sort(key=_sort_slot_key, reverse=True)
        other_slots.sort(key=_sort_slot_key, reverse=True)

        chosen_for_scaf: List[Dict[str, Any]] = []
        for tier_slots in (std13_slots, other_slots):
            if chosen_for_scaf:
                break
            sites_used = 0
            for s_idx, cand in enumerate(tier_slots, 1):
                if sites_used >= 2 or len(chosen_for_scaf) >= 4:
                    break
                ps_dir = triad_root / scaf_id / f"prescreen_{cand['chemistry']}_{s_idx:02d}"
                valid_tags = prescreen_deterministic_tags(ab_pdb, cand, ps_dir)
                if not valid_tags:
                    continue
                sites_used += 1
                for t_idx, vt in enumerate(valid_tags[:2], 1):
                    if len(chosen_for_scaf) >= 4:
                        break
                    tag_seq = vt["tag_seq"]
                    tag_lbl = vt["tag_label"]
                    run_dir = triad_root / scaf_id / f"site{s_idx:02d}_{cand['chemistry']}_{tag_lbl}"
                    recs = run_minimal_perturbation_triad_mpnn_v5b(
                        ab_pdb=ab_pdb,
                        cand=cand,
                        deterministic_tag_seq=tag_seq,
                        out_dir=run_dir,
                        num_seqs=4,
                        seed=6100 + idx_s * 100 + s_idx * 17 + t_idx,
                        apo_weight=0.45,
                        mpnn_temp=0.10,
                        relax=True,
                    )
                    for r_i, rec in enumerate(recs[:1], 1):
                        sha = pair_sha1(rec["catcher_seq"], rec["tag_seq"])
                        if sha in seen_sha:
                            continue
                        seen_sha.add(sha)
                        did = f"tA2_{scaf_id}_s{s_idx}_{tag_lbl}"
                        mpath = run_dir / f"{did}_meta.json"
                        meta = {
                            "design_id": did,
                            "scaffold_id": scaf_id,
                            "chemistry": rec["chemistry"],
                            "triad_catcher_res": rec["triad_catcher_res"],
                            "cat_tag_res": rec["cat_tag_res"],
                            "oxy_catcher_res": rec["oxy_catcher_res"],
                            "tag_label": tag_lbl,
                        }
                        mpath.write_text(json.dumps(meta, indent=2) + "\n")
                        chosen_for_scaf.append({
                            "design_id": did,
                            "scaffold_id": scaf_id,
                            "track": "TrackA_StepA2",
                            "variant": f"{cand['chemistry']}_{tag_lbl}",
                            "L_c": len(rec["catcher_seq"]),
                            "file": rec["pdb_path"],
                            "meta_json": str(mpath),
                            "pair_sha1": sha,
                            "strict_pass": True,
                            "tag_template_meta": H2_TEMPLATE_META,
                            **rec,
                        })
        all_designs.extend(chosen_for_scaf)

    all_designs = all_designs[:12]
    (step2_root / "stepA2_manifest.json").write_text(json.dumps(all_designs, indent=2) + "\n")
    print(f"[Track A Step A2] Built {len(all_designs)} catalytic backside-exit designs across {len(top_scaffolds)} scaffolds", flush=True)

    _, design_rows, _ = run_wave5b_af3_funnel(
        all_designs,
        out_root=step2_root,
        arm_label="stepA2",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=8,
        run_exit_cys=True,
    )
    return all_designs, design_rows


def run_trackA(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    _, step1_rows = run_step_a1(out_root, gpu_device=gpu_device)
    _, step2_rows = run_step_a2(out_root, step1_rows, gpu_device=gpu_device)

    n_a1_backside = sum(int(r.get("track0_backside_pass", 0)) for r in step1_rows)
    n_a2_cat = sum(1 for r in step2_rows if int(r.get("n_cat_strict", 0)) >= 1)
    n_a2_full = sum(int(r.get("full_pass", 0)) for r in step2_rows)
    (out_root / ".done_wave5b_trackA").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"stepA1={len(step1_rows)} a1_backside_pass={n_a1_backside} "
        f"stepA2={len(step2_rows)} a2_strict_cat={n_a2_cat} a2_full_pass={n_a2_full} "
        f"wall_s={round(time.time()-t0, 1)}\n"
    )
    print(
        f"[Track A COMPLETE] stepA1={len(step1_rows)} (backside_pass={n_a1_backside}), "
        f"stepA2={len(step2_rows)} (strict_cat={n_a2_cat}, full_pass={n_a2_full}) in {time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackA"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_trackA(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
