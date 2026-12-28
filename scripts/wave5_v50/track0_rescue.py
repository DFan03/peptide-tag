#!/usr/bin/env python3
"""Wave-5 Track 0: Fast Surface-Polish & Rescue of Already-Generated Backside Scaffolds (PATCH 1, 2, 7)."""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import deduplicate_ranked_candidates  # noqa: E402
from common_wave5 import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    DEFAULT_REF_PDB_DIR,
    H2_TEMPLATE_META,
    run_surfmpnn_v2,
    run_wave5_af3_funnel,
    score_split_complex_wave5,
)
from score_bakeoff_filters import THREE_TO_ONE, compute_charge_and_pi, extract_chain_sequence_and_ca, parse_structure_atoms  # noqa: E402

WAVE4C_PDBS = Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/pdbs")
S4183_MPNN_DIR = Path("<DATA_ROOT>/peptide_tag/wave4c_v43/arm3/trajs/cd_v43_H2_Ip_EG_v2_L96_s4183/solublempnn")


def _polish_arm1b_backbone(
    bb_id: str,
    ab_pdb: Path,
    full_pdb: Path,
    out_dir: Path,
    seed: int,
    k_pick: int,
    variant_label: str,
    bb07_relaxed_patch: bool = False,
) -> List[Dict[str, Any]]:
    atoms0 = parse_structure_atoms(ab_pdb)
    orig_c_seq, _, _ = extract_chain_sequence_and_ca(atoms0, "A")
    res = run_surfmpnn_v2(
        ab_pdb=ab_pdb,
        full_pdb=full_pdb,
        out_dir=out_dir,
        seed=seed,
        orig_c_seq=orig_c_seq,
        num_batches=4,
        batch_size=4,
        temp=0.10,
    )
    eligible: List[Dict[str, Any]] = []
    for c in res["candidates"]:
        if not (c["cys_count"] == 0 and c["bad_cn"] == 0 and c["catcher_fto_ok"]):
            continue
        if c["d_min_sfgfp_bbcb_A"] < 3.0 or c["sfgfp_bsa_1sided"] > 130.0:
            continue
        if c["holo_exposed_rim_w"] > 0:
            continue
        if bb07_relaxed_patch:
            patch_ok = (
                c["max_holo_exposed_hyd_patch_A2"] <= 180.0
                or (c["apo_patch_tag_buried"] and c["max_apo_hyd_patch_A2"] <= 250.0)
            )
        else:
            patch_ok = (c["max_apo_hyd_patch_A2"] <= 180.0 and c["rim_wf"] == 0)
        if not patch_ok:
            continue
        eligible.append(c)

    if not eligible:
        # Soft fallback on patch area <= 220 A^2 while keeping FTO, 0 Cys, rim_w==0, host clearance
        for c in res["candidates"]:
            if not (c["cys_count"] == 0 and c["bad_cn"] == 0 and c["catcher_fto_ok"]):
                continue
            if c["d_min_sfgfp_bbcb_A"] < 3.0 or c["sfgfp_bsa_1sided"] > 130.0:
                continue
            if c["holo_exposed_rim_w"] == 0 and (c["max_apo_hyd_patch_A2"] <= 220.0 or c["max_holo_exposed_hyd_patch_A2"] <= 200.0):
                eligible.append(c)

    eligible.sort(
        key=lambda r: (
            int(r["rim_wf"] == 0),
            int(r["max_apo_hyd_patch_A2"] <= 180.0),
            int(4.0 <= r["pI"] <= 5.2),
            -r["max_apo_hyd_patch_A2"],
            r["bb_hbs"],
        ),
        reverse=True,
    )
    picked = deduplicate_ranked_candidates(eligible, k=k_pick)
    out: List[Dict[str, Any]] = []
    for i, c in enumerate(picked, 1):
        out.append({
            "design_id": f"t0_{bb_id}__{variant_label}_s{i:02d}",
            "bb_id": bb_id,
            "scaffold_id": bb_id,
            "track": "Track0_Rescue",
            "variant": variant_label,
            "chemistry": "NONE",
            "L_c": c["catcher_len"],
            "tag_template_meta": H2_TEMPLATE_META,
            **c,
        })
    return out


def _rescue_s4183_siblings(mpnn_dir: Path, k_pick: int = 2) -> List[Dict[str, Any]]:
    """PATCH 2: Filter s4183 existing solublempnn/packed/*.pdb by catcher_fto_ok == True FIRST (min_core_np=0)."""
    packed_all = sorted((mpnn_dir / "packed").glob("*.pdb"))
    eligible: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()
    for idx_p, ab_p in enumerate(packed_all, 1):
        full_p = mpnn_dir / f"full_{idx_p:02d}.pdb"
        if not full_p.exists():
            continue
        sc = score_split_complex_wave5(
            ab_p,
            full_p,
            ref_pdb_dir=DEFAULT_REF_PDB_DIR,
            bb_hbs_min=5,
            min_core_np=0,
        )
        if not sc["catcher_fto_ok"]:
            continue
        if sc["cys_count"] != 0 or sc["bad_cn"] != 0 or re.search(r"N[^P][ST]", sc["catcher_seq"]):
            continue
        if sc["d_min_sfgfp_bbcb_A"] < 3.0 or sc["sfgfp_bsa_1sided"] > 130.0:
            continue
        if sc["pair_sha1"] in seen_sha:
            continue
        seen_sha.add(sc["pair_sha1"])
        _, pi_val = compute_charge_and_pi(sc["catcher_seq"])
        eligible.append({
            "packed_name": ab_p.stem,
            "full_name": full_p.name,
            "pI": round(pi_val, 2),
            **sc,
        })

    # Prefer _1 reps (ab_packed_4_1 -> full_13, ab_packed_5_1 -> full_17), low patch, nice pI
    eligible.sort(
        key=lambda r: (
            int(r["packed_name"].endswith("_1")),
            int(r["rim_wf"] == 0),
            int(3.8 <= r["pI"] <= 5.4),
            -r["max_apo_hyd_patch_A2"],
            r["bb_hbs"],
        ),
        reverse=True,
    )
    picked = deduplicate_ranked_candidates(eligible, k=k_pick)
    out: List[Dict[str, Any]] = []
    for i, c in enumerate(picked, 1):
        out.append({
            "design_id": f"t0_s4183_rescue_s{i:02d}",
            "bb_id": "cd_v43_H2_Ip_EG_v2_L96_s4183",
            "scaffold_id": "cd_v43_L96_s4183",
            "track": "Track0_Rescue",
            "variant": f"s4183_{c['packed_name']}",
            "chemistry": "NONE",
            "L_c": c["catcher_len"],
            "tag_template_meta": H2_TEMPLATE_META,
            **c,
        })
    return out


def run_track0(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    mpnn_root = out_root / "mpnn_polish"

    candidates: List[Dict[str, Any]] = []

    # 1. Surface polish of v43_L102_340x__bb03 (up to 3)
    candidates.extend(
        _polish_arm1b_backbone(
            bb_id="v43_L102_340x__bb03",
            ab_pdb=WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03_ab.pdb",
            full_pdb=WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03_full.pdb",
            out_dir=mpnn_root / "v43_L102_340x__bb03",
            seed=501,
            k_pick=3,
            variant_label="surfMPNN_v2",
            bb07_relaxed_patch=False,
        )
    )

    # 2. Surface polish of v43_L98_330x__bb06 (up to 2)
    candidates.extend(
        _polish_arm1b_backbone(
            bb_id="v43_L98_330x__bb06",
            ab_pdb=WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06_ab.pdb",
            full_pdb=WAVE4C_PDBS / "rfd4_v43_H2_Ip_EG_v2_L98_330x__bb06_full.pdb",
            out_dir=mpnn_root / "v43_L98_330x__bb06",
            seed=502,
            k_pick=2,
            variant_label="surfMPNN_v2",
            bb07_relaxed_patch=False,
        )
    )

    # 3. FTO-clean rescue of cd_v43_L96_s4183 (up to 2)
    candidates.extend(_rescue_s4183_siblings(S4183_MPNN_DIR, k_pick=2))

    # 4. Rescue of v43_L102_340x__bb07, v43_L106_340x__bb08, v43_L98_330x__bb04 (1 each)
    for idx_r, (bb_name, relaxed_flag) in enumerate(
        (
            ("rfd4_v43_H2_Ip_EG_v2_L102_340x__bb07", True),
            ("rfd4_v43_H2_Ip_EG_v2_L106_340x__bb08", False),
            ("rfd4_v43_H2_Ip_EG_v2_L98_330x__bb04", False),
        ),
        1,
    ):
        short_id = bb_name.replace("rfd4_v43_H2_Ip_EG_v2_", "v43_")
        candidates.extend(
            _polish_arm1b_backbone(
                bb_id=short_id,
                ab_pdb=WAVE4C_PDBS / f"{bb_name}_ab.pdb",
                full_pdb=WAVE4C_PDBS / f"{bb_name}_full.pdb",
                out_dir=mpnn_root / short_id,
                seed=510 + idx_r,
                k_pick=1,
                variant_label="surfMPNN_v2",
                bb07_relaxed_patch=relaxed_flag,
            )
        )

    candidates = candidates[:10]  # PATCH 7: cap Track 0 at <= 10 AF3 Stage-1 candidates
    (out_root / "track0_manifest.json").write_text(json.dumps(candidates, indent=2) + "\n")
    print(f"[Track 0] Built {len(candidates)} rescue/polished candidates (cap 10)", flush=True)

    _, design_rows, _ = run_wave5_af3_funnel(
        candidates,
        out_root=out_root,
        arm_label="track0",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=8,
        run_exit_cys=False,
    )

    winners = [r for r in design_rows if int(r.get("track0_promote", 0)) == 1]
    backside_winners = [r for r in design_rows if int(r.get("track0_backside_pass", 0)) == 1]
    unique_backside_scaffolds = sorted({r["scaffold_id"] for r in backside_winners})

    winners_payload = {
        "n_candidates": len(design_rows),
        "n_promote_winners": len(winners),
        "n_backside_winners": len(backside_winners),
        "n_unique_backside_scaffolds": len(unique_backside_scaffolds),
        "unique_backside_scaffolds": unique_backside_scaffolds,
        "winners": winners,
        "all_rows": design_rows,
    }
    (out_root / "track0_winners.json").write_text(json.dumps(winners_payload, indent=2) + "\n")

    n_pre15 = sum(int(r.get("pretriad_15_pass", 0)) for r in design_rows)
    (out_root / ".done_wave5_track0").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"designs={len(design_rows)} pre15={n_pre15} promote={len(winners)} "
        f"backside_scaffolds={len(unique_backside_scaffolds)} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(
        f"[Track 0 COMPLETE] designs={len(design_rows)} promote={len(winners)} "
        f"backside_scaffolds={len(unique_backside_scaffolds)} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track0"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_track0(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
