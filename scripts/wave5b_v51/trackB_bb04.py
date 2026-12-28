#!/usr/bin/env python3
"""Wave-5B Track B: Targeted bb04 Hybrid Maturation (22 Designs: B1=8, B2=8, B3=6; Overrides 4, 5, 6)."""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from pathlib import Path
from typing import Any, Dict, List

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE5_DIR = REPO_ROOT / "scripts" / "wave5_v50"
WAVE4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE5_DIR), str(WAVE4_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import pair_sha1  # noqa: E402
from common_wave5b import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    H2_TEMPLATE_META,
    TAG_PANEL_LABELS,
    cif_to_ab_pdb,
    pick_best_af3_cif,
    run_wave5b_af3_funnel,
)
from install_triad_on_binder import _mutate_tag_residue_in_pdb  # noqa: E402
from install_triad_on_binder_v5 import scan_triads_union  # noqa: E402
from install_triad_on_binder_v5b import (  # noqa: E402
    build_bb04_hybrid_base,
    run_trackB_maturation_slot,
)

BB04_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/af3_bakeoff/preds/rfd4_H2_Ip_EG_v2_L102_340x__bb04__surfMPNN__holo")
S3_T_INV_2_PACKED = Path("<DATA_ROOT>/peptide_tag/wave5_v50/track1/triad_mpnn/bb04/site03_T_inv_2/stage2_solublempnn/s1_01/packed/in_nohoh_packed_1_1.pdb")


def generate_trackB_designs(out_root: Path) -> Dict[str, Any]:
    """Generate the exact 8 + 8 + 6 = 22 Track-B bb04 hybrid maturation designs."""
    prep_dir = out_root / "prep"
    mat_dir = out_root / "maturation"
    prep_dir.mkdir(parents=True, exist_ok=True)
    mat_dir.mkdir(parents=True, exist_ok=True)

    bb04_cif = pick_best_af3_cif(BB04_HOLO_DIR, "seed-101_sample-1")
    bb04_ab = cif_to_ab_pdb(bb04_cif, prep_dir / "bb04_holo_ab.pdb")

    # OVERRIDE 4: Verify pure bb04_hybrid_base has 0 diffs inside d_tag <= 5.5 A
    hb_info = build_bb04_hybrid_base(bb04_ab, prep_dir / "bb04_hybrid_base.pdb")
    assert hb_info["diffs_inside_5p5"] == [], (
        f"bb04_hybrid_base mutated residues inside d_tag <= 5.5 A: {hb_info['diffs_inside_5p5']}"
    )

    # Apply V8I specifically for B1 & B3
    hb_v8i_info = build_bb04_hybrid_base(bb04_ab, prep_dir / "bb04_hybrid_v8i.pdb", extra_muts={8: "I"})
    hb_v8i_pdb = Path(hb_v8i_info["pdb_path"])
    slots = scan_triads_union(hb_v8i_pdb, prep_dir / "bb04_hybrid_scan", allowed_tag_res=(4, 13))
    slot_by_key = {
        (str(c["chemistry"]), int(c["catcher_cat_resseq"]), int(c["tag_cat_resseq"]), int(c["catcher_glu_resseq"])): c
        for c in slots
    }
    s1_cand = slot_by_key[("MC_4H_std", 78, 13, 6)]
    s2_cand = slot_by_key[("MC_4H_std", 6, 13, 80)]
    assert int(s1_cand["oxy_info"]["oxy_resseq"]) == 90
    assert int(s2_cand["oxy_info"]["oxy_resseq"]) == 90

    # Prepare B2 restored base: t1_bb04_s3_T_inv_2 + {15:'L', 23:'V', 52:'E'}
    b2_base_pdb = prep_dir / "s3_t_inv_2_restored.pdb"
    shutil.copyfile(S3_T_INV_2_PACKED, b2_base_pdb)
    for rn, aa in ((15, "L"), (23, "V"), (52, "E")):
        _mutate_tag_residue_in_pdb(b2_base_pdb, "A", rn, aa)

    all_designs: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()

    def _append_records(subtrack: str, recs: List[Dict[str, Any]], tag_lbl: str, expected_n: int) -> None:
        assert len(recs) >= expected_n, f"{subtrack} {tag_lbl}: expected {expected_n} unique designs, got {len(recs)}"
        for i, rec in enumerate(recs[:expected_n], 1):
            sha = pair_sha1(rec["catcher_seq"], rec["tag_seq"])
            assert sha not in seen_sha, f"Duplicate pair_sha1 in {subtrack} {tag_lbl}"
            seen_sha.add(sha)
            did = f"tB_{subtrack}_{tag_lbl}_v{i:02d}"
            mpath = mat_dir / f"{did}_meta.json"
            meta = {
                "design_id": did,
                "scaffold_id": f"bb04_{subtrack}",
                "chemistry": rec["chemistry"],
                "triad_catcher_res": rec["triad_catcher_res"],
                "cat_tag_res": rec["cat_tag_res"],
                "oxy_catcher_res": rec["oxy_catcher_res"],
                "tag_label": tag_lbl,
            }
            mpath.write_text(json.dumps(meta, indent=2) + "\n")
            all_designs.append({
                "design_id": did,
                "scaffold_id": f"bb04_{subtrack}",
                "track": "TrackB_bb04_Maturation",
                "subtrack": subtrack,
                "variant": f"{subtrack}_{tag_lbl}",
                "L_c": len(rec["catcher_seq"]),
                "file": rec["pdb_path"],
                "meta_json": str(mpath),
                "pair_sha1": sha,
                "strict_pass": True,
                "tag_template_meta": H2_TEMPLATE_META,
                **rec,
            })

    # B1: s1 (C:78=K, T:13=D, C:6=E, oxy Y90 locked); lock V8I, L82, Y90, I94, D52E; unlock {79,80,81,83,84,92}
    b1_locked = {1: "S", 6: "E", 8: "I", 21: "A", 23: "V", 25: "R", 29: "D", 30: "A", 34: "K", 52: "E", 78: "K", 82: "L", 90: "Y", 94: "I"}
    for idx_t, (tag_seq, n_req) in enumerate(
        (("RVSYRVSEGTYSDQVQ", 4), ("RVSYRVSEGTYQDQVQ", 2), ("RVSYQVREGTYTDQVQ", 2)), 1
    ):
        lbl = TAG_PANEL_LABELS[tag_seq]
        recs = run_trackB_maturation_slot(
            base_ab_pdb=hb_v8i_pdb,
            cand=s1_cand,
            chem="MC_4H_std",
            c_cat=78,
            t_cat=13,
            c_glu=6,
            oxy_res=90,
            deterministic_tag_seq=tag_seq,
            unlocked_c_res=(79, 80, 81, 83, 84, 92),
            explicit_glu_collar_res=(),
            locked_aa_expectations=b1_locked,
            out_dir=mat_dir / f"B1_s1_{lbl}",
            target_count=n_req,
            seed=7100 + idx_t * 31,
            install_triad_from_cand=True,
            relax=True,
        )
        _append_records("B1_s1", recs, lbl, n_req)

    # B2: s3 (C:20=D, T:4=K, C:9=E, oxy N44 locked); unlock {10,11,12,13,14,16,17,18,19,21,22,43,45}; Glu collar {10,12,19}
    b2_locked = {6: "V", 9: "E", 15: "L", 20: "D", 23: "V", 24: "L", 44: "N", 52: "E", 78: "F", 82: "L", 94: "I"}
    for idx_t, (tag_seq, n_req) in enumerate(
        (("RVSKQVSEGTYQVQVQ", 4), ("RVSKQVSEGTYSVQVQ", 4)), 1
    ):
        lbl = TAG_PANEL_LABELS[tag_seq]
        recs = run_trackB_maturation_slot(
            base_ab_pdb=b2_base_pdb,
            cand=None,
            chem="MC_4H_inv",
            c_cat=20,
            t_cat=4,
            c_glu=9,
            oxy_res=44,
            deterministic_tag_seq=tag_seq,
            unlocked_c_res=(10, 11, 12, 13, 14, 16, 17, 18, 19, 21, 22, 43, 45),
            explicit_glu_collar_res=(10, 12, 19),
            locked_aa_expectations=b2_locked,
            out_dir=mat_dir / f"B2_s3_{lbl}",
            target_count=n_req,
            seed=7200 + idx_t * 31,
            install_triad_from_cand=False,
            relax=False,
        )
        _append_records("B2_s3", recs, lbl, n_req)

    # B3: s2 (C:6=K, T:13=D, C:80=E, oxy Y90 locked); lock V8I, Y90, I94, Q102, D52E; unlock {78,79,81,82,83,92}; omit AG at 82
    b3_locked = {1: "S", 6: "K", 8: "I", 21: "A", 23: "V", 25: "R", 29: "D", 30: "A", 34: "K", 52: "E", 80: "E", 90: "Y", 94: "I", 102: "Q"}
    for idx_t, (tag_seq, n_req) in enumerate(
        (("RVSYRVSEGTYSDQVQ", 4), ("RVSYRVSEGTYQDQVQ", 2)), 1
    ):
        lbl = TAG_PANEL_LABELS[tag_seq]
        recs = run_trackB_maturation_slot(
            base_ab_pdb=hb_v8i_pdb,
            cand=s2_cand,
            chem="MC_4H_std",
            c_cat=6,
            t_cat=13,
            c_glu=80,
            oxy_res=90,
            deterministic_tag_seq=tag_seq,
            unlocked_c_res=(78, 79, 81, 82, 83, 92),
            explicit_glu_collar_res=(78, 82),
            locked_aa_expectations=b3_locked,
            omit_extra={82: "AG"},
            out_dir=mat_dir / f"B3_s2_{lbl}",
            target_count=n_req,
            seed=7300 + idx_t * 31,
            install_triad_from_cand=True,
            relax=True,
        )
        _append_records("B3_s2", recs, lbl, n_req)

    assert len(all_designs) == 22, f"Expected 22 Track-B designs, got {len(all_designs)}"
    (out_root / "trackB_manifest.json").write_text(json.dumps(all_designs, indent=2) + "\n")
    return {"hb_info": hb_info, "hb_v8i_info": hb_v8i_info, "designs": all_designs}


def run_trackB(out_root: Path, gpu_device: int = 0) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    gen = generate_trackB_designs(out_root)
    all_designs = gen["designs"]
    print(f"[Track B] Built {len(all_designs)} matured bb04 designs (B1=8, B2=8, B3=6)", flush=True)

    _, design_rows, _ = run_wave5b_af3_funnel(
        all_designs,
        out_root=out_root,
        arm_label="trackB",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=10,
        run_exit_cys=True,
        advance_cat_close_misses=2,
    )

    n_strict_cat = sum(1 for r in design_rows if int(r.get("n_cat_strict", 0)) >= 1)
    n_loop = sum(int(r.get("universal_loop_pass", 0)) for r in design_rows)
    n_full = sum(int(r.get("full_pass", 0)) for r in design_rows)
    n_md = sum(int(r.get("cloud_md_ready", 0)) for r in design_rows)
    (out_root / ".done_wave5b_trackB").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"designs={len(design_rows)} n_cat_strict_designs={n_strict_cat} "
        f"loop_pass={n_loop} full_pass={n_full} cloud_md_ready={n_md} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(
        f"[Track B COMPLETE] designs={len(design_rows)} strict_cat={n_strict_cat} "
        f"loop_pass={n_loop} full_pass={n_full} cloud_md_ready={n_md} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5b_v51/trackB"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_trackB(args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
