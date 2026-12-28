#!/usr/bin/env python3
"""Wave-5 Track 1: Minimal-Perturbation Catalytic Triad Grafting (PATCH 3, 4, 5, 6, 7)."""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
WAVE4B_DIR = REPO_ROOT / "scripts" / "wave4b_v42"
BAKEOFF_DIR = REPO_ROOT / "scripts" / "denovo_bakeoff_v21"

for p in (str(SCRIPT_DIR), str(WAVE4B_DIR), str(BAKEOFF_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from common_wave4b import pair_sha1  # noqa: E402
from common_wave5 import (  # noqa: E402
    DEFAULT_CAL_JSON,
    DEFAULT_JAX_CACHE,
    DEFAULT_MSA_CACHE,
    H2_TEMPLATE_META,
    cif_to_ab_pdb,
    pick_best_af3_cif,
    run_wave5_af3_funnel,
)
from install_triad_on_binder_v5 import (  # noqa: E402
    prescreen_deterministic_tags,
    run_minimal_perturbation_triad_mpnn_v5,
    scan_triads_union,
)

BB04_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/af3_bakeoff/preds/rfd4_H2_Ip_EG_v2_L102_340x__bb04__surfMPNN__holo")
V42_BB03_HOLO_DIR = Path("<DATA_ROOT>/peptide_tag/wave4b_v42/af3_bakeoff/preds/rfd4_H2_Ip_EG_v2_L96_330x__bb03__surfMPNN__holo")


def select_bb04_verified_slots(ab_pdb: Path, work_dir: Path) -> List[Dict[str, Any]]:
    """PATCH 4(a): Select verified slots t1=(MC_4H_std,78,13,6), t2=(MC_4H_std,6,13,80), t3=(MC_4H_inv,20,4,9)."""
    pool = scan_triads_union(ab_pdb, work_dir, allowed_tag_res=(4, 13))
    wanted = [
        ("MC_4H_std", 78, 13, 6),
        ("MC_4H_std", 6, 13, 80),
        ("MC_4H_inv", 20, 4, 9),
    ]
    by_key = {
        (str(c["chemistry"]), int(c["catcher_cat_resseq"]), int(c["tag_cat_resseq"]), int(c["catcher_glu_resseq"])): c
        for c in pool
    }
    return [by_key[k] for k in wanted if k in by_key]


def _build_scaffold_catalytic_designs(
    scaffold_label: str,
    ab_pdb: Path,
    slots: List[Dict[str, Any]],
    out_dir: Path,
    multistate_res_range: Optional[Tuple[int, int]],
    max_sites: int,
    max_designs_total: int,
    seed_base: int,
    seen_sha: set[str],
) -> List[Dict[str, Any]]:
    out_dir.mkdir(parents=True, exist_ok=True)
    designs: List[Dict[str, Any]] = []
    used_sites = 0

    for s_idx, cand in enumerate(slots, 1):
        if used_sites >= max_sites or len(designs) >= max_designs_total:
            break
        ps_dir = out_dir / f"prescreen_s{s_idx:02d}"
        valid_tags = prescreen_deterministic_tags(ab_pdb, cand, ps_dir)
        if not valid_tags:
            continue  # PATCH 4(d): skip sites with 0 Arg-clash-free deterministic tags
        used_sites += 1

        # Take up to 2 tags per site (1 best design per tag)
        for t_idx, vt in enumerate(valid_tags[:2], 1):
            if len(designs) >= max_designs_total:
                break
            tag_seq = vt["tag_seq"]
            tag_lbl = vt["tag_label"]
            run_dir = out_dir / f"site{s_idx:02d}_{tag_lbl}"
            recs = run_minimal_perturbation_triad_mpnn_v5(
                ab_pdb=ab_pdb,
                cand=cand,
                deterministic_tag_seq=tag_seq,
                out_dir=run_dir,
                multistate_res_range=multistate_res_range,
                num_seqs=6,
                seed=seed_base + s_idx * 41 + t_idx * 7,
                apo_weight=0.45,
                mpnn_temp=0.10,
                relax=True,
            )
            for rec in recs:
                sha = pair_sha1(rec["catcher_seq"], rec["tag_seq"])
                if sha in seen_sha:
                    continue
                seen_sha.add(sha)
                did = f"t1_{scaffold_label}_s{s_idx}_{tag_lbl}"
                mpath = run_dir / f"{did}_meta.json"
                meta = {
                    "design_id": did,
                    "scaffold_id": scaffold_label,
                    "chemistry": rec["chemistry"],
                    "triad_catcher_res": rec["triad_catcher_res"],
                    "cat_tag_res": rec["cat_tag_res"],
                    "oxy_catcher_res": rec["oxy_catcher_res"],
                    "tag_label": tag_lbl,
                }
                mpath.write_text(json.dumps(meta, indent=2) + "\n")
                designs.append({
                    "design_id": did,
                    "scaffold_id": scaffold_label,
                    "track": f"Track1_{scaffold_label}",
                    "variant": f"{cand['chemistry']}_{tag_lbl}",
                    "L_c": len(rec["catcher_seq"]),
                    "file": rec["pdb_path"],
                    "meta_json": str(mpath),
                    "pair_sha1": sha,
                    "strict_pass": True,
                    "tag_template_meta": H2_TEMPLATE_META,
                    **rec,
                })
                break
    return designs


def _collect_track_winners(track0_root: Path, track2_root: Path) -> Tuple[Optional[Dict[str, Any]], List[Dict[str, Any]]]:
    """Return (best_v43_bb03_row, other_winning_rows_by_scaffold)."""
    v43_bb03_row: Optional[Dict[str, Any]] = None
    other_by_scaf: Dict[str, Dict[str, Any]] = {}

    t0_win_p = track0_root / "track0_winners.json"
    if t0_win_p.exists():
        t0_data = json.loads(t0_win_p.read_text())
        all_t0 = t0_data.get("all_rows", [])
        bb03_rows = [r for r in all_t0 if "L102_340x__bb03" in str(r.get("scaffold_id", "")) and r.get("best_holo_cif")]
        if bb03_rows:
            bb03_rows.sort(
                key=lambda r: (int(r.get("track0_promote", 0)), float(r.get("holo_max_ipsae", 0.0))),
                reverse=True,
            )
            v43_bb03_row = bb03_rows[0]

        for r in t0_data.get("winners", []):
            scaf = str(r.get("scaffold_id", ""))
            if not scaf or "L102_340x__bb03" in scaf or not r.get("best_holo_cif"):
                continue
            prev = other_by_scaf.get(scaf)
            if prev is None or float(r.get("holo_max_ipsae", 0.0)) > float(prev.get("holo_max_ipsae", 0.0)):
                other_by_scaf[scaf] = r

    t2_win_p = track2_root / "track2_winners.json"
    if t2_win_p.exists():
        t2_data = json.loads(t2_win_p.read_text())
        for r in t2_data.get("winners", []):
            scaf = str(r.get("scaffold_id", ""))
            if not scaf or not r.get("best_holo_cif"):
                continue
            prev = other_by_scaf.get(scaf)
            if prev is None or float(r.get("holo_max_ipsae", 0.0)) > float(prev.get("holo_max_ipsae", 0.0)):
                other_by_scaf[scaf] = r

    others = sorted(other_by_scaf.values(), key=lambda r: float(r.get("holo_max_ipsae", 0.0)), reverse=True)
    return v43_bb03_row, others


def run_track1(
    track0_root: Path,
    track2_root: Path,
    out_root: Path,
    gpu_device: int = 0,
) -> int:
    t0 = time.time()
    out_root.mkdir(parents=True, exist_ok=True)
    prep_dir = out_root / "prep"
    prep_dir.mkdir(parents=True, exist_ok=True)
    triad_root = out_root / "triad_mpnn"

    all_designs: List[Dict[str, Any]] = []
    seen_sha: set[str] = set()

    # 1. Scaffold A: bb04 (verified slots t1, t2, t3; multistate C-lip 73-96)
    bb04_cif = pick_best_af3_cif(BB04_HOLO_DIR, "seed-101_sample-1")
    bb04_ab = cif_to_ab_pdb(bb04_cif, prep_dir / "bb04_holo_ab.pdb")
    bb04_slots = select_bb04_verified_slots(bb04_ab, prep_dir / "bb04_scan")
    all_designs.extend(
        _build_scaffold_catalytic_designs(
            scaffold_label="bb04",
            ab_pdb=bb04_ab,
            slots=bb04_slots,
            out_dir=triad_root / "bb04",
            multistate_res_range=(73, 96),
            max_sites=3,
            max_designs_total=6,
            seed_base=1100,
            seen_sha=seen_sha,
        )
    )

    # 2. Scaffold B: v43_L102_340x__bb03_polished (from Track 0)
    v43_bb03_row, other_winners = _collect_track_winners(track0_root, track2_root)
    if v43_bb03_row and Path(v43_bb03_row["best_holo_cif"]).exists():
        bb03_ab = cif_to_ab_pdb(Path(v43_bb03_row["best_holo_cif"]), prep_dir / "v43_bb03_polished_holo_ab.pdb")
    else:
        t0_man_p = track0_root / "track0_manifest.json"
        fallback_ab = None
        if t0_man_p.exists():
            for m in json.loads(t0_man_p.read_text()):
                if "L102_340x__bb03" in str(m.get("scaffold_id", "")):
                    fallback_ab = Path(m["ab_pdb"])
                    break
        bb03_ab = fallback_ab if (fallback_ab and fallback_ab.exists()) else Path(
            "<DATA_ROOT>/peptide_tag/wave4c_v43/arm1b/pdbs/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03_ab.pdb"
        )

    bb03_slots = scan_triads_union(bb03_ab, prep_dir / "v43_bb03_scan", allowed_tag_res=(4, 11, 13))
    all_designs.extend(
        _build_scaffold_catalytic_designs(
            scaffold_label="v43_bb03_polished",
            ab_pdb=bb03_ab,
            slots=bb03_slots,
            out_dir=triad_root / "v43_bb03_polished",
            multistate_res_range=None,
            max_sites=3,
            max_designs_total=6,
            seed_base=1300,
            seen_sha=seen_sha,
        )
    )

    # 3. Scaffold C: v42_L96_330x__bb03__surfMPNN (from Wave-4B)
    v42_bb03_cif = pick_best_af3_cif(V42_BB03_HOLO_DIR, "seed-101_sample-0")
    v42_bb03_ab = cif_to_ab_pdb(v42_bb03_cif, prep_dir / "v42_bb03_holo_ab.pdb")
    v42_bb03_slots = scan_triads_union(v42_bb03_ab, prep_dir / "v42_bb03_scan", allowed_tag_res=(4, 11, 13))
    all_designs.extend(
        _build_scaffold_catalytic_designs(
            scaffold_label="v42_bb03",
            ab_pdb=v42_bb03_ab,
            slots=v42_bb03_slots,
            out_dir=triad_root / "v42_bb03",
            multistate_res_range=None,
            max_sites=2,
            max_designs_total=4,
            seed_base=1500,
            seen_sha=seen_sha,
        )
    )

    # 4. Additional Track-0 / Track-2 winners up to cap=22
    for idx_w, wrow in enumerate(other_winners, 1):
        rem = 22 - len(all_designs)
        if rem <= 0:
            break
        scaf_lbl = str(wrow["scaffold_id"]).replace("rfd4_v43_H2_Ip_EG_v2_", "").replace("cd_v43_", "")
        w_ab = cif_to_ab_pdb(Path(wrow["best_holo_cif"]), prep_dir / f"{scaf_lbl}_holo_ab.pdb")
        w_slots = scan_triads_union(w_ab, prep_dir / f"{scaf_lbl}_scan", allowed_tag_res=(4, 11, 13))
        all_designs.extend(
            _build_scaffold_catalytic_designs(
                scaffold_label=scaf_lbl,
                ab_pdb=w_ab,
                slots=w_slots,
                out_dir=triad_root / scaf_lbl,
                multistate_res_range=None,
                max_sites=2,
                max_designs_total=min(3, rem),
                seed_base=1700 + idx_w * 100,
                seen_sha=seen_sha,
            )
        )

    all_designs = all_designs[:22]  # PATCH 7: cap Track 1 at <= 22 AF3 Stage-1 candidates
    (out_root / "track1_manifest.json").write_text(json.dumps(all_designs, indent=2) + "\n")
    print(f"[Track 1] Built {len(all_designs)} catalytic designs across scaffolds (cap 22)", flush=True)

    _, design_rows, _ = run_wave5_af3_funnel(
        all_designs,
        out_root=out_root,
        arm_label="track1",
        msa_root=DEFAULT_MSA_CACHE,
        jax_cache_dir=DEFAULT_JAX_CACHE,
        cal_json=DEFAULT_CAL_JSON,
        gpu_device=gpu_device,
        fallback_top_k=4,
        max_stage2=8,
        run_exit_cys=True,
    )

    n_strict_cat = sum(1 for r in design_rows if int(r.get("n_cat_strict", 0)) >= 1)
    n_loop = sum(int(r.get("universal_loop_pass", 0)) for r in design_rows)
    n_full = sum(int(r.get("full_pass", 0)) for r in design_rows)
    n_md = sum(int(r.get("cloud_md_ready", 0)) for r in design_rows)
    (out_root / ".done_wave5_track1").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} "
        f"designs={len(design_rows)} n_cat_strict_designs={n_strict_cat} "
        f"loop_pass={n_loop} full_pass={n_full} cloud_md_ready={n_md} wall_s={round(time.time()-t0, 1)}\n"
    )
    print(
        f"[Track 1 COMPLETE] designs={len(design_rows)} strict_cat={n_strict_cat} "
        f"loop_pass={n_loop} full_pass={n_full} cloud_md_ready={n_md} in {time.time()-t0:.1f}s",
        flush=True,
    )
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--track0-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track0"))
    ap.add_argument("--track2-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track2"))
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/wave5_v50/track1"))
    ap.add_argument("--gpu-device", type=int, default=0)
    args = ap.parse_args()
    return run_track1(args.track0_root, args.track2_root, args.out_root, gpu_device=args.gpu_device)


if __name__ == "__main__":
    raise SystemExit(main())
