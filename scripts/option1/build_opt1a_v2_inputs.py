#!/usr/bin/env python3
"""
Option 1A-v2 Input Builder, Neon Dry-Test & AF3/Chai-1 Runner (`az13..az20` surgical `res3` variants).

Reuses shared PDB mutation, AF3 JSON assembly, Chai-1 runner, and Tier-2 host+D37C job builders
from `build_opt1a_antizip_inputs.py`.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_opt1a_antizip_inputs import (  # noqa: E402
    DEFAULT_OUT_ROOT as PARTA_OUT_ROOT,
    PARENT_AB_PDBS,
    PARENT_RES3_SEQ,
    TAG_T2_SEQ,
    _ensure_af3_deps,
    _panel_to_af3_jobs,
    _write_mutated_ab_pdb,
    build_tier1_chai1_jobs,
    build_tier2_af3_jobs,
    run_chai1_tier1,
    verify_variant_invariants,
)

DEFAULT_V2_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/option1/partA_v2")

# Exact 8 surgical res3 Option 1A-v2 variants from postmortem_opt1a_antizip_2026-12-14.md Section 4
OPT1A_V2_VARIANTS: List[Dict[str, Any]] = [
    {
        "design_id": "az13_res3_combE_I76_K79",
        "parent": "res3",
        "group": "V2_G1",
        "muts": {53: "E", 55: "E", 76: "I", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az14_res3_combE_I76_noK79",
        "parent": "res3",
        "group": "V2_G1",
        "muts": {53: "E", 55: "E", 76: "I", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKQGNEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az15_res3_combE_I76_N81D_noK79",
        "parent": "res3",
        "group": "V2_G2",
        "muts": {53: "E", 55: "E", 76: "I", 81: "D", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKQGDEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az16_res3_combE_I76_K77_Q78_K79",
        "parent": "res3",
        "group": "V2_G3",
        "muts": {53: "E", 55: "E", 76: "I", 77: "K", 78: "Q", 79: "K", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGNEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az17_res3_combE_I76_K77_Q78_K79_N81D",
        "parent": "res3",
        "group": "V2_G3",
        "muts": {53: "E", 55: "E", 76: "I", 77: "K", 78: "Q", 79: "K", 81: "D", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGDEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az18_res3_combE_I76_K77_E78_N81D",
        "parent": "res3",
        "group": "V2_G4",
        "muts": {53: "E", 55: "E", 76: "I", 77: "K", 78: "E", 81: "D", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az19_res3_combE_V76_K77_Q78_K79_N81D",
        "parent": "res3",
        "group": "V2_G3",
        "muts": {53: "E", 55: "E", 76: "V", 77: "K", 78: "Q", 79: "K", 81: "D", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEVKQKGDEVEAEESKEQFIEKIKKFVEILKES",
    },
    {
        "design_id": "az20_res3_qbal_I76_K77_Q78_K79_N81D",
        "parent": "res3",
        "group": "V2_G5",
        "muts": {6: "K", 15: "Q", 19: "Q", 22: "K", 53: "E", 55: "E", 76: "I", 77: "K", 78: "Q", 79: "K", 81: "D", 82: "E", 84: "E"},
        "catcher_seq": "DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKQKGDEVEAEESKEQFIEKIKKFVEILKES",
    },
]


def verify_v2_variant_invariants(v: Dict[str, Any]) -> None:
    """Verify general anti-zip invariants plus Option 1A-v2 res3/M70/E86 invariants."""
    assert v["parent"] == "res3", f"{v['design_id']}: expected res3 parent"
    verify_variant_invariants(v)
    seq = v["catcher_seq"]
    assert seq[69] == "M", f"{v['design_id']}: M70 mutated to {seq[69]}"
    assert seq[85] == "E", f"{v['design_id']}: E86 mutated to {seq[85]}"


def build_v2_panel_and_inputs(out_root: Path) -> List[Dict[str, Any]]:
    """Build mutated _ab.pdb, _meta.json, and opt1a_manifest.json for az13..az20."""
    from build_opt1a_antizip_inputs import H2_TEMPLATE_META, compute_charge_and_pi, parse_design_pdb

    inputs_dir = out_root / "inputs"
    inputs_dir.mkdir(parents=True, exist_ok=True)
    panel: List[Dict[str, Any]] = []
    for idx, v in enumerate(OPT1A_V2_VARIANTS, 1):
        verify_v2_variant_invariants(v)
        did = v["design_id"]
        c_seq = v["catcher_seq"]
        q74, pI = compute_charge_and_pi(c_seq)

        vdir = inputs_dir / did
        vdir.mkdir(parents=True, exist_ok=True)
        ab_pdb = vdir / f"{did}_ab.pdb"
        meta_json = vdir / f"{did}_meta.json"

        par_pdb = PARENT_AB_PDBS["res3"]
        if par_pdb.exists():
            _write_mutated_ab_pdb(par_pdb, ab_pdb, v["muts"], c_seq)
            parsed = parse_design_pdb(ab_pdb)
            design_ca = parsed["catcher_ca"]
        else:
            import numpy as np
            design_ca = np.zeros((0, 3), dtype=float)

        meta_obj = {
            "design_id": did,
            "parent": "res3",
            "group": v["group"],
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "tag_seq": TAG_T2_SEQ,
            "muts": {str(k): val for k, val in v["muts"].items()},
        }
        meta_json.write_text(json.dumps(meta_obj, indent=2) + "\n")

        panel.append({
            "design_idx": idx,
            "design_id": did,
            "parent": "res3",
            "group": v["group"],
            "arm": "opt1a_v2",
            "branch": v["group"],
            "generator": "rational_antizip_v2",
            "subtrack": "res3",
            "scaffold_id": "bb08_s1_res3",
            "chemistry": "MC_4H_std",
            "triad_catcher_res": [95, 87],
            "cat_tag_res": 13,
            "L_c": len(c_seq),
            "catcher_seq": c_seq,
            "tag_seq": TAG_T2_SEQ,
            "pI": round(pI, 2),
            "q74": round(q74, 2),
            "muts": {str(k): val for k, val in v["muts"].items()},
            "ab_pdb": str(ab_pdb),
            "meta_json": str(meta_json),
            "tag_template_meta": H2_TEMPLATE_META,
            "design_ca_ready": bool(len(design_ca) == 106),
        })

    (out_root / "opt1a_manifest.json").write_text(json.dumps(panel, indent=2) + "\n")
    return panel


def stage_v2_tier1_build(out_root: Path, seeds: Sequence[int]) -> Dict[str, Any]:
    """Assemble 24 AF3 JSONs (3-seed apo1x/holo/apo2x) and 16 Chai-1 FASTAs for az13..az20."""
    from build_opt1a_antizip_inputs import assemble_pilot40_jsons

    panel = build_v2_panel_and_inputs(out_root)
    af3_root = out_root / "tier1_af3"
    af3_root.mkdir(parents=True, exist_ok=True)
    jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
    assert len(jobs) == 24, f"Expected 24 Option 1A-v2 Tier-1 AF3 jobs, got {len(jobs)}"
    assembled_dir = af3_root / "assembled_jsons"
    json_paths = assemble_pilot40_jsons(jobs, {}, assembled_dir, seeds=list(seeds))

    chai_root = out_root / "tier1_chai1"
    chai_root.mkdir(parents=True, exist_ok=True)
    chai_jobs = build_tier1_chai1_jobs(panel)
    assert len(chai_jobs) == 16, f"Expected 16 Option 1A-v2 Tier-1 Chai-1 jobs, got {len(chai_jobs)}"
    fasta_dir = chai_root / "fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)
    for cj in chai_jobs:
        lines = []
        for ch_id, seq in cj["chains"]:
            lines.append(f">protein|name={cj['job_id']}_chain{ch_id}")
            lines.append(seq)
        (fasta_dir / f"{cj['job_id']}.fasta").write_text("\n".join(lines) + "\n")
    (chai_root / "tier1_chai1_jobs.json").write_text(json.dumps(chai_jobs, indent=2) + "\n")

    (out_root / ".done_opt1a_build").write_text(
        f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} af3_jobs={len(json_paths)} chai_jobs={len(chai_jobs)}\n"
    )
    return {"panel": panel, "af3_jsons": json_paths, "chai_jobs": chai_jobs}


def run_v2_dry_test_1(out_root: Path) -> Dict[str, Any]:
    """Neon CPU Sequence & Constraint Integrity Test on all 8 az13..az20 variants (24 AF3 JSONs + 16 Chai-1 FASTAs)."""
    res = stage_v2_tier1_build(out_root, seeds=[101, 202, 303])
    expected_seqs = {v["design_id"]: v["catcher_seq"] for v in OPT1A_V2_VARIANTS}
    assembled_dir = out_root / "tier1_af3" / "assembled_jsons"
    checked_jsons = 0
    checked_designs: List[Dict[str, Any]] = []

    for jp in sorted(assembled_dir.glob("*.json")):
        payload = json.loads(jp.read_text())
        seqs = payload["sequences"]
        seq_a = seqs[0]["protein"]["sequence"]
        did = jp.stem.rsplit("__", 1)[0]
        assert did in expected_seqs, f"Unexpected JSON design_id {did}"
        assert seq_a == expected_seqs[did], f"{jp.name}: sequence mismatch vs verified spec"
        assert len(seq_a) == 106, f"{jp.name}: len(A)={len(seq_a)}"
        assert "C" not in seq_a, f"{jp.name}: Cys found"
        assert "P" not in seq_a[81:87], f"{jp.name}: Pro in C_beta4"
        assert not re.search(r"N[^P][ST]", seq_a), f"{jp.name}: N-glycan sequon"
        assert "KKK" not in seq_a and "EEE" not in seq_a, f"{jp.name}: KKK/EEE run"
        for pos1, aa in ((37, "D"), (66, "Y"), (70, "M"), (85, "A"), (86, "E"), (87, "E"), (91, "Q"), (95, "K")):
            assert seq_a[pos1 - 1] == aa, f"{jp.name}: pos {pos1} expected {aa}, got {seq_a[pos1 - 1]}"
        for entry in seqs:
            pr = entry["protein"]
            assert pr["templates"] == [], f"{jp.name}: templates non-empty"
            assert pr["pairedMsa"] == "", f"{jp.name}: pairedMsa non-empty"
            assert pr["unpairedMsa"] == "", f"{jp.name}: unpairedMsa non-empty"
        if jp.name.endswith("__holo.json"):
            seq_b = seqs[1]["protein"]["sequence"]
            assert len(seq_b) == 16 and seq_b == TAG_T2_SEQ, f"{jp.name}: bad Tag {seq_b}"
            checked_designs.append({
                "design_id": did,
                "len_A": len(seq_a),
                "len_B": len(seq_b),
                "D37_Y66_M70_A85_E86_E87_Q91_K95": "".join(seq_a[p - 1] for p in (37, 66, 70, 85, 86, 87, 91, 95)),
                "motif_75_88": seq_a[74:88],
                "cys_count": seq_a.count("C"),
                "nglyc_count": len(re.findall(r"N[^P][ST]", seq_a)),
                "pro_cb4_count": seq_a[81:87].count("P"),
            })
        checked_jsons += 1

    assert checked_jsons == 24 and len(checked_designs) == 8, f"Expected 24 JSONs / 8 designs, got {checked_jsons}/{len(checked_designs)}"
    rep = {
        "dry_test": "PartA_v2_DryTest_Sequence_Constraint_Integrity",
        "status": "PASS",
        "n_variants": len(checked_designs),
        "n_assembled_jsons": checked_jsons,
        "n_chai1_fastas": len(res["chai_jobs"]),
        "tag_T2": TAG_T2_SEQ,
        "templates_empty_all": True,
        "pairedMsa_empty_all": True,
        "unpairedMsa_empty_all": True,
        "variants_verified": checked_designs,
    }
    (out_root / "dry_test_v2_a1.json").write_text(json.dumps(rep, indent=2) + "\n")
    return rep


def prepare_az01_tier2_winner(parta_root: Path) -> Path:
    """Create az01_tier2_winner.json inside partA_antizip from opt1a_manifest.json."""
    manifest = json.loads((parta_root / "opt1a_manifest.json").read_text())
    az01 = [r for r in manifest if r["design_id"] == "az01_res3_combE_K79"]
    assert len(az01) == 1, "az01_res3_combE_K79 missing from opt1a_manifest.json"
    out_p = parta_root / "az01_tier2_winner.json"
    out_p.write_text(json.dumps(az01, indent=2) + "\n")
    return out_p


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-root", type=Path, default=DEFAULT_V2_OUT_ROOT)
    ap.add_argument("--parta-root", type=Path, default=PARTA_OUT_ROOT)
    ap.add_argument(
        "--stage",
        choices=["az01_tier2_prep", "tier1_build", "tier1_af3", "tier1_chai1", "tier2_build", "tier2_af3"],
        default="tier1_build",
    )
    ap.add_argument("--seeds", type=int, nargs="+", default=[101, 202, 303])
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--device", type=str, default="cuda:0")
    ap.add_argument("--max-tier2", type=int, default=4)
    ap.add_argument("--winners-json", type=Path, default=None)
    ap.add_argument("--only-job", type=str, default=None)
    ap.add_argument("--dry-test", action="store_true")
    args = ap.parse_args()

    if args.stage == "az01_tier2_prep":
        out_p = prepare_az01_tier2_winner(args.parta_root)
        print(f"[az01 Tier-2 Prep] Wrote {out_p}", flush=True)
        return 0

    args.out_root.mkdir(parents=True, exist_ok=True)
    if args.stage == "tier1_chai1" and not args.dry_test:
        return run_chai1_tier1(
            args.out_root, device=args.device, num_samples=args.num_samples, seed=args.seeds[0], only_job=args.only_job
        )

    _ensure_af3_deps()
    from build_opt1a_antizip_inputs import (  # noqa: E402
        DEFAULT_JAX_CACHE,
        DEFAULT_MSA_CACHE,
        WAVE5C_MSA_CACHE,
        assemble_pilot40_jsons,
        prepare_wt_host_msas_v5c,
        run_pending_inference,
    )

    if args.dry_test:
        rep = run_v2_dry_test_1(args.out_root)
        print(json.dumps(rep, indent=2), flush=True)
        return 0

    if args.stage == "tier1_build":
        res = stage_v2_tier1_build(args.out_root, seeds=args.seeds)
        print(f"[Opt1A-v2 Build] Built {len(res['af3_jsons'])} AF3 JSONs + {len(res['chai_jobs'])} Chai-1 jobs", flush=True)
        return 0

    if args.stage == "tier1_af3":
        panel = json.loads((args.out_root / "opt1a_manifest.json").read_text())
        jobs = _panel_to_af3_jobs(panel, modes=("apo1x", "holo", "apo2x"))
        if args.only_job:
            jobs = [j for j in jobs if j["job_id"] == args.only_job]
        af3_root = args.out_root / "tier1_af3"
        run_pending_inference(
            jobs,
            assembled_dir=af3_root / "assembled_jsons",
            pending_dir=af3_root / "pending_jsons",
            pred_dir=af3_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=list(args.seeds),
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        if not args.only_job:
            (args.out_root / ".done_opt1a_tier1_af3").write_text(
                f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
            )
        return 0

    if args.stage == "tier2_build":
        win_p = args.winners_json or (args.out_root / "tier1_winners.json")
        winners = json.loads(win_p.read_text())[: args.max_tier2]
        t2_root = args.out_root / "tier2_af3"
        t2_root.mkdir(parents=True, exist_ok=True)
        if not winners:
            (t2_root / "tier2_jobs_meta.json").write_text("[]\n")
            (args.out_root / ".done_opt1a_tier2_build").write_text("DONE empty winners=0\n")
            print("[Opt1A-v2 Tier2 Build] 0 Tier-1 winners -> skipping Tier 2.", flush=True)
            return 0

        jobs = build_tier2_af3_jobs(winners)
        wt_msas = prepare_wt_host_msas_v5c(
            jobs, msa_roots=[DEFAULT_MSA_CACHE, WAVE5C_MSA_CACHE], write_cache_dir=WAVE5C_MSA_CACHE, jackhmmer_cpus=8
        )
        assemble_pilot40_jsons(jobs, wt_msas, t2_root / "assembled_jsons", seeds=[101])
        meta_jobs = [{k: v for k, v in j.items() if k != "design_ca"} for j in jobs]
        (t2_root / "tier2_jobs_meta.json").write_text(json.dumps(meta_jobs, indent=2) + "\n")
        (args.out_root / ".done_opt1a_tier2_build").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} winners={len(winners)} jobs={len(jobs)}\n"
        )
        print(f"[Opt1A-v2 Tier2 Build] Built {len(jobs)} AF3 jobs for {len(winners)} winners", flush=True)
        return 0

    if args.stage == "tier2_af3":
        t2_root = args.out_root / "tier2_af3"
        jobs = json.loads((t2_root / "tier2_jobs_meta.json").read_text())
        if not jobs:
            (args.out_root / ".done_opt1a_tier2_af3").write_text("DONE empty jobs=0\n")
            return 0
        run_pending_inference(
            jobs,
            assembled_dir=t2_root / "assembled_jsons",
            pending_dir=t2_root / "pending_jsons",
            pred_dir=t2_root / "preds",
            jax_cache_dir=Path(DEFAULT_JAX_CACHE),
            seeds=[101],
            num_samples=args.num_samples,
            gpu_device=args.gpu_device,
            skip_existing=True,
        )
        (args.out_root / ".done_opt1a_tier2_af3").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} jobs={len(jobs)}\n"
        )
        return 0

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
