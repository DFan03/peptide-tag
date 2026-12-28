#!/usr/bin/env python3
"""Build 8-variant surgical Y66F AF3 manifest (0-MSA, 3-seed) + Y66F WT Stage-3 MD manifest."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import random
import re
from typing import Any, Mapping, Sequence

_PRD_BASE_CIF = Path(
    "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/"
    "w8_L104_48_s5_Y66F/w8_L104_48_s5_Y66F_seed1_holo.cif"
)
_WORK_BASE_CIF = Path(
    "<DATA_ROOT>/peptide_tag/runs/w8_rescue_af3_2026-12-17/af3_preds/"
    "w8_L104_48_s5_Y66F__holo/seed-101_sample-0/w8_L104_48_s5_Y66F__holo_seed-101_sample-0_model.cif"
)
DEFAULT_BASE_CIF = _PRD_BASE_CIF if _PRD_BASE_CIF.exists() else _WORK_BASE_CIF
DEFAULT_AF3_OUT_DIR = Path(
    "<DATA_ROOT>/peptide_tag/runs/y66f_surgical_polish_af3_2026-12-17/inputs"
)
DEFAULT_STAGE3_MANIFEST = Path(
    "<CONTROL_ROOT>/peptide_tag/runs/y66f_stage3_md_manifest.json"
)
DEFAULT_QUEUE_DIR = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue")
DEFAULT_WORK_SYNC_DIR = "<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave7/stage3_md"
DEFAULT_INPUTS_DIR = Path(
    "<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue/inputs/w8_L104_48_s5_Y66F"
)

Y66F_WT_CATCHER = (
    "MTYKITLKIYDENGNLIDEKELSASSLEELLELEFEYLKPYLESMKPGEIFVKVINYDDSEINKKFLELVKEKLPEYLKSLGFELLSEEENKEKGEYTMTYKKL"
)
Y66F_WT_TAG = "MKKITAIDSVIKEA"

AA3TO1 = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}
NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_CANON_RE = re.compile(r"R.[KR]R")

VARIANTS: list[dict[str, Any]] = [
    {"id": "Y66F_tS9T", "c_muts": {}, "t_muts": {9: "T"}, "tag_group": "tS9T", "is_combo": False},
    {"id": "Y66F_tS9A", "c_muts": {}, "t_muts": {9: "A"}, "tag_group": "tS9A", "is_combo": False},
    {"id": "Y66F_cN13Q", "c_muts": {13: "Q"}, "t_muts": {}, "tag_group": "WT", "is_combo": False},
    {"id": "Y66F_cN13S", "c_muts": {13: "S"}, "t_muts": {}, "tag_group": "WT", "is_combo": False},
    {
        "id": "Y66F_tox5",
        "c_muts": {46: "R", 76: "Q", 79: "R", 92: "R", 93: "Q"},
        "t_muts": {},
        "tag_group": "WT",
        "is_combo": False,
    },
    {
        "id": "Y66F_cN13Q_tS9T",
        "c_muts": {13: "Q"},
        "t_muts": {9: "T"},
        "tag_group": "tS9T",
        "is_combo": True,
    },
    {
        "id": "Y66F_tox5_cN13Q_tS9T",
        "c_muts": {13: "Q", 46: "R", 76: "Q", 79: "R", 92: "R", 93: "Q"},
        "t_muts": {9: "T"},
        "tag_group": "tS9T",
        "is_combo": True,
    },
    {
        "id": "Y66F_tox5_cN13Q_tS9A",
        "c_muts": {13: "Q", 46: "R", 76: "Q", 79: "R", 92: "R", 93: "Q"},
        "t_muts": {9: "A"},
        "tag_group": "tS9A",
        "is_combo": True,
    },
]


def parse_cif_chain_sequences(cif_path: Path) -> dict[str, str]:
    """Extract 1-letter sequences for chains A and B from an mmCIF ATOM table."""
    res: dict[tuple[str, int], str] = {}
    for line in cif_path.read_text(encoding="utf-8").splitlines():
        if line.startswith("ATOM "):
            parts = line.split()
            if len(parts) < 9:
                continue
            ch, seq_id, rname = parts[6], int(parts[8]), parts[5]
            if rname not in AA3TO1:
                raise ValueError(f"Unsupported residue {rname} at {ch}:{seq_id} in {cif_path}")
            res[(ch, seq_id)] = AA3TO1[rname]
    out: dict[str, str] = {}
    for ch in ("A", "B"):
        items = sorted((pos, aa) for (c, pos), aa in res.items() if c == ch)
        if not items:
            raise ValueError(f"Missing chain {ch} in {cif_path}")
        out[ch] = "".join(aa for _, aa in items)
    return out


def verify_base_cif_anchor(cif_path: Path) -> tuple[str, str]:
    """Verify exact sequence & catalytic/polish residue indices on the base Y66F CIF."""
    seqs = parse_cif_chain_sequences(cif_path)
    cseq, tseq = seqs["A"], seqs["B"]
    assert cseq == Y66F_WT_CATCHER, f"Catcher sequence mismatch in {cif_path}"
    assert tseq == Y66F_WT_TAG, f"Tag sequence mismatch in {cif_path}"
    expected_c = {13: "N", 34: "E", 46: "K", 53: "K", 66: "F", 76: "E", 79: "K", 92: "K", 93: "E"}
    for idx, aa in expected_c.items():
        assert cseq[idx - 1] == aa, f"Catcher A:{idx} expected {aa}, got {cseq[idx - 1]}"
    assert tseq[7] == "D" and tseq[8] == "S", f"Tag B:8/9 expected D/S, got {tseq[7:9]}"
    return cseq, tseq


def apply_mutations(seq: str, muts: dict[int, str]) -> str:
    chars = list(seq)
    for pos_1idx, aa in muts.items():
        chars[pos_1idx - 1] = aa
    return "".join(chars)


def check_polish_hygiene(cseq: str, tseq: str, *, label: str, is_combo: bool, check_toxsyn: bool) -> None:
    """Enforce 0-Cys, 0 N-glycan, 0 Furin, 0 DG, 0 Tag NG, and combo/ToxSyn invariants."""
    for name, seq in ((f"{label}:A", cseq), (f"{label}:B", tseq)):
        assert seq.count("C") == 0, f"{name}: 0-Cys violated"
        assert not NGLYC_RE.search(seq), f"{name}: N-X-[ST] sequon found"
        assert not FURIN_CANON_RE.search(seq), f"{name}: canonical furin motif found"
        assert "DG" not in seq, f"{name}: DG isomerization motif found"
    assert "NG" not in tseq, f"{label}:B: NG motif found on Tag"
    if is_combo:
        assert "NG" not in cseq, f"{label}:A: NG motif still present on combo"
        assert "DS" not in tseq, f"{label}:B: DS motif still present on combo"
    if check_toxsyn:
        ke_frac = (cseq.count("K") + cseq.count("E")) / len(cseq)
        r_frac = cseq.count("R") / len(cseq)
        assert ke_frac < 0.30, f"{label}: K+E={ke_frac:.3f} >= 0.30"
        assert r_frac >= 0.02, f"{label}: R={r_frac:.3f} < 0.02"


def make_same_comp_scramble(
    tag_seq: str,
    cat_pos_1idx: int = 8,
    seed: int = 42,
    exclude: Sequence[str] = (),
) -> str:
    rng = random.Random(seed)
    chars = list(tag_seq)
    orig_cat = chars[cat_pos_1idx - 1]
    excluded = set(exclude)
    for _ in range(2000):
        cand_chars = chars[:]
        rng.shuffle(cand_chars)
        cand = "".join(cand_chars)
        pos_id = sum(a == b for a, b in zip(cand, tag_seq))
        if (
            cand != tag_seq
            and cand not in excluded
            and cand[cat_pos_1idx - 1] != orig_cat
            and pos_id <= 3
            and not NGLYC_RE.search(cand)
            and not FURIN_CANON_RE.search(cand)
            and "NG" not in cand
            and "DG" not in cand
        ):
            return cand
    raise RuntimeError(f"Could not generate clean distinct low-id scramble for {tag_seq}")


def write_af3_json(
    out_path: Path,
    job_id: str,
    chains: Sequence[tuple[str, str]],
    seeds: Sequence[int] = (101, 202, 303),
) -> None:
    payload = {
        "name": job_id,
        "dialect": "alphafold3",
        "version": 2,
        "modelSeeds": list(seeds),
        "sequences": [
            {
                "protein": {
                    "id": ch_id,
                    "sequence": seq,
                    "unpairedMsa": "",
                    "pairedMsa": "",
                    "templates": [],
                }
            }
            for ch_id, seq in chains
        ],
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload) + "\n", encoding="utf-8")


def build_y66f_af3_manifest(
    *,
    out_dir: Path = DEFAULT_AF3_OUT_DIR,
    base_cif: Path = DEFAULT_BASE_CIF,
    seeds: Sequence[int] = (101, 202, 303),
) -> dict[str, Any]:
    """Generate 0-MSA 3-seed AF3 JSONs for all 8 surgical variants + 3 scr_v2 decoys per unique Tag."""
    c_wt, t_wt = verify_base_cif_anchor(base_cif)
    out_dir.mkdir(parents=True, exist_ok=True)

    jobs: list[dict[str, Any]] = []
    unique_tags: dict[str, str] = {"WT": t_wt}
    for v in VARIANTS:
        unique_tags[v["tag_group"]] = apply_mutations(t_wt, v["t_muts"])

    scr_by_tag: dict[str, list[str]] = {}
    for tgroup, tseq in unique_tags.items():
        scrs: list[str] = []
        for k in range(1, 4):
            scr = make_same_comp_scramble(tseq, cat_pos_1idx=8, seed=42 + k, exclude=scrs)
            scrs.append(scr)
        scr_by_tag[tgroup] = scrs

    for v in VARIANTS:
        vid = v["id"]
        cseq = apply_mutations(c_wt, v["c_muts"])
        tseq = apply_mutations(t_wt, v["t_muts"])
        check_polish_hygiene(
            cseq,
            tseq,
            label=vid,
            is_combo=bool(v["is_combo"]),
            check_toxsyn=("tox5" in vid),
        )

        for kind, chains in (
            ("holo", [("A", cseq), ("B", tseq)]),
            ("apo1x", [("A", cseq)]),
            ("apo2x", [("A", cseq), ("B", cseq)]),
        ):
            jid = f"{vid}_{kind}"
            jp = out_dir / f"{jid}.json"
            write_af3_json(jp, jid, chains, seeds=seeds)
            jobs.append({"job_id": jid, "variant": vid, "kind": kind, "json_path": str(jp)})

        for k, scr in enumerate(scr_by_tag[v["tag_group"]], 1):
            jid = f"{vid}_scr_v2_{k}"
            jp = out_dir / f"{jid}.json"
            write_af3_json(jp, jid, [("A", cseq), ("B", scr)], seeds=seeds)
            jobs.append(
                {
                    "job_id": jid,
                    "variant": vid,
                    "kind": f"scr_v2_{k}",
                    "tag_group": v["tag_group"],
                    "scr_seq": scr,
                    "json_path": str(jp),
                }
            )

    manifest = {
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "base_cif": str(base_cif),
        "seeds": list(seeds),
        "n_variants": len(VARIANTS),
        "n_unique_tags": len(unique_tags),
        "n_jobs": len(jobs),
        "jobs": jobs,
    }
    (out_dir.parent / "y66f_surgical_polish_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def build_y66f_stage3_md_jobs(
    *,
    queue_dir: Path = DEFAULT_QUEUE_DIR,
    inputs_dir: Path = DEFAULT_INPUTS_DIR,
    work_sync_dir: str = DEFAULT_WORK_SYNC_DIR,
    priority_score: int = 310,
    lean_md: bool = True,
    finalist_holo_ns: float = 20.0,
) -> list[dict[str, Any]]:
    """Build Stage-3 Finalist Lock MD jobs for w8_L104_48_s5_Y66F (Lean default: 1x20ns b1_holo_neut + 1x50ns apo pH7.4)."""
    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    jobs: list[dict[str, Any]] = []

    if lean_md:
        cif_p = inputs_dir / "w8_L104_48_s5_Y66F_seed1_holo.cif"
        if not cif_p.exists():
            raise FileNotFoundError(f"Missing holo input CIF: {cif_p}")
        sys_name = "b1_holo_neut_w8_L104_48_s5_Y66F"
        run_tag = f"{sys_name}_rep1"
        jid = f"colab_s3_{run_tag}"
        jobs.append({
            "job_id": jid,
            "job_type": "stage2_3_md",
            "priority": "normal",
            "priority_score": int(priority_score),
            "output_dir": str(queue_dir / "stage" / f"{jid}_out"),
            "gpu_waterfall": ["G4", "A100", "L4"],
            "sys_name": sys_name,
            "input_cif": str(cif_p),
            "spec_override": {
                "mode": "b1_holo_neut",
                "chemistry": "Lys-Asp",
                "variant": "HOLO_NEUT_ASP_4H",
                "default_ns": float(finalist_holo_ns),
                "default_temp_K": 310.0,
                "lys": ["A", "53"],
                "asx": ["B", "8"],
                "glu": ["A", "34"],
                "glu_var": "GLH",
            },
            "replicate": 1,
            "temp_k": 310.0,
            "duration_ns": float(finalist_holo_ns),
            "dt_fs": 2.0,
            "eq_dt_fs": 1.0,
            "hmr_amu": None,
            "box_shape": "dodecahedron",
            "eq_preset": "standard",
            "direct_step": True,
            "ho_sigma_nm": 0.04,
            "attempts": 0,
            "max_retries": 3,
            "infra_attempts": 0,
            "max_infra_attempts": 10,
            "status": "pending",
            "created_utc": now_utc,
            "history": [],
            "work_sync_dir": work_sync_dir,
            "work_sync_host": "work",
            "claim_ssh_host": "work",
            "claim_dir": work_sync_dir,
            "claim_run_tag": run_tag,
        })
    else:
        for rep in (1, 2, 3):
            cif_p = inputs_dir / f"w8_L104_48_s5_Y66F_seed{rep}_holo.cif"
            if not cif_p.exists():
                raise FileNotFoundError(f"Missing TI input CIF: {cif_p}")
            sys_name = "w8_L104_48_s5_Y66F__ti_20ns"
            run_tag = f"{sys_name}_rep{rep}"
            jid = f"colab_s3_{run_tag}"
            jobs.append({
                "job_id": jid,
                "job_type": "stage2_3_md",
                "priority": "normal",
                "priority_score": int(priority_score),
                "output_dir": str(queue_dir / "stage" / f"{jid}_out"),
                "gpu_waterfall": ["G4", "A100", "L4"],
                "sys_name": sys_name,
                "input_cif": str(cif_p),
                "spec_override": {
                    "mode": "b2_ti",
                    "chemistry": "Lys-Asp",
                    "variant": "TI_ASP_4H",
                    "default_ns": 20.0,
                    "default_temp_K": 300.0,
                    "lys": ["A", "53"],
                    "asx": ["B", "8"],
                    "glu": ["A", "34"],
                    "oxyanion_donor": None,
                    "glu_var": "GLH",
                    "max_t0_d_nz_cg_A": 4.5,
                },
                "replicate": rep,
                "temp_k": 300.0,
                "duration_ns": 20.0,
                "dt_fs": 1.0,
                "eq_dt_fs": 1.0,
                "hmr_amu": None,
                "box_shape": "dodecahedron",
                "eq_preset": "standard",
                "direct_step": True,
                "ho_sigma_nm": 0.04,
                "attempts": 0,
                "max_retries": 3,
                "infra_attempts": 0,
                "max_infra_attempts": 10,
                "status": "pending",
                "created_utc": now_utc,
                "history": [],
                "work_sync_dir": work_sync_dir,
                "work_sync_host": "work",
                "claim_ssh_host": "work",
                "claim_dir": work_sync_dir,
                "claim_run_tag": run_tag,
            })

    apo_cif = inputs_dir / "w8_L104_48_s5_Y66F_apo1x.cif"
    if not apo_cif.exists():
        raise FileNotFoundError(f"Missing apo input CIF: {apo_cif}")
    apo_tag = "w8_L104_48_s5_Y66F_apo_pH74_310K"
    apo_jid = f"colab_s3_{apo_tag}"
    jobs.append({
        "job_id": apo_jid,
        "job_type": "stage2_3_md",
        "priority": "normal",
        "priority_score": int(priority_score),
        "output_dir": str(queue_dir / "stage" / f"{apo_jid}_out"),
        "gpu_waterfall": ["G4", "A100", "L4"],
        "sys_name": "w8_L104_48_s5_Y66F_apo_pH74",
        "input_cif": str(apo_cif),
        "spec_override": {
            "mode": "b1_apo",
            "chemistry": "apo",
            "variant": "APO",
            "default_ns": 50.0,
            "default_temp_K": 310.0,
            "lys": ["A", "53"],
            "asx": None,
            "glu": ["A", "34"],
            "glu_var": None,
            "ph": 7.4,
            "apo_variants": None,
        },
        "replicate": 1,
        "temp_k": 310.0,
        "duration_ns": 50.0,
        "dt_fs": 2.0,
        "eq_dt_fs": 1.0,
        "hmr_amu": 0.0,
        "box_shape": "dodecahedron",
        "eq_preset": "standard",
        "direct_step": True,
        "ho_sigma_nm": 0.04,
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": now_utc,
        "history": [],
        "work_sync_dir": work_sync_dir,
        "work_sync_host": "work",
        "claim_ssh_host": "work",
        "claim_dir": work_sync_dir,
        "claim_run_tag": apo_tag,
    })
    return jobs


def atomic_write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def enqueue_stage3_jobs(jobs: Sequence[dict[str, Any]], queue_dir: Path = DEFAULT_QUEUE_DIR) -> int:
    pend_dir = queue_dir / "pending"
    pend_dir.mkdir(parents=True, exist_ok=True)
    written = 0
    for j in jobs:
        jid = j["job_id"]
        if any((queue_dir / st / f"{jid}.json").exists() for st in ("pending", "running", "done")):
            continue
        atomic_write_json(pend_dir / f"{jid}.json", j)
        written += 1
    return written


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build-af3", action="store_true")
    ap.add_argument("--build-stage3", action="store_true")
    ap.add_argument("--af3-out-dir", type=Path, default=DEFAULT_AF3_OUT_DIR)
    ap.add_argument("--base-cif", type=Path, default=DEFAULT_BASE_CIF)
    ap.add_argument("--stage3-manifest-out", type=Path, default=DEFAULT_STAGE3_MANIFEST)
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    ap.add_argument("--inputs-dir", type=Path, default=DEFAULT_INPUTS_DIR)
    ap.add_argument("--enqueue", action="store_true")
    ap.add_argument("--legacy-3x20ns-ti", action="store_true", help="Legacy opt-in to 3x20ns covalent TI instead of Lean Finalist Lock.")
    ap.add_argument("--finalist-holo-ns", type=float, default=20.0)
    args = ap.parse_args()

    if args.build_af3:
        m = build_y66f_af3_manifest(out_dir=args.af3_out_dir, base_cif=args.base_cif)
        print(f"AF3 manifest: {m['n_jobs']} jobs ({m['n_variants']} variants, {m['n_unique_tags']} tags) -> {args.af3_out_dir}")

    if args.build_stage3 or args.enqueue or not args.build_af3:
        jobs = build_y66f_stage3_md_jobs(
            queue_dir=args.queue_dir,
            inputs_dir=args.inputs_dir,
            lean_md=not args.legacy_3x20ns_ti,
            finalist_holo_ns=args.finalist_holo_ns,
        )
        atomic_write_json(args.stage3_manifest_out, jobs)
        print(f"Stage-3 manifest: {len(jobs)} jobs -> {args.stage3_manifest_out}")

        if args.enqueue:
            n = enqueue_stage3_jobs(jobs, queue_dir=args.queue_dir)
            print(f"Enqueued {n} new Stage-3 jobs into {args.queue_dir / 'pending'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
