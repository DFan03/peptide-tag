#!/usr/bin/env python3
"""Wave-10 Burial-Targeted RFD4 Motif-Scaffolding Pipeline (Multi-GPU cloud2 / work).

- Dry test (2 min): 3 arms (arm0_uncond, arm1_ras, arm2_ras_hphob) x 2 modes (linear14 L=102, hp16 L=102),
  n_rep=16, bsz=8 (or 16 VRAM check), C_CATH=OFF, C_HOT=OFF, prevalidate_inputs=true, compile_lengths=null.
- Auto-selects best burial arm per mode (highest n_buried_sanity, tie-break n_sanity, prefer arm1_ras > arm0_uncond).
  Hard guard: if all 3 hp16 arms get 0/16 buried-sanity, reallocate hp16 GPUs to linear14.
- Production Batch 1 (2,500 bbs = 500/GPU across 5 GPUs; --batch-factor 2 for 5,000 bbs).
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from typing import Any

import gemmi
import numpy as np

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from filter_wave10_buried import evaluate_cif_geometry_and_burial  # noqa: E402

SRC_LINEAR_CIF = Path("<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_holo_spy003/af3_holo_spy003_model.cif")
SRC_HP16_CIF = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint1/inputs/res3_D41S_K43E_0cys/res3_D41S_K43E_0cys_holo.cif")
DEFAULT_W10_DIR = Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b_wave10")

ARMS = ("arm0_uncond", "arm1_ras", "arm2_ras_hphob")

PROD_GPU_PLANS = {
    0: ("linear14", [92, 94, 96, 98], 10101),
    1: ("linear14", [100, 102, 104, 106], 10201),
    2: ("linear14", [98, 102, 106, 108], 10301),
    3: ("hp16", [96, 100, 104, 108], 10401),
    4: ("hp16", [98, 102, 106, 108], 10501),
}

HP16_FALLBACK_LENGTHS = {
    3: [94, 98, 102, 106],
    4: [96, 100, 104, 108],
}


def detect_rfd4_bin() -> str | None:
    for cand in (
        shutil.which("rfd4-generate"),
        "/data/miniforge3/envs/rfd4/bin/rfd4-generate",
        "<DATA_ROOT>/miniforge3/envs/rfd4/bin/rfd4-generate",
    ):
        if cand and Path(cand).exists():
            return str(cand)
    return None


def _to_yaml(obj: Any, indent: int = 0) -> str:
    pad = "  " * indent
    if isinstance(obj, dict):
        lines = []
        for k, v in obj.items():
            if isinstance(v, (dict, list)):
                lines.append(f"{pad}{k}:")
                lines.append(_to_yaml(v, indent + 1))
            elif isinstance(v, bool):
                lines.append(f"{pad}{k}: {'true' if v else 'false'}")
            else:
                lines.append(f"{pad}{k}: {v}")
        return "\n".join(lines)
    if isinstance(obj, list):
        return "\n".join(f"{pad}- {x}" for x in obj)
    return f"{pad}{obj}"


def _strip_h(res: gemmi.Residue) -> None:
    for aname in [a.name for a in res if a.element.name == "H" or a.name.startswith("H")]:
        res.remove_atom(aname, " ", gemmi.Element("H"))


def _strip_to_ala(res: gemmi.Residue) -> None:
    res.name = "ALA"
    keep = {"N", "CA", "C", "O", "CB"}
    for aname in [a.name for a in res if a.name not in keep]:
        res.remove_atom(aname, " ", gemmi.Element("X"))
    if "CB" not in res:
        n = np.array(res["N"][0].pos.tolist())
        ca = np.array(res["CA"][0].pos.tolist())
        c = np.array(res["C"][0].pos.tolist())
        u_bn = (n - ca) / np.linalg.norm(n - ca)
        u_bc = (c - ca) / np.linalg.norm(c - ca)
        bis = (u_bn + u_bc) / np.linalg.norm(u_bn + u_bc)
        perp = np.cross(u_bn, u_bc)
        perp /= np.linalg.norm(perp)
        cb_dir = -np.sqrt(1.0 / 3.0) * bis + np.sqrt(2.0 / 3.0) * perp
        cb_pos = ca + 1.522 * cb_dir
        cb = gemmi.Atom()
        cb.name = "CB"
        cb.element = gemmi.Element("C")
        cb.pos = gemmi.Position(*cb_pos)
        cb.occ = 1.0
        cb.b_iso = 20.0
        res.add_atom(cb)


def build_polyala_motif(
    src_cif: Path,
    dst_cif: Path,
    tag_range: tuple[int, int],
    asp_src_res: int,
    lys_src_res: int,
    glu_src_res: int,
    graft_triad_from: Path | None = None,
) -> None:
    st = gemmi.read_structure(str(src_cif))
    m_src = st[0]
    new_st = gemmi.Structure()
    new_m = gemmi.Model("1")

    ch_a = gemmi.Chain("A")
    for idx, rnum in enumerate(range(tag_range[0], tag_range[1] + 1), start=1):
        res = m_src["B"][str(rnum)][0].clone()
        _strip_h(res)
        res.subchain = "A"
        res.seqid = gemmi.SeqId(idx, " ")
        res.label_seq = idx
        if rnum != asp_src_res and res.name != "GLY":
            _strip_to_ala(res)
        ch_a.add_residue(res)

    if graft_triad_from is not None:
        m_ref = gemmi.read_structure(str(graft_triad_from))[0]
        ref_asp = m_ref["A"]["8"][0]
        dst_asp = ch_a[asp_src_res - tag_range[0]]
        sup = gemmi.superpose_positions(
            [dst_asp[an][0].pos for an in ("CB", "CG", "OD2", "OD1")],
            [ref_asp[an][0].pos for an in ("CB", "CG", "OD1", "OD2")],
        )
        for a in dst_asp:
            if a.name in ("CG", "OD1", "OD2"):
                a.pos = gemmi.Position(sup.transform.apply(ref_asp[a.name][0].pos))
        new_m.add_chain(ch_a)
        ch_b = gemmi.Chain("B")
        for idx in (1, 2):
            res = m_ref["B"][str(idx)][0].clone()
            _strip_h(res)
            for a in res:
                a.pos = gemmi.Position(sup.transform.apply(a.pos))
            res.subchain = "B"
            res.seqid = gemmi.SeqId(idx, " ")
            res.label_seq = idx
            ch_b.add_residue(res)
        new_m.add_chain(ch_b)
    else:
        new_m.add_chain(ch_a)
        ch_b = gemmi.Chain("B")
        for idx, rnum in enumerate((lys_src_res, glu_src_res), start=1):
            res = m_src["A"][str(rnum)][0].clone()
            _strip_h(res)
            res.subchain = "B"
            res.seqid = gemmi.SeqId(idx, " ")
            res.label_seq = idx
            ch_b.add_residue(res)
        new_m.add_chain(ch_b)

    coords = np.array([[a.pos.x, a.pos.y, a.pos.z] for ch in new_m for r in ch for a in r], dtype=float)
    com = coords.mean(axis=0)
    for ch in new_m:
        for r in ch:
            for a in r:
                a.pos = gemmi.Position(a.pos.x - com[0], a.pos.y - com[1], a.pos.z - com[2])

    new_st.add_model(new_m)
    new_st.setup_entities()
    new_st.assign_label_seq_id()
    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    new_st.make_mmcif_document().write_file(str(dst_cif))


def build_annotated_theozyme_cif(
    base_cif: Path,
    dst_cif: Path,
    lc: int,
    asp_idx1: int,
    arm: str,
) -> None:
    """Build AtomWorks annotated CIF with C_CATH=OFF, C_HOT=OFF, and optional C_RAS / C_HPHOB."""
    if arm not in ARMS:
        raise ValueError(f"Unsupported arm={arm!r}; expected one of {ARMS}")

    import rfproteina.conditions  # noqa: F401
    from atomworks.io import parse
    from atomworks.io.transforms.atom_array import add_id_and_entity_annotations, add_iid_annotations
    from atomworks.io.utils.annotator import ensure_annotations
    from atomworks.io.utils.atom_array_plus import as_atom_array_plus
    from atomworks.io.utils.io_utils import to_cif_file
    from atomworks.ml.conditions import C_CRD, C_IDX, C_SEQ
    from atomworks.ml.utils.expandable_segment import insert_expandable_segment
    from rfproteina.conditions import C_HPHOB, C_IDXGRP, C_RAS, C_SEQ_PROB_CYS, RasaEnum
    from rfproteina.conditions_reporting import sync_index_groups
    from rfproteina.utils.parse_presets import DISTILLATION

    parsed = parse(str(base_cif), config=DISTILLATION)
    aa = as_atom_array_plus(parsed["assemblies"]["1"][0])
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)
    ensure_annotations(aa, "is_res_start", "is_protein")

    anchor = np.flatnonzero((aa.chain_id == "B") & (aa.res_id == 1) & aa.is_res_start)
    assert len(anchor) == 1, f"Expected 1 anchor for B/1, got {len(anchor)}"
    aa = insert_expandable_segment(aa, seg_min=int(lc), seg_max=int(lc), atom_idx=int(anchor[0]), insert_before=True, new_chain=False)
    aa = add_id_and_entity_annotations(aa, overwrite=True)
    aa = add_iid_annotations(aa, overwrite=True)

    crd_mask = (
        ((aa.chain_id == "A") & np.isin(aa.atom_name, ["N", "CA", "C", "O"]))
        | ((aa.chain_id == "A") & (aa.res_id == asp_idx1) & np.isin(aa.atom_name, ["CG", "OD1", "OD2"]))
        | ((aa.chain_id == "B") & (aa.res_id == 1) & np.isin(aa.atom_name, ["CG", "CD", "CE", "NZ"]))
        | ((aa.chain_id == "B") & (aa.res_id == 2) & np.isin(aa.atom_name, ["CG", "CD", "OE1", "OE2"]))
    )
    C_CRD.set_annotation_from_ground_truth(aa, crd_mask)

    seq_mask = ((aa.chain_id == "A") & (aa.res_id == asp_idx1)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
    if asp_idx1 == 13:
        seq_mask = seq_mask | ((aa.chain_id == "A") & (aa.res_id == 9))
    C_SEQ.set_annotation_from_ground_truth(aa, seq_mask)

    k_mask = (aa.chain_id == "B") & (aa.res_id == 1)
    e_mask = (aa.chain_id == "B") & (aa.res_id == 2)
    indexed = np.ones(aa.array_length(), dtype=bool)
    indexed[k_mask | e_mask] = False
    C_IDX.set_annotation(aa, indexed)
    sync_index_groups(aa, preserve_manual_edits=True)
    groups = C_IDXGRP.annotation(aa, default="generate").copy()
    next_grp = int(groups.max()) + 1
    groups[k_mask] = next_grp
    groups[e_mask] = next_grp + 1
    C_IDXGRP.set_annotation(aa, groups)

    cys_prob = C_SEQ_PROB_CYS.default_annotation(aa).copy()
    des_mask = ((aa.chain_id == "B") & (aa.res_id == 0)) | ((aa.chain_id == "A") & (aa.res_id != asp_idx1))
    cys_prob[des_mask] = 0.0
    C_SEQ_PROB_CYS.set_annotation(aa, cys_prob)

    triad_mask = ((aa.chain_id == "A") & (aa.res_id == asp_idx1)) | ((aa.chain_id == "B") & np.isin(aa.res_id, [1, 2]))
    if arm in ("arm1_ras", "arm2_ras_hphob"):
        ras_ann = C_RAS.default_annotation(aa).copy()
        ras_ann[triad_mask] = int(RasaEnum.BURIED)
        C_RAS.set_annotation(aa, ras_ann)
    if arm == "arm2_ras_hphob":
        hphob_ann = C_HPHOB.default_annotation(aa).copy()
        hphob_ann[triad_mask] = True
        C_HPHOB.set_annotation(aa, hphob_ann)

    dst_cif.parent.mkdir(parents=True, exist_ok=True)
    to_cif_file(aa, str(dst_cif), save_standard_annotations=True, chain_disambiguation="chain_iid")


def select_best_arm(arm_stats: dict[str, dict[str, int]]) -> str:
    """Pick arm with highest n_buried_sanity (tie-break: n_sanity, prefer arm1_ras > arm0_uncond > arm2_ras_hphob)."""
    pref = {"arm1_ras": 3, "arm0_uncond": 2, "arm2_ras_hphob": 1}
    best = max(
        ARMS,
        key=lambda a: (
            int(arm_stats.get(a, {}).get("n_buried_sanity", 0)),
            int(arm_stats.get(a, {}).get("n_sanity", 0)),
            pref[a],
        ),
    )
    return best


def build_prod_specs(
    *,
    w10_dir: Path,
    motif_linear_cif: Path,
    motif_hp16_cif: Path,
    gpus: list[int],
    selected_arms: dict[str, str],
    hp16_enabled: bool,
    n_rep_per_len: int = 125,
    batch_size: int = 8,
    prepare_only: bool = False,
) -> list[dict[str, Any]]:
    specs: list[dict[str, Any]] = []
    # Map logical slots 0..4 onto available physical GPUs
    for slot_idx in sorted(PROD_GPU_PLANS):
        phys_gpu = gpus[slot_idx % len(gpus)]
        mode_tag, lengths, base_seed = PROD_GPU_PLANS[slot_idx]
        if mode_tag == "hp16" and not hp16_enabled:
            mode_tag = "linear14"
            lengths = HP16_FALLBACK_LENGTHS[slot_idx]
        arm = selected_arms[mode_tag]
        base_cif = motif_linear_cif if mode_tag == "linear14" else motif_hp16_cif
        tag_len = 14 if mode_tag == "linear14" else 16
        asp_idx1 = 8 if mode_tag == "linear14" else 13
        for j, lc in enumerate(lengths):
            key = f"w10_{mode_tag}_L{lc}_{arm}_s{slot_idx}"
            ann_cif = w10_dir / "inputs" / f"{key}_theozyme.cif"
            yp = w10_dir / "yamls" / f"{key}.yaml"
            out_dir = w10_dir / "rfd4_out" / key
            if not prepare_only:
                build_annotated_theozyme_cif(base_cif, ann_cif, lc, asp_idx1, arm)
            else:
                ann_cif.parent.mkdir(parents=True, exist_ok=True)
            yp.parent.mkdir(parents=True, exist_ok=True)
            yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
            specs.append({
                "key": key,
                "gpu": phys_gpu,
                "slot": slot_idx,
                "mode_tag": mode_tag,
                "arm": arm,
                "tag_len": tag_len,
                "asp_idx1": asp_idx1,
                "base_cif": str(base_cif),
                "L_c": lc,
                "n_rep": n_rep_per_len,
                "batch_size": batch_size,
                "seed": base_seed + j,
                "yaml_path": str(yp),
                "out_dir": str(out_dir),
            })
    return specs


def _run_spec_list(
    specs: list[dict[str, Any]],
    rfd4_bin: str,
    base_env: dict[str, str],
    gpu_id: int,
    recycle_strategy: str = "medium/front_loaded",
) -> None:
    env = dict(base_env)
    env["CUDA_VISIBLE_DEVICES"] = str(gpu_id)
    for sp in specs:
        out_dir = Path(sp["out_dir"])
        existing = sorted((out_dir / "inference_samples").rglob("*_generated.cif")) if (out_dir / "inference_samples").exists() else []
        target_cifs = int(sp.get("expected_cifs", sp["n_rep"]))
        if len(existing) >= target_cifs:
            print(f"[GPU {gpu_id}] SKIP {sp['key']} ({len(existing)} cifs >= {target_cifs})", flush=True)
            continue
        out_dir.mkdir(parents=True, exist_ok=True)
        rs = sp.get("recycle_strategy", recycle_strategy)
        sp_env = dict(env)
        if sp.get("pythonpath"):
            prev_pp = sp_env.get("PYTHONPATH", "")
            sp_env["PYTHONPATH"] = f"{sp['pythonpath']}:{prev_pp}" if prev_pp else str(sp["pythonpath"])
        print(f"[GPU {gpu_id}] START {sp['key']} n_rep={sp['n_rep']} expected={target_cifs} bsz={sp['batch_size']} rs={rs} seed={sp['seed']}", flush=True)
        cmd = [rfd4_bin]
        if sp.get("config_dir"):
            cmd.append(f"--config-dir={sp['config_dir']}")
        if sp.get("inference_experiment"):
            cmd.append(f"inference_experiment={sp['inference_experiment']}")
        cmd.extend([
            f"inputs={sp['yaml_path']}",
            f"recycle_strategy={rs}",
            f"num_replicates={sp['n_rep']}",
            f"batch_size={sp['batch_size']}",
            f"seed={sp['seed']}",
            "prevalidate_inputs=true",
            "compile_lengths=null",
            f"out_dir={out_dir}",
        ])
        subprocess.run(cmd, env=sp_env, check=True)


def run_parallel_by_gpu(
    specs: list[dict[str, Any]],
    rfd4_bin: str,
    base_env: dict[str, str],
    recycle_strategy: str = "medium/front_loaded",
) -> None:
    by_gpu: dict[int, list[dict[str, Any]]] = {}
    for sp in specs:
        by_gpu.setdefault(int(sp["gpu"]), []).append(sp)
    with ThreadPoolExecutor(max_workers=max(1, len(by_gpu))) as ex:
        futs = [
            ex.submit(_run_spec_list, gpu_specs, rfd4_bin, base_env, g, recycle_strategy)
            for g, gpu_specs in sorted(by_gpu.items())
        ]
        for f in futs:
            f.result()


def evaluate_dry_test(specs: list[dict[str, Any]]) -> dict[str, Any]:
    try:
        import Bio.PDB  # noqa: F401
    except ImportError:
        for py in ("/data/miniforge3/envs/mtgase_md/bin/python", "<DATA_ROOT>/miniforge3/envs/mtgase_md/bin/python"):
            if Path(py).exists():
                code = (
                    "import json, sys; sys.path.insert(0, %r); "
                    "from run_wave10_rfd4 import evaluate_dry_test; "
                    "print(json.dumps(evaluate_dry_test(json.loads(sys.stdin.read()))))"
                ) % str(THIS_DIR)
                proc = subprocess.run([py, "-c", code], input=json.dumps(specs), text=True, capture_output=True, check=True)
                res = json.loads(proc.stdout.strip().splitlines()[-1])
                for k, d in res["details"].items():
                    print(f"[DRY-TEST] {k}: sanity={d['n_sanity']}/{d['total']} buried_sanity={d['n_buried_sanity']}/{d['total']}", flush=True)
                return res
        raise

    per_mode_stats: dict[str, dict[str, dict[str, int]]] = {"linear14": {}, "hp16": {}}
    details: dict[str, Any] = {}
    for sp in specs:
        cifs = sorted((Path(sp["out_dir"]) / "inference_samples").rglob("*_generated.cif"))
        n_sanity = 0
        n_buried_sanity = 0
        rows = []
        for cp in cifs:
            info = evaluate_cif_geometry_and_burial(cp, Path(sp["base_cif"]), int(sp["tag_len"]), int(sp["asp_idx1"]))
            s_ok = bool(info.get("sanity_ok"))
            b_ok = s_ok and (float(info.get("pre_mean_rasa", 1.0)) <= 0.08) and (int(info.get("ca_min8", 0)) >= 12)
            n_sanity += int(s_ok)
            n_buried_sanity += int(b_ok)
            rows.append({k: v for k, v in info.items() if k != "cat_ca"})
        per_mode_stats[sp["mode_tag"]][sp["arm"]] = {
            "total": len(cifs),
            "n_sanity": n_sanity,
            "n_buried_sanity": n_buried_sanity,
        }
        details[sp["key"]] = {
            "mode_tag": sp["mode_tag"],
            "arm": sp["arm"],
            "total": len(cifs),
            "n_sanity": n_sanity,
            "n_buried_sanity": n_buried_sanity,
            "rows": rows,
        }
        print(
            f"[DRY-TEST] {sp['key']}: sanity={n_sanity}/{len(cifs)} buried_sanity={n_buried_sanity}/{len(cifs)}",
            flush=True,
        )

    selected_arms = {
        "linear14": select_best_arm(per_mode_stats["linear14"]),
        "hp16": select_best_arm(per_mode_stats["hp16"]),
    }
    hp16_enabled = any(v["n_buried_sanity"] > 0 for v in per_mode_stats["hp16"].values())
    return {
        "per_mode_stats": per_mode_stats,
        "selected_arms": selected_arms,
        "hp16_enabled": hp16_enabled,
        "details": details,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("dry-test", "prod", "all-auto", "track10a", "track10b"), default="dry-test")
    ap.add_argument("--work-dir", type=Path, default=DEFAULT_W10_DIR)
    ap.add_argument("--src-linear-cif", type=Path, default=SRC_LINEAR_CIF)
    ap.add_argument("--src-hp16-cif", type=Path, default=SRC_HP16_CIF)
    ap.add_argument("--gpus", type=int, nargs="+", default=[0, 1, 2])
    ap.add_argument("--dry-n-rep", type=int, default=16)
    ap.add_argument("--dry-batch-size", type=int, default=8)
    ap.add_argument("--prod-batch-size", type=int, default=16)
    ap.add_argument("--track10b-reps-per-len", type=int, default=8, help="Beam replicates per length (x4 beam_width = 32 winners/len).")
    ap.add_argument("--recycle-strategy", default="thinking_high")
    ap.add_argument("--batch-factor", type=int, default=1, help="1 -> 2,500 bbs (125/len); 2 -> 5,000 bbs (250/len).")
    ap.add_argument("--hf-home", default="<DATA_ROOT>/hf_cache")
    ap.add_argument("--prepare-only", action="store_true")
    ap.add_argument("--skip-motif-build", action="store_true")
    args = ap.parse_args()

    w10_dir = args.work_dir
    w10_dir.mkdir(parents=True, exist_ok=True)
    motif_linear = w10_dir / "inputs" / "spy003_triad_polyala14.cif"
    motif_hp16 = w10_dir / "inputs" / "bb08_triad_polyala16.cif"

    if not args.skip_motif_build:
        build_polyala_motif(args.src_linear_cif, motif_linear, (3, 16), 10, 34, 80)
        build_polyala_motif(args.src_hp16_cif, motif_hp16, (1, 16), 13, 95, 87, graft_triad_from=motif_linear)

    rfd4_bin = detect_rfd4_bin()
    if not rfd4_bin and not args.prepare_only:
        raise RuntimeError("rfd4-generate binary not found")

    env = os.environ.copy()
    env["HF_HOME"] = args.hf_home
    env["HF_HUB_CACHE"] = f"{args.hf_home}/hub"
    env["HF_HUB_OFFLINE"] = "1"

    dry_summary_p = w10_dir / "dry_test_summary.json"
    if args.mode in ("dry-test", "all-auto"):
        dry_specs: list[dict[str, Any]] = []
        idx = 0
        for mode_tag, base_cif, tag_len, asp_idx1 in (
            ("linear14", motif_linear, 14, 8),
            ("hp16", motif_hp16, 16, 13),
        ):
            for arm in ARMS:
                key = f"dry_{mode_tag}_L102_{arm}"
                ann_cif = w10_dir / "inputs" / f"{key}_theozyme.cif"
                yp = w10_dir / "yamls" / f"{key}.yaml"
                if not args.prepare_only:
                    build_annotated_theozyme_cif(base_cif, ann_cif, 102, asp_idx1, arm)
                yp.parent.mkdir(parents=True, exist_ok=True)
                yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
                dry_specs.append({
                    "key": key,
                    "gpu": args.gpus[idx % len(args.gpus)],
                    "mode_tag": mode_tag,
                    "arm": arm,
                    "tag_len": tag_len,
                    "asp_idx1": asp_idx1,
                    "base_cif": str(base_cif),
                    "L_c": 102,
                    "n_rep": args.dry_n_rep,
                    "batch_size": args.dry_batch_size,
                    "seed": 10001 + idx,
                    "yaml_path": str(yp),
                    "out_dir": str(w10_dir / "rfd4_out" / key),
                })
                idx += 1
        if not args.prepare_only:
            run_parallel_by_gpu(dry_specs, rfd4_bin or "", env)
            dry_res = evaluate_dry_test(dry_specs)
            dry_summary_p.write_text(json.dumps(dry_res, indent=2) + "\n", encoding="utf-8")
            print(f"[DRY-TEST VERDICT] selected={dry_res['selected_arms']} hp16_enabled={dry_res['hp16_enabled']}", flush=True)
        if args.mode == "dry-test":
            return 0

    if args.mode == "track10a":
        t10a_plan = [
            (args.gpus[0], "linear14", motif_linear, 14, 8, [(92, 80), (96, 80), (100, 80), (104, 80), (108, 64)], 20101),
            (args.gpus[1 % len(args.gpus)], "hp16", motif_hp16, 16, 13, [(96, 64), (100, 64), (104, 64), (108, 64)], 20201),
        ]
        t10a_specs: list[dict[str, Any]] = []
        for phys_gpu, mode_tag, base_cif, tag_len, asp_idx1, len_counts, base_seed in t10a_plan:
            for j, (lc, n_rep) in enumerate(len_counts):
                key = f"w10a_{mode_tag}_L{lc}_arm1_ras"
                ann_cif = w10_dir / "inputs" / f"{key}_theozyme.cif"
                yp = w10_dir / "yamls" / f"{key}.yaml"
                if not args.prepare_only:
                    build_annotated_theozyme_cif(base_cif, ann_cif, lc, asp_idx1, "arm1_ras")
                yp.parent.mkdir(parents=True, exist_ok=True)
                yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
                t10a_specs.append({
                    "key": key, "gpu": phys_gpu, "mode_tag": mode_tag, "arm": "arm1_ras",
                    "tag_len": tag_len, "asp_idx1": asp_idx1, "base_cif": str(base_cif),
                    "L_c": lc, "n_rep": n_rep, "batch_size": args.prod_batch_size,
                    "recycle_strategy": args.recycle_strategy, "seed": base_seed + j,
                    "yaml_path": str(yp), "out_dir": str(w10_dir / "rfd4_out_10a" / key),
                })
        manifest = {"mode": "track10a", "total_backbones": sum(s["n_rep"] for s in t10a_specs), "specs": t10a_specs}
        (w10_dir / "wave10a_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        if not args.prepare_only:
            run_parallel_by_gpu(t10a_specs, rfd4_bin or "", env, recycle_strategy=args.recycle_strategy)
            (w10_dir / ".done_wave10a").write_text(f"DONE {manifest['total_backbones']}\n", encoding="utf-8")
        print(f"WAVE-10A COMPLETE total_backbones={manifest['total_backbones']}", flush=True)
        return 0

    if args.mode == "track10b":
        scripts_dir = str(THIS_DIR)
        t10b_plan = [
            ("linear14", motif_linear, 14, 8, [92, 96, 100, 104], 30101),
            ("hp16", motif_hp16, 16, 13, [96, 100, 104, 108], 30201),
        ]
        t10b_specs: list[dict[str, Any]] = []
        idx = 0
        for mode_tag, base_cif, tag_len, asp_idx1, lengths, base_seed in t10b_plan:
            for j, lc in enumerate(lengths):
                key = f"w10b_{mode_tag}_L{lc}_beam4"
                ann_cif = w10_dir / "inputs" / f"{key}_theozyme.cif"
                yp = w10_dir / "yamls" / f"{key}.yaml"
                if not args.prepare_only:
                    build_annotated_theozyme_cif(base_cif, ann_cif, lc, asp_idx1, "arm1_ras")
                yp.parent.mkdir(parents=True, exist_ok=True)
                yp.write_text(_to_yaml({key: {"input": str(ann_cif), "input_as_annotated_cif": True}}) + "\n", encoding="utf-8")
                n_rep = int(args.track10b_reps_per_len)
                t10b_specs.append({
                    "key": key,
                    "gpu": args.gpus[idx % len(args.gpus)],
                    "mode_tag": mode_tag,
                    "arm": "arm1_ras",
                    "tag_len": tag_len,
                    "asp_idx1": asp_idx1,
                    "base_cif": str(base_cif),
                    "L_c": lc,
                    "n_rep": n_rep,
                    "expected_cifs": n_rep * 4,
                    "batch_size": 1,
                    "recycle_strategy": args.recycle_strategy,
                    "config_dir": scripts_dir,
                    "inference_experiment": "wave10b_extrinsic_beam",
                    "pythonpath": scripts_dir,
                    "seed": base_seed + j,
                    "yaml_path": str(yp),
                    "out_dir": str(w10_dir / "rfd4_out_10b" / key),
                })
                idx += 1
        manifest = {
            "mode": "track10b",
            "total_replicates": sum(s["n_rep"] for s in t10b_specs),
            "expected_winners": sum(s["expected_cifs"] for s in t10b_specs),
            "specs": t10b_specs,
        }
        (w10_dir / "wave10b_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
        if not args.prepare_only:
            run_parallel_by_gpu(t10b_specs, rfd4_bin or "", env, recycle_strategy=args.recycle_strategy)
            (w10_dir / ".done_wave10b").write_text(f"DONE {manifest['expected_winners']}\n", encoding="utf-8")
        print(f"WAVE-10B COMPLETE expected_winners={manifest['expected_winners']}", flush=True)
        return 0

    if dry_summary_p.exists():
        dry_res = json.loads(dry_summary_p.read_text(encoding="utf-8"))
        selected_arms = dry_res["selected_arms"]
        hp16_enabled = bool(dry_res["hp16_enabled"])
    else:
        selected_arms = {"linear14": "arm1_ras", "hp16": "arm1_ras"}
        hp16_enabled = False

    prod_specs = build_prod_specs(
        w10_dir=w10_dir,
        motif_linear_cif=motif_linear,
        motif_hp16_cif=motif_hp16,
        gpus=args.gpus,
        selected_arms=selected_arms,
        hp16_enabled=hp16_enabled,
        n_rep_per_len=125 * args.batch_factor,
        batch_size=args.prod_batch_size,
        prepare_only=args.prepare_only,
    )
    manifest = {
        "mode": args.mode,
        "selected_arms": selected_arms,
        "hp16_enabled": hp16_enabled,
        "total_backbones": sum(s["n_rep"] for s in prod_specs),
        "specs": prod_specs,
    }
    (w10_dir / "wave10_prod_manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    if not args.prepare_only:
        run_parallel_by_gpu(prod_specs, rfd4_bin or "", env, recycle_strategy=args.recycle_strategy)
        (w10_dir / ".done_wave10_prod").write_text(f"DONE {manifest['total_backbones']}\n", encoding="utf-8")
    print(f"WAVE-10 COMPLETE total_backbones={manifest['total_backbones']}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
