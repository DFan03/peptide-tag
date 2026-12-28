#!/usr/bin/env python3
"""
Tier 1 Chai-1 Single-Sequence Orthogonal Check Runner (`cloud:0`, CUDA_VISIBLE_DEVICES=0).
Reuses all 32 exact-sequence seed-101 jobs from <DATA_ROOT>/peptide_tag/r2_chai1/preds/
via read-only symlinks into <out_root>/chai1_preds/<jid>/seed-101/, and runs only pending seeds
into <out_root>/chai1_preds/<jid>/seed-<seed>/ without mutating r2_chai1.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parents[1]
R2_CAL_DIR = REPO_ROOT / "scripts" / "r2_calibration"
for _p in (str(SCRIPT_DIR), str(R2_CAL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from build_xval_tier1_inputs import build_chai1_tier1_jobs, load_panel  # noqa: E402


def link_reused_chai1_seed101(
    chai_jobs: list[dict[str, Any]],
    chai_pred_dir: Path,
    r2_chai_preds: Path,
) -> int:
    chai_pred_dir.mkdir(parents=True, exist_ok=True)
    n_linked = 0
    for job in chai_jobs:
        r2_name = job.get("reused_r2_dir")
        if not r2_name:
            continue
        src = r2_chai_preds / r2_name
        assert src.is_dir(), f"Missing r2_chai1 dir: {src}"
        dst_s101 = chai_pred_dir / job["job_id"] / "seed-101"
        dst_s101.mkdir(parents=True, exist_ok=True)
        for idx in range(5):
            for pat in (f"pred.model_idx_{idx}.cif", f"scores.model_idx_{idx}.npz"):
                sf = src / pat
                df = dst_s101 / pat
                assert sf.exists(), f"Missing reused file: {sf}"
                if not df.exists() and not df.is_symlink():
                    df.symlink_to(sf)
        pae_src = src / "pae_all.npy"
        pae_dst = dst_s101 / "pae_all.npy"
        if pae_src.exists() and not pae_dst.exists() and not pae_dst.is_symlink():
            pae_dst.symlink_to(pae_src)
        done_f = dst_s101 / ".done_seed_101"
        if not done_f.exists():
            done_f.write_text("REUSED_FROM_R2_CHAI1\n")
        n_linked += 1
    return n_linked


def is_chai_seed_done(seed_dir: Path, num_samples: int = 5) -> bool:
    if not (seed_dir / "pae_all.npy").exists():
        return False
    for idx in range(num_samples):
        if not (seed_dir / f"pred.model_idx_{idx}.cif").exists():
            return False
        if not (seed_dir / f"scores.model_idx_{idx}.npz").exists():
            return False
    return True


_CHAI_CACHE_STATE: dict[str, Any] = {
    "installed": False,
    "conformer_gen": None,
    "exported": {},
    "esm_seq_cache": {},
}


def install_chai_caches(device: str) -> None:
    """Install one-time process caches for RefConformerGenerator, TorchScript modules, and ESM embeddings."""
    if _CHAI_CACHE_STATE["installed"]:
        return

    import torch
    import chai_lab.chai1 as chai1_mod
    import chai_lab.data.dataset.embeddings.esm as esm_mod
    import chai_lab.data.dataset.inference_dataset as inf_ds
    import chai_lab.data.sources.rdkit as rdkit_mod

    t0 = time.time()
    torch_device = torch.device(device)

    conformer_gen = rdkit_mod.RefConformerGenerator()
    _CHAI_CACHE_STATE["conformer_gen"] = conformer_gen
    inf_ds.RefConformerGenerator = lambda *a, **kw: conformer_gen

    orig_load_exported = chai1_mod.load_exported
    exported_cache: dict[tuple[str, str], Any] = _CHAI_CACHE_STATE["exported"]
    for comp_key in (
        "feature_embedding.pt",
        "bond_loss_input_proj.pt",
        "token_embedder.pt",
        "trunk.pt",
        "diffusion_module.pt",
        "confidence_head.pt",
    ):
        exported_cache[(comp_key, str(torch_device))] = orig_load_exported(comp_key, torch_device)

    def _cached_load_exported(comp_key: str, dev: torch.device):
        k = (comp_key, str(dev))
        if k not in exported_cache:
            exported_cache[k] = orig_load_exported(comp_key, dev)
        return exported_cache[k]

    chai1_mod.load_exported = _cached_load_exported

    orig_get_esm = esm_mod._get_esm_contexts_for_sequences
    esm_seq_cache: dict[str, Any] = _CHAI_CACHE_STATE["esm_seq_cache"]

    def _cached_get_esm(prot_sequences: set[str], device: Any):
        missing = {s for s in prot_sequences if s not in esm_seq_cache}
        if missing:
            esm_seq_cache.update(orig_get_esm(missing, device=device))
        return {s: esm_seq_cache[s] for s in prot_sequences}

    esm_mod._get_esm_contexts_for_sequences = _cached_get_esm
    _CHAI_CACHE_STATE["installed"] = True
    print(f"[Tier1 Chai-1 Cache] Preloaded RefConformerGenerator + 6 TorchScript modules in {time.time() - t0:.1f}s", flush=True)


def build_chai_feature_context(
    fasta_path: Path,
    seed_dir_placeholder: Path,
    device: str = "cuda:0",
) -> Any:
    import torch
    from chai_lab.chai1 import make_all_atom_feature_context

    install_chai_caches(device)
    return make_all_atom_feature_context(
        fasta_file=fasta_path,
        output_dir=seed_dir_placeholder,
        use_esm_embeddings=True,
        use_msa_server=False,
        msa_directory=None,
        use_templates_server=False,
        templates_path=None,
        esm_device=torch.device(device),
    )


def run_chai_seed(
    job: dict[str, Any],
    seed: int,
    fasta_path: Path,
    seed_dir: Path,
    num_samples: int = 5,
    device: str = "cuda:0",
    feature_context: Any | None = None,
) -> float:
    import torch
    from chai_lab.chai1 import run_folding_on_context

    install_chai_caches(device)
    if seed_dir.exists() and not is_chai_seed_done(seed_dir, num_samples):
        for p in seed_dir.iterdir():
            if p.is_dir() and not p.is_symlink():
                shutil.rmtree(p)
            else:
                p.unlink()
    seed_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    if feature_context is None:
        feature_context = build_chai_feature_context(fasta_path, seed_dir, device=device)

    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)

    candidates = run_folding_on_context(
        feature_context,
        output_dir=seed_dir,
        num_trunk_recycles=3,
        num_diffn_timesteps=200,
        num_diffn_samples=num_samples,
        recycle_msa_subsample=0,
        seed=seed,
        device=torch.device(device),
        low_memory=True,
    )
    pae_tensor = candidates.pae.detach().cpu().numpy()
    np.save(seed_dir / "pae_all.npy", pae_tensor)
    wall = time.time() - t0
    (seed_dir / f".done_seed_{seed}").write_text(f"DONE wall={wall:.2f}s\n")
    return wall


def score_chai1_tier1(
    chai_jobs: list[dict[str, Any]],
    chai_pred_dir: Path,
    ref_dir: Path,
) -> list[dict[str, Any]]:
    from run_af3_controls_r2 import compute_dunbrack_ipsae, parse_mmcif_chains
    from score_xval_tier1 import _ca_rg, _strict_triad_geom, score_host_cif

    ref_cache: dict[str, dict[str, Any]] = {}
    rows: list[dict[str, Any]] = []
    apo1x_rg_by_short: dict[str, list[float]] = {}

    for job in chai_jobs:
        jid = job["job_id"]
        jdir = chai_pred_dir / jid
        if not jdir.exists():
            continue
        token_chains: list[str] = []
        for ch in job["chains"]:
            token_chains.extend([ch["id"]] * len(ch["seq"]))
        ch_arr = np.array(token_chains)
        inter_mask = ch_arr[:, None] != ch_arr[None, :]

        for seed in job["all_seeds"]:
            sdir = jdir / f"seed-{seed}"
            if not is_chai_seed_done(sdir):
                continue
            pae_all = np.load(sdir / "pae_all.npy")
            for idx in range(5):
                cif_f = sdir / f"pred.model_idx_{idx}.cif"
                sc = np.load(sdir / f"scores.model_idx_{idx}.npz")
                ptm = float(np.asarray(sc["ptm"]).item())
                iptm = float(np.asarray(sc["iptm"]).item()) if len(job["chains"]) >= 2 else 0.0
                agg = float(np.asarray(sc["aggregate_score"]).item())
                pae = pae_all[idx]
                if len(job["chains"]) >= 2:
                    min_pae_inter = float(np.min(pae[inter_mask]))
                    ipsae = compute_dunbrack_ipsae(pae, token_chains, cutoff=10.0)
                else:
                    min_pae_inter = float("nan")
                    ipsae = 0.0

                cs = parse_mmcif_chains(cif_f)
                rg_a = _ca_rg(cs, "A")
                if job["category"] == "apo1x":
                    apo1x_rg_by_short.setdefault(job["apo_short_id"], []).append(rg_a)

                tri = (
                    _strict_triad_geom(cs, job["lys"], job["asx"], job["glu"])
                    if job.get("lys") is not None
                    else {k: float("nan") for k in ("d_nz_cg_A", "d_glu_lys_A", "d_glu_asx_A", "burgi_dunitz_deg", "tag_d_nc_A")}
                )

                row: dict[str, Any] = {
                    "engine": "Chai1",
                    "job_id": jid,
                    "category": job["category"],
                    "control_id": job["control_id"],
                    "short_id": job["short_id"],
                    "apo_short_id": job["apo_short_id"],
                    "host_context": job.get("host_context") or "",
                    "sample": f"seed-{seed}_sample-{idx}",
                    "ptm": round(ptm, 4),
                    "iptm": round(iptm, 4),
                    "ipsae": round(ipsae, 4),
                    "ranking_score": round(agg, 4),
                    "mean_pLDDT": float("nan"),
                    "core_pLDDT": float("nan"),
                    "min_pae_inter": round(min_pae_inter, 3) if math.isfinite(min_pae_inter) else float("nan"),
                    "rg_CA_A": round(rg_a, 3) if math.isfinite(rg_a) else float("nan"),
                    "apo_vs_holo_core_rmsd_A": float("nan"),
                    **{k: (round(v, 3) if math.isfinite(v) else float("nan")) for k, v in tri.items()},
                    "cif_path": str(cif_f),
                }
                if job.get("host_context"):
                    hm = score_host_cif(
                        cif_f,
                        ref_pdb=job["ref_pdb"],
                        host_chain="B",
                        catcher_chain="A",
                        tag_range_b=tuple(job["tag_range_b"]),
                        linker_pad=tuple(job["linker_pad"]),
                        is_terminal=bool(job["is_terminal"]),
                        is_fc_dimer=bool(job["is_fc_dimer"]),
                        conf_json=None,
                        ref_cache=ref_cache,
                        ref_dir=ref_dir,
                    )
                    row.update(hm)
                rows.append(row)

    apo1x_rg_mean = {k: float(np.mean(v)) for k, v in apo1x_rg_by_short.items() if v}
    for row in rows:
        if row["category"] == "apo2x":
            ref_rg = apo1x_rg_mean.get(row["apo_short_id"], float("nan"))
            if math.isfinite(ref_rg) and ref_rg > 0 and math.isfinite(row["rg_CA_A"]):
                rg_rat = row["rg_CA_A"] / ref_rg
                row["Rg_ratio"] = round(rg_rat, 4)
                row["domain_swap_flag"] = int(rg_rat > 1.10 and row["ipsae"] >= 0.20)
            else:
                row["Rg_ratio"] = float("nan")
                row["domain_swap_flag"] = 0
        else:
            row["Rg_ratio"] = float("nan")
            row["domain_swap_flag"] = 0

    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--panel-json", type=Path, default=SCRIPT_DIR / "xval_panel_n22.json")
    ap.add_argument("--out-root", type=Path, default=Path("<DATA_ROOT>/peptide_tag/xval_tier1"))
    ap.add_argument("--r2-chai1-preds", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r2_chai1/preds"))
    ap.add_argument("--results-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/results/xval_2026-12-15"))
    ap.add_argument("--ref-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/reference/structures"))
    ap.add_argument("--device", type=str, default="cuda:0")
    ap.add_argument("--num-samples", type=int, default=5)
    ap.add_argument(
        "--seeds",
        type=str,
        default="101,202,303,404,505",
        help="Comma-separated seeds to run and score (e.g. 101,202)",
    )
    ap.add_argument("--infer-only", action="store_true")
    ap.add_argument("--score-only", action="store_true")
    ap.add_argument("--write-done", action="store_true")
    args = ap.parse_args()

    if args.infer_only and args.score_only:
        ap.error("--infer-only and --score-only are mutually exclusive")

    os.environ.setdefault("CHAI_DOWNLOADS_DIR", "/data/weights/chai1")
    os.environ.setdefault("DISABLE_PANDERA_IMPORT_WARNING", "True")

    panel = load_panel(args.panel_json)
    chai_jobs = build_chai1_tier1_jobs(panel)
    allowed_seeds = [int(s.strip()) for s in args.seeds.split(",") if s.strip()]
    if not allowed_seeds:
        ap.error("--seeds must specify at least one integer seed")
    allowed_set = set(allowed_seeds)
    for job in chai_jobs:
        job["pending_seeds"] = [s for s in job["pending_seeds"] if s in allowed_set]
        job["all_seeds"] = [s for s in job["all_seeds"] if s in allowed_set]
    chai_pred_dir = args.out_root / "chai1_preds"
    fasta_dir = args.out_root / "chai1_fastas"
    fasta_dir.mkdir(parents=True, exist_ok=True)

    n_linked = link_reused_chai1_seed101(chai_jobs, chai_pred_dir, args.r2_chai1_preds)
    print(
        f"[Tier1 Chai-1] Seeds={allowed_seeds} | Linked {n_linked} reused seed-101 jobs from {args.r2_chai1_preds}",
        flush=True,
    )

    if not args.score_only:
        total_pending = sum(
            1
            for j in chai_jobs
            for s in j["pending_seeds"]
            if not is_chai_seed_done(chai_pred_dir / j["job_id"] / f"seed-{s}", args.num_samples)
        )
        done_cnt = 0
        t_all = time.time()
        if total_pending > 0:
            install_chai_caches(args.device)
        for job in chai_jobs:
            jid = job["job_id"]
            pending_job_seeds = [
                int(seed)
                for seed in job["pending_seeds"]
                if not is_chai_seed_done(chai_pred_dir / jid / f"seed-{seed}", args.num_samples)
            ]
            if not pending_job_seeds:
                continue

            fasta_p = fasta_dir / f"{jid}.fasta"
            lines = []
            for ch in job["chains"]:
                lines.append(f">protein|name={jid}_chain{ch['id']}")
                lines.append(ch["seq"])
            fasta_p.write_text("\n".join(lines) + "\n")

            feature_ctx = build_chai_feature_context(
                fasta_p, chai_pred_dir / jid / f"seed-{pending_job_seeds[0]}", device=args.device
            )
            for seed in pending_job_seeds:
                sdir = chai_pred_dir / jid / f"seed-{seed}"
                done_cnt += 1
                w = run_chai_seed(
                    job,
                    seed,
                    fasta_p,
                    sdir,
                    args.num_samples,
                    args.device,
                    feature_context=feature_ctx,
                )
                print(f"[{done_cnt}/{total_pending}] {jid} seed-{seed} OK ({w:.1f}s)", flush=True)
        print(f"[Tier1 Chai-1 Infer DONE] total_new_runs={done_cnt} wall={time.time()-t_all:.1f}s", flush=True)

    if args.infer_only:
        return 0

    from score_xval_tier1 import compute_tier1_stats, write_tsv

    rows = score_chai1_tier1(chai_jobs, chai_pred_dir, args.ref_dir)
    stats_rows = compute_tier1_stats(panel, rows, engine="Chai1")
    write_tsv(rows, args.results_dir / "tier1_chai1_models.tsv")
    write_tsv(stats_rows, args.results_dir / "tier1_chai1_stats.tsv")
    (args.results_dir / "tier1_chai1_stats.json").write_text(json.dumps(stats_rows, indent=2) + "\n")

    if not args.score_only or args.write_done:
        (args.out_root / ".done_xval_tier1_chai1").write_text(
            f"DONE {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} rows={len(rows)}\n"
        )
    print(f"[Tier1 Chai-1 Score DONE] rows={len(rows)} -> {args.results_dir / 'tier1_chai1_models.tsv'}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
