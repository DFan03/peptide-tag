#!/usr/bin/env python3
"""
Sec 3 C4: Orthogonal Boltz-2 Co-Folding Gate (Spec v3.0):
  - Uses installed Boltz-2 (<DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz,
    cache/weights <DATA_ROOT>/pd/weights/boltz2).
  - Batches YAMLs by zero_msa vs msa directory across seeds (101, 202, 303)
    with --diffusion_samples 1 --seed <sd> (<= 6 model loads total).
  - Modes: holo, decoy_scr_v2 (Asx-preserving, <4 WT identity), decoy_spy003,
    decoy_dogtag, cargo_sfgfp_n, cargo_sfgfp_c, apo4x, apo6x.
  - Parses pae_*_model_*.npz via compute_dunbrack_ipsae_directional + Catcher-aligned
    Tag CA-RMSD vs AF3 (<= 2.5 A pass criterion).
  - Supports --dry-run (CPU-only YAML + scramble + directory batching verification).
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
R2_DIR = SCRIPT_DIR.parent / "r2_calibration"
for p in (str(SCRIPT_DIR), str(R2_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from run_af3_controls_r2 import compute_dunbrack_ipsae_directional  # noqa: E402

BOLTZ_BIN_DEFAULT = "<DATA_ROOT>/miniforge3/envs/boltz2/bin/boltz"
BOLTZ_CACHE_DEFAULT = "<DATA_ROOT>/pd/weights/boltz2"
DEFAULT_OUT_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/boltz2_c4_2026-12-17")
SEEDS_DEFAULT = (101, 202, 303)

SPYTAG003 = "RGVPHIVMVDAYKRYK"
DOGTAG = "DIPATYEFTDGKHYITNEPIPPK"
WT_SFGFP_238 = (
    "MRKGEELFTGVVPILVELDGDVNGHKFSVRGEGEGDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFARYPDHMKQHDFFKSAMPEGYVQERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNSHNVYITADKQKNGIKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)
SFGFP_SEQ = WT_SFGFP_238
COGNATE_DECOY_JOB_IDS = frozenset({
    "ctl_spy003__decoy_spy003",
    "ctl_spy001_e77d__decoy_spy003",
    "ctl_dog__decoy_dogtag",
    "ctl_sdy_dang_short__decoy_spy003",
})
REF_SFGFP_PDB = Path("<DATA_ROOT>/peptide_tag/reference/structures/2B3P.pdb")


def _extract_chain_ca(struct_path: Path, chain_id: str) -> tuple[str, np.ndarray]:
    st = gemmi.read_structure(str(struct_path))[0]
    ch = st.find_chain(chain_id)
    if ch is None:
        raise KeyError(f"Chain {chain_id} not in {struct_path}")
    seq = gemmi.one_letter_code([r.name for r in ch])
    coords = np.array(
        [[r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z] for r in ch if "CA" in r],
        dtype=float,
    )
    return seq, coords


def catcher_aligned_tag_ca_rmsd(
    af3_cif: Path,
    boltz_cif: Path,
    boltz_tag_slice: tuple[int, int] | None = None,
) -> float:
    _, af3_c = _extract_chain_ca(af3_cif, "A")
    _, af3_t = _extract_chain_ca(af3_cif, "B")
    _, bz_c = _extract_chain_ca(boltz_cif, "A")
    _, bz_t = _extract_chain_ca(boltz_cif, "B")
    if boltz_tag_slice is not None:
        s0, s1 = boltz_tag_slice
        bz_t = bz_t[s0:s1]
    if len(af3_c) != len(bz_c) or len(af3_t) != len(bz_t):
        return float("nan")
    sup = gemmi.superpose_positions(
        [gemmi.Position(*p) for p in af3_c],
        [gemmi.Position(*p) for p in bz_c],
    )
    rot = np.array(sup.transform.mat.tolist(), dtype=float)
    vec = np.array([sup.transform.vec.x, sup.transform.vec.y, sup.transform.vec.z], dtype=float)
    bz_t_aligned = (bz_t @ rot.T) + vec
    diff = af3_t - bz_t_aligned
    return float(np.sqrt(np.mean(np.sum(diff * diff, axis=1))))


def sfgfp_core_ca_rmsd(
    boltz_cif: Path,
    host_slice: tuple[int, int],
    ref_pdb: Path = REF_SFGFP_PDB,
) -> float:
    if not ref_pdb.exists():
        return float("nan")
    ref_st = gemmi.read_structure(str(ref_pdb))[0]
    ref_ch = ref_st[0]
    ref_by_num = {
        int(r.seqid.num): np.array([r["CA"][0].pos.x, r["CA"][0].pos.y, r["CA"][0].pos.z], dtype=float)
        for r in ref_ch
        if "CA" in r
    }
    _, bz_b = _extract_chain_ca(boltz_cif, "B")
    s0, s1 = host_slice
    bz_host = bz_b[s0:s1]
    # Core residues 5..228 of WT_SFGFP_238, skipping 65..67 (CRO66 chromophore absent in 2B3P CA)
    ref_pts: list[gemmi.Position] = []
    bz_pts: list[gemmi.Position] = []
    for i, coord in enumerate(bz_host):
        resnum = i + 1
        if 5 <= resnum <= 228 and resnum in ref_by_num:
            ref_pts.append(gemmi.Position(*ref_by_num[resnum]))
            bz_pts.append(gemmi.Position(*coord))
    if len(ref_pts) <= 20:
        return float("nan")
    sup = gemmi.superpose_positions(ref_pts, bz_pts)
    return float(sup.rmsd)


def write_boltz_yaml(
    out_yaml: Path,
    chains: list[tuple[str, str] | tuple[str, str, bool]],
    *,
    zero_msa: bool = True,
) -> None:
    lines = ["version: 1", "sequences:"]
    for item in chains:
        if len(item) == 3:
            cid, seq, use_msa = item
        else:
            cid, seq = item
            use_msa = not zero_msa
        lines.append("  - protein:")
        lines.append(f"      id: {cid}")
        lines.append(f"      sequence: {seq}")
        if not use_msa:
            lines.append("      msa: empty")
    out_yaml.write_text("\n".join(lines) + "\n")


def make_asx_preserving_scramble(seq: str, asx_pos_1based: int = 8, seed: int = 101) -> str:
    """Scramble non-reactive residues, keeping reactive Asx fixed and <4 WT positional matches."""
    idx_fix = max(0, min(len(seq) - 1, asx_pos_1based - 1))
    other_idx = [i for i in range(len(seq)) if i != idx_fix]
    other_chars = [seq[i] for i in other_idx]
    best_s = seq
    best_id = len(seq)
    for attempt in range(50):
        rng = np.random.default_rng(seed + attempt * 31)
        perm = list(other_chars)
        rng.shuffle(perm)
        arr = list(seq)
        for j, pos in enumerate(other_idx):
            arr[pos] = perm[j]
        cand = "".join(arr)
        ident = sum(1 for a, b in zip(cand, seq) if a == b)
        if ident < best_id:
            best_id = ident
            best_s = cand
        if ident < 4:
            return cand
    return best_s


def build_target_jobs(targets: list[dict[str, Any]], yaml_root: Path) -> tuple[list[dict[str, Any]], dict[str, Path]]:
    z_dir = yaml_root / "zero_msa"
    m_dir = yaml_root / "msa"
    z_dir.mkdir(parents=True, exist_ok=True)
    m_dir.mkdir(parents=True, exist_ok=True)
    for d in (z_dir, m_dir):
        for old_y in d.glob("*.yaml"):
            old_y.unlink()

    jobs: list[dict[str, Any]] = []
    for t in targets:
        cid = t["catcher_id"]
        cseq = t["cseq"]
        tseq = t["tseq"]
        zero_msa = bool(t.get("zero_msa", True))
        asx_pos = int(t.get("asx_pos", 8))
        scr = t.get("scr_seq") or make_asx_preserving_scramble(tseq, asx_pos_1based=asx_pos, seed=101)
        modes: list[tuple[str, list[tuple[str, str, bool]]]] = [
            ("holo", [("A", cseq, not zero_msa), ("B", tseq, not zero_msa)]),
            ("decoy_scr_v2", [("A", cseq, not zero_msa), ("B", scr, not zero_msa)]),
            ("decoy_spy003", [("A", cseq, not zero_msa), ("B", SPYTAG003, not zero_msa)]),
            ("decoy_dogtag", [("A", cseq, not zero_msa), ("B", DOGTAG, not zero_msa)]),
            ("cargo_sfgfp_n", [("A", cseq, not zero_msa), ("B", f"{tseq}GSG{WT_SFGFP_238}", True)]),
            ("cargo_sfgfp_c", [("A", cseq, not zero_msa), ("B", f"{WT_SFGFP_238}GSG{tseq}", True)]),
            ("apo4x", [("A", cseq, not zero_msa), ("B", cseq, not zero_msa), ("C", cseq, not zero_msa), ("D", cseq, not zero_msa)]),
            ("apo6x", [("A", cseq, not zero_msa), ("B", cseq, not zero_msa), ("C", cseq, not zero_msa), ("D", cseq, not zero_msa), ("E", cseq, not zero_msa), ("F", cseq, not zero_msa)]),
        ]
        for mode, chs in modes:
            jid = f"{cid}__{mode}"
            # Cargo modes always include natural sfGFP Chain B with MSA -> route to msa batch
            batch_name = "msa" if (not zero_msa or mode.startswith("cargo_")) else "zero_msa"
            target_dir = m_dir if batch_name == "msa" else z_dir
            yp = target_dir / f"{jid}.yaml"
            write_boltz_yaml(yp, chs, zero_msa=zero_msa)
            tag_b_slice = None
            host_b_slice = None
            if mode == "cargo_sfgfp_n":
                tag_b_slice = [0, len(tseq)]
                host_b_slice = [len(tseq) + 3, len(tseq) + 3 + len(WT_SFGFP_238)]
            elif mode == "cargo_sfgfp_c":
                host_b_slice = [0, len(WT_SFGFP_238)]
                tag_b_slice = [len(WT_SFGFP_238) + 3, len(WT_SFGFP_238) + 3 + len(tseq)]
            jobs.append(
                {
                    "job_id": jid,
                    "catcher_id": cid,
                    "mode": mode,
                    "zero_msa": zero_msa,
                    "msa_regime": "0-MSA" if zero_msa else "paired-MSA",
                    "batch_name": batch_name,
                    "is_cognate_control": jid in COGNATE_DECOY_JOB_IDS,
                    "c_len": len(cseq),
                    "t_len": len(chs[1][1]) if len(chs) > 1 and not mode.startswith("apo") else 0,
                    "tag_b_slice": tag_b_slice,
                    "host_b_slice": host_b_slice,
                    "chain_lens": [len(s) for _, s, _ in chs],
                    "chain_ids": [c for c, _, _ in chs],
                    "yaml_path": str(yp),
                    "af3_holo_cif": t.get("af3_holo_cif"),
                }
            )
    return jobs, {"zero_msa": z_dir, "msa": m_dir}


def parse_boltz_outputs(pred_root: Path, job: dict[str, Any], seeds: tuple[int, ...] = SEEDS_DEFAULT) -> dict[str, Any]:
    jid = job["job_id"]
    batch_name = job.get("batch_name") or ("zero_msa" if job["zero_msa"] else "msa")
    iptms: list[float] = []
    ptms: list[float] = []
    plddts: list[float] = []
    ipsae_mins: list[float] = []
    ipsae_maxs: list[float] = []
    tag_ipsaes: list[float] = []
    nontag_ipsaes: list[float] = []
    best_cif = None
    best_iptm = -1.0

    for sd in seeds:
        out_sub = pred_root / f"seed_{sd}" / f"boltz_results_{batch_name}" / "predictions" / jid
        if not out_sub.is_dir():
            out_sub = pred_root / f"seed_{sd}" / f"boltz_results_{jid}" / "predictions" / jid
        for cf in sorted(out_sub.glob(f"confidence_{jid}_model_*.json")):
            d = json.loads(cf.read_text())
            iptm = float(d.get("iptm", float("nan")))
            ptm = float(d.get("ptm", float("nan")))
            pl = float(d.get("complex_plddt", float("nan")))
            if np.isfinite(iptm):
                iptms.append(iptm)
            if np.isfinite(ptm):
                ptms.append(ptm)
            if np.isfinite(pl):
                plddts.append(pl)
            idx = cf.stem.split("_model_")[-1]
            cif_p = out_sub / f"{jid}_model_{idx}.cif"
            if cif_p.exists() and iptm > best_iptm:
                best_iptm = iptm
                best_cif = cif_p
            pae_p = out_sub / f"pae_{jid}_model_{idx}.npz"
            chain_lens = job.get("chain_lens") or ([int(job["c_len"]), int(job["t_len"])] if job["t_len"] > 0 else [])
            if pae_p.exists() and len(chain_lens) >= 2:
                pae_arr = np.load(pae_p)["pae"]
                if len(chain_lens) == 2:
                    c_len = int(chain_lens[0])
                    tok_ch = ["A"] * c_len + ["B"] * (len(pae_arr) - c_len)
                    ip_dir = compute_dunbrack_ipsae_directional(pae_arr, tok_ch)
                    if np.isfinite(ip_dir["ipsae_min"]):
                        ipsae_mins.append(ip_dir["ipsae_min"])
                        ipsae_maxs.append(ip_dir["ipsae_max"])
                    tag_slice = job.get("tag_b_slice")
                    host_slice = job.get("host_b_slice")
                    if tag_slice and host_slice:
                        t0, t1 = c_len + int(tag_slice[0]), c_len + int(tag_slice[1])
                        h0, h1 = c_len + int(host_slice[0]), c_len + int(host_slice[1])
                        if t1 <= len(pae_arr) and h1 <= len(pae_arr):
                            idx_tag = np.r_[0:c_len, t0:t1]
                            ip_tag = compute_dunbrack_ipsae_directional(
                                pae_arr[np.ix_(idx_tag, idx_tag)],
                                ["A"] * c_len + ["B"] * (t1 - t0),
                            )
                            if np.isfinite(ip_tag["ipsae_min"]):
                                tag_ipsaes.append(ip_tag["ipsae_min"])
                            idx_host = np.r_[0:c_len, h0:h1]
                            ip_host = compute_dunbrack_ipsae_directional(
                                pae_arr[np.ix_(idx_host, idx_host)],
                                ["A"] * c_len + ["B"] * (h1 - h0),
                            )
                            if np.isfinite(ip_host["ipsae_max"]):
                                nontag_ipsaes.append(ip_host["ipsae_max"])
                else:
                    # Multi-chain oligomer (apo4x/apo6x): compute max pairwise inter-chain ipSAE
                    offsets = []
                    cur = 0
                    for clen in chain_lens:
                        offsets.append((cur, cur + int(clen)))
                        cur += int(clen)
                    best_pair_max = float("-inf")
                    best_pair_min = float("-inf")
                    for i in range(len(offsets)):
                        for j in range(i + 1, len(offsets)):
                            s_i, e_i = offsets[i]
                            s_j, e_j = offsets[j]
                            if e_j > len(pae_arr):
                                continue
                            idx_ij = np.r_[s_i:e_i, s_j:e_j]
                            sub_pae = pae_arr[np.ix_(idx_ij, idx_ij)]
                            tok_ij = ["A"] * (e_i - s_i) + ["B"] * (e_j - s_j)
                            ip_ij = compute_dunbrack_ipsae_directional(sub_pae, tok_ij)
                            if np.isfinite(ip_ij["ipsae_max"]) and ip_ij["ipsae_max"] > best_pair_max:
                                best_pair_max = ip_ij["ipsae_max"]
                                best_pair_min = ip_ij["ipsae_min"]
                    if np.isfinite(best_pair_max) and best_pair_max > float("-inf"):
                        ipsae_maxs.append(best_pair_max)
                        ipsae_mins.append(best_pair_min)

    tag_rmsd = float("nan")
    sfgfp_rmsd = float("nan")
    if job["mode"] in ("holo", "cargo_sfgfp_n", "cargo_sfgfp_c") and best_cif and job.get("af3_holo_cif"):
        af3_p = Path(job["af3_holo_cif"])
        if af3_p.exists():
            ts = tuple(job["tag_b_slice"]) if job.get("tag_b_slice") else None
            tag_rmsd = catcher_aligned_tag_ca_rmsd(af3_p, best_cif, boltz_tag_slice=ts)
    if job["mode"] in ("cargo_sfgfp_n", "cargo_sfgfp_c") and best_cif and job.get("host_b_slice"):
        hs = tuple(job["host_b_slice"])
        sfgfp_rmsd = sfgfp_core_ca_rmsd(best_cif, hs)
    return {
        "job_id": jid,
        "catcher_id": job["catcher_id"],
        "mode": job["mode"],
        "msa_regime": job.get("msa_regime", "0-MSA" if job.get("zero_msa", True) else "paired-MSA"),
        "is_cognate_control": bool(job.get("is_cognate_control", False)),
        "n_models": len(iptms),
        "iptm_mean": round(float(np.mean(iptms)), 4) if iptms else None,
        "ipsae_min_mean": round(float(np.mean(ipsae_mins)), 4) if ipsae_mins else None,
        "ipsae_max_mean": round(float(np.mean(ipsae_maxs)), 4) if ipsae_maxs else None,
        "tag_ipSAE": round(float(np.mean(tag_ipsaes)), 4) if tag_ipsaes else None,
        "nontag_ipSAE": round(float(np.mean(nontag_ipsaes)), 4) if nontag_ipsaes else None,
        "nontag_ipSAE_pass": (bool(np.mean(nontag_ipsaes) <= 0.05) if nontag_ipsaes else None),
        "ptm_mean": round(float(np.mean(ptms)), 4) if ptms else None,
        "plddt_mean": round(float(np.mean(plddts)), 4) if plddts else None,
        "tag_ca_rmsd_vs_af3": round(tag_rmsd, 3) if np.isfinite(tag_rmsd) else None,
        "sfgfp_core_rmsd": round(sfgfp_rmsd, 3) if np.isfinite(sfgfp_rmsd) else None,
        "rmsd_pass_le_2p5": bool(np.isfinite(tag_rmsd) and tag_rmsd <= 2.5),
        "best_cif": str(best_cif) if best_cif else None,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", type=Path, required=True, help="JSON list of {catcher_id, cseq, tseq, zero_msa, asx_pos, af3_holo_cif}")
    ap.add_argument("--out-root", type=Path, default=DEFAULT_OUT_ROOT)
    ap.add_argument("--boltz-bin", default=BOLTZ_BIN_DEFAULT)
    ap.add_argument("--cache-dir", default=BOLTZ_CACHE_DEFAULT)
    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    targets = json.loads(args.manifest.read_text())
    yaml_root = args.out_root / "yamls"
    pred_root = args.out_root / "preds"
    yaml_root.mkdir(parents=True, exist_ok=True)
    pred_root.mkdir(parents=True, exist_ok=True)

    jobs, dir_map = build_target_jobs(targets, yaml_root)
    print(f"[Boltz2-C4] Built {len(jobs)} YAML jobs for {len(targets)} targets -> {yaml_root}", flush=True)
    if args.dry_run:
        print(f"[Boltz2-C4] --dry-run complete (0 GPU calls). zero_msa={len(list(dir_map['zero_msa'].glob('*.yaml')))}, msa={len(list(dir_map['msa'].glob('*.yaml')))}")
        return 0

    env = {**os.environ, "CUDA_VISIBLE_DEVICES": str(args.gpu_device)}
    for sd_idx, sd in enumerate(SEEDS_DEFAULT):
        seed_out = pred_root / f"seed_{sd}"
        seed_out.mkdir(parents=True, exist_ok=True)
        for batch_name, bdir in dir_map.items():
            if not list(bdir.glob("*.yaml")):
                continue
            if sd_idx > 0:
                s101_res = pred_root / f"seed_{SEEDS_DEFAULT[0]}" / f"boltz_results_{batch_name}"
                cur_res = seed_out / f"boltz_results_{batch_name}"
                cur_res.mkdir(parents=True, exist_ok=True)
                for sub in ("processed", "msa"):
                    src_sub = s101_res / sub
                    dst_sub = cur_res / sub
                    if src_sub.exists() and not dst_sub.exists():
                        dst_sub.symlink_to(src_sub)
            cmd = [
                args.boltz_bin, "predict", str(bdir),
                "--out_dir", str(seed_out),
                "--cache", args.cache_dir,
                "--accelerator", "gpu",
                "--devices", "1",
                "--diffusion_samples", "1",
                "--seed", str(sd),
            ]
            if batch_name == "msa" and sd_idx == 0:
                cmd.append("--use_msa_server")
            subprocess.run(cmd, env=env, check=True)

    results = [parse_boltz_outputs(pred_root, job) for job in jobs]
    # Normalize apo4x/apo6x against monomeric controls (ctl_spy003, ctl_dog)
    for apo_mode in ("apo4x", "apo6x"):
        ctl_rows = [r for r in results if r["mode"] == apo_mode and r["catcher_id"] in ("ctl_spy003", "ctl_dog") and r["iptm_mean"] is not None]
        if ctl_rows:
            ctl_iptm = float(np.mean([r["iptm_mean"] for r in ctl_rows]))
            ctl_ipsae = float(np.mean([r["ipsae_max_mean"] for r in ctl_rows if r["ipsae_max_mean"] is not None])) if any(r["ipsae_max_mean"] is not None for r in ctl_rows) else None
            for r in results:
                if r["mode"] == apo_mode and r["iptm_mean"] is not None:
                    r["iptm_delta_vs_mono_ctl"] = round(r["iptm_mean"] - ctl_iptm, 4)
                    if ctl_ipsae is not None and r["ipsae_max_mean"] is not None:
                        r["ipsae_delta_vs_mono_ctl"] = round(r["ipsae_max_mean"] - ctl_ipsae, 4)

    non_cog_decoys = [r for r in results if r["mode"].startswith("decoy_") and not r.get("is_cognate_control") and r["ipsae_max_mean"] is not None]
    if non_cog_decoys:
        max_decoy = max(non_cog_decoys, key=lambda r: r["ipsae_max_mean"])
        print(f"[Boltz2-C4] Non-cognate decoy max ipsae_max={max_decoy['ipsae_max_mean']} ({max_decoy['job_id']})", flush=True)

    for res in results:
        print(f"  {res['job_id']}: iptm={res['iptm_mean']} ipsae_min={res['ipsae_min_mean']} rmsd_vs_af3={res['tag_ca_rmsd_vs_af3']}", flush=True)

    summary_p = args.out_root / "boltz2_c4_summary.json"
    summary_p.write_text(json.dumps(results, indent=2) + "\n")
    print(f"[Boltz2-C4] Saved -> {summary_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
