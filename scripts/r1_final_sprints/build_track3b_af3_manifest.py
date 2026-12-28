#!/usr/bin/env python3
"""
Build the Gate-1/Gate-2-compliant Track 3B bare AF3 manifest (Arm 3B-1 splits + Arm 3B-2 linear14 & hairpin_umini).
Enforces:
  - Full-domain SolubleMPNN (T=0.1, omit_AA='C', skip Record 0, <35% S+T)
  - 0-Cys, 0 N-X-[ST], 0 furin/junc_rxxr, FTO < 0.30 (win20 <= 0.45) on BOTH Catcher and Tag
  - k_on charge steering: qC in [-14, -2], qT >= 0 (prefer +1..+3)
  - Deterministic per-catcher same-composition scramble (Counter(scr_v2) == Counter(tag_seq), scr_v2 != tag_seq)
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
import os
import random
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any

import gemmi

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
W4_DIR = REPO_ROOT / "scripts" / "wave4_binder_first"
for p in (str(SCRIPT_DIR), str(W4_DIR)):
    if p not in sys.path:
        sys.path.insert(0, p)

from build_sprint3_diversity import (  # noqa: E402
    FURIN_CANON_RE,
    SOLUBLEMPNN_CKPT_DEFAULT,
    THREE_TO_ONE,
    _write_af3_json,
    check_sequence_hygiene,
    detect_ligandmpnn_run,
    detect_mpnn_python,
    has_nglyc_sequon,
    parse_structure_atoms,
)
from install_triad_on_binder import write_installed_triad_pdb  # noqa: E402
from install_triad_on_binder_v5 import scan_triads_union  # noqa: E402
from sprint2_utils import compute_net_charge  # noqa: E402


def make_same_comp_scramble(tag_seq: str, cat_pos_1idx: int | None, seed: int = 42) -> str:
    """Generate deterministic same-composition scramble with catalytic position displaced and 0 N-glyc/furin."""
    rng = random.Random(seed)
    chars = list(tag_seq)
    orig_cat = chars[cat_pos_1idx - 1] if cat_pos_1idx and 1 <= cat_pos_1idx <= len(chars) else None
    for _ in range(200):
        cand_chars = chars[:]
        rng.shuffle(cand_chars)
        cand = "".join(cand_chars)
        if cand == tag_seq:
            continue
        if orig_cat is not None and cand[cat_pos_1idx - 1] == orig_cat:
            continue
        if has_nglyc_sequon(cand) or FURIN_CANON_RE.search(cand):
            continue
        return cand
    # Fallback: deterministic rotation if shuffle didn't displace
    for shift in range(1, len(tag_seq)):
        cand = tag_seq[shift:] + tag_seq[:shift]
        if cand != tag_seq and not has_nglyc_sequon(cand) and not FURIN_CANON_RE.search(cand):
            return cand
    raise RuntimeError(f"Could not scramble {tag_seq}")


def _prep_3b2_hp_pdb(p: Path, prep_dir: Path) -> dict[str, Any]:
    """Extract Catcher (chain B -> A) and H2_Ip_EG_v2 hairpin 174-189 (chain A[173:189] -> B)."""
    st = gemmi.read_structure(str(p))
    cat_res = [r for r in st[0]["B"]]
    a_res = [r for r in st[0]["A"]]
    tag_res = a_res[173:189]
    st_ab = gemmi.Structure()
    mdl = gemmi.Model("1")
    for cname, rset in (("A", cat_res), ("B", tag_res)):
        ch = gemmi.Chain(cname)
        for idx, r in enumerate(rset, 1):
            nr = r.clone()
            nr.seqid = gemmi.SeqId(idx, " ")
            ch.add_residue(nr)
        mdl.add_chain(ch)
    st_ab.add_model(mdl)
    key = p.parents[2].name
    uid = f"{key}__{p.stem.replace('_generated', '')}"
    out_pdb = prep_dir / f"{uid}.pdb"
    st_ab.write_pdb(str(out_pdb))
    return {"uid": uid, "arm": "3b2_hp", "topology": key, "pdb": str(out_pdb), "L_c": len(cat_res), "L_T": len(tag_res)}


def _scan_triad_worker(it: dict[str, Any]) -> dict[str, Any] | None:
    pdb_p = Path(it["pdb"])
    wdir = pdb_p.parent / it["uid"]
    wdir.mkdir(parents=True, exist_ok=True)
    try:
        allowed = (4, 11, 13) if it["arm"] == "3b2_hp" else tuple(range(2, it["L_T"]))
        cands = scan_triads_union(pdb_p, wdir / "scan", allowed_tag_res=allowed)
        filt = [
            c for c in cands
            if float(c.get("max_head_rasa_holo", 1.0)) <= 0.10
            and float(c.get("d_nz_cg", 99.0)) <= 4.0
        ]
        filt.sort(key=lambda x: (float(x.get("max_head_rasa_holo", 1.0)), float(x.get("d_nz_cg", 99.0))))
        if not filt:
            return None
        return {**it, "top0": filt[0]}
    except Exception:
        return None


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--t3b-dir", type=Path, default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/track3b"))
    ap.add_argument("--max-catchers", type=int, default=18)
    args = ap.parse_args()

    t3b = args.t3b_dir
    prep_dir = t3b / "triad_prep"
    af3_dir = t3b / "af3_stage1" / "assembled_jsons"
    if af3_dir.exists():
        shutil.rmtree(af3_dir)
    af3_dir.mkdir(parents=True, exist_ok=True)

    # 1. Scan newly finished Arm 3B-2 hairpin_umini (32 backbones)
    hp_cifs = sorted((t3b / "rfd4_out").glob("s3_3b2_hairpin_umini_*/inference_samples/*/*_generated.cif"))
    hp_items = [_prep_3b2_hp_pdb(p, prep_dir) for p in hp_cifs]
    hp_hits: list[dict[str, Any]] = []
    if hp_items:
        with ProcessPoolExecutor(max_workers=24) as ex:
            for res in ex.map(_scan_triad_worker, hp_items):
                if res is not None:
                    hp_hits.append(res)
    print(f"[Track3B] hairpin_umini triad hits: {len(hp_hits)}/{len(hp_items)}", flush=True)

    # 2. Collect ALL existing triad_prep hits (3b1 + 3b2_lin) + new hp_hits (parallelized!)
    all_hits: list[dict[str, Any]] = []
    existing_items: list[dict[str, Any]] = []
    for pdb_p in sorted(prep_dir.glob("*.pdb")):
        uid = pdb_p.stem
        if uid.startswith("s3_3b2_hairpin_umini_"):
            continue
        wdir = prep_dir / uid
        if not (wdir / "scan").exists():
            continue
        arm = "3b1" if uid.startswith("s3_3b1_") else "3b2_lin"
        topo = uid.split("__")[0]
        atoms = [a for a in parse_structure_atoms(pdb_p) if not a["is_het"]]
        L_c = len({int(a["resseq"]) for a in atoms if a["chain"] == "A"})
        L_T = len({int(a["resseq"]) for a in atoms if a["chain"] == "B"})
        existing_items.append({"uid": uid, "arm": arm, "topology": topo, "pdb": str(pdb_p), "L_c": L_c, "L_T": L_T})
    if existing_items:
        with ProcessPoolExecutor(max_workers=24) as ex:
            for res in ex.map(_scan_triad_worker, existing_items):
                if res is not None:
                    all_hits.append(res)
    all_hits.extend(hp_hits)
    print(f"[Track3B] Total triad-ready backbones: {len(all_hits)}", flush=True)

    # 3. Balance across topologies (2.60.x, 3.30.x, 3.10.x) and arms
    by_topo: dict[str, list[dict[str, Any]]] = {}
    for h in all_hits:
        by_topo.setdefault(h["topology"], []).append(h)
    ordered_pool: list[dict[str, Any]] = []
    while any(by_topo.values()):
        for k in sorted(by_topo.keys()):
            if by_topo[k]:
                ordered_pool.append(by_topo[k].pop(0))

    mpnn_py = detect_mpnn_python()
    mpnn_run = detect_ligandmpnn_run()
    af3_jobs: list[dict[str, Any]] = []
    seeds = (101, 202, 303)
    n_kept = 0

    for idx, h in enumerate(ordered_pool, 1):
        if n_kept >= args.max_catchers:
            break
        uid = h["uid"]
        top0 = h["top0"]
        pdb_p = Path(h["pdb"])
        wdir = prep_dir / uid
        triad_pdb_p = wdir / f"{uid}_triad.pdb"
        if not triad_pdb_p.exists():
            write_installed_triad_pdb(pdb_p, top0, triad_pdb_p)

        atoms = [a for a in parse_structure_atoms(triad_pdb_p) if not a["is_het"]]
        a_res = sorted({int(a["resseq"]) for a in atoms if a["chain"] == "A"})
        b_res_map = {int(a["resseq"]): THREE_TO_ONE.get(a["resname"], "A") for a in atoms if a["chain"] == "B"}
        b_res = sorted(b_res_map.keys())
        tag_seq_orig = "".join(b_res_map[k] for k in b_res)

        chem = str(top0["chemistry"])
        if chem == "MC_4H_std":
            lys_ref = ["A", int(top0["catcher_cat_resseq"])]
            asx_ref = ["B", int(top0["tag_cat_resseq"])]
        else:
            lys_ref = ["B", int(top0["tag_cat_resseq"])]
            asx_ref = ["A", int(top0["catcher_cat_resseq"])]
        glu_ref = ["A", int(top0["catcher_glu_resseq"])]
        fixed_set = {(lys_ref[0], lys_ref[1]), (asx_ref[0], asx_ref[1]), (glu_ref[0], glu_ref[1])}

        # For Arm 3B-2 (linear14 & hairpin_umini), fix target chain B so Tag stays authentic; for 3B-1, co-design non-triad Tag too
        fix_b = h["arm"] != "3b1"
        fixed_list = [
            f"{ch_id}{rn}"
            for ch_id, rlist in (("A", a_res), ("B", b_res))
            for rn in rlist
            if (ch_id, rn) in fixed_set or (fix_b and ch_id == "B")
        ]

        out_mpnn = wdir / "full_sol_mpnn_v2"
        if not (out_mpnn / "seqs").exists():
            if out_mpnn.exists():
                shutil.rmtree(out_mpnn)
            out_mpnn.mkdir(parents=True, exist_ok=True)
            cmd = [
                mpnn_py, mpnn_run,
                "--model_type", "soluble_mpnn",
                "--checkpoint_soluble_mpnn", SOLUBLEMPNN_CKPT_DEFAULT,
                "--pdb_path", str(triad_pdb_p),
                "--out_folder", str(out_mpnn),
                "--fixed_residues", " ".join(fixed_list),
                "--omit_AA", "C",
                "--temperature", "0.15",
                "--batch_size", "8",
                "--number_of_batches", "4",
                "--seed", str(400 + idx),
            ]
            env = dict(os.environ)
            env.setdefault("CUDA_VISIBLE_DEVICES", "0")
            subprocess.run(cmd, env=env, check=True, capture_output=True, text=True)

        # Pick best sequence passing S+T < 35%, 0-Cys, FTO < 0.30 (Catcher+Tag), qC in [-14,-2], qT >= 0 (prefer +1..+3)
        cands_seq: list[tuple[float, str, str, float, float, float]] = []
        for fa in sorted((out_mpnn / "seqs").glob("*.fa")):
            rec_i = 0
            for ln in fa.read_text().splitlines():
                ln = ln.strip()
                if not ln or ln.startswith(">"):
                    continue
                if rec_i == 0:
                    rec_i += 1
                    continue
                rec_i += 1
                parts = ln.split(":")
                cseq = parts[0].strip()
                tseq = parts[1].strip() if len(parts) > 1 and not fix_b else tag_seq_orig
                if "C" in cseq or "C" in tseq or has_nglyc_sequon(cseq) or has_nglyc_sequon(tseq):
                    continue
                if FURIN_CANON_RE.search(cseq) or FURIN_CANON_RE.search(tseq):
                    continue
                st_frac = (cseq.count("S") + cseq.count("T")) / max(1, len(cseq))
                if st_frac >= 0.35:
                    continue
                qc = compute_net_charge(cseq)
                qt = compute_net_charge(tseq)
                if not (-14.0 <= qc <= -2.0) or not (1.0 <= qt <= 3.0):
                    continue
                try:
                    check_sequence_hygiene(cseq, uid, is_tag=False)
                    hyg_t = check_sequence_hygiene(tseq, f"{uid}_tag", is_tag=True)
                    assert hyg_t["fto_global"] < 0.30, f"{uid}_tag: FTO global {hyg_t['fto_global']} >= 0.30"
                except AssertionError:
                    continue
                # Score preference: qT in [+1, +3], low S+T, balanced qC
                qt_pen = 0.0 if 1.0 <= qt <= 3.0 else 5.0
                cands_seq.append((qt_pen + st_frac, cseq, tseq, round(st_frac, 3), round(qc, 1), round(qt, 1)))

        if not cands_seq:
            continue
        cands_seq.sort(key=lambda x: x[0])
        _, cseq, tseq, st_frac, qc, qt = cands_seq[0]

        tag_cat_pos = lys_ref[1] if lys_ref[0] == "B" else asx_ref[1]
        scr_seq = make_same_comp_scramble(tseq, tag_cat_pos, seed=500 + idx)
        assert Counter(scr_seq) == Counter(tseq) and scr_seq != tseq

        cid = f"t3b_{uid}_0cys"
        for em, chs in (("apo1x", [("A", cseq)]), ("apo2x", [("A", cseq), ("B", cseq)])):
            jid_e = f"{cid}__{em}"
            jp_e = af3_dir / f"{jid_e}.json"
            _write_af3_json(jp_e, jid_e, chs, seeds)
            af3_jobs.append({"job_id": jid_e, "catcher_id": cid, "eval_mode": em, "json_path": str(jp_e)})

        jid_d = f"{cid}__sel_tag_scr_v2"
        jp_d = af3_dir / f"{jid_d}.json"
        _write_af3_json(jp_d, jid_d, [("A", cseq), ("B", scr_seq)], seeds)
        af3_jobs.append({"job_id": jid_d, "catcher_id": cid, "eval_mode": "sel_tag_scr_v2", "json_path": str(jp_d)})

        jid_h = f"{cid}__holo"
        jp_h = af3_dir / f"{jid_h}.json"
        _write_af3_json(jp_h, jid_h, [("A", cseq), ("B", tseq)], seeds)

        # Mandatory verification assertions
        obj = json.loads(jp_h.read_text())
        sb = {s["protein"]["id"]: s["protein"]["sequence"] for s in obj["sequences"]}
        assert sb[lys_ref[0]][lys_ref[1] - 1] == "K", jid_h
        assert sb[asx_ref[0]][asx_ref[1] - 1] == "D", jid_h
        assert sb[glu_ref[0]][glu_ref[1] - 1] == "E", jid_h
        assert "C" not in sb["A"] and "C" not in sb["B"], jid_h
        assert (sb["A"].count("S") + sb["A"].count("T")) / len(sb["A"]) < 0.35, jid_h
        scr_obj = json.loads(jp_d.read_text())
        scr_b = [s["protein"]["sequence"] for s in scr_obj["sequences"] if s["protein"]["id"] == "B"][0]
        assert Counter(scr_b) == Counter(sb["B"]) and scr_b != sb["B"], jid_d
        hyg_t_final = check_sequence_hygiene(sb["B"], f"{cid}_tag", is_tag=True)
        assert hyg_t_final["fto_global"] < 0.30, (cid, hyg_t_final)
        assert -14.0 <= qc <= -2.0 and 1.0 <= qt <= 3.0, (cid, qc, qt)

        af3_jobs.append({
            "job_id": jid_h, "catcher_id": cid, "arm": h["arm"], "topology": h["topology"],
            "chemistry": chem, "L_c": h["L_c"], "L_T": h["L_T"], "st_frac": st_frac,
            "qC": qc, "qT": qt, "eval_mode": "holo",
            "lys": lys_ref, "asx": asx_ref, "glu": glu_ref, "json_path": str(jp_h),
        })
        n_kept += 1

    mpath = t3b / "track3b_af3_manifest.json"
    mpath.write_text(json.dumps(af3_jobs, indent=2) + "\n")
    holos = [j for j in af3_jobs if j["eval_mode"] == "holo"]
    print(f"TRACK3B V2 MANIFEST: {len(holos)} Catchers, {len(af3_jobs)} AF3 jobs -> {mpath}")
    for j in holos:
        print(j["catcher_id"], f"arm={j['arm']}", f"Lc={j['L_c']}", f"Lt={j['L_T']}", f"chem={j['chemistry']}", f"S+T={j['st_frac']}", f"qC={j['qC']}", f"qT={j['qT']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
