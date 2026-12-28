#!/usr/bin/env python3
"""
Blind Zero-Leak AlphaFold3 Preparation, Verification, Analysis & Fallback Builder
for DLL4-C3 (3:3 Homotrimer Complex):
  1. dll4_c3_spy001_3x3    (C3_SC 3x346 + DLL4_ST_mature 3x400 = 2,238 aa)
  2. dll4_c3_res3_t2wt_3x3 (C3_res3 3x336 + DLL4_T2WT_mature 3x403 = 2,217 aa)

STRICT ZERO-LEAK VISUALIZATION ONLY: no sequence optimization for DLL4 or C3.
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import re
from pathlib import Path
from typing import Any

STANDARD_20_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Verified segment building blocks from docs/wetlab_test_assay_dll4_c3_2026-12-16.md
DLL4_SIGNAL_PEPTIDE = "MAAASRSASGWALLLLVALWQQRAAG"
DLL4_MATURE_CORE = (
    "SGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGR"
    "NPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVI"
    "CSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGR"
    "LCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCE"
    "LELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGS"
    "NCEKK"
)
DLL4_LINKER_5 = "GS"
SPYTAG_001 = "AHIVMVDAYKPTK"
T2_WT_TAG = "RVSYRVSEGTYSDQVQ"
DLL4_SUFFIX = "GSGHHHHHH"

C3_N_PREFIX = "MHHHHHHS"
SPYCATCHER_001 = (
    "GAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPG"
    "KYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI"
)
RES3_0CYS = (
    "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENF"
    "ETTKQGNTVSAEESKEQFIEKIKKFVEILKES"
)
C3_LINKER_251 = "GGSGGSGG"
C3_CORE = (
    "KMEELFKKHKIVAVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQ"
    "CRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFP"
    "NVKFVPTGGVNLDNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTE"
)
C3_C_SUFFIX = "GSLEHHHHHH"

C3_SC = C3_N_PREFIX + SPYCATCHER_001 + C3_LINKER_251 + C3_CORE + C3_C_SUFFIX
DLL4_ST_MATURE = DLL4_MATURE_CORE + DLL4_LINKER_5 + SPYTAG_001 + DLL4_SUFFIX
C3_RES3 = C3_N_PREFIX + RES3_0CYS + C3_LINKER_251 + C3_CORE + C3_C_SUFFIX
DLL4_T2WT_MATURE = DLL4_MATURE_CORE + DLL4_LINKER_5 + T2_WT_TAG + DLL4_SUFFIX

# Exact 1-based catalytic residue indices in full chains:
# C3_SC: 8 (MHHHHHHS) + SpyCatcher001 (K34=4MLI_K31, E80=4MLI_E77) -> K42, E88
# DLL4_ST_MATURE: 376 (DLL4) + 2 (GS) + SpyTag001 D7 -> D385
# C3_RES3: 8 (MHHHHHHS) + res3_0cys (K95, E87) -> K103, E95
# DLL4_T2WT_MATURE: 376 (DLL4) + 2 (GS) + T2_WT D13 -> D391
TRIAD_SPECS: dict[str, dict[str, Any]] = {
    "dll4_c3_spy001_3x3": {
        "c3_len": 346,
        "dll4_len": 400,
        "catcher_range": (9, 124),
        "tag_range": (379, 391),
        "lys_idx": 42,
        "glu_idx": 88,
        "asx_idx": 385,
    },
    "dll4_c3_res3_t2wt_3x3": {
        "c3_len": 336,
        "dll4_len": 403,
        "catcher_range": (9, 114),
        "tag_range": (379, 394),
        "lys_idx": 103,
        "glu_idx": 95,
        "asx_idx": 391,
    },
}


def run_dry_test_assertions() -> dict[str, str]:
    """Run all Neon-specified pre-launch sequence and schema assertions."""
    # Check building block lengths
    assert len(DLL4_SIGNAL_PEPTIDE) == 26
    assert len(DLL4_MATURE_CORE) == 376
    assert DLL4_MATURE_CORE.startswith("SGVFQL") and DLL4_MATURE_CORE.endswith("NCEKK")
    assert len(DLL4_LINKER_5) == 2 and DLL4_LINKER_5 == "GS"
    assert len(SPYTAG_001) == 13 and SPYTAG_001 == "AHIVMVDAYKPTK"
    assert len(T2_WT_TAG) == 16 and T2_WT_TAG == "RVSYRVSEGTYSDQVQ"
    assert len(DLL4_SUFFIX) == 9 and DLL4_SUFFIX == "GSGHHHHHH"

    assert len(C3_N_PREFIX) == 8 and C3_N_PREFIX == "MHHHHHHS"
    assert len(SPYCATCHER_001) == 116
    assert SPYCATCHER_001.startswith("GAMVDT") and SPYCATCHER_001.endswith("GDAHI")
    assert len(RES3_0CYS) == 106
    assert RES3_0CYS.startswith("DEKLEE") and RES3_0CYS.endswith("EILKES")
    assert len(C3_LINKER_251) == 8 and C3_LINKER_251 == "GGSGGSGG"
    assert len(C3_CORE) == 204
    assert C3_CORE.startswith("KMEELF") and C3_CORE.endswith("IRGCTE")
    assert len(C3_C_SUFFIX) == 10 and C3_C_SUFFIX == "GSLEHHHHHH"

    # 1. C3_SC (346 aa)
    assert len(C3_SC) == 346, f"C3_SC len={len(C3_SC)}"
    assert C3_SC[0:8] == "MHHHHHHS"
    assert C3_SC[8:124] == SPYCATCHER_001
    assert C3_SC[124:132] == "GGSGGSGG"
    assert C3_SC[132:336] == C3_CORE
    assert C3_SC[336:346] == "GSLEHHHHHH"

    # 2. DLL4_ST_mature (400 aa)
    assert len(DLL4_ST_MATURE) == 400, f"DLL4_ST_mature len={len(DLL4_ST_MATURE)}"
    assert DLL4_ST_MATURE[0:376] == DLL4_MATURE_CORE
    assert DLL4_ST_MATURE[376:378] == "GS"
    assert DLL4_ST_MATURE[378:391] == SPYTAG_001
    assert DLL4_ST_MATURE[391:400] == "GSGHHHHHH"

    # 3. C3_res3 (336 aa): exact swap of 9..124 -> res3_0cys (106 aa)
    assert len(C3_RES3) == 336, f"C3_res3 len={len(C3_RES3)}"
    assert C3_RES3[:8] == C3_SC[:8]
    assert C3_RES3[8:114] == RES3_0CYS
    assert C3_RES3[114:] == C3_SC[124:]

    # 4. DLL4_T2WT_mature (403 aa): exact swap of 379..391 -> T2_WT (16 aa)
    assert len(DLL4_T2WT_MATURE) == 403, f"DLL4_T2WT_mature len={len(DLL4_T2WT_MATURE)}"
    assert DLL4_T2WT_MATURE[:378] == DLL4_ST_MATURE[:378]
    assert DLL4_T2WT_MATURE[378:394] == T2_WT_TAG
    assert DLL4_T2WT_MATURE[394:] == DLL4_ST_MATURE[391:]

    # Verify exact catalytic residues at 1-based positions
    assert C3_SC[42 - 1] == "K" and C3_SC[88 - 1] == "E"
    assert DLL4_ST_MATURE[385 - 1] == "D"
    assert C3_RES3[103 - 1] == "K" and C3_RES3[95 - 1] == "E"
    assert DLL4_T2WT_MATURE[391 - 1] == "D"

    # Verify ZERO whitespace and ONLY standard 20 AA letters
    seqs = {
        "C3_SC": C3_SC,
        "DLL4_ST_mature": DLL4_ST_MATURE,
        "C3_res3": C3_RES3,
        "DLL4_T2WT_mature": DLL4_T2WT_MATURE,
    }
    for name, seq in seqs.items():
        assert not re.search(r"\s", seq), f"{name} contains whitespace"
        bad = set(seq) - STANDARD_20_AA
        assert not bad, f"{name} contains non-standard AA chars: {bad}"

    return seqs


def build_af3_payloads() -> list[dict[str, Any]]:
    """Construct validated 6-chain AF3 v2 JSON payloads."""
    run_dry_test_assertions()
    jobs = [
        {
            "name": "dll4_c3_spy001_3x3",
            "modelSeeds": [101],
            "sequences": [
                {"protein": {"id": ["A", "B", "C"], "sequence": C3_SC}},
                {"protein": {"id": ["D", "E", "F"], "sequence": DLL4_ST_MATURE}},
            ],
            "dialect": "alphafold3",
            "version": 2,
        },
        {
            "name": "dll4_c3_res3_t2wt_3x3",
            "modelSeeds": [101],
            "sequences": [
                {"protein": {"id": ["A", "B", "C"], "sequence": C3_RES3}},
                {"protein": {"id": ["D", "E", "F"], "sequence": DLL4_T2WT_MATURE}},
            ],
            "dialect": "alphafold3",
            "version": 2,
        },
    ]

    for payload in jobs:
        assert payload["dialect"] == "alphafold3"
        assert payload["version"] == 2
        assert payload["modelSeeds"] == [101]
        total_aa = 0
        seen_ids: list[str] = []
        for entry in payload["sequences"]:
            p = entry["protein"]
            ids = p["id"]
            seq = p["sequence"]
            assert not re.search(r"\s", seq)
            assert not (set(seq) - STANDARD_20_AA)
            seen_ids.extend(ids)
            total_aa += len(ids) * len(seq)
        assert seen_ids == ["A", "B", "C", "D", "E", "F"], f"Unexpected chains: {seen_ids}"
        expected_total = 2238 if payload["name"] == "dll4_c3_spy001_3x3" else 2217
        assert total_aa == expected_total, f"{payload['name']} total_aa={total_aa} != {expected_total}"

    return jobs


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _angle_deg(a: tuple[float, float, float], b: tuple[float, float, float], c: tuple[float, float, float]) -> float:
    v1 = (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    v2 = (c[0] - b[0], c[1] - b[1], c[2] - b[2])
    n1 = math.sqrt(sum(x * x for x in v1))
    n2 = math.sqrt(sum(x * x for x in v2))
    if n1 < 1e-8 or n2 < 1e-8:
        return float("nan")
    cos_t = max(-1.0, min(1.0, sum(x * y for x, y in zip(v1, v2)) / (n1 * n2)))
    return math.degrees(math.acos(cos_t))


def parse_cif_atoms(cif_path: Path) -> dict[str, dict[int, dict[str, Any]]]:
    """Parse AF3 mmCIF _atom_site into chains[chain_id][seq_id] = {'resname': str, 'atoms': dict}."""
    lines = cif_path.read_text().splitlines()
    headers: list[str] = []
    chains: dict[str, dict[int, dict[str, Any]]] = {}
    in_atom_loop = False
    for i, line in enumerate(lines):
        s = line.strip()
        if s == "loop_":
            if i + 1 < len(lines) and lines[i + 1].strip().startswith("_atom_site."):
                in_atom_loop = True
                headers = []
                continue
        if in_atom_loop:
            if s.startswith("_atom_site."):
                headers.append(s)
                continue
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_"):
                in_atom_loop = False
                continue
            parts = s.split()
            if len(parts) < len(headers):
                continue
            col = dict(zip(headers, parts))
            if col.get("group_PDB", col.get("_atom_site.group_PDB", "ATOM")) not in ("ATOM", "HETATM"):
                continue
            ch = col.get("_atom_site.label_asym_id") or col.get("_atom_site.auth_asym_id", "")
            seq_s = col.get("_atom_site.label_seq_id") or col.get("_atom_site.auth_seq_id", "")
            if not ch or not seq_s or seq_s == ".":
                continue
            seq_id = int(seq_s)
            resname = col.get("_atom_site.label_comp_id") or col.get("_atom_site.auth_comp_id", "")
            aname = col.get("_atom_site.label_atom_id") or col.get("_atom_site.auth_atom_id", "")
            el = col.get("_atom_site.type_symbol", "").upper()
            if el == "H":
                continue
            xyz = (
                float(col["_atom_site.Cartn_x"]),
                float(col["_atom_site.Cartn_y"]),
                float(col["_atom_site.Cartn_z"]),
            )
            cdict = chains.setdefault(ch, {})
            rdict = cdict.setdefault(seq_id, {"resname": resname, "atoms": {}})
            rdict["atoms"][aname] = xyz
    return chains


def _domain_min_atom_dist(
    c_chain: dict[int, dict[str, Any]],
    c_range: tuple[int, int],
    d_chain: dict[int, dict[str, Any]],
    d_range: tuple[int, int],
) -> float:
    c_pts = [
        xyz
        for r in range(c_range[0], c_range[1] + 1)
        if r in c_chain
        for xyz in c_chain[r]["atoms"].values()
    ]
    d_pts = [
        xyz
        for r in range(d_range[0], d_range[1] + 1)
        if r in d_chain
        for xyz in d_chain[r]["atoms"].values()
    ]
    if not c_pts or not d_pts:
        return float("nan")
    best = float("inf")
    for a in c_pts:
        ax, ay, az = a
        for b in d_pts:
            dx = ax - b[0]
            dy = ay - b[1]
            dz = az - b[2]
            d2 = dx * dx + dy * dy + dz * dz
            if d2 < best:
                best = d2
    return math.sqrt(best)


def analyze_prediction(pred_dir: Path, job_name: str) -> dict[str, Any]:
    """Parse summary_confidences.json + top CIF and compute 3-arm binding geometry."""
    spec = TRIAD_SPECS[job_name]
    sum_path = pred_dir / f"{job_name}_summary_confidences.json"
    cif_path = pred_dir / f"{job_name}_model.cif"
    if not sum_path.exists():
        raise FileNotFoundError(f"Missing summary_confidences: {sum_path}")
    if not cif_path.exists():
        raise FileNotFoundError(f"Missing model cif: {cif_path}")

    summary = json.loads(sum_path.read_text())
    chains = parse_cif_atoms(cif_path)
    chain_ids = ["A", "B", "C", "D", "E", "F"]
    assert all(ch in chains for ch in chain_ids), f"Missing chains in {cif_path}: {list(chains.keys())}"
    for ch in ("A", "B", "C"):
        assert len(chains[ch]) == spec["c3_len"], f"{ch} len={len(chains[ch])} != {spec['c3_len']}"
    for ch in ("D", "E", "F"):
        assert len(chains[ch]) == spec["dll4_len"], f"{ch} len={len(chains[ch])} != {spec['dll4_len']}"

    cp_iptm = summary["chain_pair_iptm"]
    c3_arms = ["A", "B", "C"]
    dll4_arms = ["D", "E", "F"]

    # Compute all 3x3 pairwise distances & ipTMs, then pick optimal 1-to-1 pairing by min d_nz_cg
    pair_matrix: dict[str, dict[str, dict[str, Any]]] = {}
    for ci, c_ch in enumerate(c3_arms):
        pair_matrix[c_ch] = {}
        rk = chains[c_ch][spec["lys_idx"]]
        re_res = chains[c_ch][spec["glu_idx"]]
        assert rk["resname"] == "LYS", f"{c_ch}:{spec['lys_idx']} is {rk['resname']}"
        assert re_res["resname"] == "GLU", f"{c_ch}:{spec['glu_idx']} is {re_res['resname']}"
        nz = rk["atoms"]["NZ"]
        glu_oes = [re_res["atoms"][k] for k in ("OE1", "OE2") if k in re_res["atoms"]]
        d_glu_lys = min(_dist(oe, nz) for oe in glu_oes)
        for di, d_ch in enumerate(dll4_arms):
            rd = chains[d_ch][spec["asx_idx"]]
            assert rd["resname"] == "ASP", f"{d_ch}:{spec['asx_idx']} is {rd['resname']}"
            cg = rd["atoms"]["CG"]
            asp_ods = [rd["atoms"][k] for k in ("OD1", "OD2") if k in rd["atoms"]]
            d_nz_cg = _dist(nz, cg)
            d_glu_asx = min(_dist(oe, od) for oe in glu_oes for od in asp_ods)
            bd_deg = _angle_deg(nz, cg, rd["atoms"]["OD1"]) if "OD1" in rd["atoms"] else float("nan")
            min_ct_dist = _domain_min_atom_dist(
                chains[c_ch], spec["catcher_range"], chains[d_ch], spec["tag_range"]
            )
            pair_matrix[c_ch][d_ch] = {
                "pair_iptm": float(cp_iptm[ci][3 + di]),
                "d_nz_cg_A": round(d_nz_cg, 3),
                "d_glu_lys_A": round(d_glu_lys, 3),
                "d_glu_asx_A": round(d_glu_asx, 3),
                "burgi_dunitz_deg": round(bd_deg, 2),
                "catcher_tag_min_atom_dist_A": round(min_ct_dist, 3),
            }

    # Optimal bijection A,B,C -> D,E,F minimizing sum(d_nz_cg_A)
    best_perm = min(
        itertools.permutations(dll4_arms),
        key=lambda perm: sum(pair_matrix[c_ch][d_ch]["d_nz_cg_A"] for c_ch, d_ch in zip(c3_arms, perm)),
    )
    arms = []
    n_docked_strict = 0
    n_docked_geom = 0
    for c_ch, d_ch in zip(c3_arms, best_perm):
        m = pair_matrix[c_ch][d_ch]
        geom_ok = m["d_nz_cg_A"] <= 10.0
        iptm_ok = m["pair_iptm"] >= 0.50
        if geom_ok:
            n_docked_geom += 1
        if geom_ok and iptm_ok:
            n_docked_strict += 1
        arms.append({"c3_chain": c_ch, "dll4_chain": d_ch, **m, "geom_docked": geom_ok, "iptm_ok": iptm_ok})

    c3_trimer_iptm = {
        "AB": round(float(cp_iptm[0][1]), 4),
        "AC": round(float(cp_iptm[0][2]), 4),
        "BC": round(float(cp_iptm[1][2]), 4),
    }

    needs_fallback = (n_docked_strict < 2)
    return {
        "job_name": job_name,
        "cif_path": str(cif_path),
        "summary_path": str(sum_path),
        "ranking_score": summary.get("ranking_score"),
        "iptm": summary.get("iptm"),
        "ptm": summary.get("ptm"),
        "fraction_disordered": summary.get("fraction_disordered"),
        "has_clash": summary.get("has_clash"),
        "c3_trimer_iptm": c3_trimer_iptm,
        "arms": arms,
        "n_arms_docked_geom_le_10A": n_docked_geom,
        "n_arms_docked_strict_iptm050_geom10A": n_docked_strict,
        "needs_independent_fallback": needs_fallback,
        "pair_matrix": pair_matrix,
    }


def build_independent_jsons_from_data(data_json_path: Path, job_name: str, out_dir: Path) -> tuple[Path, Path]:
    """Extract pre-computed MSAs/templates from _data.json into 3x C3-Catcher & 1x DLL4-Tag JSONs."""
    data = json.loads(data_json_path.read_text())
    seqs = data["sequences"]
    assert len(seqs) == 2, f"Expected 2 sequence entries in {data_json_path}, got {len(seqs)}"

    c3_entry = json.loads(json.dumps(seqs[0]))
    dll4_entry = json.loads(json.dumps(seqs[1]))
    c3_entry["protein"]["id"] = ["A", "B", "C"]
    dll4_entry["protein"]["id"] = ["A"]

    prefix = job_name.replace("_3x3", "")
    c3_name = f"{prefix}_c3_trimer"
    dll4_name = f"{prefix}_dll4_monomer"

    c3_payload = {
        "name": c3_name,
        "modelSeeds": [101],
        "sequences": [c3_entry],
        "dialect": "alphafold3",
        "version": 2,
    }
    dll4_payload = {
        "name": dll4_name,
        "modelSeeds": [101],
        "sequences": [dll4_entry],
        "dialect": "alphafold3",
        "version": 2,
    }

    out_dir.mkdir(parents=True, exist_ok=True)
    c3_path = out_dir / f"{c3_name}_data.json"
    dll4_path = out_dir / f"{dll4_name}_data.json"
    c3_path.write_text(json.dumps(c3_payload) + "\n")
    dll4_path.write_text(json.dumps(dll4_payload) + "\n")
    return c3_path, dll4_path


def main() -> None:
    ap = argparse.ArgumentParser(description="Blind Zero-Leak DLL4-C3 AF3 Prep/Analysis")
    ap.add_argument("--mode", choices=["dry-test", "prepare", "analyze", "build-independent"], required=True)
    ap.add_argument("--out-dir", type=Path, default=Path("."))
    ap.add_argument("--pred-dir", type=Path, help="AF3 output job dir containing _model.cif and _summary_confidences.json")
    ap.add_argument("--job-name", choices=list(TRIAD_SPECS.keys()))
    ap.add_argument("--data-json", type=Path, help="Step 2 _data.json for independent split")
    args = ap.parse_args()

    if args.mode == "dry-test":
        seqs = run_dry_test_assertions()
        payloads = build_af3_payloads()
        print("DRY_TEST_PASS")
        for k, v in seqs.items():
            print(f"  {k}: {len(v)} aa")
        for p in payloads:
            print(f"  JSON {p['name']}: chains={[s['protein']['id'] for s in p['sequences']]}")
    elif args.mode == "prepare":
        payloads = build_af3_payloads()
        args.out_dir.mkdir(parents=True, exist_ok=True)
        for p in payloads:
            out_p = args.out_dir / f"{p['name']}.json"
            out_p.write_text(json.dumps(p, indent=2) + "\n")
            print(f"WROTE {out_p}")
    elif args.mode == "analyze":
        if not args.pred_dir or not args.job_name:
            ap.error("--pred-dir and --job-name are required for --mode analyze")
        res = analyze_prediction(args.pred_dir, args.job_name)
        print(json.dumps(res, indent=2))
    elif args.mode == "build-independent":
        if not args.data_json or not args.job_name:
            ap.error("--data-json and --job-name are required for --mode build-independent")
        c3_p, dll4_p = build_independent_jsons_from_data(args.data_json, args.job_name, args.out_dir)
        print(f"WROTE {c3_p}")
        print(f"WROTE {dll4_p}")


if __name__ == "__main__":
    main()
