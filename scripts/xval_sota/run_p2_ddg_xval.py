#!/usr/bin/env python3
"""
Pillar 2 Fast Stability Cross-Validation on work CPU (CUDA_VISIBLE_DEVICES="").

Evaluates:
  1. StaB-ddG (stability_finetuned.pt folding_ddG & stabddg.pt binding_ddG) across:
     - 6 real mutational ladders inside N=22 (+ R2CatcherB)
     - Internal de novo probes (res3->mpnn3, res3->az01/az18/az21/QBAL14, D37C vs E61C)
  2. ThermoMPNN (ens1..3) & ThermoMPNN-D (epistatic ens1..3) on the exact same ladders & probes.
  3. SolubleMPNN (solublempnn_v_48_020.pt) & ProteinMPNN (proteinmpnn_v_48_020.pt) NLL/res
     across all N=22 (x5 apo1x models) + internal probes (saved per-residue for Pillar 3 too).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import statistics
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import Bio.PDB
import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from xval_metrics_utils import compute_classification_metrics, write_summary_tsv  # noqa: E402

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}

R2_CATCHER_B_MUTS = ["D4E", "N11D", "N13T", "N47D", "K59T", "A75P", "N92D"]

# Exact sequences for internal probes
SEQ_RES3 = "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES"
SEQ_MPNN3 = "DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKES"
SEQ_AZ01 = "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAEESKEQFIEKIKKFVEILKES"
SEQ_AZ18 = "DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKES"
SEQ_AZ21 = "DQKLQKILQKLENAQTIEQYYKAFQQLAKYLLKQFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEIKEQGDEVEAEESKEQFIEKIKKFVEILKQS"
QBAL14_MUTS = {2: "Q", 5: "Q", 6: "K", 9: "Q", 15: "Q", 19: "Q", 22: "K", 26: "Q", 33: "K", 34: "Q", 105: "Q"}


def cif_to_pdb(cif_path: Path, pdb_path: Path, keep_chains: tuple[str, ...]) -> str:
    parser = Bio.PDB.MMCIFParser(QUIET=True)
    struct = parser.get_structure("s", str(cif_path))
    model = struct[0]

    class Sel(Bio.PDB.Select):
        def accept_chain(self, chain: Bio.PDB.Chain.Chain) -> int:
            return 1 if chain.id in keep_chains else 0

        def accept_residue(self, residue: Bio.PDB.Residue.Residue) -> int:
            return 1 if residue.id[0] == " " else 0

    io = Bio.PDB.PDBIO()
    io.set_structure(struct)
    io.save(str(pdb_path), Sel())
    seq_a = ""
    if "A" in model:
        seq_a = "".join(THREE_TO_ONE.get(r.get_resname().strip(), "X") for r in model["A"].get_residues() if r.id[0] == " ")
    return seq_a


def collect_seed_cifs(pred_dir: Path, max_models: int = 5) -> list[tuple[str, Path]]:
    out: list[tuple[str, Path]] = []
    if not pred_dir.exists():
        return out
    for sdir in sorted(pred_dir.glob("seed-*_sample-*")):
        cifs = sorted(sdir.glob("*_model.cif"))
        if cifs:
            out.append((sdir.name, cifs[0]))
        if len(out) >= max_models:
            break
    if not out:
        cifs = sorted(pred_dir.glob("*_model.cif"))
        if cifs:
            out.append(("top", cifs[0]))
    return out


def seq_diff_muts(wt: str, mut: str, chain: str) -> list[str]:
    assert len(wt) == len(mut), f"Length mismatch {len(wt)} != {len(mut)}"
    return [f"{w}{chain}{i+1}{m}" for i, (w, m) in enumerate(zip(wt, mut)) if w != m]


def build_ladders_and_probes(n22_rows: list[dict[str, str]], xval_preds: Path, work_root: Path, pdb_dir: Path) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    """
    Prepare:
      1) ladder_tasks: mutational ladders & point/multi-mut probes for StaB-ddG & ThermoMPNN-D
      2) apo_struct_entries: N=22 + internal probes apo1x PDBs for SolubleMPNN / ProteinMPNN NLL
    """
    by_id = {r["control_id"]: r for r in n22_rows}
    apo_struct_entries: list[dict[str, Any]] = []

    for r in n22_rows:
        cid = r["control_id"]
        apo_dir = xval_preds / f"af3_apo_{r['apo_short_id']}"
        cifs = collect_seed_cifs(apo_dir, max_models=5)
        for mlabel, cif in cifs:
            pdb_out = pdb_dir / f"n22__{cid}__{mlabel}__apo.pdb"
            cif_to_pdb(cif, pdb_out, ("A",))
            apo_struct_entries.append({
                "group": "N22",
                "item_id": cid,
                "label_name": r["catcher_name"],
                "tier": r["tier"],
                "sol_binary_strict": 1 if int(r["sol_tier_ord"]) >= 2 else 0,
                "sol_binary_all": 1 if int(r["sol_tier_ord"]) == 3 else 0,
                "model_label": mlabel,
                "pdb_path": str(pdb_out),
            })

    # Internal apo1x probes (quarantined from N=22 AUROC)
    internal_probe_dirs = [
        ("mpnn3", "BAD_MELT_350K", 0, work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x"),
        ("res3", "GOOD_STABLE", 1, work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x"),
        ("az01", "ANTIZIP_STICKY", 1, work_root / "option1/partA_antizip/tier1_af3/preds/az01_res3_combE_K79__apo1x"),
        ("az18", "ANTIZIP_STICKY", 1, work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__apo1x"),
        ("az21", "ANTIZIP_STICKY", 1, work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__apo1x"),
        ("az31", "ANTIZIP_STICKY", 1, work_root / "option1/partA_v3/tier1_af3/preds/az31_az18_qbal6__apo1x"),
        ("v43_bb03", "COLLAPSED_TRAP", 1, work_root / "wave4c_v43/arm1b/af3_stage1/preds/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__apo1x"),
        ("az21_D37C", "CYS_HANDLE", 1, work_root / "option1/partA_v3/sidecar_af3/preds/az21_az18_qbal14__D37C__apo1x"),
        ("az21_E61C", "CYS_HANDLE", 1, work_root / "option1/partA_v3/sidecar_af3/preds/az21_az18_qbal14__E61C__apo1x"),
        ("az18_D37C", "CYS_HANDLE", 1, work_root / "option1/partA_v3/sidecar_af3/preds/az18_res3_combE_I76_K77_E78_N81D__D37C__apo1x"),
        ("az18_E61C", "CYS_HANDLE", 1, work_root / "option1/partA_v3/sidecar_af3/preds/az18_res3_combE_I76_K77_E78_N81D__E61C__apo1x"),
    ]
    for pid, ptier, pstab, pdir in internal_probe_dirs:
        cifs = collect_seed_cifs(pdir, max_models=5)
        for mlabel, cif in cifs:
            pdb_out = pdb_dir / f"probe__{pid}__{mlabel}__apo.pdb"
            cif_to_pdb(cif, pdb_out, ("A",))
            apo_struct_entries.append({
                "group": "PROBE",
                "item_id": pid,
                "label_name": pid,
                "tier": ptier,
                "sol_binary_strict": pstab,
                "sol_binary_all": pstab,
                "model_label": mlabel,
                "pdb_path": str(pdb_out),
            })

    # Helper to convert holo CIFs
    def _prep_holo_pdbs(tag_name: str, hdir: Path) -> list[tuple[str, str]]:
        out = []
        for mlabel, cif in collect_seed_cifs(hdir, max_models=5):
            pdb_out = pdb_dir / f"holo__{tag_name}__{mlabel}.pdb"
            cif_to_pdb(cif, pdb_out, ("A", "B"))
            out.append((mlabel, str(pdb_out)))
        return out

    def _get_apo_pdbs(group: str, item_id: str) -> list[tuple[str, str]]:
        return [(e["model_label"], e["pdb_path"]) for e in apo_struct_entries if e["group"] == group and e["item_id"] == item_id]

    spy001_apo = _get_apo_pdbs("N22", "ctl_spy001")
    spy001_holo = _prep_holo_pdbs("ctl_spy001", xval_preds / "af3_holo_spy001")
    spy003_apo = _get_apo_pdbs("N22", "ctl_spy003")
    spy003_holo = _prep_holo_pdbs("ctl_spy003", xval_preds / "af3_holo_spy003")
    r2_apo = _get_apo_pdbs("N22", "ctl_r2")
    dog_r2c_holo = _prep_holo_pdbs("ctl_dog_r2c", xval_preds / "af3_holo_dog_r2c")
    sdy_wt_apo = _get_apo_pdbs("N22", "ctl_sdy_wt_short")
    sdy_wt_holo = _prep_holo_pdbs("ctl_sdy_wt_short", xval_preds / "af3_holo_sdy_wt_short")

    res3_apo = _get_apo_pdbs("PROBE", "res3")
    res3_holo = _prep_holo_pdbs("res3", work_root / "wave5c_v52/arm2/af3_stage1/preds/w5c_arm2B_s1_res3_E86_Q91_T2__holo")
    az21_apo = _get_apo_pdbs("PROBE", "az21")
    az21_holo = _prep_holo_pdbs("az21", work_root / "option1/partA_v3/tier1_af3/preds/az21_az18_qbal14__holo")
    az18_apo = _get_apo_pdbs("PROBE", "az18")
    az18_holo = _prep_holo_pdbs("az18", work_root / "option1/partA_v2/tier1_af3/preds/az18_res3_combE_I76_K77_E78_N81D__holo")

    # Mutational ladders (real N=22 + R2CatcherB + internal probes)
    ladder_defs = [
        {
            "ladder_id": "L1_Spy001_F75V_F92A_I3Y",
            "group": "N22_LADDER",
            "zone": "ZoneB_PocketCore",
            "expected": "DESTABILIZING",
            "muts_apo": ["FA78V", "FA95A"],
            "muts_holo": ["FA78V", "FA95A", "IB3Y"],
            "apo_pdbs": spy001_apo,
            "holo_pdbs": spy001_holo,
        },
        {
            "ladder_id": "L2a_Spy001_E77D",
            "group": "N22_LADDER",
            "zone": "ZoneC_Catalytic",
            "expected": "NEUTRAL_OR_FALSE_STAB",
            "muts_apo": ["EA80D"],
            "muts_holo": ["EA80D"],
            "apo_pdbs": spy001_apo,
            "holo_pdbs": spy001_holo,
        },
        {
            "ladder_id": "L2b_Spy003_E77Q",
            "group": "N22_LADDER",
            "zone": "ZoneC_Catalytic",
            "expected": "NEUTRAL_OR_FALSE_STAB",
            "muts_apo": ["EA80Q"],
            "muts_holo": ["EA80Q"],
            "apo_pdbs": spy003_apo,
            "holo_pdbs": spy003_holo,
        },
        {
            "ladder_id": "L3_Spy001_to_Spy003",
            "group": "N22_LADDER",
            "zone": "ZoneAB_13mut",
            "expected": "STABILIZING_OR_NEUTRAL",
            "muts_apo": seq_diff_muts(by_id["ctl_spy001"]["catcher_seq"], by_id["ctl_spy003"]["catcher_seq"], "A"),
            "muts_holo": seq_diff_muts(by_id["ctl_spy001"]["catcher_seq"], by_id["ctl_spy003"]["catcher_seq"], "A"),
            "apo_pdbs": spy001_apo,
            "holo_pdbs": spy001_holo,
        },
        {
            "ladder_id": "L5a_R2_to_R2CatcherB",
            "group": "N22_LADDER",
            "zone": "ZoneA_7mut",
            "expected": "TOLERANT_SOL_RESCUE",
            "muts_apo": [m[0] + "A" + m[1:] for m in R2_CATCHER_B_MUTS],
            "muts_holo": [m[0] + "A" + m[1:] for m in R2_CATCHER_B_MUTS],
            "apo_pdbs": r2_apo,
            "holo_pdbs": dog_r2c_holo,
        },
        {
            "ladder_id": "L5b_R2_to_DogCatcher",
            "group": "N22_LADDER",
            "zone": "ZoneAB_10mut",
            "expected": "TOLERANT_SOL_AND_BIND",
            "muts_apo": seq_diff_muts(by_id["ctl_dog_r2c"]["catcher_seq"], by_id["ctl_dog"]["catcher_seq"][3:], "A"),
            "muts_holo": seq_diff_muts(by_id["ctl_dog_r2c"]["catcher_seq"], by_id["ctl_dog"]["catcher_seq"][3:], "A"),
            "apo_pdbs": r2_apo,
            "holo_pdbs": dog_r2c_holo,
        },
        {
            "ladder_id": "L6_SdyWT_to_DANG",
            "group": "N22_LADDER",
            "zone": "ZoneB_I34A",
            "expected": "NEUTRAL_STERIC_RELIEF",
            "muts_apo": seq_diff_muts(by_id["ctl_sdy_wt_short"]["catcher_seq"], by_id["ctl_sdy_dang_short"]["catcher_seq"], "A"),
            "muts_holo": seq_diff_muts(by_id["ctl_sdy_wt_short"]["catcher_seq"], by_id["ctl_sdy_dang_short"]["catcher_seq"], "A"),
            "apo_pdbs": sdy_wt_apo,
            "holo_pdbs": sdy_wt_holo,
        },
        # Quarantined internal probes
        {
            "ladder_id": "P_res3_to_mpnn3",
            "group": "PROBE_LADDER",
            "zone": "Core_14mut_350Kmelt",
            "expected": "DESTABILIZING",
            "muts_apo": seq_diff_muts(SEQ_RES3, SEQ_MPNN3, "A"),
            "muts_holo": seq_diff_muts(SEQ_RES3, SEQ_MPNN3, "A"),
            "apo_pdbs": res3_apo,
            "holo_pdbs": res3_holo,
        },
        {
            "ladder_id": "P_res3_to_az01",
            "group": "PROBE_LADDER",
            "zone": "b3b4_5mut",
            "expected": "TOLERANT",
            "muts_apo": seq_diff_muts(SEQ_RES3, SEQ_AZ01, "A"),
            "muts_holo": seq_diff_muts(SEQ_RES3, SEQ_AZ01, "A"),
            "apo_pdbs": res3_apo,
            "holo_pdbs": res3_holo,
        },
        {
            "ladder_id": "P_res3_to_az18",
            "group": "PROBE_LADDER",
            "zone": "b3b4_9mut",
            "expected": "TOLERANT",
            "muts_apo": seq_diff_muts(SEQ_RES3, SEQ_AZ18, "A"),
            "muts_holo": seq_diff_muts(SEQ_RES3, SEQ_AZ18, "A"),
            "apo_pdbs": res3_apo,
            "holo_pdbs": res3_holo,
        },
        {
            "ladder_id": "P_res3_to_az21_QBAL14",
            "group": "PROBE_LADDER",
            "zone": "QBAL14_b3b4_19mut",
            "expected": "TOLERANT_OR_STABILIZING",
            "muts_apo": seq_diff_muts(SEQ_RES3, SEQ_AZ21, "A"),
            "muts_holo": seq_diff_muts(SEQ_RES3, SEQ_AZ21, "A"),
            "apo_pdbs": res3_apo,
            "holo_pdbs": res3_holo,
        },
        {
            "ladder_id": "P_res3_to_QBAL11_only",
            "group": "PROBE_LADDER",
            "zone": "ZoneA_Backside_11mut",
            "expected": "STABILIZING_OR_NEUTRAL",
            "muts_apo": [f"{SEQ_RES3[pos-1]}A{pos}{aa}" for pos, aa in sorted(QBAL14_MUTS.items()) if SEQ_RES3[pos-1] != aa],
            "muts_holo": [f"{SEQ_RES3[pos-1]}A{pos}{aa}" for pos, aa in sorted(QBAL14_MUTS.items()) if SEQ_RES3[pos-1] != aa],
            "apo_pdbs": res3_apo,
            "holo_pdbs": res3_holo,
        },
        {
            "ladder_id": "P_az21_D37C",
            "group": "PROBE_LADDER",
            "zone": "CysHandle_D37C",
            "expected": "TOLERANT",
            "muts_apo": ["DA37C"],
            "muts_holo": ["DA37C"],
            "apo_pdbs": az21_apo,
            "holo_pdbs": az21_holo,
        },
        {
            "ladder_id": "P_az21_E61C",
            "group": "PROBE_LADDER",
            "zone": "CysHandle_E61C",
            "expected": "TOLERANT",
            "muts_apo": ["EA61C"],
            "muts_holo": ["EA61C"],
            "apo_pdbs": az21_apo,
            "holo_pdbs": az21_holo,
        },
        {
            "ladder_id": "P_az18_D37C",
            "group": "PROBE_LADDER",
            "zone": "CysHandle_D37C",
            "expected": "TOLERANT",
            "muts_apo": ["DA37C"],
            "muts_holo": ["DA37C"],
            "apo_pdbs": az18_apo,
            "holo_pdbs": az18_holo,
        },
        {
            "ladder_id": "P_az18_E61C",
            "group": "PROBE_LADDER",
            "zone": "CysHandle_E61C",
            "expected": "TOLERANT",
            "muts_apo": ["EA61C"],
            "muts_holo": ["EA61C"],
            "apo_pdbs": az18_apo,
            "holo_pdbs": az18_holo,
        },
    ]
    return apo_struct_entries, ladder_defs


def run_stabddg_worker(tasks: list[dict[str, Any]], stabddg_py: str, mc_samples: int = 10) -> dict[str, Any]:
    """Run StaB-ddG (folding_ddG + binding_ddG) strictly on CPU."""
    helper = r"""
import json, os, sys, time, torch
os.environ["CUDA_VISIBLE_DEVICES"] = ""
torch.set_num_threads(16)
sys.path.insert(0, "<DATA_ROOT>/pd/tools/StaB-ddG")
from stabddg.mpnn_utils import ProteinMPNN, parse_PDB
from stabddg.model import StaBddG

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_TO_IDX = {a: i for i, a in enumerate(ALPHABET)}

def load_model(ckpt_path, noise_level=0.1):
    pmpnn = ProteinMPNN(node_features=128, edge_features=128, hidden_dim=128,
                        num_encoder_layers=3, num_decoder_layers=3, k_neighbors=48,
                        dropout=0.0, augment_eps=0.0)
    ck = torch.load(ckpt_path, map_location="cpu")
    pmpnn.load_state_dict(ck["model_state_dict"] if "model_state_dict" in ck else ck)
    m = StaBddG(pmpnn=pmpnn, use_antithetic_variates=True, noise_level=noise_level, device="cpu")
    m.eval()
    return m

def apply_muts_to_domain(dom, muts, chain_filter=None):
    # dom has 'seq' and 'seq_chain_A', etc.
    seq_list = list(dom["seq"])
    # build chain offset map
    offsets = {}
    cur = 0
    for ch in dom["chain_order"]:
        ch_seq = dom[f"seq_chain_{ch}"]
        offsets[ch] = cur
        cur += len(ch_seq)
    for m in muts:
        wt, ch, pos, mt = m[0], m[1], int(m[2:-1]), m[-1]
        if chain_filter and ch not in chain_filter:
            continue
        idx = offsets[ch] + (pos - 1)
        assert seq_list[idx] == wt, f"Mismatch at {m}: expected {wt}, got {seq_list[idx]}"
        seq_list[idx] = mt
    tens = torch.tensor([[AA_TO_IDX.get(a, 20) for a in seq_list]], dtype=torch.long)
    return tens

def parse_domain(pdb_path, chains):
    d = parse_PDB(pdb_path, input_chain_list=chains)[0]
    d["chain_order"] = list(chains)
    d["masked_list"] = list(chains)
    d["visible_list"] = []
    return d

payload = json.loads(sys.stdin.read())
mc = int(payload["mc_samples"])
tasks = payload["tasks"]

m_fold = load_model("<DATA_ROOT>/pd/tools/StaB-ddG/model_ckpts/stability_finetuned.pt")
m_bind = load_model("<DATA_ROOT>/pd/tools/StaB-ddG/model_ckpts/stabddg.pt")

results = {}
t0 = time.perf_counter()
n_calls = 0
for t in tasks:
    lid = t["ladder_id"]
    fold_vals, bind_vals = [], []
    torch.manual_seed(42)
    for ml, apdb in t["apo_pdbs"]:
        dom = parse_domain(apdb, ["A"])
        mut_t = apply_muts_to_domain(dom, t["muts_apo"], {"A"})
        preds = []
        with torch.no_grad():
            for _ in range(mc):
                # MegaScale dG_unfold convention -> negate so >0 = destabilizing
                preds.append(float(-m_fold.folding_ddG(dom, mut_t).item()))
        fold_vals.append(sum(preds) / len(preds))
        n_calls += 1
    for ml, hpdb in t["holo_pdbs"]:
        c_dom = parse_domain(hpdb, ["A", "B"])
        b1_dom = parse_domain(hpdb, ["A"])
        b2_dom = parse_domain(hpdb, ["B"])
        c_mut = apply_muts_to_domain(c_dom, t["muts_holo"], {"A", "B"})
        b1_mut = apply_muts_to_domain(b1_dom, t["muts_holo"], {"A"})
        b2_mut = apply_muts_to_domain(b2_dom, t["muts_holo"], {"B"})
        preds = []
        with torch.no_grad():
            for _ in range(mc):
                # SKEMPI binding convention -> negate per run_stabddg.py so >0 = destabilizing
                preds.append(float(-m_bind.binding_ddG(c_dom, b1_dom, b2_dom, c_mut, b1_mut, b2_mut).item()))
        bind_vals.append(sum(preds) / len(preds))
        n_calls += 1
    results[lid] = {"fold_vals": fold_vals, "bind_vals": bind_vals}

elapsed = time.perf_counter() - t0
print("JSON_RESULT:" + json.dumps({"results": results, "elapsed_sec": elapsed, "n_calls": n_calls}))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [stabddg_py, "-c", helper],
        input=json.dumps({"tasks": tasks, "mc_samples": mc_samples}),
        text=True,
        capture_output=True,
        env=env,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"StaB-ddG failed (rc={proc.returncode}):\n{proc.stderr}\n{proc.stdout}")
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("JSON_RESULT:"):
            return json.loads(ln[len("JSON_RESULT:"):])
    raise RuntimeError(f"StaB-ddG missing JSON_RESULT in stdout:\n{proc.stdout}\n{proc.stderr}")


def run_thermompnn_worker(tasks: list[dict[str, Any]], thermompnn_py: str) -> dict[str, Any]:
    """Run ThermoMPNN (3-ens single/additive) & ThermoMPNN-D (3-ens epistatic) on CPU."""
    helper = r"""
import json, os, sys, time, torch, numpy as np
os.environ["CUDA_VISIBLE_DEVICES"] = ""
torch.set_num_threads(16)
tdir = "<DATA_ROOT>/pd/tools/ThermoMPNN-D"
if tdir not in sys.path:
    sys.path.insert(0, tdir)
from omegaconf import OmegaConf
from thermompnn.train_thermompnn import parse_cfg
from thermompnn.trainer.v2_trainer import TransferModelPLv2, TransferModelPLv2Siamese
from thermompnn.ssm_utils import load_pdb, get_dmat
from thermompnn.datasets.dataset_utils import Mutation
from thermompnn.datasets.v2_datasets import tied_featurize_mut
from thermompnn.model.v2_model import _dist, batched_index_select

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_IDX = {a: i for i, a in enumerate(ALPHABET)}

cfg_local = OmegaConf.load(os.path.join(tdir, "examples/configs/local.yaml"))
cfg_s = parse_cfg(OmegaConf.merge(cfg_local, OmegaConf.load(os.path.join(tdir, "examples/configs/single.yaml"))))
cfg_d = parse_cfg(OmegaConf.merge(cfg_local, OmegaConf.load(os.path.join(tdir, "examples/configs/epistatic.yaml"))))

s_models = [TransferModelPLv2.load_from_checkpoint(os.path.join(tdir, f"model_weights/ThermoMPNN-ens{k}.ckpt"), cfg=cfg_s, map_location="cpu").model.eval() for k in (1, 2, 3)]
d_models = [TransferModelPLv2Siamese.load_from_checkpoint(os.path.join(tdir, f"model_weights/ThermoMPNN-D-ens{k}.ckpt"), cfg=cfg_d, map_location="cpu").model.eval() for k in (1, 2, 3)]

def single_ddg_matrix(pdb_data):
    pdb_data["mutation"] = Mutation([0], ["A"], ["A"], [0.0], "")
    X, S, mask, lengths, chain_M, chain_encoding_all, residue_idx, *_ = tied_featurize_mut([pdb_data])
    X = torch.nan_to_num(X, nan=0.0)
    S_sq = torch.squeeze(S)
    ddgs = []
    with torch.no_grad():
        for m in s_models:
            all_hid, embed, _, _ = m.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_encoding_all)
            h = torch.cat(all_hid[:cfg_s.model.num_final_layers], -1)
            h = torch.squeeze(torch.cat([h, embed], -1), 0)
            h = m.light_attention(torch.unsqueeze(h, -1))
            out = m.ddg_out(h)
            wt = batched_index_select(out, dim=-1, index=S_sq)
            ddgs.append((out - wt.expand(-1, 21)).numpy())
    return np.mean(ddgs, axis=0), S_sq.numpy()

def epistatic_pair_ddg(pdb_data, pairs):
    # pairs: list of (pos0, wt0_idx, mut0_idx, pos1, wt1_idx, mut1_idx)
    if not pairs:
        return []
    pdb_data["mutation"] = Mutation([0], ["A"], ["A"], [0.0], "")
    X, S, mask, lengths, chain_M, chain_encoding_all, residue_idx, *_ = tied_featurize_mut([pdb_data])
    X = torch.nan_to_num(X, nan=0.0)
    pos_t = torch.tensor([[p[0], p[3]] for p in pairs], dtype=torch.long)
    wt_t = torch.tensor([[p[1], p[4]] for p in pairs], dtype=torch.long)
    mut_t = torch.tensor([[p[2], p[5]] for p in pairs], dtype=torch.long)
    # Build edge indices matching run_double
    all_preds = []
    with torch.no_grad():
        for m in d_models:
            all_hid, embed, _, mpnn_edges_raw = m.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_encoding_all)
            _, E_idx_base = _dist(X[:, :, 1, :], mask)
            all_hid_c = torch.cat(all_hid[:cfg_d.model.num_final_layers], -1)
            all_hid_c = all_hid_c.expand(len(pairs), -1, -1)
            embed_exp = embed.expand(len(pairs), -1, -1)
            mut_embed = m.prot_mpnn.W_s(mut_t).permute(0, 2, 1)
            E_idx = E_idx_base.expand(len(pairs), -1, -1)
            mpnn_edges_v = mpnn_edges_raw.expand(len(pairs), -1, -1, -1)
            # edges for each pair
            edges = []
            for idx_i, idx_j in ((0, 1), (1, 0)):
                pos_a = pos_t[:, idx_i:idx_i+1]
                pos_b = pos_t[:, idx_j:idx_j+1]
                nb = torch.gather(E_idx, 1, pos_a.unsqueeze(-1).expand(-1, 1, E_idx.size(2))).squeeze(1)
                e_a = torch.gather(mpnn_edges_v, 1, pos_a.unsqueeze(-1).unsqueeze(-1).expand(-1, 1, mpnn_edges_v.size(2), mpnn_edges_v.size(3))).squeeze(1)
                match = (nb == pos_b)
                edge = torch.zeros(len(pairs), e_a.size(-1))
                rows, cols = torch.where(match)
                edge[rows] = e_a[rows, cols]
                edges.append(edge)
            mpnn_edges = torch.stack(edges, dim=-1)
            final_embed = []
            for i in range(2):
                cp = pos_t[:, i:i+1]
                gs = torch.gather(all_hid_c, 1, cp.unsqueeze(-1).expand(-1, 1, all_hid_c.size(2))).squeeze(1)
                gq = torch.gather(embed_exp, 1, cp.unsqueeze(-1).expand(-1, 1, embed_exp.size(2))).squeeze(1)
                if cfg_d.model.mutant_embedding:
                    gq = gq - mut_embed[:, :, i]
                ge = torch.cat([gs, gq], -1)
                if cfg_d.model.edges:
                    ge = torch.cat([ge, mpnn_edges[:, :, i]], -1)
                final_embed.append(ge)
            fe = m.light_attention(torch.stack(final_embed, dim=0))
            embAB = torch.cat((fe[0], fe[1]), dim=-1)
            embBA = torch.cat((fe[1], fe[0]), dim=-1)
            out = 0.5 * (m.ddg_out(embAB) + m.ddg_out(embBA)).squeeze(-1)
            all_preds.append(out.numpy())
    return np.mean(all_preds, axis=0).tolist()

payload = json.loads(sys.stdin.read())
tasks = payload["tasks"]
t0 = time.perf_counter()
results = {}
n_calls = 0
for t in tasks:
    lid = t["ladder_id"]
    muts = t["muts_apo"]
    single_sums = []
    epi_vals = []
    for ml, apdb in t["apo_pdbs"]:
        pdata = load_pdb(apdb, ["A"])
        dmat = get_dmat(pdata)
        smat, S_np = single_ddg_matrix(pdata)
        parsed = []
        s_sum = 0.0
        for m in muts:
            wt, ch, pos, mt = m[0], m[1], int(m[2:-1]), m[-1]
            p0 = pos - 1
            assert ALPHABET[S_np[p0]] == wt, f"ThermoMPNN mismatch {m} vs {ALPHABET[S_np[p0]]}"
            s_sum += float(smat[p0, AA_IDX[mt]])
            parsed.append((p0, AA_IDX[wt], AA_IDX[mt]))
        single_sums.append(s_sum)
        # Check epistatic pairs within 8.0 A (for k==2, always evaluate direct pair!)
        pairs = []
        for i in range(len(parsed)):
            for j in range(i + 1, len(parsed)):
                p1, w1, m1 = parsed[i]
                p2, w2, m2 = parsed[j]
                if len(parsed) == 2 or dmat[p1, p2] <= 8.0:
                    pairs.append((p1, w1, m1, p2, w2, m2))
        if pairs:
            p_preds = epistatic_pair_ddg(pdata, pairs)
            if len(parsed) == 2:
                epi_vals.append(float(p_preds[0]))
            else:
                # max destabilizing pair among close contacts
                epi_vals.append(float(max(p_preds)))
        n_calls += 1
    results[lid] = {"thermompnn_add_ddg": single_sums, "thermompnn_d_epi_ddg": epi_vals}

elapsed = time.perf_counter() - t0
print("JSON_RESULT:" + json.dumps({"results": results, "elapsed_sec": elapsed, "n_calls": n_calls}))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [thermompnn_py, "-c", helper],
        input=json.dumps({"tasks": tasks}),
        text=True,
        capture_output=True,
        env=env,
        cwd="<DATA_ROOT>/pd/tools/ThermoMPNN-D",
    )
    if proc.returncode != 0:
        raise RuntimeError(f"ThermoMPNN-D failed (rc={proc.returncode}):\n{proc.stderr}\n{proc.stdout}")
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("JSON_RESULT:"):
            return json.loads(ln[len("JSON_RESULT:"):])
    raise RuntimeError(f"ThermoMPNN-D missing JSON_RESULT in stdout:\n{proc.stdout}\n{proc.stderr}")


def run_mpnn_nll_worker(entries: list[dict[str, Any]], mpnn_py: str, n_batches: int = 5) -> dict[str, Any]:
    """Run SolubleMPNN & ProteinMPNN autoregressive per-residue scoring on CPU."""
    helper = r"""
import json, os, sys, time, torch, numpy as np
os.environ["CUDA_VISIBLE_DEVICES"] = ""
torch.set_num_threads(16)
sys.path.insert(0, "<DATA_ROOT>/pd/tools/LigandMPNN")
from data_utils import featurize, parse_PDB, restype_int_to_str
from model_utils import ProteinMPNN

def load_mpnn(ckpt_path, model_type):
    ck = torch.load(ckpt_path, map_location="cpu")
    m = ProteinMPNN(
        node_features=128, edge_features=128, hidden_dim=128,
        num_encoder_layers=3, num_decoder_layers=3,
        k_neighbors=ck["num_edges"], device="cpu",
        atom_context_num=1, model_type=model_type,
        ligand_mpnn_use_side_chain_context=False,
    )
    m.load_state_dict(ck["model_state_dict"])
    m.eval()
    return m

def score_pdb(model, pdb_path, model_type, n_batches):
    pdict, *_ = parse_PDB(pdb_path, device="cpu", chains=["A"], parse_all_atoms=False, parse_atoms_with_zero_occupancy=False)
    pdict["chain_mask"] = torch.ones(len(pdict["R_idx"]), dtype=torch.int32)
    fdict = featurize(pdict, cutoff_for_score=8.0, use_atom_context=0, number_of_ligand_atoms=1, model_type=model_type)
    fdict["batch_size"] = n_batches
    fdict["symmetry_residues"] = [[]]
    torch.manual_seed(42)
    fdict["randn"] = torch.randn([n_batches, fdict["mask"].shape[1]], device="cpu")
    with torch.no_grad():
        sd = model.score(fdict, use_sequence=True)
    lp = sd["log_probs"].mean(dim=0).numpy()  # [L, 21]
    nat = fdict["S"][0].numpy()               # [L]
    ridx = [int(x) for x in pdict["R_idx"].numpy()]
    per_res_ll = [float(lp[i, nat[i]]) for i in range(len(nat))]
    return ridx, per_res_ll

payload = json.loads(sys.stdin.read())
entries = payload["entries"]
n_batches = int(payload["n_batches"])

m_sol = load_mpnn("<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/solublempnn_v_48_020.pt", "soluble_mpnn")
m_pmp = load_mpnn("<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/proteinmpnn_v_48_020.pt", "protein_mpnn")

t0 = time.perf_counter()
out = {}
for e in entries:
    pdb_p = e["pdb_path"]
    ridx, ll_sol = score_pdb(m_sol, pdb_p, "soluble_mpnn", n_batches)
    _, ll_pmp = score_pdb(m_pmp, pdb_p, "protein_mpnn", n_batches)
    nll_sol = [-x for x in ll_sol]
    nll_pmp = [-x for x in ll_pmp]
    k10 = max(1, int(round(0.10 * len(nll_sol))))
    worst10 = float(np.mean(sorted(nll_sol, reverse=True)[:k10]))
    out[pdb_p] = {
        "ridx": ridx,
        "ll_sol": ll_sol,
        "ll_pmp": ll_pmp,
        "mean_nll_solmpnn": float(np.mean(nll_sol)),
        "mean_nll_pmpnn": float(np.mean(nll_pmp)),
        "worst10_nll_solmpnn": worst10,
        "mean_delta_ll_sol": float(np.mean([a - b for a, b in zip(ll_sol, ll_pmp)])),
    }
elapsed = time.perf_counter() - t0
print("JSON_RESULT:" + json.dumps({"results": out, "elapsed_sec": elapsed, "n_structs": len(entries)}))
"""
    env = dict(os.environ)
    env["CUDA_VISIBLE_DEVICES"] = ""
    proc = subprocess.run(
        [mpnn_py, "-c", helper],
        input=json.dumps({"entries": entries, "n_batches": n_batches}),
        text=True,
        capture_output=True,
        env=env,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"MPNN NLL failed (rc={proc.returncode}):\n{proc.stderr}\n{proc.stdout}")
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("JSON_RESULT:"):
            return json.loads(ln[len("JSON_RESULT:"):])
    raise RuntimeError(f"MPNN NLL missing JSON_RESULT in stdout:\n{proc.stdout}\n{proc.stderr}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n22-tsv", default="<DATA_ROOT>/peptide_tag/scripts/xval_optionA/xval_panel_n22.tsv")
    ap.add_argument("--xval-preds", default="<DATA_ROOT>/peptide_tag/xval_tier1/af3_preds")
    ap.add_argument("--work-root", default="<DATA_ROOT>/peptide_tag")
    ap.add_argument("--out-dir", default="<DATA_ROOT>/peptide_tag/results/xval_sota")
    ap.add_argument("--stabddg-py", default="<DATA_ROOT>/miniforge3/envs/stabddg/bin/python")
    ap.add_argument("--thermompnn-py", default="<DATA_ROOT>/miniforge3/envs/thermompnn/bin/python")
    ap.add_argument("--mpnn-py", default="<DATA_ROOT>/miniforge3/envs/mpnn/bin/python")
    args = ap.parse_args()

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    with Path(args.n22_tsv).open() as fh:
        n22_rows = list(csv.DictReader(fh, delimiter="\t"))

    with tempfile.TemporaryDirectory(prefix="p2_xval_") as td_str:
        td = Path(td_str)
        apo_entries, ladder_defs = build_ladders_and_probes(
            n22_rows, Path(args.xval_preds), Path(args.work_root), td
        )
        print(f"[P2] Prepared {len(apo_entries)} apo structures and {len(ladder_defs)} mutational ladders/probes", flush=True)

        print("[P2] Running SolubleMPNN + ProteinMPNN NLL on CPU...", flush=True)
        mpnn_res = run_mpnn_nll_worker(apo_entries, args.mpnn_py, n_batches=5)
        print(f"[P2] SolubleMPNN/ProteinMPNN done in {mpnn_res['elapsed_sec']:.2f}s ({mpnn_res['n_structs']} structs)", flush=True)

        # Save per-residue MPNN scores immediately so Pillar 3 can consume them
        per_res_export: dict[str, Any] = {}
        by_item: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
        for e in apo_entries:
            sc = mpnn_res["results"][e["pdb_path"]]
            key = f"{e['group']}::{e['item_id']}::{e['model_label']}"
            per_res_export[key] = {
                "ridx": sc["ridx"],
                "ll_sol": sc["ll_sol"],
                "ll_pmp": sc["ll_pmp"],
                "mean_nll_solmpnn": sc["mean_nll_solmpnn"],
                "mean_nll_pmpnn": sc["mean_nll_pmpnn"],
                "worst10_nll_solmpnn": sc["worst10_nll_solmpnn"],
                "mean_delta_ll_sol": sc["mean_delta_ll_sol"],
            }
            by_item[(e["group"], e["item_id"])].append({**e, **sc})
        (out_dir / "mpnn_per_res_scores.json").write_text(json.dumps(per_res_export))

        print("[P2] Running ThermoMPNN + ThermoMPNN-D on CPU...", flush=True)
        tmpnn_res = run_thermompnn_worker(ladder_defs, args.thermompnn_py)
        print(f"[P2] ThermoMPNN-D done in {tmpnn_res['elapsed_sec']:.2f}s ({tmpnn_res['n_calls']} calls)", flush=True)

        print("[P2] Running StaB-ddG (folding_ddG + binding_ddG) on CPU...", flush=True)
        stab_res = run_stabddg_worker(ladder_defs, args.stabddg_py, mc_samples=6)
        print(f"[P2] StaB-ddG done in {stab_res['elapsed_sec']:.2f}s ({stab_res['n_calls']} calls)", flush=True)

    # Build N22 + Probe panel table
    panel_rows: list[dict[str, Any]] = []
    for (grp, iid), items in by_item.items():
        r0 = items[0]
        m_sol = float(np.mean([x["mean_nll_solmpnn"] for x in items]))
        sd_sol = float(np.std([x["mean_nll_solmpnn"] for x in items], ddof=1)) if len(items) > 1 else 0.0
        m_pmp = float(np.mean([x["mean_nll_pmpnn"] for x in items]))
        m_w10 = float(np.mean([x["worst10_nll_solmpnn"] for x in items]))
        m_dll = float(np.mean([x["mean_delta_ll_sol"] for x in items]))
        panel_rows.append({
            "group": grp,
            "item_id": iid,
            "label_name": r0["label_name"],
            "tier": r0["tier"],
            "n_models": len(items),
            "sol_binary_strict": r0["sol_binary_strict"],
            "sol_binary_all": r0["sol_binary_all"],
            "mean_nll_solmpnn": f"{m_sol:.4f}",
            "sd_nll_solmpnn": f"{sd_sol:.4f}",
            "mean_nll_pmpnn": f"{m_pmp:.4f}",
            "worst10_nll_solmpnn": f"{m_w10:.4f}",
            "mean_delta_ll_sol": f"{m_dll:.4f}",
        })

    with (out_dir / "p2_mpnn_nll_panel.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(panel_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(panel_rows)

    # Save Ladders & Probes TSV
    ladder_rows: list[dict[str, Any]] = []
    for t in ladder_defs:
        lid = t["ladder_id"]
        sr = stab_res["results"][lid]
        tr = tmpnn_res["results"][lid]
        fv = sr["fold_vals"]
        bv = sr["bind_vals"]
        tv = tr["thermompnn_add_ddg"]
        ev = tr["thermompnn_d_epi_ddg"]
        def _msd(arr):
            if not arr:
                return float("nan"), float("nan")
            return float(np.mean(arr)), (float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0)
        fm, fsd = _msd(fv)
        bm, bsd = _msd(bv)
        tm, tsd = _msd(tv)
        em, esd = _msd(ev)
        ladder_rows.append({
            "ladder_id": lid,
            "group": t["group"],
            "zone": t["zone"],
            "n_muts": len(t["muts_apo"]),
            "expected": t["expected"],
            "stabddg_fold_mean": f"{fm:.4f}" if math.isfinite(fm) else "nan",
            "stabddg_fold_sd": f"{fsd:.4f}" if math.isfinite(fsd) else "nan",
            "stabddg_bind_mean": f"{bm:.4f}" if math.isfinite(bm) else "nan",
            "stabddg_bind_sd": f"{bsd:.4f}" if math.isfinite(bsd) else "nan",
            "thermompnn_add_mean": f"{tm:.4f}" if math.isfinite(tm) else "nan",
            "thermompnn_add_sd": f"{tsd:.4f}" if math.isfinite(tsd) else "nan",
            "thermompnn_d_epi_mean": f"{em:.4f}" if math.isfinite(em) else "nan",
            "thermompnn_d_epi_sd": f"{esd:.4f}" if math.isfinite(esd) else "nan",
        })

    with (out_dir / "p2_ladders_probes.tsv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ladder_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ladder_rows)

    # Classification summary on N=22 (all22 & unique) + probes
    n22_panel = [r for r in panel_rows if r["group"] == "N22"]
    by_id_n22 = {r["control_id"]: r for r in n22_rows}
    seen_seq = set()
    n22_uniq = []
    for r in n22_panel:
        cseq = by_id_n22[r["item_id"]]["catcher_seq"]
        if cseq not in seen_seq:
            seen_seq.add(cseq)
            n22_uniq.append(r)

    rt_mpnn = mpnn_res["elapsed_sec"] / max(1, mpnn_res["n_structs"])
    rt_stab = stab_res["elapsed_sec"] / max(1, stab_res["n_calls"])
    rt_tmpnn = tmpnn_res["elapsed_sec"] / max(1, tmpnn_res["n_calls"])

    sum_rows: list[dict[str, Any]] = []
    for ds_name, sub, lab_col in [
        ("N22_all22", n22_panel, "sol_binary_strict"),
        ("N22_uniq_catcher", n22_uniq, "sol_binary_strict"),
        ("N22_all22", n22_panel, "sol_binary_all"),
        ("N22_uniq_catcher", n22_uniq, "sol_binary_all"),
    ]:
        task = "sol_strict_insol" if lab_col == "sol_binary_strict" else "sol_incl_lowyield"
        for mname, col in [
            ("SolubleMPNN_NLL_res", "mean_nll_solmpnn"),
            ("ProteinMPNN_NLL_res", "mean_nll_pmpnn"),
            ("SolubleMPNN_worst10_NLL", "worst10_nll_solmpnn"),
            ("SolubleMPNN_deltaLL_global", "mean_delta_ll_sol"),
        ]:
            vals = [float(r[col]) for r in sub]
            labs = [int(r[lab_col]) for r in sub]
            sum_rows.append(
                compute_classification_metrics(
                    vals, labs, task=task, dataset=ds_name, method=mname,
                    runtime_sec_per_struct=rt_mpnn,
                )
            )

    # Also test N22_LADDER + PROBE_LADDER destabilization vs tolerant (1=TOLERANT/GOOD, 0=DESTABILIZING/BAD)
    # Exclude ZoneC catalytic knockouts from stability veto check (or log separately!)
    non_zonec_ladders = [r for r in ladder_rows if "ZoneC" not in r["zone"]]
    labs_lad = [0 if r["expected"] == "DESTABILIZING" else 1 for r in non_zonec_ladders]
    for mname, col, rt in [
        ("StaB_ddG_fold", "stabddg_fold_mean", rt_stab),
        ("StaB_ddG_bind", "stabddg_bind_mean", rt_stab),
        ("ThermoMPNN_additive", "thermompnn_add_mean", rt_tmpnn),
        ("ThermoMPNN_D_epistatic", "thermompnn_d_epi_mean", rt_tmpnn),
    ]:
        vals = [float(r[col]) for r in non_zonec_ladders]
        sum_rows.append(
            compute_classification_metrics(
                vals, labs_lad, task="mut_stability_nonZoneC", dataset="Ladders_and_Probes",
                method=mname, runtime_sec_per_struct=rt,
            )
        )

    write_summary_tsv(out_dir / "p2_ddg_summary.tsv", sum_rows)
    print(f"[P2 DONE] Wrote {out_dir / 'p2_ddg_summary.tsv'}", flush=True)


if __name__ == "__main__":
    main()
