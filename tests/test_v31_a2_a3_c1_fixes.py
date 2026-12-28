#!/usr/bin/env python3
"""Unit tests for v3.1-LOCKED C1 HO=0.04, Tier A2 (Wave-9), and Tier A3 (scorers)."""
from __future__ import annotations

import json
import math
import sys
import types
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
for p in (
    str(REPO_ROOT / "scripts" / "r1_final_sprints"),
    str(REPO_ROOT / "scripts" / "r2_calibration"),
    str(REPO_ROOT / "scripts" / "option1"),
):
    if p not in sys.path:
        sys.path.insert(0, p)


def test_c1_ho_sigma_nm_config() -> None:
    r2_src = (REPO_ROOT / "scripts" / "r2_calibration" / "run_cloud_md_r2.py").read_text()
    assert "ho_sigma_nm: float = 0.1400" in r2_src
    assert "--ho-sigma-nm" in r2_src
    colab_src = (REPO_ROOT / "scripts" / "r1_final_sprints" / "run_colab_stage_md.py").read_text()
    assert 'ho_sigma_nm=float(job.get("ho_sigma_nm", 0.1400))' in colab_src
    prep_src = (REPO_ROOT / "scripts" / "r1_final_sprints" / "prepare_compact_parity_sprint.py").read_text()
    assert 'default=0.04' in prep_src

    c1_pending = sorted((REPO_ROOT / "runs" / "colab_md_queue" / "pending").glob("c1_parity_*.json"))
    assert len(c1_pending) == 24
    assert all(json.loads(p.read_text()).get("ho_sigma_nm") == 0.04 for p in c1_pending)


def test_a2_approx_tm_score_and_hp16_parse(tmp_path: Path) -> None:
    sys.modules.setdefault("gemmi", types.SimpleNamespace())
    sys.modules.setdefault("Bio", types.SimpleNamespace())
    sys.modules.setdefault("Bio.PDB", types.SimpleNamespace())
    sys.modules.setdefault("Bio.PDB.SASA", types.SimpleNamespace(ShrakeRupley=object))
    from build_wave7_af3_manifest import _parse_mpnn_seqs, approx_tm_score

    # 1. approx_tm_score invariance to 1/2/5/8-aa shift on helical+sheet trace
    t = np.linspace(0.0, 12.0 * np.pi, 104)
    ca = np.column_stack([8.0 * np.cos(t), 8.0 * np.sin(t), 1.5 * t])
    for sh in (1, 2, 5, 8):
        assert approx_tm_score(ca, ca[sh:]) >= 0.90

    # 2. _parse_mpnn_seqs parameterized for hp16 (idx_d=13, fixed_gly_pos=9)
    fa = tmp_path / "hp16.fa"
    cseq = ("AEVQLWTY" * 4) + ("AVQLWTYF" * 9) + "AV"  # 106 aa, qC ~ -4, 0 Cys/NGly/Furin
    tseq_hp16 = "AAVAKAAKGAAADAAK"  # len=16, pos9=G, pos13=D, qT=+2
    assert len(tseq_hp16) == 16 and tseq_hp16[8] == "G" and tseq_hp16[12] == "D"
    fa.write_text(f">native\n{cseq}:{tseq_hp16}\n>d1, overall_confidence=0.45\n{cseq}:{tseq_hp16}\n")
    parsed = _parse_mpnn_seqs(tmp_path, "hp16_u", idx_d=13, fixed_gly_pos=9)
    assert len(parsed) == 1


def test_a3_hygiene_p3b_pinc_and_fto(tmp_path: Path) -> None:
    for mod in ("gemmi",):
        sys.modules.setdefault(mod, types.SimpleNamespace())
    from score_v21_pipeline import check_p0_seq_hygiene_v21, evaluate_md_pillar3b_v21
    from run_af3_controls_r2 import compute_pinc
    from sprint2_utils import _nw_identity_minlen, max_20aa_window_identity

    # 1. Hygiene: N-glycan, furin, i0-2 NGN
    assert check_p0_seq_hygiene_v21("AAANLTAAA", "AHIVMVDAYKPTK", "Lys-Asp", ("A", 1), ("B", 7))[0] is False
    assert check_p0_seq_hygiene_v21("AAARKKRAA", "AHIVMVDAYKPTK", "Lys-Asp", ("A", 1), ("B", 7))[0] is False
    assert check_p0_seq_hygiene_v21("AAAAAAAAA", "AHIVMNGNYKPTK", "Lys-Asn", ("A", 1), ("B", 8))[0] is False

    # 2. Pillar 3b fail-closed on n_apo=0 and GLN E77Q
    rep = [{"mean_d_glu_leave_A": 3.1, "mean_waters_4A_nz": 0.0, "mean_n_hb_od1_triad": 0.9, "mean_n_hb_od1_prot": 0.1, "glu_res_name": "GLN"}]
    out_gln = evaluate_md_pillar3b_v21(rep * 3, "Lys-Asp", require_apo=True)
    assert out_gln["ti_md_pass"] is False
    assert out_gln["apo_guard_pass"] is False

    # 3. Badonyi sphere-intersection Pinc + asymmetric-PAE transpose + ipsae2_C2T
    conf_p = tmp_path / "conf.json"
    pae = np.full((4, 4), 2.0, dtype=float)
    pae[0, 2] = 1.0
    pae[2, 0] = 3.0
    pae[1, 3] = 20.0
    pae[3, 1] = 20.0
    cprobs = np.zeros((4, 4), dtype=float)
    cprobs[0, 2] = 0.8
    cprobs[2, 0] = 0.8
    conf_p.write_text(json.dumps({"pae": pae.tolist(), "token_chain_ids": ["A", "A", "B", "B"], "contact_probs": cprobs.tolist()}))
    pinc_val = compute_pinc(conf_p, None)
    assert math.isfinite(pinc_val) and 0.9 <= pinc_val <= 1.0

    from run_af3_controls_r2 import compute_dunbrack_ipsae_directional
    ip_d = compute_dunbrack_ipsae_directional(pae, ["A", "A", "B", "B"])
    assert "ipsae2_C2T" in ip_d and ip_d["ipsae2_C2T"] > ip_d["ipsae_C2T"]

    # 4. Import/key invariants for Wave-9, Stage-1A, and MD summary
    w9_src = (REPO_ROOT / "scripts" / "r1_final_sprints" / "build_wave9_af3_manifest.py").read_text()
    assert "from build_sprint3_diversity import" in w9_src and "score_exit_cone" in w9_src
    s1a_src = (REPO_ROOT / "scripts" / "r1_final_sprints" / "run_stage1a_v21_batch.py").read_text()
    assert "from build_sprint3_diversity import score_exit_cone" in s1a_src
    assert 'cone_res.get("catcher_exit_angle_deg"' in s1a_src
    assert "rism_yellow_flag" in s1a_src and "ppc_warn" in s1a_src
    r2_src = (REPO_ROOT / "scripts" / "r2_calibration" / "run_cloud_md_r2.py").read_text()
    assert '"ho_sigma_nm": ho_sig_val' in r2_src

    # 5. FTO affine-gap local SW min-len normalization + 20-aa window
    frag = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVVHSLAKWKRQTLGQHDFSAGEGLYTHMKALR"
    ref = "G" * 100 + frag + "A" * 100
    assert _nw_identity_minlen(frag, ref) == 1.0
    mut50 = "".join(ch if i % 2 == 0 else "W" for i, ch in enumerate(frag))
    assert _nw_identity_minlen(mut50, ref) >= 0.45
    rand106 = ("AEVQLWTY" * 4) + ("AVQLWTYF" * 9) + "AV"
    assert _nw_identity_minlen(rand106, ref) < 0.25
    assert max_20aa_window_identity(frag, ref) == 1.0

    # 6. Vectorized max_20aa_window_identity bit-exact parity vs reference triple-loop
    def _ref_win(query: str, reference: str, win: int = 20) -> float:
        qq, rr = query.strip().upper(), reference.strip().upper()
        if len(qq) < win or len(rr) < win:
            return _nw_identity_minlen(qq, rr)
        best = 0.0
        for i in range(0, len(qq) - win + 1):
            wq = qq[i : i + win]
            for j in range(0, len(rr) - win + 1):
                wr = rr[j : j + win]
                ident = sum(1 for a, b in zip(wq, wr) if a == b) / float(win)
                if ident > best:
                    best = ident
        return float(best)

    cases = [
        ("ACDEFGHIK", "ACDEFGHIKLMNPQRSTVWY", 20),  # len < 20
        ("ACDEFGHIKLMNPQRSTVWY", "ACDEFGHIKLMNPQRSTVWY", 20),  # len == 20 exact match
        ("a" * 35, "A" * 25, 20),  # identical residues, mixed case
        ("  " + frag.lower() + "  ", ref, 20),  # whitespace + lowercase
        (rand106, frag, 20),  # partial overlap
        ("MKVYVLIDALIKKQGGSGGAA", "ZZZZZMKVYVLIDALIKKQWW", 20),  # shifted window
    ]
    for q_s, r_s, w_s in cases:
        assert max_20aa_window_identity(q_s, r_s, w_s) == _ref_win(q_s, r_s, w_s)
