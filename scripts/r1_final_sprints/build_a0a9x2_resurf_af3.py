#!/usr/bin/env python3
"""Build 4-variant surgical backside-only A0A9X2_Tsteer2 resurfacing AF3 manifest (MSA-enabled, 3-seed)."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import random
import re
import sys
from typing import Any, Sequence

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_exh_miner_af3_manifest import slice_paired_and_catcher_a3m  # noqa: E402

DEFAULT_OUT_DIR = Path("<DATA_ROOT>/peptide_tag/runs/a0a9x2_resurf_af3_2026-12-17/inputs")
DEFAULT_PRECURSOR_DATA_JSON = Path(
    "<DATA_ROOT>/peptide_tag/runs/exh_miner_af3_2026-12-16/msa_cache/"
    "A0A9X2H4H0_402_714340e5c692/msa_A0A9X2H4H0_402_714340e5c692/"
    "msa_A0A9X2H4H0_402_714340e5c692_data.json"
)

A0A9X2_WT_CATCHER = (
    "FSVAKELSGVDAADLADGTAFQVRYVALEPGGTVATGVLALNPDGTPASPADDFPFGTRVTLVEIAPSDDVLPPELAWTDVTWSGDTTFVIDAT"
)
TSTEER2_TAG = "HPSFKLKVTDTAQR"  # 14 aa, catalytic D10 (1-indexed), qB=+2

NGLYC_RE = re.compile(r"N[^P][ST]")
FURIN_CANON_RE = re.compile(r"R.[KR]R")
DIBASIC_RE = re.compile(r"[KR]{2}")

VARIANTS: list[dict[str, Any]] = [
    {
        "id": "A0A9X2_Tsteer2_rs6",
        "muts": {13: "Q", 28: "Q", 34: "T", 38: "T", 51: "K", 74: "Q"},
        "cseq": "FSVAKELSGVDAQDLADGTAFQVRYVAQEPGGTTATGTLALNPDGTPASPKDDFPFGTRVTLVEIAPSDDVLPQELAWTDVTWSGDTTFVIDAT",
    },
    {
        "id": "A0A9X2_Tsteer2_rs7_F56K",
        "muts": {13: "Q", 28: "Q", 34: "T", 38: "T", 51: "K", 56: "K", 74: "Q"},
        "cseq": "FSVAKELSGVDAQDLADGTAFQVRYVAQEPGGTTATGTLALNPDGTPASPKDDFPKGTRVTLVEIAPSDDVLPQELAWTDVTWSGDTTFVIDAT",
    },
    {
        "id": "A0A9X2_Tsteer2_rs8_noF56",
        "muts": {13: "K", 26: "T", 28: "Q", 34: "T", 38: "T", 40: "T", 51: "K", 74: "Q"},
        "cseq": "FSVAKELSGVDAKDLADGTAFQVRYTAQEPGGTTATGTLTLNPDGTPASPKDDFPFGTRVTLVEIAPSDDVLPQELAWTDVTWSGDTTFVIDAT",
    },
    {
        "id": "A0A9X2_Tsteer2_rs9_full",
        "muts": {13: "K", 26: "T", 28: "Q", 34: "T", 38: "T", 40: "T", 51: "K", 56: "Q", 74: "Q"},
        "cseq": "FSVAKELSGVDAKDLADGTAFQVRYTAQEPGGTTATGTLTLNPDGTPASPKDDFPQGTRVTLVEIAPSDDVLPQELAWTDVTWSGDTTFVIDAT",
    },
]


def verify_mutations_and_hygiene(cseq: str, tseq: str, muts: dict[int, str], label: str) -> None:
    chars = list(A0A9X2_WT_CATCHER)
    for pos_1idx, aa in muts.items():
        chars[pos_1idx - 1] = aa
    expected = "".join(chars)
    assert cseq == expected, f"{label}: sequence mismatch vs WT+{muts}"
    assert len(cseq) == 94 and cseq[4] == "K" and cseq[63] == "E" and cseq[62] == "V" and cseq[64] == "I"
    assert len(tseq) == 14 and tseq[9] == "D"

    for name, seq in ((f"{label}:A", cseq), (f"{label}:B", tseq)):
        assert seq.count("C") == 0, f"{name}: Cys found"
        assert not NGLYC_RE.search(seq), f"{name}: N-X-[ST] found"
        assert not FURIN_CANON_RE.search(seq), f"{name}: Furin found"
        assert not DIBASIC_RE.search(seq), f"{name}: Dibasic found"
        for motif in ("NG", "NS", "DS"):
            assert motif not in seq, f"{name}: {motif} found"
    assert cseq.count("DG") <= A0A9X2_WT_CATCHER.count("DG"), f"{label}:A: new DG motif introduced"
    assert "DG" not in tseq, f"{label}:B: DG found"


def make_same_comp_scramble(
    tag_seq: str,
    cat_pos_1idx: int = 10,
    seed: int = 42,
    exclude: Sequence[str] = (),
) -> str:
    rng = random.Random(seed)
    chars = list(tag_seq)
    orig_cat = chars[cat_pos_1idx - 1]
    excluded = set(exclude)
    for _ in range(3000):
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
            and not DIBASIC_RE.search(cand)
            and all(m not in cand for m in ("NG", "NS", "DG", "DS"))
        ):
            return cand
    raise RuntimeError(f"Could not generate clean distinct scramble for {tag_seq}")


def write_msa_af3_json(
    out_path: Path,
    job_id: str,
    chains: Sequence[tuple[str, str, str, str]],
    seeds: Sequence[int] = (101, 202, 303),
) -> None:
    """Write MSA-enabled AF3 v2 JSON with explicit unpairedMsa, pairedMsa, and templates=[]."""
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
                    "unpairedMsa": unpaired_msa,
                    "pairedMsa": paired_msa,
                    "templates": [],
                }
            }
            for ch_id, seq, unpaired_msa, paired_msa in chains
        ],
    }
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(payload) + "\n", encoding="utf-8")


def validate_resurf_af3_jsons(json_paths: Sequence[Path]) -> None:
    """Validate AF3 v2 JSONs using alphafold3 parser (allowing empty decoy B MSAs)."""
    from alphafold3.common import folding_input
    from alphafold3.data import msa as af3_msa
    from alphafold3.data import msa_identifiers

    for jp in json_paths:
        raw = jp.read_text(encoding="utf-8")
        inp = folding_input.Input.from_json(raw)
        is_scr = "_scr_v2_" in jp.stem
        for ch in inp.chains:
            if is_scr and ch.id == "B":
                assert ch.unpaired_msa == "", f"{jp.name} decoy B must have empty unpaired_msa"
                assert ch.paired_msa == "", f"{jp.name} decoy B must have empty paired_msa"
                continue
            assert ch.unpaired_msa, f"{jp.name} chain {ch.id} empty unpaired_msa"
            m_unp = af3_msa.Msa.from_a3m(
                query_sequence=ch.sequence,
                chain_poly_type="proteinChain",
                a3m=ch.unpaired_msa,
                deduplicate=False,
            )
            assert m_unp.depth >= 1
            if ch.paired_msa:
                m_pair = af3_msa.Msa.from_a3m(
                    query_sequence=ch.sequence,
                    chain_poly_type="proteinChain",
                    a3m=ch.paired_msa,
                    deduplicate=False,
                )
                assert m_pair.depth >= 1
                assert all(
                    msa_identifiers.get_identifiers(d).species_id
                    for d in m_pair.descriptions[1:]
                ), f"{jp.name} chain {ch.id} has paired_msa rows without species_id"


def build_a0a9x2_resurf_manifest(
    *,
    out_dir: Path = DEFAULT_OUT_DIR,
    precursor_data_json: Path = DEFAULT_PRECURSOR_DATA_JSON,
    precursor_a3m: str | None = None,
    seeds: Sequence[int] = (101, 202, 303),
) -> dict[str, Any]:
    out_dir.mkdir(parents=True, exist_ok=True)
    if precursor_a3m is None:
        precursor_a3m = json.loads(precursor_data_json.read_text(encoding="utf-8"))["sequences"][0]["protein"]["unpairedMsa"]

    scrs: list[str] = []
    for k in range(1, 4):
        scrs.append(make_same_comp_scramble(TSTEER2_TAG, cat_pos_1idx=10, seed=42 + k, exclude=scrs))

    jobs: list[dict[str, Any]] = []
    for v in VARIANTS:
        vid = v["id"]
        cseq = v["cseq"]
        verify_mutations_and_hygiene(cseq, TSTEER2_TAG, v["muts"], vid)
        paired_a, paired_b, cat_a3m, n_pair, n_cat = slice_paired_and_catcher_a3m(
            precursor_a3m=precursor_a3m,
            catcher_seq=cseq,
            tag_seq=TSTEER2_TAG,
            catcher_cols=(0, 94),
            tag_cols=(94, 108),
            cid=vid,
        )

        for kind, chains in (
            ("holo", [("A", cseq, cat_a3m, paired_a), ("B", TSTEER2_TAG, paired_b, paired_b)]),
            ("apo1x", [("A", cseq, cat_a3m, "")]),
            ("apo2x", [("A", cseq, cat_a3m, ""), ("B", cseq, cat_a3m, "")]),
        ):
            jid = f"{vid}_{kind}"
            jp = out_dir / f"{jid}.json"
            write_msa_af3_json(jp, jid, chains, seeds=seeds)
            jobs.append(
                {
                    "job_id": jid,
                    "variant": vid,
                    "kind": kind,
                    "n_paired_msa": n_pair,
                    "n_catcher_msa": n_cat,
                    "json_path": str(jp),
                }
            )

        for k, scr in enumerate(scrs, 1):
            jid = f"{vid}_scr_v2_{k}"
            jp = out_dir / f"{jid}.json"
            write_msa_af3_json(
                jp,
                jid,
                [("A", cseq, cat_a3m, ""), ("B", scr, "", "")],
                seeds=seeds,
            )
            jobs.append(
                {
                    "job_id": jid,
                    "variant": vid,
                    "kind": f"scr_v2_{k}",
                    "scr_seq": scr,
                    "n_paired_msa": n_pair,
                    "n_catcher_msa": n_cat,
                    "json_path": str(jp),
                }
            )

    manifest = {
        "created_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "msa_enabled": True,
        "paired_msa_mode": "precursor_sliced",
        "precursor_data_json": str(precursor_data_json),
        "seeds": list(seeds),
        "tag_seq": TSTEER2_TAG,
        "n_variants": len(VARIANTS),
        "n_jobs": len(jobs),
        "jobs": jobs,
    }
    (out_dir.parent / "a0a9x2_resurf_manifest.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    return manifest


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    ap.add_argument("--precursor-data-json", type=Path, default=DEFAULT_PRECURSOR_DATA_JSON)
    ap.add_argument("--build-af3", action="store_true")
    ap.add_argument("--validate", action="store_true")
    args = ap.parse_args()
    if args.build_af3:
        m = build_a0a9x2_resurf_manifest(
            out_dir=args.out_dir,
            precursor_data_json=args.precursor_data_json,
        )
        if args.validate:
            validate_resurf_af3_jsons([Path(j["json_path"]) for j in m["jobs"]])
        print(f"A0A9X2 resurf AF3 manifest: {m['n_jobs']} MSA jobs ({m['n_variants']} variants) -> {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
