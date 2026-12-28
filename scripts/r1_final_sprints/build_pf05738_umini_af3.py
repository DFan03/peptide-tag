#!/usr/bin/env python3
"""
Build bare AF3 JSONs (apo1x, apo2x, sel_tag_scr_v2, holo) for the 4 ultra-mini 72-79 aa PF05738
linear C-tag hits (both native Lys-Asn and N->D engineered Lys-Asp).
"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
import json
import shutil
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from build_sprint3_diversity import _write_af3_json, has_nglyc_sequon, FURIN_CANON_RE  # noqa: E402
from build_track3b_af3_manifest import make_same_comp_scramble  # noqa: E402

TARGET_UIDS = (
    "A0A430AWX5_509",
    "A0A0A8B5T5_985",
    "A0A087ECV4_331",
    "A0A430B232_599",
)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--stage0-tsv",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/results/r1_final_sprints/exhaustive_isopeptide_stage0.tsv"),
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=Path("<DATA_ROOT>/peptide_tag/r1_final_sprints/sprint3/pf05738_umini"),
    )
    args = ap.parse_args()

    rows_by_uid: dict[str, dict[str, str]] = {}
    with args.stage0_tsv.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["uid"] in TARGET_UIDS:
                rows_by_uid[r["uid"]] = r

    missing = [u for u in TARGET_UIDS if u not in rows_by_uid]
    assert not missing, f"Missing UIDs in {args.stage0_tsv}: {missing}"

    af3_dir = args.out_dir / "af3_stage1" / "assembled_jsons"
    if af3_dir.exists():
        shutil.rmtree(af3_dir)
    af3_dir.mkdir(parents=True, exist_ok=True)

    seeds = (101, 202, 303)
    jobs: list[dict[str, Any]] = []

    for idx, uid in enumerate(TARGET_UIDS, 1):
        r = rows_by_uid[uid]
        cseq = r["catcher_seq"].strip()
        tseq_nat = r["tag_seq"].strip()
        dom_start = int(r["dom_start"])
        lys_pos = int(r["lys_res"]) - dom_start + 1
        glu_pos = int(r["glu_res"]) - dom_start + 1
        asx_pos_tag = int(r["asx_res"]) - (dom_start + len(cseq)) + 1

        assert cseq[lys_pos - 1] == "K", (uid, lys_pos, cseq[lys_pos - 1])
        assert cseq[glu_pos - 1] == "E", (uid, glu_pos, cseq[glu_pos - 1])
        assert tseq_nat[asx_pos_tag - 1] == "N", (uid, asx_pos_tag, tseq_nat[asx_pos_tag - 1])
        assert "C" not in cseq and "C" not in tseq_nat, uid
        assert not has_nglyc_sequon(cseq) and not has_nglyc_sequon(tseq_nat), uid

        tseq_n2d = tseq_nat[: asx_pos_tag - 1] + "D" + tseq_nat[asx_pos_tag:]
        assert tseq_n2d[asx_pos_tag - 1] == "D"
        assert not has_nglyc_sequon(tseq_n2d) and not FURIN_CANON_RE.search(tseq_n2d), uid

        for var_name, tseq, chem in (
            ("natKN", tseq_nat, "Lys-Asn"),
            ("n2dKD", tseq_n2d, "Lys-Asp"),
        ):
            cid = f"pf05738_{uid}_{var_name}"
            scr_seq = make_same_comp_scramble(tseq, asx_pos_tag, seed=700 + idx * 10 + (0 if var_name == "natKN" else 1))
            assert Counter(scr_seq) == Counter(tseq) and scr_seq != tseq, cid

            for em, chs in (("apo1x", [("A", cseq)]), ("apo2x", [("A", cseq), ("B", cseq)])):
                jid = f"{cid}__{em}"
                jp = af3_dir / f"{jid}.json"
                _write_af3_json(jp, jid, chs, seeds)
                jobs.append({"job_id": jid, "catcher_id": cid, "eval_mode": em, "json_path": str(jp)})

            jid_d = f"{cid}__sel_tag_scr_v2"
            jp_d = af3_dir / f"{jid_d}.json"
            _write_af3_json(jp_d, jid_d, [("A", cseq), ("B", scr_seq)], seeds)
            jobs.append({"job_id": jid_d, "catcher_id": cid, "eval_mode": "sel_tag_scr_v2", "json_path": str(jp_d)})

            jid_h = f"{cid}__holo"
            jp_h = af3_dir / f"{jid_h}.json"
            _write_af3_json(jp_h, jid_h, [("A", cseq), ("B", tseq)], seeds)
            jobs.append({
                "job_id": jid_h,
                "catcher_id": cid,
                "uid": uid,
                "variant": var_name,
                "chemistry": chem,
                "L_c": len(cseq),
                "L_T": len(tseq),
                "eval_mode": "holo",
                "lys": ["A", lys_pos],
                "asx": ["B", asx_pos_tag],
                "glu": ["A", glu_pos],
                "json_path": str(jp_h),
            })

    mpath = args.out_dir / "pf05738_umini_af3_manifest.json"
    mpath.write_text(json.dumps(jobs, indent=2) + "\n")
    print(f"PF05738 UMINI MANIFEST: {len([j for j in jobs if j['eval_mode'] == 'holo'])} variants, {len(jobs)} AF3 jobs -> {mpath}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
