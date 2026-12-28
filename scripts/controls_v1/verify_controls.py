#!/usr/bin/env python3
"""
Verified Tier-0 Control Sequences & Catalytic Triad Dry Test.
All sequences extracted directly from NCBI GenBank (JQ478411, MN433887, MZ365292,
MZ365294), RCSB PDB (4MLI, 2WW8, 2X5P), and primary publications in docs/.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path
import sys


@dataclass(frozen=True)
class ControlPair:
    control_id: str
    role: str
    catcher_name: str
    catcher_seq: str
    catcher_source: str
    tag_name: str
    tag_seq: str
    tag_source: str
    # 1-based indices within catcher_seq or tag_seq
    lys_chain: str  # "catcher" or "tag"
    lys_idx: int
    glu_chain: str  # "catcher" or "tag"
    glu_idx: int
    asx_chain: str  # "catcher" or "tag"
    asx_idx: int
    asx_expected: str  # "D" or "N" (or "A" for dead mutant)
    halo_loop_name: str | None = None
    halo_loop_seq: str | None = None


VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")

# Verified primary sequences:
# 1. SpyCatcher001 (JQ478411 post-TEV, 116 aa)
SPY_CATCHER_001 = (
    "GAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTW"
    "ISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI"
)
SPY_TAG_001 = "AHIVMVDAYKPTK"  # 13 aa, 4MLI/Zakeri 2012

# 2. SpyCatcher003 (MN433887 post-TEV core without C-term GSSGS cloning scar, 116 aa;
#    note MN433887 full post-TEV is 121 aa ending in GSSGS; core 116 aa matches Table 1B)
SPY_CATCHER_003 = (
    "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTW"
    "ISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT"
)
SPY_TAG_003 = "RGVPHIVMVDAYKRYK"  # 16 aa, Keeble 2019

# 3. DogCatcher (MZ365292 post-TEV, 107 aa: GAM + 104 aa core 734-837)
DOG_CATCHER = (
    "GAMKLGEIEFIKVDKTDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQDVRTGEDGKLT"
    "FTNLSDGKYRLIENSEPPGYKPVQNKPIVSFRIVDGEVRDVTSIVPQ"
)
DOG_TAG = "DIPATYEFTDGKHYITNEPIPPK"  # 23 aa, Keeble 2022 / MZ223440

# 4. R2Catcher WT (2WW8 734-837 core, 104 aa — WT ancestor before 10 DogCatcher muts;
#    precipitates at 0.6 mM due to pI 6.6/9.19!)
R2_CATCHER_WT = (
    "KLGDIEFIKVNKNDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKN"
    "LSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQ"
)
R2_TAG_WT = "DIPAGYEFTNDKHYITNEPIPPK"  # 2WW8 838-860 (23 aa)

# 5. LemonCatcher = SpyCatcher003 + R32V / T56A / S59T / V94I / N95T (2X5P numbering;
#    in 0-based SPY_CATCHER_003 where idx 3 = 2X5P pos 1: idx = pos + 2)
def _mutate_2x5p(seq: str, muts: dict[int, tuple[str, str]]) -> str:
    arr = list(seq)
    for pos_2x5p, (expected, new_aa) in muts.items():
        idx = pos_2x5p + 2  # -2=G(0), -1=A(1), 0=M(2), 1=V(3)
        assert arr[idx] == expected, f"Mismatch at 2X5P {pos_2x5p}: got {arr[idx]}, expected {expected}"
        arr[idx] = new_aa
    return "".join(arr)


LEMON_CATCHER = _mutate_2x5p(
    SPY_CATCHER_003,
    {
        32: ("R", "V"),  # R32V
        56: ("T", "A"),  # T56A
        59: ("S", "T"),  # S59T
        94: ("V", "I"),  # V94I
        95: ("N", "T"),  # N95T
    },
)
LEMON_TAG = "VPTIVMVDAYKPYK"        # 14 aa, SpyTag002 R121P
LEMON_TAG_DEAD = "VPTIVPVAAYKPYK"   # 14 aa, M115P / D117A

# 6. HaloTag7SS (mature without His6 leader MGSSHHHHHHSSG) + GSGSGS-Tag-GSGSGS at D139-E140
# From MZ365294 (skipping 13-aa MGSSHHHHHHSSG leader)
HALO_N = (
    "EIGTGFPFDPHYVEVLGERMHYVDVGPRDGTPVLFLHGNPTSSYVWRNIIPHVAPTHRSIA"
    "PDLIGMGKSDKPDLGYFFDDHVRFMDAFIEALGLEEVVLVIHDWGSALGFHWAKRNPERVK"
    "GIAFMEFIRPIPTWD"
)
HALO_C = (
    "EWPEFARETFQAFRTTDVGRKLIIDQNVFIEGTLPMGVVRPLTEVEMDHYREPFLNPVDRE"
    "PLWRFPNELPIAGEPANIVALVEEYMDWLHQSPVPKLLFWGTPGVLIPPAEAARLAKSLPN"
    "SKAVDIGPGLNLLQEDNPDLIGSEIARWLSTLEISG"
)
HALO_LOOP_DOGTAG = f"{HALO_N}GSGSGS{DOG_TAG}GSGSGS{HALO_C}"
HALO_LOOP_SPYTAG003 = f"{HALO_N}GSGSGS{SPY_TAG_003}GSGSGS{HALO_C}"


CONTROLS: list[ControlPair] = [
    ControlPair(
        control_id="ctl_spy001",
        role="+ctl_spy001 (4MLI baseline)",
        catcher_name="SpyCatcher001",
        catcher_seq=SPY_CATCHER_001,
        catcher_source="GenBank:JQ478411 (post-TEV)",
        tag_name="SpyTag001",
        tag_seq=SPY_TAG_001,
        tag_source="PDB:4MLI / Zakeri 2012",
        lys_chain="catcher",
        lys_idx=34,   # 2X5P K31 -> 1-based idx 34
        glu_chain="catcher",
        glu_idx=80,   # 2X5P E77 -> 1-based idx 80
        asx_chain="tag",
        asx_idx=7,    # AHIVMV[D]AYKPTK
        asx_expected="D",
    ),
    ControlPair(
        control_id="ctl_spy003",
        role="+ctl_spy003 (fast linear gold standard)",
        catcher_name="SpyCatcher003",
        catcher_seq=SPY_CATCHER_003,
        catcher_source="GenBank:MN433887 (post-TEV core)",
        tag_name="SpyTag003",
        tag_seq=SPY_TAG_003,
        tag_source="Keeble 2019",
        lys_chain="catcher",
        lys_idx=34,   # K31
        glu_chain="catcher",
        glu_idx=80,   # E77
        asx_chain="tag",
        asx_idx=10,   # RGVPHIVMV[D]AYKRYK
        asx_expected="D",
        halo_loop_name="HaloTag7SS_loop_SpyTag003",
        halo_loop_seq=HALO_LOOP_SPYTAG003,
    ),
    ControlPair(
        control_id="ctl_dog",
        role="+ctl_dog (loop-friendly Lys-Asn)",
        catcher_name="DogCatcher",
        catcher_seq=DOG_CATCHER,
        catcher_source="GenBank:MZ365292 (post-TEV)",
        tag_name="DogTag",
        tag_seq=DOG_TAG,
        tag_source="GenBank:MZ223440 / Keeble 2022",
        lys_chain="catcher",
        lys_idx=12,   # GAM + KLGEIEFI[K] (2WW8 K742)
        glu_chain="catcher",
        glu_idx=73,   # 2WW8 E803
        asx_chain="tag",
        asx_idx=17,   # DIPATYEFTDGKHYIT[N]EPIPPK (2WW8 N854)
        asx_expected="N",
        halo_loop_name="HaloTag7SS_loop_DogTag",
        halo_loop_seq=HALO_LOOP_DOGTAG,
    ),
    ControlPair(
        control_id="ctl_r2",
        role="-ctl_r2_insol (R2Catcher WT solubility fail at 0.6 mM)",
        catcher_name="R2Catcher_WT",
        catcher_seq=R2_CATCHER_WT,
        catcher_source="PDB:2WW8 (734-837)",
        tag_name="R2Tag_WT",
        tag_seq=R2_TAG_WT,
        tag_source="PDB:2WW8 (838-860)",
        lys_chain="catcher",
        lys_idx=9,    # KLGDIEFI[K] (2WW8 K742)
        glu_chain="catcher",
        glu_idx=70,   # 2WW8 E803
        asx_chain="tag",
        asx_idx=17,   # DIPAGYEFTNDKHYIT[N]EPIPPK (2WW8 N854)
        asx_expected="N",
    ),
    ControlPair(
        control_id="ctl_lemon",
        role="+ctl_lemon (acidophilic & RT superfast)",
        catcher_name="LemonCatcher",
        catcher_seq=LEMON_CATCHER,
        catcher_source="MN433887 + R32V/T56A/S59T/V94I/N95T (Hammerschmid 2026)",
        tag_name="LemonTag",
        tag_seq=LEMON_TAG,
        tag_source="SpyTag002 R121P (Hammerschmid 2026)",
        lys_chain="catcher",
        lys_idx=34,   # K31
        glu_chain="catcher",
        glu_idx=80,   # E77
        asx_chain="tag",
        asx_idx=8,    # VPTIVMV[D]AYKPYK
        asx_expected="D",
    ),
    ControlPair(
        control_id="ctl_lemon_dead",
        role="-ctl_dead (M115P/D117A null binding & null catalysis)",
        catcher_name="LemonCatcher",
        catcher_seq=LEMON_CATCHER,
        catcher_source="MN433887 + R32V/T56A/S59T/V94I/N95T",
        tag_name="LemonTag_dead_M115P_D117A",
        tag_seq=LEMON_TAG_DEAD,
        tag_source="Hammerschmid 2026 LemonTag(PA)",
        lys_chain="catcher",
        lys_idx=34,   # K31
        glu_chain="catcher",
        glu_idx=80,   # E77
        asx_chain="tag",
        asx_idx=8,    # VPTIVPVA[A]YKPYK (mutated D->A)
        asx_expected="A",
    ),
]


def verify_all() -> list[dict]:
    records = []
    for c in CONTROLS:
        for label, seq in [("catcher", c.catcher_seq), ("tag", c.tag_seq)]:
            bad = set(seq) - VALID_AA
            assert not bad, f"{c.control_id} {label} has invalid/unknown AA: {bad}"
        if c.halo_loop_seq:
            bad = set(c.halo_loop_seq) - VALID_AA
            assert not bad, f"{c.control_id} halo_loop has invalid AA: {bad}"
            assert c.tag_seq in c.halo_loop_seq, f"{c.control_id} tag missing in halo_loop"

        k_seq = c.catcher_seq if c.lys_chain == "catcher" else c.tag_seq
        e_seq = c.catcher_seq if c.glu_chain == "catcher" else c.tag_seq
        a_seq = c.catcher_seq if c.asx_chain == "catcher" else c.tag_seq

        k_res = k_seq[c.lys_idx - 1]
        e_res = e_seq[c.glu_idx - 1]
        a_res = a_seq[c.asx_idx - 1]

        assert k_res == "K", f"{c.control_id}: Lys idx {c.lys_idx} is {k_res}, expected K"
        assert e_res == "E", f"{c.control_id}: Glu idx {c.glu_idx} is {e_res}, expected E"
        assert a_res == c.asx_expected, (
            f"{c.control_id}: Asx idx {c.asx_idx} is {a_res}, expected {c.asx_expected}"
        )

        rec = {
            **asdict(c),
            "catcher_len": len(c.catcher_seq),
            "tag_len": len(c.tag_seq),
            "triad": f"{c.lys_chain}:{k_res}{c.lys_idx}-{c.asx_chain}:{a_res}{c.asx_idx}-{c.glu_chain}:{e_res}{c.glu_idx}",
            "halo_loop_len": len(c.halo_loop_seq) if c.halo_loop_seq else None,
        }
        records.append(rec)
    return records


def main() -> int:
    records = verify_all()
    print("=== TIER-0 VERIFIED SEQUENCE & TRIAD DRY TEST (PASS) ===")
    for r in records:
        halo_info = (
            f" | halo_loop={r['halo_loop_name']}({r['halo_loop_len']}aa)"
            if r["halo_loop_len"]
            else ""
        )
        print(
            f"{r['control_id']:15s} | {r['catcher_name']}({r['catcher_len']}aa) + "
            f"{r['tag_name']}({r['tag_len']}aa) | triad={r['triad']} | X=0{halo_info}"
        )
    if "--json" in sys.argv:
        out = Path(sys.argv[sys.argv.index("--json") + 1])
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(records, indent=2) + "\n")
        print(f"Wrote {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
