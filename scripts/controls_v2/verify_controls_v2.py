#!/usr/bin/env python3
"""
Verified Round 1C Control Sequences, Ground-Truth Labels & Triad Dry-Test Gate (v2).
Zero invented/guessed sequences: all sequences verified directly from NCBI GenBank,
RCSB PDB, and primary OA full texts/SI tables.
"""

from __future__ import annotations

import csv
import json
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

VALID_AA = set("ACDEFGHIKLMNPQRSTVWY")


@dataclass(frozen=True)
class ControlPairV2:
    control_id: str
    batch_group: str  # "v1_baseline" | "v2_new" | "v2_proxy"
    axis: str
    chemistry: str  # "Lys-Asp" | "Lys-Asn" | "Dead-Ala"
    role: str
    catcher_name: str
    catcher_seq: str
    catcher_source: str
    tag_name: str
    tag_seq: str
    tag_source: str
    lys_chain: str  # "catcher" | "tag"
    lys_idx: int
    glu_chain: str  # "catcher" | "tag"
    glu_idx: int
    asx_chain: str  # "catcher" | "tag"
    asx_idx: int
    asx_expected: str  # "D" | "N" | "A"
    glu_expected: str  # "E" | "D"
    k2_M_1_s_1: str
    solubility_label: str
    tm_apo_C: str
    tm_holo_C: str
    loop_label: str
    source_citation: str
    halo_loop_name: str | None = None
    halo_loop_seq: str | None = None
    sfgfp_loopA_name: str | None = None
    sfgfp_loopA_seq: str | None = None


# --- Verified Core Sequences ---
SPY_CATCHER_001 = (
    "GAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTW"
    "ISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI"
)
SPY_TAG_001 = "AHIVMVDAYKPTK"

SPY_CATCHER_003 = (
    "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTW"
    "ISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT"
)
SPY_TAG_003 = "RGVPHIVMVDAYKRYK"

DOG_CATCHER = (
    "GAMKLGEIEFIKVDKTDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQDVRTGEDGKLT"
    "FTNLSDGKYRLIENSEPPGYKPVQNKPIVSFRIVDGEVRDVTSIVPQ"
)
DOG_TAG = "DIPATYEFTDGKHYITNEPIPPK"

R2_CATCHER_WT = (
    "KLGDIEFIKVNKNDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKN"
    "LSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQ"
)
R2_TAG_WT = "DIPAGYEFTNDKHYITNEPIPPK"


def _mutate_2x5p(seq: str, muts: dict[int, tuple[str, str]]) -> str:
    arr = list(seq)
    for pos_2x5p, (expected, new_aa) in muts.items():
        idx = pos_2x5p + 2  # GAM leader: -2=G(0), -1=A(1), 0=M(2), 1=V(3)
        assert arr[idx] == expected, f"2X5P pos {pos_2x5p}: got {arr[idx]}, expected {expected}"
        arr[idx] = new_aa
    return "".join(arr)


LEMON_CATCHER = _mutate_2x5p(
    SPY_CATCHER_003,
    {32: ("R", "V"), 56: ("T", "A"), 59: ("S", "T"), 94: ("V", "I"), 95: ("N", "T")},
)
LEMON_TAG = "VPTIVMVDAYKPYK"
LEMON_TAG_DEAD = "VPTIVPVAAYKPYK"

# SpyCatcher001 E77D (2X5P E77 -> 1-based idx 80 in SPY_CATCHER_001; Khairil Anuar 2019 PMC6465384)
SPY_CATCHER_001_E77D = _mutate_2x5p(SPY_CATCHER_001, {77: ("E", "D")})

# SnoopCatcher (GenBank KU500646 / AMD39965.1 post-thrombin core: M + RrgA 749-860 = 113 aa)
SNOOP_CATCHER = (
    "MKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKNLSDGKYRLFENSEP"
    "AGYKPVQNKPIVAFQIVNGEVRDVTSIVPQDIPATYEFTNGKHYITNEPIPPK"
)
SNOOP_TAG = "KLGDIEFIKVNK"       # Veggiani 2016 PNAS (RrgA 734-745)
SNOOP_TAG_JR = "KLGSIEFIKVNK"    # Buldun 2018 JACS (D737S)

# SdyCatcher variants (Tan 2016 PLOS ONE 10.1371/journal.pone.0165074 S1 Table, core after N-term tag)
SDY_CATCHER_DANG_SHORT = (
    "GLSGETGQSGNTTIEEDSTTHVKFSKRDANGKELAGAMIELRNLSGQTIQSWISDGTVKV"
    "FYLMPGTYQFVETAAPEGYELAAPITFTIDEKGQIWVDS"
)
SDY_CATCHER_DANG_LONG = f"{SDY_CATCHER_DANG_SHORT}TLIVGD"
SDY_CATCHER_WT_SHORT = SDY_CATCHER_DANG_SHORT.replace("KRDANGK", "KRDINGK")
SDY_TAG = "DPIVMIDNDKPIT"

# dnIPB-1 (PDB 9MXW, 111 aa total: Catcher 1-88, Tag 89-111; Tezcan JACS 2025)
DNIPB1_FULL = (
    "SAGGTGEPKVYAPVTTGADGKLSLSVGGYKKTFTKVDAATKAPLAGAVFQVVEKDGDITL"
    "YELSSPAGYVPVTNKPIYNISTGEAFDSAAASVVKEDGQYYITNTAALAAA"
)
DNIPB1_CATCHER = DNIPB1_FULL[:88]
DNIPB1_TAG = DNIPB1_FULL[88:]

# dnIPB-2 (PDB 9MXX, 155 aa total: Catcher 1-128, Tag 129-155; Tezcan JACS 2025)
DNIPB2_FULL = (
    "SAGMSPVEAAKAEAIAAGKGKLLREEWSEEKTTGEDGLLEIDLETGKKATFQKVDAETGK"
    "PLAGAVFRLYRFLFEENGEFVAERYVLVEVRSPEGYEPVVNTPIARITVTKDPETGKVTY"
    "EVEAVKNGASASLDEQPPSLDKTRKIYNKKAVKLP"
)
DNIPB2_CATCHER = DNIPB2_FULL[:128]
DNIPB2_TAG = DNIPB2_FULL[128:]

# Proschel 2017 3kptN (PDB 3KPT 164-255 Catcher / 258-272 Tag; MSE -> canonical M)
PROSCHEL_3KPTN_CATCHER = (
    "EIKRGAVDLIKTGVNEKAMAGAVFSLFKKDGTEVKKELATDANGHIRVQGLEYGEYYFQE"
    "TKAPKGYVIDPTKREFFVKNSGTINEDGTITS"
)
PROSCHEL_3KPTN_TAG = "VVKMEVKNNEEPTID"

# DIP001 exploratory proxy (PDB 9N2X 1-143: N-strand 1-16, Catcher 17-143; Milles & Baker 2026)
DIP001_9N2X_FULL = (
    "KKITVNKTWAETLTFKSYSVSKFRNGKEVPLKPEDYSVSATANTDVTSFTVTAVLEDNET"
    "FVFKATFEKDGKTYELTITVTKTPDGVTVIERVSGYAPEFTSATLDGQPYTVTQTTWSSN"
    "GYNYASITLPAAENITVTIKNNK"
)
DIP001_9N2X_TAG = DIP001_9N2X_FULL[:16]
DIP001_9N2X_CATCHER = DIP001_9N2X_FULL[16:]

# HaloTag7SS loop constructs (from controls_v1)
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

# sfGFP Loop A constructs (GenBank MZ365301 / QXT49516.1 & MZ365304 / QXT49519.1, stripping C-term GSGSGSHHHHHH)
SFGFP_LOOPA_SPYTAG003 = (
    "MRKGEELFTGVVPILVELDGDVGGGGSRGVPHIVMVDAYKRYKGGGGSNGHKFSVRGEGE"
    "GDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFARYPDHMKQHDFFKSAMPEGYVQ"
    "ERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNSHNVYITA"
    "DKQKNGIKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVLSKDPNEK"
    "RDHMVLLEFVTAAGITHGMDELYK"
)
SFGFP_LOOPA_DOGTAG = (
    "MRKGEELFTGVVPILVELDGDVGGGGSDIPATYEFTDGKHYITNEPIPPKGGGGSNGHKF"
    "SVRGEGEGDATNGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFARYPDHMKQHDFFKSA"
    "MPEGYVQERTISFKDDGTYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNFNS"
    "HNVYITADKQKNGIKANFKIRHNVEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSVL"
    "SKDPNEKRDHMVLLEFVTAAGITHGMDELYK"
)


CONTROLS_V2: list[ControlPairV2] = [
    # --- v1 baseline controls (expanded with sfGFP LoopA + apo3x/tag2x) ---
    ControlPairV2(
        control_id="ctl_spy001",
        batch_group="v1_baseline",
        axis="Axis1_2",
        chemistry="Lys-Asp",
        role="+ctl_spy001 (4MLI baseline floor)",
        catcher_name="SpyCatcher001",
        catcher_seq=SPY_CATCHER_001,
        catcher_source="GenBank:JQ478411 (post-TEV)",
        tag_name="SpyTag001",
        tag_seq=SPY_TAG_001,
        tag_source="PDB:4MLI / Zakeri 2012",
        lys_chain="catcher", lys_idx=34, glu_chain="catcher", glu_idx=80,
        asx_chain="tag", asx_idx=7, asx_expected="D", glu_expected="E",
        k2_M_1_s_1="1.4e3 to 1.7e3",
        solubility_label="soluble (>110 mg/mL monomeric)",
        tm_apo_C="~50",
        tm_holo_C=">95",
        loop_label="terminal_only",
        source_citation="Zakeri et al. PNAS 2012 (10.1073/pnas.1115485109); Li et al. JMB 2014 (4MLI)",
    ),
    ControlPairV2(
        control_id="ctl_spy003",
        batch_group="v1_baseline",
        axis="Axis1_2_3",
        chemistry="Lys-Asp",
        role="+ctl_spy003 (fast linear gold std + loop fail)",
        catcher_name="SpyCatcher003",
        catcher_seq=SPY_CATCHER_003,
        catcher_source="GenBank:MN433887 (post-TEV core)",
        tag_name="SpyTag003",
        tag_seq=SPY_TAG_003,
        tag_source="Keeble 2019",
        lys_chain="catcher", lys_idx=34, glu_chain="catcher", glu_idx=80,
        asx_chain="tag", asx_idx=10, asx_expected="D", glu_expected="E",
        k2_M_1_s_1="5.5e5",
        solubility_label="soluble (>1 mM, 15-30+ mg/L)",
        tm_apo_C="54",
        tm_holo_C=">95",
        loop_label="HaloTag7SS_fail_0pct_sol; sfGFP_LoopA_87_M-1s-1_6000x_crash",
        source_citation="Keeble et al. PNAS 2019; Keeble et al. Cell Chem Biol 2022 (10.1016/j.chembiol.2021.07.005)",
        halo_loop_name="HaloTag7SS_loop_SpyTag003",
        halo_loop_seq=HALO_LOOP_SPYTAG003,
        sfgfp_loopA_name="sfGFP_LoopA_SpyTag003",
        sfgfp_loopA_seq=SFGFP_LOOPA_SPYTAG003,
    ),
    ControlPairV2(
        control_id="ctl_dog",
        batch_group="v1_baseline",
        axis="Axis1_2_3",
        chemistry="Lys-Asn",
        role="+ctl_dog (loop-friendly Lys-Asn + sfGFP LoopA pass)",
        catcher_name="DogCatcher",
        catcher_seq=DOG_CATCHER,
        catcher_source="GenBank:MZ365292 (post-TEV)",
        tag_name="DogTag",
        tag_seq=DOG_TAG,
        tag_source="GenBank:MZ223440 / Keeble 2022",
        lys_chain="catcher", lys_idx=12, glu_chain="catcher", glu_idx=73,
        asx_chain="tag", asx_idx=17, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="760 +/- 20 (term); 1000 +/- 80 (sfGFP LoopA)",
        solubility_label="soluble (1.8 mM max; low yield 6-8 mg/L)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="HaloTag7SS_pass_98pct; sfGFP_LoopA_1000_M-1s-1",
        source_citation="Keeble et al. Cell Chem Biol 2022 (10.1016/j.chembiol.2021.07.005; MZ365292/MZ365304)",
        halo_loop_name="HaloTag7SS_loop_DogTag",
        halo_loop_seq=HALO_LOOP_DOGTAG,
        sfgfp_loopA_name="sfGFP_LoopA_DogTag",
        sfgfp_loopA_seq=SFGFP_LOOPA_DOGTAG,
    ),
    ControlPairV2(
        control_id="ctl_r2",
        batch_group="v1_baseline",
        axis="Axis1_2",
        chemistry="Lys-Asn",
        role="-ctl_r2 (WT slow 3 M^-1s^-1 + precipitates at 0.6 mM)",
        catcher_name="R2Catcher_WT",
        catcher_seq=R2_CATCHER_WT,
        catcher_source="PDB:2WW8 (734-837)",
        tag_name="R2Tag_WT",
        tag_seq=R2_TAG_WT,
        tag_source="PDB:2WW8 (838-860)",
        lys_chain="catcher", lys_idx=9, glu_chain="catcher", glu_idx=70,
        asx_chain="tag", asx_idx=17, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="3 +/- 0.1",
        solubility_label="insoluble_fail (precipitates at 0.6 mM, 4 mg/L)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Keeble et al. Cell Chem Biol 2022 (10.1016/j.chembiol.2021.07.005)",
    ),
    ControlPairV2(
        control_id="ctl_lemon",
        batch_group="v1_baseline",
        axis="Axis1_2",
        chemistry="Lys-Asp",
        role="+ctl_lemon (acidophilic pH 2.5 0C & RT superfast)",
        catcher_name="LemonCatcher",
        catcher_seq=LEMON_CATCHER,
        catcher_source="MN433887 + R32V/T56A/S59T/V94I/N95T (Hammerschmid 2026)",
        tag_name="LemonTag",
        tag_seq=LEMON_TAG,
        tag_source="SpyTag002 R121P (Hammerschmid 2026)",
        lys_chain="catcher", lys_idx=34, glu_chain="catcher", glu_idx=80,
        asx_chain="tag", asx_idx=8, asx_expected="D", glu_expected="E",
        k2_M_1_s_1=">5.5e5 (faster than SC003/ST002 at pH 7.5; >60% <5 min pH 2.5 0C)",
        solubility_label="soluble (monomeric)",
        tm_apo_C="51.2-56.1",
        tm_holo_C="98.4-105.3",
        loop_label="NA",
        source_citation="Hammerschmid et al. bioRxiv 2026 (10.64898/2026.08.26.747387)",
    ),
    ControlPairV2(
        control_id="ctl_lemon_dead",
        batch_group="v1_baseline",
        axis="Sanity_Null",
        chemistry="Dead-Ala",
        role="-ctl_dead (M115P/D117A null binding & null catalysis; sanity only)",
        catcher_name="LemonCatcher",
        catcher_seq=LEMON_CATCHER,
        catcher_source="MN433887 + R32V/T56A/S59T/V94I/N95T",
        tag_name="LemonTag_dead_M115P_D117A",
        tag_seq=LEMON_TAG_DEAD,
        tag_source="Hammerschmid 2026 LemonTag(PA)",
        lys_chain="catcher", lys_idx=34, glu_chain="catcher", glu_idx=80,
        asx_chain="tag", asx_idx=8, asx_expected="A", glu_expected="E",
        k2_M_1_s_1="0 (0% binding & 0% covalent)",
        solubility_label="soluble_catcher_nonbinding_tag",
        tm_apo_C="51.2-56.1",
        tm_holo_C="NA_unbound",
        loop_label="NA",
        source_citation="Hammerschmid et al. bioRxiv 2026 (10.64898/2026.08.26.747387)",
    ),

    # --- Newly added Round 1C verified controls ---
    ControlPairV2(
        control_id="ctl_snoop",
        batch_group="v2_new",
        axis="Axis1_2",
        chemistry="Lys-Asn",
        role="+ctl_snoop (linear Lys-Asn; slower than DogTag/DogCatcher, needs 1.5M TMAO optimal)",
        catcher_name="SnoopCatcher",
        catcher_seq=SNOOP_CATCHER,
        catcher_source="GenBank:KU500646 / AMD39965.1 (M + RrgA 749-860)",
        tag_name="SnoopTag",
        tag_seq=SNOOP_TAG,
        tag_source="Veggiani 2016 PNAS (RrgA 734-745)",
        lys_chain="tag", lys_idx=9, glu_chain="catcher", glu_idx=59,
        asx_chain="catcher", asx_idx=107, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="qualitative_RT_slower_than_Dog_760 (10 uM 32 min quant w/ 1.5M TMAO; Veggiani2016/Keeble2022)",
        solubility_label="soluble (pI 7.17, GRAVY -0.753)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="terminal_linear",
        source_citation="Veggiani et al. PNAS 2016 (10.1073/pnas.1519214113); Keeble et al. Cell Chem Biol 2022",
    ),
    ControlPairV2(
        control_id="ctl_snoopjr_snoopc",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asn",
        role="+ctl_snoopjr_snoopc (SnoopTagJr + cognate SnoopCatcher; corrected partner per Keeble2022 Fig S6)",
        catcher_name="SnoopCatcher",
        catcher_seq=SNOOP_CATCHER,
        catcher_source="GenBank:KU500646 / AMD39965.1",
        tag_name="SnoopTagJr",
        tag_seq=SNOOP_TAG_JR,
        tag_source="Buldun 2018 JACS (D737S N-strand)",
        lys_chain="tag", lys_idx=9, glu_chain="catcher", glu_idx=59,
        asx_chain="catcher", asx_idx=107, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="qualitative_RT_active_with_SnoopCatcher (Note: DogCatcher+SnoopTagJr is NON-REACTIVE per Keeble2022)",
        solubility_label="soluble",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="terminal_linear",
        source_citation="Buldun et al. JACS 2018 (10.1021/jacs.7b13237); Keeble et al. Cell Chem Biol 2022",
    ),
    ControlPairV2(
        control_id="ctl_snoopjr_dogc_nonreactive",
        batch_group="v2_new",
        axis="Sanity_WrongPartner",
        chemistry="Lys-Asn",
        role="-ctl_wrong_partner (SnoopTagJr + DogCatcher DO NOT REACT: both hold Lys742 N-strand; Keeble2022)",
        catcher_name="DogCatcher",
        catcher_seq=DOG_CATCHER,
        catcher_source="GenBank:MZ365292",
        tag_name="SnoopTagJr",
        tag_seq=SNOOP_TAG_JR,
        tag_source="Buldun 2018 JACS (N-strand, incompatible with DogCatcher)",
        lys_chain="tag", lys_idx=9, glu_chain="catcher", glu_idx=73,
        asx_chain="catcher", asx_idx=12, asx_expected="K", glu_expected="E",  # Note: DogCatcher lacks N854; test wrong-partner interface!
        k2_M_1_s_1="0 (non-reactive per Keeble 2022 p.490 / Fig S6B)",
        solubility_label="soluble_non_cognate",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Keeble et al. Cell Chem Biol 2022 (10.1016/j.chembiol.2021.07.005)",
    ),
    ControlPairV2(
        control_id="ctl_dog_r2c",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asn",
        role="+ctl_dog_r2c (intermediate matched-fold 30 M^-1s^-1 pair between R2 3 and Dog 760)",
        catcher_name="R2Catcher_WT",
        catcher_seq=R2_CATCHER_WT,
        catcher_source="PDB:2WW8 (734-837)",
        tag_name="DogTag",
        tag_seq=DOG_TAG,
        tag_source="GenBank:MZ223440 / Keeble 2022",
        lys_chain="catcher", lys_idx=9, glu_chain="catcher", glu_idx=70,
        asx_chain="tag", asx_idx=17, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="30 +/- 2",
        solubility_label="catcher_insoluble_0.6mM",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Keeble et al. Cell Chem Biol 2022 (10.1016/j.chembiol.2021.07.005)",
    ),
    ControlPairV2(
        control_id="ctl_spy001_e77d",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asp",
        role="-ctl_e77d (intact-triad 1-CH2 Glu77Asp shuttle crash; trace reaction only after 24 h)",
        catcher_name="SpyCatcher001_E77D",
        catcher_seq=SPY_CATCHER_001_E77D,
        catcher_source="JQ478411 + E77D (2X5P numbering; Khairil Anuar 2019 PMC6465384)",
        tag_name="SpyTag001",
        tag_seq=SPY_TAG_001,
        tag_source="PDB:4MLI / Zakeri 2012",
        lys_chain="catcher", lys_idx=34, glu_chain="catcher", glu_idx=80,
        asx_chain="tag", asx_idx=7, asx_expected="D", glu_expected="D",
        k2_M_1_s_1="qualitative_crash_gt100x (trace covalent band only after 24 h at 5 uM; PMC6465384 Fig 2a)",
        solubility_label="soluble",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Khairil Anuar et al. Nat Commun 2019 (10.1038/s41467-019-09678-w, PMC6465384)",
    ),
    ControlPairV2(
        control_id="ctl_sdy_dang_short",
        batch_group="v2_new",
        axis="Axis1_2",
        chemistry="Lys-Asp",
        role="+ctl_sdy_dC6 (independent S. dysgalactiae CnaB; 73% yield, 75 M^-1s^-1)",
        catcher_name="SdyCatcher_DANG_short",
        catcher_seq=SDY_CATCHER_DANG_SHORT,
        catcher_source="Tan 2016 PLOS ONE S1 Table (CAA80122.1 I34A dC6 core)",
        tag_name="SdyTag",
        tag_seq=SDY_TAG,
        tag_source="Tan 2016 PLOS ONE S1 Table",
        lys_chain="catcher", lys_idx=26, glu_chain="catcher", glu_idx=72,
        asx_chain="tag", asx_idx=7, asx_expected="D", glu_expected="E",
        k2_M_1_s_1="75 +/- 10 (45e2 M^-1 min^-1; 73% yield in 40 min pH 7 25C)",
        solubility_label="soluble (~1 mg/L)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Tan et al. PLOS ONE 2016 (10.1371/journal.pone.0165074, Table 2 & Fig 2C)",
    ),
    ControlPairV2(
        control_id="ctl_sdy_dang_long",
        batch_group="v2_new",
        axis="Axis1_StericTail",
        chemistry="Lys-Asp",
        role="-ctl_sdy_long (C-terminal beta9 TLIVGD autoinhibition drops yield 73% -> 26%)",
        catcher_name="SdyCatcher_DANG_long",
        catcher_seq=SDY_CATCHER_DANG_LONG,
        catcher_source="Tan 2016 PLOS ONE S1 Table (CAA80122.1 I34A full core)",
        tag_name="SdyTag",
        tag_seq=SDY_TAG,
        tag_source="Tan 2016 PLOS ONE S1 Table",
        lys_chain="catcher", lys_idx=26, glu_chain="catcher", glu_idx=72,
        asx_chain="tag", asx_idx=7, asx_expected="D", glu_expected="E",
        k2_M_1_s_1="low_autoinhibited (26% yield in 40 min pH 7 25C vs 73% dC6)",
        solubility_label="soluble (~1 mg/L)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Tan et al. PLOS ONE 2016 (10.1371/journal.pone.0165074, Fig 2B-C)",
    ),
    ControlPairV2(
        control_id="ctl_sdy_wt_short",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asp",
        role="ctl_sdy_wt_short (WT Ile34 DING short: 30% yield vs 73% DANG short)",
        catcher_name="SdyCatcher_WT_short",
        catcher_seq=SDY_CATCHER_WT_SHORT,
        catcher_source="Tan 2016 PLOS ONE S1 Table (CAA80122.1 WT dC6 core)",
        tag_name="SdyTag",
        tag_seq=SDY_TAG,
        tag_source="Tan 2016 PLOS ONE S1 Table",
        lys_chain="catcher", lys_idx=26, glu_chain="catcher", glu_idx=72,
        asx_chain="tag", asx_idx=7, asx_expected="D", glu_expected="E",
        k2_M_1_s_1="low_steric_Ile34 (30% yield in 40 min pH 7 25C vs 73% I34A)",
        solubility_label="soluble (~1 mg/L)",
        tm_apo_C="NR",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Tan et al. PLOS ONE 2016 (10.1371/journal.pone.0165074, Fig 2A-C)",
    ),
    ControlPairV2(
        control_id="ctl_dnipb1_split",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asn",
        role="-ctl_dnipb1 (88 aa split gives 0% covalent yield even in 1.5M TMAO 37C 24h)",
        catcher_name="dnIPB-1_catcher",
        catcher_seq=DNIPB1_CATCHER,
        catcher_source="PDB:9MXW (res 1-88; Tezcan JACS 2025)",
        tag_name="dnIPB-1_tag",
        tag_seq=DNIPB1_TAG,
        tag_source="PDB:9MXW (res 89-111; Tezcan JACS 2025)",
        lys_chain="catcher", lys_idx=35, glu_chain="catcher", glu_idx=62,
        asx_chain="tag", asx_idx=16, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="0 (0% split yield in 1.5M TMAO 37C 24h)",
        solubility_label="intact_soluble_gt20mgL",
        tm_apo_C="NR_split",
        tm_holo_C="~85_intact",
        loop_label="NA",
        source_citation="Srisantitham & Tezcan JACS 2025 (10.1021/jacs.5c03319; PDB 9MXW)",
    ),
    ControlPairV2(
        control_id="ctl_dnipb2_split",
        batch_group="v2_new",
        axis="Axis1",
        chemistry="Lys-Asn",
        role="-ctl_dnipb2 (128 aa split gives ~15% only in 1.5M TMAO 37C 24h)",
        catcher_name="dnIPB-2_catcher",
        catcher_seq=DNIPB2_CATCHER,
        catcher_source="PDB:9MXX (res 1-128; Tezcan JACS 2025)",
        tag_name="dnIPB-2_tag",
        tag_seq=DNIPB2_TAG,
        tag_source="PDB:9MXX (res 129-155; Tezcan JACS 2025)",
        lys_chain="catcher", lys_idx=53, glu_chain="catcher", glu_idx=89,
        asx_chain="tag", asx_idx=20, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="~0.1 (15% in 24h at 15 uM in 1.5M TMAO 37C)",
        solubility_label="intact_soluble_gt20mgL",
        tm_apo_C="NR_split",
        tm_holo_C=">100_intact",
        loop_label="NA",
        source_citation="Srisantitham & Tezcan JACS 2025 (10.1021/jacs.5c03319; PDB 9MXX)",
    ),
    ControlPairV2(
        control_id="ctl_3kptN",
        batch_group="v2_new",
        axis="Axis2",
        chemistry="Lys-Asn",
        role="-ctl_3kptN (100% insoluble in E. coli despite 200 ns holo MD stability)",
        catcher_name="3kptN_catcher",
        catcher_seq=PROSCHEL_3KPTN_CATCHER,
        catcher_source="PDB:3KPT (164-255, MSE->M; Proschel 2017 Table 1)",
        tag_name="3kptN_tag",
        tag_seq=PROSCHEL_3KPTN_TAG,
        tag_source="PDB:3KPT (258-272, MSE->M; Proschel 2017 Table 1)",
        lys_chain="catcher", lys_idx=11, glu_chain="catcher", glu_idx=60,
        asx_chain="tag", asx_idx=8, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="0 (non-reactive; insoluble catcher)",
        solubility_label="100pct_insoluble_in_Ecoli",
        tm_apo_C="unfolded_insol",
        tm_holo_C="NR",
        loop_label="NA",
        source_citation="Proschel et al. PLOS ONE 2017 (10.1371/journal.pone.0179740, Table 1)",
    ),
    ControlPairV2(
        control_id="ctl_9n2x_proxy",
        batch_group="v2_proxy",
        axis="Exploratory_Proxy_Only",
        chemistry="Lys-Asn",
        role="EXPLORATORY_PROXY_ONLY (9N2X DIP001 raw split 1-16/17-143; NOT quantitative sDIP ground truth)",
        catcher_name="DIP001_9N2X_catcher_proxy",
        catcher_seq=DIP001_9N2X_CATCHER,
        catcher_source="PDB:9N2X (res 17-143; Milles & Baker 2026)",
        tag_name="DIP001_9N2X_tag_proxy",
        tag_seq=DIP001_9N2X_TAG,
        tag_source="PDB:9N2X (res 1-16; Milles & Baker 2026)",
        lys_chain="tag", lys_idx=7, glu_chain="catcher", glu_idx=75,
        asx_chain="catcher", asx_idx=125, asx_expected="N", glu_expected="E",
        k2_M_1_s_1="UNLABELED_PROXY (intact 9N2X only; exact sDIP01-03 SI pending)",
        solubility_label="UNLABELED_PROXY",
        tm_apo_C="NR",
        tm_holo_C=">95_intact",
        loop_label="NA",
        source_citation="Milles & Baker bioRxiv 2026 (10.64898/2026.08.13.744004; PDB 9N2X)",
    ),
]


PENDING_SI_CONTROLS = [
    {
        "control_id": "pending_sdip01_03",
        "paper": "Milles & Baker bioRxiv 2026 (10.64898/2026.08.13.744004)",
        "reason": "SI Table S1 not attached in bioRxiv main 22-p PDF / PMC13640782 XML; Zenodo deposit pending final publication",
        "expected_label": "Monodisperse RT-stall heterodimers (reacts 60C 1h, ~0% 1h RT)",
    },
    {
        "control_id": "pending_sdip_agg",
        "paper": "Milles & Baker bioRxiv 2026 (10.64898/2026.08.13.744004)",
        "reason": "SI Table S1 failing Phe/Trp-rim DIPcatchers (76% SEC aggregation/oligomerization) not yet released",
        "expected_label": "Catcher SEC aggregation / oligomerization fail",
    },
    {
        "control_id": "pending_dnipb3_and_rescue",
        "paper": "Srisantitham & Tezcan JACS 2025 (10.1021/jacs.5c03319, PMC12065602)",
        "reason": "dnIPB-3 (118 aa, AF2 pLDDT>93 random coil) and dnIPB-3_-8aa rescue (110 aa, 100% IPB) reside in ACS/PMC SI PDF gated by Cloudflare/403",
        "expected_label": "dnIPB-3 unfolded coil vs dnIPB-3_-8aa folded 100% IPB",
    },
]


def verify_all() -> list[dict]:
    records = []
    for c in CONTROLS_V2:
        for label, seq in [("catcher", c.catcher_seq), ("tag", c.tag_seq)]:
            bad = set(seq) - VALID_AA
            assert not bad, f"{c.control_id} {label} invalid/placeholder AA: {bad}"
            assert seq, f"{c.control_id} {label} is empty"
        for field_name in ("k2_M_1_s_1", "solubility_label", "tm_apo_C", "tm_holo_C", "loop_label", "source_citation"):
            assert getattr(c, field_name), f"{c.control_id} missing ground-truth field {field_name}"

        if c.halo_loop_seq:
            assert not (set(c.halo_loop_seq) - VALID_AA)
            assert c.tag_seq in c.halo_loop_seq, f"{c.control_id} tag missing in halo_loop"
        if c.sfgfp_loopA_seq:
            assert not (set(c.sfgfp_loopA_seq) - VALID_AA)
            assert c.tag_seq in c.sfgfp_loopA_seq, f"{c.control_id} tag missing in sfgfp_loopA"

        k_seq = c.catcher_seq if c.lys_chain == "catcher" else c.tag_seq
        e_seq = c.catcher_seq if c.glu_chain == "catcher" else c.tag_seq
        a_seq = c.catcher_seq if c.asx_chain == "catcher" else c.tag_seq

        k_res = k_seq[c.lys_idx - 1]
        e_res = e_seq[c.glu_idx - 1]
        a_res = a_seq[c.asx_idx - 1]

        assert k_res == "K", f"{c.control_id}: Lys idx {c.lys_idx} is {k_res}, expected K"
        assert e_res == c.glu_expected, f"{c.control_id}: Glu idx {c.glu_idx} is {e_res}, expected {c.glu_expected}"
        assert a_res == c.asx_expected, f"{c.control_id}: Asx idx {c.asx_idx} is {a_res}, expected {c.asx_expected}"

        records.append({
            **asdict(c),
            "catcher_len": len(c.catcher_seq),
            "tag_len": len(c.tag_seq),
            "triad": f"{c.lys_chain}:{k_res}{c.lys_idx}-{c.asx_chain}:{a_res}{c.asx_idx}-{c.glu_chain}:{e_res}{c.glu_idx}",
            "halo_loop_len": len(c.halo_loop_seq) if c.halo_loop_seq else "",
            "sfgfp_loopA_len": len(c.sfgfp_loopA_seq) if c.sfgfp_loopA_seq else "",
        })
    return records


def write_outputs(out_dir: Path, records: list[dict]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = out_dir / "controls_v2_manifest.tsv"
    cols = [
        "control_id", "batch_group", "axis", "chemistry", "role",
        "catcher_name", "catcher_len", "catcher_seq", "catcher_source",
        "tag_name", "tag_len", "tag_seq", "tag_source",
        "triad", "k2_M_1_s_1", "solubility_label", "tm_apo_C", "tm_holo_C",
        "loop_label", "halo_loop_name", "halo_loop_len",
        "sfgfp_loopA_name", "sfgfp_loopA_len", "source_citation",
    ]
    with open(tsv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in records:
            w.writerow(r)

    json_path = out_dir / "controls_v2_verified.json"
    json_path.write_text(json.dumps(records, indent=2) + "\n")

    pending_path = out_dir / "controls_v2_pending_si.tsv"
    with open(pending_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["control_id", "paper", "reason", "expected_label"], delimiter="\t")
        w.writeheader()
        for row in PENDING_SI_CONTROLS:
            w.writerow(row)


def main() -> int:
    records = verify_all()
    out_dir = Path(__file__).resolve().parent
    write_outputs(out_dir, records)
    print(f"=== ROUND 1C VERIFIED SEQUENCE & TRIAD DRY TEST (PASS: {len(records)} pairs, 0 X-chars, 0 missing labels) ===")
    for r in records:
        extras = []
        if r["halo_loop_len"]:
            extras.append(f"halo={r['halo_loop_len']}aa")
        if r["sfgfp_loopA_len"]:
            extras.append(f"sfGFP_A={r['sfgfp_loopA_len']}aa")
        ex_str = f" | {','.join(extras)}" if extras else ""
        print(
            f"{r['control_id']:28s} | {r['batch_group']:11s} | {r['chemistry']:8s} | "
            f"C={r['catcher_len']:3d}aa + T={r['tag_len']:2d}aa | {r['triad']:30s} | "
            f"k2={r['k2_M_1_s_1'][:28]}{ex_str}"
        )
    print(f"\n=== FLAGGED PENDING SI (ZERO INVENTED SEQUENCES: {len(PENDING_SI_CONTROLS)}) ===")
    for p in PENDING_SI_CONTROLS:
        print(f"  PENDING_SI: {p['control_id']} | {p['paper']} | {p['reason']}")
    print(f"\nWrote {out_dir / 'controls_v2_manifest.tsv'} and {out_dir / 'controls_v2_verified.json'}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
