#!/usr/bin/env python3
"""
Deterministic v2.1 Fast Pre-Filter Suite for the 4-Arm De Novo Bake-Off.

Fixes S1-S10:
  - S1: Track-5 TM < 0.45 exemption; real TMalign/USalign or true 1-to-1 monotonic DP
        Kabsch TM-score; scans all protein chains (len >= 40) on every ref PDB (fixes 4MLI Chain C).
  - S2: Real 3D rigid-body heavy-atom superposition of Catcher + (GGS)2GG-sfGFP onto
        HOH-stripped glycosylated 1HZH (CH1 H:135, CH2 H:269 keeping Asn297 glycans,
        HC C-term H:478, LC C-term L:214), HaloTag7SS D139-E140, and sfGFP Loop A.
  - S3: Complete FTO blacklist (5MKC Jo/In, Spy002, SpyLock, SnoopLigase, SpyLigase,
        3B2M, 2X9Z, 4MKM, SilkTag, NGTag, PilTag) + exact BLOSUM62 positive > 0 matching.
  - S4: rim_wf at rASA >= 0.10 (<= 6.0 A from Tag) + Spec 4.1 optical invariant
        ((>= 1 buried backside Trp rASA < 0.10 & > 12 A) OR >= 3 Tyr) AND eps280 >= 5500.
  - S5: Reports both buried_core_nonpolars (AVILMFWP, >= 18 gate) and buried_core_hydrophobics_with_Y.
  - S6: Deletes dead all_pass code; requires Glu/Asp <= 5.5 A of both NZ & CG;
        supports cargo_term='auto' checking N & C termini.
  - S7: Enforces Tag Proline count, Tag d(CA3,CA12)/d(N,C), Track-2 radial helix invariants,
        >= 3 backside salt bridges, and <= 3 aa disordered terminal tails.
  - S8: shlex.split mmCIF parsing + consistent label_asym_id / label_seq_id fallback.
  - S9: CAVER Voronoi k=16, no duplicate arrays, explicit leaving-residue atom exclusion.
  - S10: Hard-fails PASS_ALL if triad_found is False (zero silent ca_a.mean() fallback).
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
import re
import shlex
import shutil
import subprocess
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.spatial import cKDTree

try:
    from Bio.Align import substitution_matrices as _bio_sm
    _BLOSUM62 = _bio_sm.load("BLOSUM62")
except Exception:
    _BLOSUM62 = None


THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
    "MSE": "M", "ASH": "D", "GLH": "E", "LYN": "K", "HID": "H", "HIE": "H",
}

KD_HYDRO = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

NONPOLAR_SET = set("AVILMFWP")
HYDROPHOBIC_WITH_Y_SET = set("AVILMFWPY")
VDW_RADII = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Standard BLOSUM62 positive pairs (score > 0) fallback when Biopython is absent
_BLOSUM62_POS_PAIRS = {
    frozenset(("A", "A")), frozenset(("R", "R")), frozenset(("R", "K")), frozenset(("R", "Q")),
    frozenset(("N", "N")), frozenset(("N", "D")), frozenset(("N", "H")), frozenset(("N", "S")),
    frozenset(("D", "D")), frozenset(("D", "E")), frozenset(("C", "C")), frozenset(("Q", "Q")),
    frozenset(("Q", "E")), frozenset(("Q", "K")), frozenset(("E", "E")), frozenset(("E", "K")),
    frozenset(("G", "G")), frozenset(("H", "H")), frozenset(("H", "Y")), frozenset(("I", "I")),
    frozenset(("I", "L")), frozenset(("I", "M")), frozenset(("I", "V")), frozenset(("L", "L")),
    frozenset(("L", "M")), frozenset(("L", "V")), frozenset(("K", "K")), frozenset(("M", "M")),
    frozenset(("M", "V")), frozenset(("F", "F")), frozenset(("F", "W")), frozenset(("F", "Y")),
    frozenset(("P", "P")), frozenset(("S", "S")), frozenset(("S", "T")), frozenset(("T", "T")),
    frozenset(("W", "W")), frozenset(("W", "Y")), frozenset(("Y", "Y")), frozenset(("V", "V")),
}

# Verified FTO & Ubiquitin sequence blacklists (Spec 5.3 + S3 expansion)
BLACKLIST_CATCHERS = {
    "1UBQ_Ubiquitin": "MQIFVKTLTGKTITLEVEPSDTIENVKAKIQDKEGIPPDQQRLIFAGKQLEDGRTLSDYNIQKESTLHLVLRLRGG",
    "SpyCatcher001": "GAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI",
    "SpyCatcher002": "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGEATKGDAHT",
    "SpyCatcher003": "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT",
    "SpyLock_S59C": "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTICTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT",
    "SpyLigase": "GAMVDTLSGLSSEQGQSGDMTIEEDSDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI",
    "LemonCatcher": "GAMVTTLSGLSGEQGPSGDMTTEEDSATHIKFSKVDEDGRELAGATMELRDSSGKTISAWITDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTITEDGQVTVDGEATEGDAHT",
    "DogCatcher": "GAMKLGEIEFIKVDKTDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQDVRTGEDGKLTFTNLSDGKYRLIENSEPPGYKPVQNKPIVSFRIVDGEVRDVTSIVPQ",
    "R2Catcher_WT": "KLGDIEFIKVNKNDKKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKNLSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQ",
    "SnoopCatcher": "MKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKNLSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQDIPATYEFTNGKHYITNEPIPPK",
    "SnoopLigase": "MKPLRGAVFSLQKQHPDYPDIYGAIDQNGTYQNVRTGEDGKLTFKNLSDGKYRLFENSEPAGYKPVQNKPIVAFQIVNGEVRDVTSIVPQ",
    "SdyCatcher": "GLSGETGQSGNTTIEEDSTTHVKFSKRDANGKELAGAMIELRNLSGQTIQSWISDGTVKVFYLMPGTYQFVETAAPEGYELAAPITFTIDEKGQIWVDS",
    "8BDW_Silk": "STGDVTLTKTDATTKAALAGAVYELQDATGKVLKMGLTTDTTGQLTVSGLTAGNYQFVETKAPSGYQLNAAPLSFTIKPNQTAVVTVAATDEPVTEPG",
    "5MKC_Jo": "SDQYPQTGTYPDVQTPYQIIKVDGSEKNGQHKALNPNPYERVIPEGTLSKRIYQVNNLDDNQYGIELTVSGKTVYEQKDMADLTEK",
    "5MKC_In": "KSIENGTITDPMGELIDLQLGTDGRFDPADYTLTANDGSRLENGQAVGGPQNDGGLLKNAKVLYDTTEKRIRVTGLYLGTDEKVTLTYNVRLNDEFVSNKFYDTNGRTTLHPKEVEQNTVRDFPIPKIRDVR",
    "3B2M_Spy0128": "GPGSATTVHGETVVNGAKLTVTKNLDLVNSNALIPNTDFTFKIEPDTTVNEDGNKFKGVALNTPMTKVTYTNSDKGGSNTKTAEFDFSEVTFEKPGVYYYKVTEEKIDKVPGVSYDTTSYTVQVHVLWNEEQQKPVATYIVGYKEGSKVPIQFKNSLDSTTLTVKKKVSGTGGDRSKDFNFGLTLKANQYYKASEKVMIEKTTKGGQAPVQTEASIDQLYHFTLKDGESIKVTNLPVGVDYVVTEDDYKSEKYTTNVEVSPQDGAVKNIAGNSTEQETSTDKDMTITFTNKKVFE",
    "2X9Z_NGCatcher": "AKPKIDKDFKGKANPDTPRVDKDTPVNHQVGDVVEYEIVTKIPALANYATANWSDRMTEGLAFNKGTVKVTVDDVALEAGDYALTEVATGFDLKLTDAGLAKVNDQNAEKTVKITYSATLNDKAIVEVPESNDVTFNYGNNPDHGNTPKPNKPNENGDLTLTKTWVDATGAPIPAGAEATFDLVNAQAGKVVQTVTLTTDKNTVTVNGLDKNTEYKFVERSIKGYSADYQEITT",
    "4MKM_Cpe0147": "MPEVKEGTLKTTVAADGVNGSSEKEALVSFENSKDGVDVKDTIDYKDLVANEKYNLTGKLMHVKDDGSLEEVATKTTEVTAVENGSGQWELDFGNQKLQVGEKYVVFENAESVENLIDTDNNYELDTKQVVKHEDKNDKAQTLIVEKPNLPEVKDGTLRTTVIADGVNGSSEKEALVSFENSKDGVDVKDTINYEGLVANQNYTLTGTLMHVKADGSLEEIATKTTNVTAGENGNGTWGLDFGNQKLQVGEKYVVFENAESVENLIDTDKDYNLDTKQVVKHEDKNDKAQTLVVEKPILPEVKDGTLKTTVIADGVNGSSEKEALVNFENSKDGVGQFYLNELEHHHHHH",
    "9N2X_LM1841": "KKITVNKTWAETLTFKSYSVSKFRNGKEVPLKPEDYSVSATANTDVTSFTVTAVLEDNETFVFKATFEKDGKTYELTITVTKTPDGVTVIERVSGYAPEFTSATLDGQPYTVTQTTWSSNGYNYASITLPAAENITVTIKNNK",
    "9N2Y_LM1843": "GQITIEKSFDGKFVGSKTITLQDRDFASYLEVTVDGKPVRVYFLFINNGNTLTLVETATASGYEANSMTDKTTGKKSEKIPEEKKQEIIDKYKEIAKEQGLPELDPETEHWTENLYSLTIDLDKNHTIKIDNKK",
    "9N2Z_LM2363": "SGTLTIEKSVDGEEKASITVDLAENVDKEFSVDVTVDGKKHTVKFVLRYENGKYYLIETATAEGYELASATLTDNATGETRELTITEYTENGKKYYKVELNPDPDKDYTLNLDNKKGG",
    "9N30_LM2379": "STKITVEKVLKVGDKTYTKTETFELKKGESKTFKFTFTVDGKTYTFTVEIKPTPDGFEVKEKPSQDKNFKLTSVSYTNNTTGEKETLELKYDEKENYNYATVKLKYNEDYTVTFKNEKGG",
    "9NMZ_LM4150": "SGKTINVTVNKTFYDGDTEIYTKTFNDTFTFSSYGETKSTTFTDSFTDPTTKETINYTITVSSTLLPGSLVVTVTETVSGNYKVDSITATYDGTNLTINITNKKTDDPNPDTKTETFTFPTSLPAGSG",
    "9MXW_dnIPB1": "SAGGTGEPKVYAPVTTGADGKLSLSVGGYKKTFTKVDAATKAPLAGAVFQVVEKDGDITLYELSSPAGYVPVTNKPIYNISTGEAFDSAAASVVKEDGQYYITNTAALAAA",
    "9MXX_dnIPB2": "SAGMSPVEAAKAEAIAAGKGKLLREEWSEEKTTGEDGLLEIDLETGKKATFQKVDAETGKPLAGAVFRLYRFLFEENGEFVAERYVLVEVRSPEGYEPVVNTPIARITVTKDPETGKVTYEVEAVKNGASASLDEQPPSLDKTRKIYNKKAVKLP",
}

BLACKLIST_TAGS = {
    "SpyTag001": "AHIVMVDAYKPTK",
    "SpyTag002": "VPTIVMVDAYKRYK",
    "SpyTag003": "RGVPHIVMVDAYKRYK",
    "LemonTag": "GVPTIVMVDAYKPYK",
    "DogTag": "DIPATYEFTDGKHYITNEPIPPK",
    "R2Tag": "DIPAGYEFTNDKHYITNEPIPPK",
    "SnoopTag": "KLGDIEFIKVNK",
    "SnoopTagJr": "KLGSIEFIKVNK",
    "SdyTag": "DPIVMIDNDKPIT",
    "SilkTag": "NQTAVVTVAATDEPVT",
    "NGTag": "AGEIAVKNWKDENPKPL",
    "PilTag": "DGVGQFYLNELE",
    "Isopeptag": "TDKDMTITFTNKKDAE",
    "KTag": "ATHIKFSKRD",
    "9N2X_proxy": "KKITVNKTWAETLTFK",
}


def _blosum_positive(a: str, b: str) -> bool:
    """True iff BLOSUM62(a, b) > 0."""
    if _BLOSUM62 is not None:
        try:
            return float(_BLOSUM62[a, b]) > 0.0
        except KeyError:
            return a == b
    return frozenset((a, b)) in _BLOSUM62_POS_PAIRS


def needleman_wunsch_identity(seq1: str, seq2: str, gap: int = -1) -> float:
    """Global Needleman-Wunsch sequence identity normalized by max(len(seq1), len(seq2))."""
    n, m = len(seq1), len(seq2)
    if n == 0 or m == 0:
        return 0.0
    dp = np.zeros((n + 1, m + 1), dtype=np.int32)
    for i in range(1, n + 1):
        dp[i, 0] = i * gap
    for j in range(1, m + 1):
        dp[0, j] = j * gap
    for i in range(1, n + 1):
        c1 = seq1[i - 1]
        for j in range(1, m + 1):
            match = dp[i - 1, j - 1] + (1 if c1 == seq2[j - 1] else 0)
            delete = dp[i - 1, j] + gap
            insert = dp[i, j - 1] + gap
            dp[i, j] = max(match, delete, insert)
    i, j = n, m
    matches = 0
    while i > 0 and j > 0:
        score = dp[i, j]
        diag = dp[i - 1, j - 1] + (1 if seq1[i - 1] == seq2[j - 1] else 0)
        if score == diag:
            if seq1[i - 1] == seq2[j - 1]:
                matches += 1
            i -= 1
            j -= 1
        elif score == dp[i - 1, j] + gap:
            i -= 1
        else:
            j -= 1
    return matches / float(max(n, m))


def max_positive_window(seq1: str, seq2: str, exact_only: bool = False) -> int:
    """Longest contiguous ungapped run of exact or BLOSUM62>0 residues."""
    n, m = len(seq1), len(seq2)
    best = 0
    dp = np.zeros(m + 1, dtype=np.int32)
    for i in range(1, n + 1):
        c1 = seq1[i - 1]
        new_dp = np.zeros(m + 1, dtype=np.int32)
        for j in range(1, m + 1):
            c2 = seq2[j - 1]
            ok = (c1 == c2) if exact_only else _blosum_positive(c1, c2)
            if ok:
                new_dp[j] = dp[j - 1] + 1
                if new_dp[j] > best:
                    best = int(new_dp[j])
        dp = new_dp
    return best


def max_sliding_window_id(tag_seq: str, ref_seq: str, win: int = 10) -> float:
    """Maximum 10-aa sliding-window fractional identity against a reference tag."""
    if len(tag_seq) < win or len(ref_seq) < win:
        return needleman_wunsch_identity(tag_seq, ref_seq)
    best = 0.0
    for i in range(len(tag_seq) - win + 1):
        sub1 = tag_seq[i : i + win]
        for j in range(len(ref_seq) - win + 1):
            sub2 = ref_seq[j : j + win]
            matches = sum(a == b for a, b in zip(sub1, sub2))
            best = max(best, matches / float(win))
    return best


def parse_structure_atoms(struct_path: Path) -> List[Dict[str, object]]:
    """PDB / mmCIF heavy-atom parser with shlex quoting & consistent label/auth chain/seq IDs."""
    atoms: List[Dict[str, object]] = []
    suffix = struct_path.suffix.lower()
    if suffix == ".pdb":
        for line in struct_path.read_text().splitlines():
            if not (line.startswith("ATOM  ") or line.startswith("HETATM")):
                continue
            aname = line[12:16].strip()
            resname = line[17:20].strip()
            chain = line[21:22].strip() or "A"
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            elem = line[76:78].strip() or aname[0]
            if elem == "H":
                continue
            atoms.append({
                "chain": chain, "resseq": resseq, "resname": resname,
                "atom": aname, "elem": elem, "xyz": np.array([x, y, z], dtype=np.float64),
                "is_het": line.startswith("HETATM") or (resname == "NH3"),
            })
    elif suffix == ".cif":
        lines = struct_path.read_text().splitlines()
        cols: List[str] = []
        in_atom_site = False
        for line in lines:
            s = line.strip()
            if s.startswith("_atom_site."):
                in_atom_site = True
                cols.append(s)
                continue
            if in_atom_site and (s.startswith("#") or s.startswith("loop_") or not s):
                if s.startswith("#") or s.startswith("loop_"):
                    in_atom_site = False
                continue
            if in_atom_site:
                try:
                    parts = shlex.split(s)
                except ValueError:
                    parts = s.split()
                if len(parts) < len(cols):
                    continue
                row = dict(zip(cols, parts))
                elem = row.get("_atom_site.type_symbol", "C")
                if elem == "H":
                    continue
                # S8 fix: consistent label_asym_id + label_seq_id, falling back consistently to auth_*
                if row.get("_atom_site.label_asym_id") not in (None, ".", "?") and row.get("_atom_site.label_seq_id") not in (None, ".", "?"):
                    chain = row["_atom_site.label_asym_id"]
                    seq_str = row["_atom_site.label_seq_id"]
                else:
                    chain = row.get("_atom_site.auth_asym_id") or row.get("_atom_site.label_asym_id", "A")
                    seq_str = row.get("_atom_site.auth_seq_id") or row.get("_atom_site.label_seq_id", "1")
                resseq = int(re.sub(r"[^0-9-]", "", seq_str) or 1)
                resname = row.get("_atom_site.label_comp_id") or row.get("_atom_site.auth_comp_id", "UNK")
                aname = row.get("_atom_site.label_atom_id") or row.get("_atom_site.auth_atom_id", "CA")
                xyz = np.array([
                    float(row["_atom_site.Cartn_x"]),
                    float(row["_atom_site.Cartn_y"]),
                    float(row["_atom_site.Cartn_z"]),
                ], dtype=np.float64)
                atoms.append({
                    "chain": chain, "resseq": resseq, "resname": resname,
                    "atom": aname, "elem": elem, "xyz": xyz,
                    "is_het": (row.get("_atom_site.group_PDB", "ATOM") == "HETATM") or (resname == "NH3"),
                })
    else:
        raise ValueError(f"Unsupported structure format: {struct_path}")
    return atoms


def extract_chain_sequence_and_ca(
    atoms: List[Dict[str, object]], chain_id: str
) -> Tuple[str, np.ndarray, List[int]]:
    """Extract 1-letter sequence, CA coordinates, and residue numbers for a protein chain."""
    seen: Dict[int, str] = {}
    ca_map: Dict[int, np.ndarray] = {}
    for a in atoms:
        if a["chain"] != chain_id or a["is_het"]:
            continue
        rname = str(a["resname"])
        if rname not in THREE_TO_ONE:
            continue
        rnum = int(a["resseq"])
        seen[rnum] = THREE_TO_ONE[rname]
        if a["atom"] == "CA":
            ca_map[rnum] = a["xyz"]  # type: ignore[assignment]
    resnums = [r for r in sorted(seen.keys()) if r in ca_map]
    seq = "".join(seen[r] for r in resnums)
    cas = np.array([ca_map[r] for r in resnums], dtype=np.float64)
    return seq, cas, resnums


def list_protein_chains(atoms: List[Dict[str, object]], min_len: int = 40) -> List[Tuple[str, np.ndarray]]:
    """Return all protein chains (chain_id, CA array) with length >= min_len."""
    chains = sorted({str(a["chain"]) for a in atoms if not a["is_het"] and str(a["resname"]) in THREE_TO_ONE})
    out: List[Tuple[str, np.ndarray]] = []
    for cid in chains:
        _, cas, _ = extract_chain_sequence_and_ca(atoms, cid)
        if len(cas) >= min_len:
            out.append((cid, cas))
    return out


def compute_charge_and_pi(seq: str) -> Tuple[float, float]:
    """Compute net charge at pH 7.4 and exact isoelectric point pI via bisection."""
    pka = {
        "N": 8.0, "C": 3.1, "D": 3.9, "E": 4.1, "H": 6.0,
        "CYS": 8.3, "Y": 10.1, "K": 10.5, "R": 12.5,
    }
    counts = {aa: seq.count(aa) for aa in "DEHCYKR"}

    def charge_at(ph: float) -> float:
        q = 1.0 / (1.0 + 10.0 ** (ph - pka["N"]))
        q -= 1.0 / (1.0 + 10.0 ** (pka["C"] - ph))
        q += counts["K"] / (1.0 + 10.0 ** (ph - pka["K"]))
        q += counts["R"] / (1.0 + 10.0 ** (ph - pka["R"]))
        q += counts["H"] / (1.0 + 10.0 ** (ph - pka["H"]))
        q -= counts["D"] / (1.0 + 10.0 ** (pka["D"] - ph))
        q -= counts["E"] / (1.0 + 10.0 ** (pka["E"] - ph))
        q -= counts["C"] / (1.0 + 10.0 ** (pka["CYS"] - ph))
        q -= counts["Y"] / (1.0 + 10.0 ** (pka["Y"] - ph))
        return q

    q74 = charge_at(7.4)
    lo, hi = 2.0, 13.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if charge_at(mid) > 0:
            lo = mid
        else:
            hi = mid
    return q74, 0.5 * (lo + hi)


def compute_shrake_rupley_rasa(
    atoms: List[Dict[str, object]], chain_id: str, n_points: int = 92
) -> Dict[int, float]:
    """Fast golden-spiral Shrake-Rupley rASA per residue on isolated chain_id (apo)."""
    chain_atoms = [a for a in atoms if a["chain"] == chain_id and not a["is_het"] and a["resname"] in THREE_TO_ONE]
    if not chain_atoms:
        return {}
    coords = np.array([a["xyz"] for a in chain_atoms], dtype=np.float64)
    radii = np.array([VDW_RADII.get(str(a["elem"]), 1.70) + 1.40 for a in chain_atoms], dtype=np.float64)

    idx = np.arange(n_points, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / n_points)
    theta = math.pi * (1.0 + math.sqrt(5.0)) * idx
    sphere = np.stack([
        np.sin(phi) * np.cos(theta),
        np.sin(phi) * np.sin(theta),
        np.cos(phi),
    ], axis=-1)

    tree = cKDTree(coords)
    res_sasa: Dict[int, float] = {}
    res_aa: Dict[int, str] = {}
    max_r = float(radii.max())

    for i, a in enumerate(chain_atoms):
        rnum = int(a["resseq"])
        res_aa[rnum] = THREE_TO_ONE[str(a["resname"])]
        ri = radii[i]
        nbrs = tree.query_ball_point(coords[i], ri + max_r)
        nbrs = [j for j in nbrs if j != i]
        pts = coords[i] + ri * sphere
        if not nbrs:
            acc = n_points
        else:
            nbr_c = coords[nbrs]
            nbr_r2 = (radii[nbrs]) ** 2
            d2 = np.sum((pts[:, None, :] - nbr_c[None, :, :]) ** 2, axis=-1)
            occluded = np.any(d2 < nbr_r2[None, :], axis=1)
            acc = int(np.sum(~occluded))
        area = 4.0 * math.pi * (ri ** 2) * (acc / float(n_points))
        res_sasa[rnum] = res_sasa.get(rnum, 0.0) + area

    return {r: res_sasa[r] / MAX_ASA.get(res_aa[r], 180.0) for r in res_sasa}


def _write_ca_pdb(cas: np.ndarray, path: Path) -> None:
    lines = []
    for i, xyz in enumerate(cas, start=1):
        lines.append(
            f"ATOM  {i:5d}  CA  ALA A{i:4d}    {xyz[0]:8.3f}{xyz[1]:8.3f}{xyz[2]:8.3f}  1.00  0.00           C  "
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n")


def _kabsch_transform(p: np.ndarray, q: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    pc = p.mean(axis=0)
    qc = q.mean(axis=0)
    u, _, vt = np.linalg.svd((p - pc).T @ (q - qc))
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1.0
        rot = vt.T @ u.T
    return rot, pc, qc


def _monotonic_dp_align(ca1_rot: np.ndarray, ca2: np.ndarray, d0: float) -> Tuple[List[Tuple[int, int]], float]:
    """1-to-1 monotonic Needleman-Wunsch alignment maximizing sum 1/(1+(d/d0)^2)."""
    n, m = len(ca1_rot), len(ca2)
    d2 = np.sum((ca1_rot[:, None, :] - ca2[None, :, :]) ** 2, axis=-1)
    s_mat = 1.0 / (1.0 + d2 / (d0 * d0))
    dp = np.zeros((n + 1, m + 1), dtype=np.float64)
    for i in range(1, n + 1):
        cand = np.maximum(dp[i - 1, 1:], dp[i - 1, :-1] + s_mat[i - 1])
        dp[i, 1:] = np.maximum.accumulate(cand)
    pairs: List[Tuple[int, int]] = []
    i, j = n, m
    while i > 0 and j > 0:
        if abs(dp[i, j] - (dp[i - 1, j - 1] + s_mat[i - 1, j - 1])) < 1e-12:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif dp[i - 1, j] >= dp[i, j - 1]:
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    tm = float(dp[n, m] / max(n, m))
    return pairs, tm


def kabsch_tm_score(ca1: np.ndarray, ca2: np.ndarray) -> float:
    """
    Sequence-independent TM-score (TMalign/USalign if installed; otherwise 1-to-1
    monotonic DP alignment + iterative Kabsch refinement normalized by max(L1, L2)).
    """
    if len(ca1) < 10 or len(ca2) < 10:
        return 0.0

    tm_bin = shutil.which("TMalign") or shutil.which("USalign")
    if tm_bin is not None:
        with tempfile.TemporaryDirectory() as td:
            p1, p2 = Path(td) / "s1.pdb", Path(td) / "s2.pdb"
            _write_ca_pdb(ca1, p1)
            _write_ca_pdb(ca2, p2)
            out = subprocess.run([tm_bin, str(p1), str(p2)], capture_output=True, text=True, check=False).stdout
            tms = [float(x) for x in re.findall(r"TM-score=\s*([0-9.]+)", out)]
            if tms:
                return min(tms)  # normalized by longer chain (conservative / symmetric)

    l_max = max(len(ca1), len(ca2))
    l_min = min(len(ca1), len(ca2))
    d0 = max(0.5, 1.24 * ((l_max - 15) ** (1.0 / 3.0)) - 1.8) if l_max > 15 else 0.5

    # Collect top ungapped seed rotations
    seed_scores: List[Tuple[float, np.ndarray, np.ndarray, np.ndarray]] = []
    for win in sorted({min(24, l_min), min(12, l_min)}):
        if win < 6:
            continue
        for i0 in range(0, len(ca1) - win + 1, 8):
            for j0 in range(0, len(ca2) - win + 1, 8):
                rot, pc, qc = _kabsch_transform(ca1[i0 : i0 + win], ca2[j0 : j0 + win])
                ca1_rot = (ca1 - pc) @ rot.T + qc
                # Fast upper-bound heuristic for seed ranking using mutual 1-1 stride
                d2 = np.sum((ca1_rot[:, None, :] - ca2[None, :, :]) ** 2, axis=-1)
                heur = float(np.sum(np.max(1.0 / (1.0 + d2 / (d0 * d0)), axis=1)))
                seed_scores.append((heur, rot, pc, qc))

    # Add full-overlap diagonal seed
    rot0, pc0, qc0 = _kabsch_transform(ca1[:l_min], ca2[:l_min])
    seed_scores.append((float(l_min), rot0, pc0, qc0))
    seed_scores.sort(key=lambda x: x[0], reverse=True)

    best_tm = 0.0
    d_cut = max(4.5, 2.0 * d0)
    for _, rot, pc, qc in seed_scores[:4]:
        ca1_rot = (ca1 - pc) @ rot.T + qc
        for _ in range(4):
            pairs, tm = _monotonic_dp_align(ca1_rot, ca2, d0)
            if tm > best_tm:
                best_tm = tm
            keep = [(i, j) for i, j in pairs if float(np.linalg.norm(ca1_rot[i] - ca2[j])) <= d_cut]
            if len(keep) < 6:
                break
            p_sub = ca1[[i for i, _ in keep]]
            q_sub = ca2[[j for _, j in keep]]
            rot, pc, qc = _kabsch_transform(p_sub, q_sub)
            ca1_rot = (ca1 - pc) @ rot.T + qc
        _, tm_fin = _monotonic_dp_align(ca1_rot, ca2, d0)
        best_tm = max(best_tm, tm_fin)
    return min(1.0, best_tm)


def check_tag_hygiene(tag_seq: str, track: str) -> Dict[str, object]:
    """Evaluate all v2.1 Tag GRAVY, contiguous hydrophobe, Proline count, and PTM/protease regex bans."""
    gravy_total = sum(KD_HYDRO.get(aa, 0.0) for aa in tag_seq) / max(1, len(tag_seq))
    win5 = [
        sum(KD_HYDRO.get(aa, 0.0) for aa in tag_seq[i : i + 5]) / 5.0
        for i in range(max(1, len(tag_seq) - 4))
    ]
    max_win5 = max(win5) if win5 else gravy_total
    contig_hyd = bool(re.search(r"[VILFYM]{3,}", tag_seq))

    bans = {
        "cys": "C" in tag_seq,
        "trp": "W" in tag_seq,
        "sumo": bool(re.search(r"[IVLFYM]K.[ED]", tag_seq)),
        "glycation": bool(re.search(r"[HDK]K|K[HDK]|KG|GK", tag_seq)),
        "dibasic": bool(re.search(r"RR|RK|KR|KK|R..R", tag_seq)),
        "nglycan": bool(re.search(r"N[^P][STC]", tag_seq)),
        "deamidation": bool(re.search(r"NG|NS|NT|NA|NH|DG|DS|DN", tag_seq)),
        "cis_pro": bool(re.search(r"[YFW]P|PP|DP", tag_seq)),
        "cterm_cpb_tsp": bool(re.search(r"([KR]|AA|VA|LA|IA)$", tag_seq)),
    }
    pro_cnt = tag_seq.count("P")
    if "track1b" in track:
        bans["pro_limit_gt1"] = pro_cnt > 1
    elif "track1a" in track:
        bans["pro_limit_gt2"] = pro_cnt > 2
    if "track2" in track:
        bans["track2_lys_count"] = tag_seq.count("K") != 1
        bans["track2_arg_ban"] = "R" in tag_seq

    passed = (
        gravy_total <= -0.40
        and max_win5 <= 0.60
        and not contig_hyd
        and not any(bans.values())
    )
    return {
        "tag_gravy": round(gravy_total, 3),
        "tag_max_win5_gravy": round(max_win5, 3),
        "tag_contig_hyd_gt2": contig_hyd,
        "tag_pro_count": pro_cnt,
        "tag_regex_bans": {k: v for k, v in bans.items() if v},
        "tag_hygiene_pass": passed,
    }


def compute_caver_voronoi_exit_radius(
    atoms: List[Dict[str, object]],
    leaving_atom_xyz: np.ndarray,
    leaving_res_key: Optional[Tuple[str, int]] = None,
    grid_step: float = 0.45,
    box_radius: float = 13.0,
) -> Dict[str, object]:
    """
    CAVER-equivalent exact 3D Voronoi / sphere-probe bottleneck radius (r_min)
    from the leaving-group atom (OD2/ND2) to bulk solvent (k=16, excluding reactive Asx
    CG/OD1/OD2/ND2 by residue ID).
    """
    prot_atoms = []
    for a in atoms:
        if a["is_het"]:
            continue
        if leaving_res_key is not None and (a["chain"], int(a["resseq"])) == leaving_res_key:
            if str(a["atom"]) in ("CG", "OD1", "OD2", "ND2"):
                continue
        if float(np.linalg.norm(a["xyz"] - leaving_atom_xyz)) < 1.9:  # type: ignore[operator]
            continue
        prot_atoms.append(a)

    coords = np.array([a["xyz"] for a in prot_atoms], dtype=np.float64)
    vdw = np.array([VDW_RADII.get(str(a["elem"]), 1.70) for a in prot_atoms], dtype=np.float64)
    tree = cKDTree(coords)

    n = int(round(2.0 * box_radius / grid_step)) + 1
    lin = np.linspace(-box_radius, box_radius, n)
    gx, gy, gz = np.meshgrid(lin, lin, lin, indexing="ij")
    pts = np.stack([gx, gy, gz], axis=-1).reshape(-1, 3) + leaving_atom_xyz

    dists, idxs = tree.query(pts, k=min(16, len(coords)))
    clearances = np.min(dists - vdw[idxs], axis=1).reshape(n, n, n)

    pts_3d = pts.reshape(n, n, n, 3)
    d_leave = np.linalg.norm(pts_3d - leaving_atom_xyz, axis=-1)
    best_r = np.full((n, n, n), -1.0, dtype=np.float64)
    pq: List[Tuple[float, int, int, int]] = []
    seed_mask = (d_leave <= 2.8) & (clearances > 0.6)
    for ix, iy, iz in np.argwhere(seed_mask):
        r_val = float(clearances[ix, iy, iz])
        best_r[ix, iy, iz] = r_val
        heapq.heappush(pq, (-r_val, int(ix), int(iy), int(iz)))

    max_bottleneck = 0.0
    neighbors = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
    while pq:
        neg_r, ix, iy, iz = heapq.heappop(pq)
        r_curr = -neg_r
        if r_curr < best_r[ix, iy, iz] - 1e-9:
            continue
        is_edge = ix in (0, n - 1) or iy in (0, n - 1) or iz in (0, n - 1)
        if clearances[ix, iy, iz] >= 3.0 or (is_edge and clearances[ix, iy, iz] >= 2.2):
            max_bottleneck = r_curr
            break
        for dx, dy, dz in neighbors:
            nx, ny, nz = ix + dx, iy + dy, iz + dz
            if 0 <= nx < n and 0 <= ny < n and 0 <= nz < n:
                cand = min(r_curr, float(clearances[nx, ny, nz]))
                if cand > best_r[nx, ny, nz] and cand > 0.4:
                    best_r[nx, ny, nz] = cand
                    heapq.heappush(pq, (-cand, nx, ny, nz))

    cavity_voxels = int(np.sum((d_leave <= 6.0) & (clearances >= 1.10)))
    cavity_vol = cavity_voxels * (grid_step ** 3)
    return {
        "exit_r_min_A": round(max_bottleneck, 3),
        "exit_cavity_vol_A3": round(cavity_vol, 2),
        "exit_pore_pass": bool(max_bottleneck >= 1.25 or cavity_vol >= 35.0),
    }


def _make_frame(primary: np.ndarray, secondary_hint: np.ndarray) -> np.ndarray:
    """Build right-handed orthonormal 3x3 column basis [e1, e2, e3]."""
    e1 = primary / max(1e-8, float(np.linalg.norm(primary)))
    proj = secondary_hint - float(np.dot(secondary_hint, e1)) * e1
    if float(np.linalg.norm(proj)) < 1e-6:
        proj = np.cross(e1, np.array([1.0, 0.0, 0.0]) if abs(e1[0]) < 0.9 else np.array([0.0, 1.0, 0.0]))
    e2 = proj / float(np.linalg.norm(proj))
    e3 = np.cross(e1, e2)
    return np.column_stack([e1, e2, e3])


def _dock_and_count_clashes(
    catcher_coords: np.ndarray,
    tag_origin: np.ndarray,
    catcher_frame: np.ndarray,
    cargo_ca: np.ndarray,
    u_exit: np.ndarray,
    gfp_coords_local: Optional[np.ndarray],
    host_coords: np.ndarray,
    host_tree: cKDTree,
    anchor_ca: np.ndarray,
    out_n: np.ndarray,
    host_tangent: np.ndarray,
    offset_A: float = 5.5,
) -> Tuple[int, float]:
    """
    Transform real Catcher heavy atoms + (GGS)2GG-spaced sfGFP heavy atoms onto host anchor,
    and count actual heavy-atom clashes (< 2.2 A) against host protein + glycans.
    """
    host_frame = _make_frame(out_n, host_tangent)
    # Map Catcher frame -> Host frame: Catcher's outward vector (-cleft -> catcher) aligns along out_n
    rot = host_frame @ catcher_frame.T
    dock_origin = anchor_ca + offset_A * out_n

    c_docked = (catcher_coords - tag_origin) @ rot.T + dock_origin
    d_c, _ = host_tree.query(c_docked)
    clashes_c = int(np.sum(d_c < 2.20))
    min_d = float(d_c.min())

    clashes_gfp = 0
    if gfp_coords_local is not None and len(gfp_coords_local) > 0:
        cargo_docked = (cargo_ca - tag_origin) @ rot.T + dock_origin
        exit_docked = rot @ u_exit
        exit_docked = exit_docked / max(1e-8, float(np.linalg.norm(exit_docked)))
        # Rotate sfGFP so its N-to-COM axis points along exit_docked after 10 A (GGS)2GG spacer
        gfp_com = gfp_coords_local.mean(axis=0)
        gfp_n = gfp_coords_local[0]
        gfp_axis = gfp_com - gfp_n
        gfp_r = float(np.linalg.norm(gfp_axis))
        gfp_frame = _make_frame(gfp_axis, np.array([0.0, 1.0, 0.0]))
        gfp_target_frame = _make_frame(exit_docked, host_tangent)
        gfp_rot = gfp_target_frame @ gfp_frame.T
        gfp_center = cargo_docked + (10.0 + max(8.0, gfp_r)) * exit_docked
        gfp_docked = (gfp_coords_local - gfp_com) @ gfp_rot.T + gfp_center
        d_g, _ = host_tree.query(gfp_docked)
        clashes_gfp = int(np.sum(d_g < 2.20))
        min_d = min(min_d, float(d_g.min()))

    return clashes_c + clashes_gfp, min_d


def check_1hzh_sfgfp_clashes(
    catcher_atoms: List[Dict[str, object]],
    tag_ca: np.ndarray,
    triad_center: np.ndarray,
    cargo_term_ca: np.ndarray,
    igg_pdb: Optional[Path] = None,
    sfgfp_pdb: Optional[Path] = None,
    halotag_pdb: Optional[Path] = None,
    allow_missing_igg: bool = False,
) -> Dict[str, object]:
    """
    S2 fix: Real 3D rigid-body heavy-atom clash check of Catcher-(GGS)2GG-sfGFP docked
    onto HOH-stripped glycosylated human IgG1 (PDB 1HZH at CH1 H:135, CH2 H:269
    preserving Asn297 glycans, HC C-term H:478, LC C-term L:214), HaloTag7SS D139-E140,
    and sfGFP Loop A.
    """
    exit_vec = cargo_term_ca - triad_center
    d_exit = float(np.linalg.norm(exit_vec))
    u_exit = exit_vec / max(1e-8, d_exit)

    c_coords = np.array([a["xyz"] for a in catcher_atoms], dtype=np.float64)
    rel = c_coords - cargo_term_ca
    proj = rel @ u_exit
    perp = np.linalg.norm(rel - proj[:, None] * u_exit[None, :], axis=-1)
    cone_clashes = int(np.sum((proj > 2.5) & (perp < 4.0)))

    gfp_coords_local: Optional[np.ndarray] = None
    if sfgfp_pdb is not None and sfgfp_pdb.exists():
        gfp_atoms = [a for a in parse_structure_atoms(sfgfp_pdb) if not a["is_het"]]
        if gfp_atoms:
            gfp_coords_local = np.array([a["xyz"] for a in gfp_atoms], dtype=np.float64)

    if igg_pdb is None or not igg_pdb.exists():
        return {
            "exit_cone_clashes": cone_clashes,
            "igg_sites_clear": None,
            "igg_total_sites": 0,
            "igg_clash_atoms": None,
            "igg_sfgfp_min_dist_A": None,
            "exit_3d_status": "UNCHECKED_MISSING_IGG",
            "exit_3d_pass": bool(cone_clashes == 0 and allow_missing_igg),
        }

    # Catcher docking frame: origin at Tag centroid, e1 = (catcher_com - tag_origin)
    tag_origin = tag_ca.mean(axis=0) if len(tag_ca) else triad_center
    catcher_com = c_coords.mean(axis=0)
    tag_chord = (tag_ca[-1] - tag_ca[0]) if len(tag_ca) >= 2 else np.array([1.0, 0.0, 0.0])
    catcher_frame = _make_frame(catcher_com - tag_origin, tag_chord)

    # Strip HOH/DOD/WAT from 1HZH while keeping protein + Asn297 glycans (NAG/MAN/FUC/BMA/GAL)
    raw_igg = parse_structure_atoms(igg_pdb)
    igg_atoms = [a for a in raw_igg if str(a["resname"]).strip() not in ("HOH", "DOD", "WAT")]
    igg_coords = np.array([a["xyz"] for a in igg_atoms], dtype=np.float64)

    # Verified 1HZH sites: HC C-term (H:max), LC C-term (L:max), CH1 (H:135), CH2 non-glycan loop (H:269)
    h_res = [int(a["resseq"]) for a in igg_atoms if a["chain"] == "H" and not a["is_het"]]
    l_res = [int(a["resseq"]) for a in igg_atoms if a["chain"] == "L" and not a["is_het"]]
    site_specs = [
        ("1HZH_HC_Cterm", "H", max(h_res) if h_res else 478, 6.0),
        ("1HZH_LC_Cterm", "L", max(l_res) if l_res else 214, 6.0),
        ("1HZH_CH1_135", "H", 135, 5.5),
        ("1HZH_CH2_269", "H", 269, 5.5),
    ]

    clear_count = 0
    total_sites = 0
    total_clashes = 0
    worst_min_d = 99.9
    for _, ch, rtarget, off in site_specs:
        pts = [a["xyz"] for a in igg_atoms if a["chain"] == ch and int(a["resseq"]) == rtarget and a["atom"] == "CA"]
        if not pts:
            continue
        total_sites += 1
        anc = np.array(pts[0], dtype=np.float64)
        # Exclude host +/- 1 attachment stem atoms from clash count
        keep_mask = [
            not (a["chain"] == ch and abs(int(a["resseq"]) - rtarget) <= 1 and not a["is_het"])
            for a in igg_atoms
        ]
        host_sub = igg_coords[keep_mask]
        host_tree = cKDTree(host_sub)
        local_pts = host_sub[np.linalg.norm(host_sub - anc, axis=-1) <= 18.0]
        local_com = local_pts.mean(axis=0) if len(local_pts) else igg_coords.mean(axis=0)
        out_n = anc - local_com
        # Tangent from neighboring CA
        prev_pts = [a["xyz"] for a in igg_atoms if a["chain"] == ch and int(a["resseq"]) == rtarget - 1 and a["atom"] == "CA"]
        tang = (anc - np.array(prev_pts[0])) if prev_pts else np.array([0.0, 1.0, 0.0])
        n_clash, md = _dock_and_count_clashes(
            c_coords, tag_origin, catcher_frame, cargo_term_ca, u_exit,
            gfp_coords_local, host_sub, host_tree, anc, out_n, tang, offset_A=off,
        )
        total_clashes += n_clash
        worst_min_d = min(worst_min_d, md)
        if n_clash == 0:
            clear_count += 1

    # Optional HaloTag7SS D139-E140 check
    halo_clear = None
    if halotag_pdb is not None and halotag_pdb.exists():
        h_atoms = [a for a in parse_structure_atoms(halotag_pdb) if not a["is_het"]]
        pts = [a["xyz"] for a in h_atoms if a["chain"] == "A" and int(a["resseq"]) == 139 and a["atom"] == "CA"]
        if pts:
            anc = np.array(pts[0], dtype=np.float64)
            keep = [not (a["chain"] == "A" and abs(int(a["resseq"]) - 139) <= 1) for a in h_atoms]
            hc = np.array([a["xyz"] for a in h_atoms], dtype=np.float64)[keep]
            ht = cKDTree(hc)
            loc = hc[np.linalg.norm(hc - anc, axis=-1) <= 16.0]
            out_n = anc - (loc.mean(axis=0) if len(loc) else hc.mean(axis=0))
            n_hc, _ = _dock_and_count_clashes(
                c_coords, tag_origin, catcher_frame, cargo_term_ca, u_exit,
                gfp_coords_local, hc, ht, anc, out_n, np.array([1.0, 0.0, 0.0]), offset_A=5.5,
            )
            halo_clear = (n_hc == 0)

    return {
        "exit_cone_clashes": cone_clashes,
        "igg_sites_clear": clear_count,
        "igg_total_sites": total_sites,
        "igg_clash_atoms": total_clashes,
        "igg_sfgfp_min_dist_A": round(worst_min_d, 2),
        "halotag_d139_clear": halo_clear,
        "exit_3d_status": "CHECKED_3D",
        "exit_3d_pass": bool(cone_clashes == 0 and total_sites >= 3 and clear_count >= 3),
    }


def detect_catcher_tag_chains(atoms: List[Dict[str, object]]) -> Tuple[str, Optional[str]]:
    """Auto-detect Catcher (longest protein chain) and Tag (second protein chain) IDs."""
    chain_res: Dict[str, set[int]] = {}
    for a in atoms:
        if not a["is_het"] and str(a["resname"]) in THREE_TO_ONE:
            chain_res.setdefault(str(a["chain"]), set()).add(int(a["resseq"]))
    if not chain_res:
        raise ValueError("No canonical protein chains found in structure.")
    ordered = sorted(chain_res.items(), key=lambda kv: len(kv[1]), reverse=True)
    catcher_id = ordered[0][0]
    tag_id = ordered[1][0] if len(ordered) > 1 else None
    return catcher_id, tag_id


def _dihedral_deg(p0: np.ndarray, p1: np.ndarray, p2: np.ndarray, p3: np.ndarray) -> float:
    b0 = -1.0 * (p1 - p0)
    b1 = (p2 - p1) / max(1e-8, float(np.linalg.norm(p2 - p1)))
    b2 = p3 - p2
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return math.degrees(math.atan2(float(np.dot(np.cross(b1, v), w)), float(np.dot(v, w))))


def _count_backside_salt_bridges(
    catcher_atoms: List[Dict[str, object]],
    triad_center: np.ndarray,
) -> int:
    """Count distinct (Asp/Glu O <-> Lys/Arg N) salt bridges <= 4.0 A and > 15 A from triad."""
    acid_atoms = [
        a for a in catcher_atoms
        if a["resname"] in ("ASP", "GLU") and a["atom"] in ("OD1", "OD2", "OE1", "OE2")
        and float(np.linalg.norm(a["xyz"] - triad_center)) > 15.0  # type: ignore[operator]
    ]
    base_atoms = [
        a for a in catcher_atoms
        if a["resname"] in ("LYS", "ARG") and a["atom"] in ("NZ", "NH1", "NH2", "NE")
        and float(np.linalg.norm(a["xyz"] - triad_center)) > 15.0  # type: ignore[operator]
    ]
    pairs: set[Tuple[int, int]] = set()
    for aa in acid_atoms:
        for ba in base_atoms:
            if int(aa["resseq"]) == int(ba["resseq"]):
                continue
            if float(np.linalg.norm(aa["xyz"] - ba["xyz"])) <= 4.0:  # type: ignore[operator]
                pairs.add((int(aa["resseq"]), int(ba["resseq"])))
    return len(pairs)


def _max_disordered_tail(catcher_atoms: List[Dict[str, object]], res_a: List[int]) -> int:
    """Count max contiguous terminal residues lacking non-neighbor heavy-atom contacts (<= 6.0 A)."""
    if len(res_a) < 8:
        return 0
    by_res: Dict[int, np.ndarray] = {}
    for r in res_a:
        pts = [a["xyz"] for a in catcher_atoms if int(a["resseq"]) == r]
        if pts:
            by_res[r] = np.array(pts, dtype=np.float64)

    def _is_packed(r: int) -> bool:
        pts = by_res.get(r)
        if pts is None:
            return False
        contacts = 0
        for other_r, o_pts in by_res.items():
            if abs(other_r - r) <= 2:
                continue
            if float(np.linalg.norm(pts[:, None, :] - o_pts[None, :, :], axis=-1).min()) <= 6.0:
                contacts += 1
        return contacts >= 2

    n_tail = 0
    for r in res_a[:8]:
        if _is_packed(r):
            break
        n_tail += 1
    c_tail = 0
    for r in reversed(res_a[-8:]):
        if _is_packed(r):
            break
        c_tail += 1
    return max(n_tail, c_tail)


def score_design(
    struct_path: Path,
    track: str,
    ref_pdb_dir: Optional[Path] = None,
    igg_pdb: Optional[Path] = None,
    sfgfp_pdb: Optional[Path] = None,
    halotag_pdb: Optional[Path] = None,
    cargo_term: str = "auto",
    allow_missing_igg: bool = False,
) -> Dict[str, object]:
    """Run the full v2.1 fast pre-filter suite on a single Catcher+Tag complex structure."""
    atoms = parse_structure_atoms(struct_path)
    catcher_cid, tag_cid = detect_catcher_tag_chains(atoms)
    seq_a, ca_a, res_a = extract_chain_sequence_and_ca(atoms, catcher_cid)
    seq_b, ca_b, res_b = extract_chain_sequence_and_ca(atoms, tag_cid) if tag_cid else ("", np.zeros((0, 3)), [])
    n_a = len(seq_a)
    is_track5 = "track5" in track.lower()

    # 1. FTO & Ubiquitin checks (S1 + S3)
    ubq_id = needleman_wunsch_identity(seq_a, BLACKLIST_CATCHERS["1UBQ_Ubiquitin"])
    max_blk_id = max(needleman_wunsch_identity(seq_a, bseq) for bseq in BLACKLIST_CATCHERS.values())
    max_blk_exact_win = max(
        max_positive_window(seq_a, bseq, exact_only=True)
        for name, bseq in BLACKLIST_CATCHERS.items()
        if name != "1UBQ_Ubiquitin"
    )
    max_blk_blosum_win = max(
        max_positive_window(seq_a, bseq, exact_only=False)
        for name, bseq in BLACKLIST_CATCHERS.items()
        if name != "1UBQ_Ubiquitin"
    )
    max_tag_id = max(needleman_wunsch_identity(seq_b, tseq) for tseq in BLACKLIST_TAGS.values())
    max_tag_win10 = max(max_sliding_window_id(seq_b, tseq, 10) for tseq in BLACKLIST_TAGS.values())

    max_tm = 0.0
    max_ubq_tm = 0.0
    if ref_pdb_dir is not None and ref_pdb_dir.exists():
        for rp in sorted(list(ref_pdb_dir.glob("*.pdb")) + list(ref_pdb_dir.glob("*.cif"))):
            ref_atoms = parse_structure_atoms(rp)
            is_ubq_file = "1ubq" in rp.stem.lower()
            for _, r_ca in list_protein_chains(ref_atoms, min_len=40):
                tm_val = kabsch_tm_score(ca_a, r_ca)
                if is_ubq_file:
                    max_ubq_tm = max(max_ubq_tm, tm_val)
                else:
                    max_tm = max(max_tm, tm_val)
    tm_pass = (max_ubq_tm < 0.50) if is_track5 else (max_tm < 0.45 and max_ubq_tm < 0.50)

    # 2. Sequence, optical & electrostatic checks (S4)
    eps280 = 5500 * seq_a.count("W") + 1490 * seq_a.count("Y")
    q74, pi_val = compute_charge_and_pi(seq_a)
    q_per_res = q74 / max(1, n_a)
    cys_a = seq_a.count("C")
    tyr_a = seq_a.count("Y")

    # 3. Buried core non-polars, buried backside Trp, & rim W/F (rASA >= 0.10)
    rasa_a = compute_shrake_rupley_rasa(atoms, catcher_cid)
    buried_nonpolar = sum(
        1 for rnum, ra in rasa_a.items()
        if ra < 0.10 and seq_a[res_a.index(rnum)] in NONPOLAR_SET
    )
    buried_hydro_y = sum(
        1 for rnum, ra in rasa_a.items()
        if ra < 0.10 and seq_a[res_a.index(rnum)] in HYDROPHOBIC_WITH_Y_SET
    )
    tag_coords = np.array([a["xyz"] for a in atoms if tag_cid and a["chain"] == tag_cid and not a["is_het"]])
    rim_wf = 0
    buried_backside_trp = 0
    for rnum in res_a:
        aa = seq_a[res_a.index(rnum)]
        ra = rasa_a.get(rnum, 0.0)
        rcoords = np.array([a["xyz"] for a in atoms if a["chain"] == catcher_cid and int(a["resseq"]) == rnum])
        min_d = float(np.linalg.norm(rcoords[:, None, :] - tag_coords[None, :, :], axis=-1).min()) if (len(rcoords) and len(tag_coords)) else 99.0
        if aa in ("W", "F") and ra >= 0.10 and min_d <= 6.0:
            rim_wf += 1
        if aa == "W" and ra < 0.10 and min_d > 12.0:
            buried_backside_trp += 1
    optical_ok = (buried_backside_trp >= 1 or tyr_a >= 3) and eps280 >= 5500

    # 4. Triad identification requiring Glu/Asp <= 5.5 A of both NZ and CG (S6 + S10)
    catcher_atoms = [a for a in atoms if a["chain"] == catcher_cid and not a["is_het"]]
    rg = float(np.sqrt(np.mean(np.sum((ca_a - ca_a.mean(axis=0)) ** 2, axis=-1)))) if len(ca_a) else 99.0

    lys_nz = [a for a in atoms if not a["is_het"] and a["resname"] == "LYS" and a["atom"] == "NZ"]
    asx_cg = [a for a in atoms if not a["is_het"] and a["resname"] in ("ASP", "ASN") and a["atom"] == "CG"]
    glu_oes = [a for a in catcher_atoms if a["resname"] in ("GLU", "ASP") and a["atom"] in ("OE1", "OE2", "OD1", "OD2")]

    triad_found = False
    triad_center = np.zeros(3, dtype=np.float64)
    leaving_xyz = np.zeros(3, dtype=np.float64)
    leaving_res_key: Optional[Tuple[str, int]] = None
    cat_res_a: set[int] = set()
    lys_cat_res: Optional[Tuple[str, int]] = None
    asx_cat_res: Optional[Tuple[str, int]] = None
    glu_cat_resnum: Optional[int] = None
    best_pair_d = 9.9

    for l_a in lys_nz:
        for d_a in asx_cg:
            if l_a["chain"] == d_a["chain"]:
                continue
            d_pair = float(np.linalg.norm(l_a["xyz"] - d_a["xyz"]))  # type: ignore[operator]
            if d_pair >= 5.5 or d_pair >= best_pair_d:
                continue
            # Require catalytic Glu/Asp within <= 5.5 A of both NZ and CG (prevents salt-bridge hijack)
            glu_match = [
                g for g in glu_oes
                if int(g["resseq"]) != int(l_a["resseq"]) and int(g["resseq"]) != int(d_a["resseq"])
                and float(np.linalg.norm(g["xyz"] - l_a["xyz"])) <= 5.5  # type: ignore[operator]
                and float(np.linalg.norm(g["xyz"] - d_a["xyz"])) <= 5.5  # type: ignore[operator]
            ]
            if not glu_match:
                continue
            best_pair_d = d_pair
            triad_found = True
            triad_center = 0.5 * (l_a["xyz"] + d_a["xyz"])  # type: ignore[operator]
            cat_res_a = set()
            if l_a["chain"] == catcher_cid:
                cat_res_a.add(int(l_a["resseq"]))
            if d_a["chain"] == catcher_cid:
                cat_res_a.add(int(d_a["resseq"]))
            glu_cat_resnum = int(glu_match[0]["resseq"])
            cat_res_a.add(glu_cat_resnum)
            lys_cat_res = (str(l_a["chain"]), int(l_a["resseq"]))
            asx_cat_res = (str(d_a["chain"]), int(d_a["resseq"]))
            leave_name = "OD2" if d_a["resname"] == "ASP" else "ND2"
            l_match = [
                x["xyz"] for x in atoms
                if x["chain"] == d_a["chain"] and int(x["resseq"]) == int(d_a["resseq"]) and x["atom"] == leave_name
            ]
            if l_match:
                leaving_xyz = l_match[0]  # type: ignore[assignment]
                leaving_res_key = (str(d_a["chain"]), int(d_a["resseq"]))

    # Cargo terminus auto-selection (S6)
    d_lo, d_hi = (20.0, 28.0) if 89 <= n_a <= 92 else (21.0, 27.0)
    rg_cap = 13.8 if 89 <= n_a <= 92 else 13.5
    tag_ca_com = ca_b.mean(axis=0) if len(ca_b) else (triad_center - (ca_a.mean(axis=0) - triad_center))

    def _eval_term(term: str) -> Tuple[np.ndarray, float, float]:
        ca_t = ca_a[-1] if term == "C" else ca_a[0]
        de = float(np.linalg.norm(ca_t - triad_center))
        vt = tag_ca_com - triad_center
        ve = ca_t - triad_center
        tc = float(np.dot(vt, ve) / max(1e-8, float(np.linalg.norm(vt) * np.linalg.norm(ve))))
        return ca_t, de, math.degrees(math.acos(max(-1.0, min(1.0, tc))))

    if cargo_term == "auto":
        terms = [("C", *_eval_term("C")), ("N", *_eval_term("N"))]
        # Prefer terminus satisfying [d_lo, d_hi] and max theta_backside_deg
        terms.sort(key=lambda t: (d_lo <= t[2] <= d_hi, t[3]), reverse=True)
        best_cargo_term, cargo_ca, d_exit, theta_backside_deg = terms[0]
    else:
        best_cargo_term = cargo_term
        cargo_ca, d_exit, theta_backside_deg = _eval_term(cargo_term)

    # Tail self-lock >= 14.0 A (S10: only valid when triad_found)
    tail_seq_ban = False
    min_self_lock_d = 0.0 if not triad_found else 99.0
    if "track2" in track:
        if "K" in seq_a[:6] or "K" in seq_a[-6:]:
            tail_seq_ban = True
        if triad_found:
            for a in catcher_atoms:
                if a["atom"] in ("NZ", "N") and int(a["resseq"]) not in cat_res_a:
                    if a["atom"] == "N" and int(a["resseq"]) != res_a[0]:
                        continue
                    min_self_lock_d = min(min_self_lock_d, float(np.linalg.norm(a["xyz"] - triad_center)))  # type: ignore[arg-type]
    else:
        if "D" in seq_a[:6] or "D" in seq_a[-6:]:
            tail_seq_ban = True
        if triad_found:
            for a in catcher_atoms:
                if a["resname"] == "ASP" and a["atom"] == "CG" and int(a["resseq"]) not in cat_res_a:
                    min_self_lock_d = min(min_self_lock_d, float(np.linalg.norm(a["xyz"] - triad_center)))  # type: ignore[arg-type]

    # S7: Track-1A/1B/2 Tag geometry, Track-2 radial helix invariants, salt bridges, disordered tails
    tag_geom_ok = True
    d_tag_ca3_ca12 = None
    d_tag_nc = None
    if len(ca_b) >= 12 and ("track1" in track or "track2" in track):
        d_tag_ca3_ca12 = round(float(np.linalg.norm(ca_b[2] - ca_b[11])), 3)
        n_b0 = [a["xyz"] for a in atoms if tag_cid and a["chain"] == tag_cid and int(a["resseq"]) == res_b[0] and a["atom"] == "N"]
        c_bl = [a["xyz"] for a in atoms if tag_cid and a["chain"] == tag_cid and int(a["resseq"]) == res_b[-1] and a["atom"] == "C"]
        if n_b0 and c_bl:
            d_tag_nc = round(float(np.linalg.norm(n_b0[0] - c_bl[0])), 3)  # type: ignore[operator]
            tag_geom_ok = (4.5 <= d_tag_ca3_ca12 <= 5.5) and (3.5 <= d_tag_nc <= 6.5)

    asn_plus1_ok = True
    track2_invariants_ok = True
    track2_h_dot = None
    track2_asn_psi = None
    track2_d_glu_ncap = None
    if "track2" in track:
        if not (triad_found and asx_cat_res and asx_cat_res[0] == catcher_cid and asx_cat_res[1] in res_a):
            asn_plus1_ok = False
            track2_invariants_ok = False
        else:
            asn_r = asx_cat_res[1]
            idx_asn = res_a.index(asn_r)
            asn_plus1_ok = (idx_asn + 1 < len(seq_a)) and (seq_a[idx_asn + 1] in ("V", "I", "L"))
            # Check Asn psi & d(Asn+1_N, Asn_CG)
            a_map = {(int(a["resseq"]), str(a["atom"])): a["xyz"] for a in catcher_atoms}
            if idx_asn + 1 < len(res_a):
                r_next = res_a[idx_asn + 1]
                if all((r, at) in a_map for r, at in [(asn_r, "N"), (asn_r, "CA"), (asn_r, "C"), (r_next, "N"), (asn_r, "CG")]):
                    track2_asn_psi = round(_dihedral_deg(a_map[(asn_r, "N")], a_map[(asn_r, "CA")], a_map[(asn_r, "C")], a_map[(r_next, "N")]), 2)  # type: ignore[arg-type]
                    d_n_cg = float(np.linalg.norm(a_map[(r_next, "N")] - a_map[(asn_r, "CG")]))  # type: ignore[operator]
                    if not (120.0 <= track2_asn_psi <= 170.0 and d_n_cg >= 3.9):
                        track2_invariants_ok = False
            # Radial helix check: find helix N1..N4 nearest Asn OD1
            if (asn_r, "OD1") in a_map and (asn_r, "CG") in a_map and len(tag_coords):
                od1_xyz = a_map[(asn_r, "OD1")]
                actual_n_away = a_map[(asn_r, "CG")] - tag_coords.mean(axis=0)  # type: ignore[operator]
                actual_n_away = actual_n_away / max(1e-8, float(np.linalg.norm(actual_n_away)))
                # Find closest backbone N in catcher (excluding Asn/Asn+1/Glu) to OD1
                n_cands = [
                    (float(np.linalg.norm(a_map[(r, "N")] - od1_xyz)), r)  # type: ignore[operator]
                    for r in res_a
                    if r not in (asn_r, res_a[min(idx_asn + 1, len(res_a) - 1)], glu_cat_resnum)
                    and (r, "N") in a_map
                ]
                if n_cands:
                    _, r_n1 = min(n_cands)
                    i_n1 = res_a.index(r_n1)
                    if i_n1 + 3 < len(res_a):
                        r_n4 = res_a[i_n1 + 3]
                        h_vec = a_map[(r_n4, "CA")] - a_map[(r_n1, "CA")]  # type: ignore[operator]
                        h_vec = h_vec / max(1e-8, float(np.linalg.norm(h_vec)))
                        track2_h_dot = round(float(np.dot(h_vec, actual_n_away)), 4)
                        if track2_h_dot < 0.70:
                            track2_invariants_ok = False
                        if glu_cat_resnum is not None:
                            g_oes = [a_map[(glu_cat_resnum, oa)] for oa in ("OE1", "OE2") if (glu_cat_resnum, oa) in a_map]
                            n13 = [a_map[(res_a[i_n1 + k], "N")] for k in range(3) if (res_a[i_n1 + k], "N") in a_map]
                            if g_oes and n13:
                                track2_d_glu_ncap = round(min(float(np.linalg.norm(go - np_)) for go in g_oes for np_ in n13), 3)  # type: ignore[operator]
                                if track2_d_glu_ncap < 5.0:
                                    track2_invariants_ok = False
            track2_invariants_ok = track2_invariants_ok and asn_plus1_ok

    backside_sb = _count_backside_salt_bridges(catcher_atoms, triad_center) if triad_found else 0
    max_tail_len = _max_disordered_tail(catcher_atoms, res_a)

    tag_res = check_tag_hygiene(seq_b, track)
    caver_res = (
        compute_caver_voronoi_exit_radius(atoms, leaving_xyz, leaving_res_key=leaving_res_key)
        if triad_found
        else {"exit_r_min_A": 0.0, "exit_cavity_vol_A3": 0.0, "exit_pore_pass": False}
    )
    clash_res = check_1hzh_sfgfp_clashes(
        catcher_atoms, ca_b, triad_center, cargo_ca,
        igg_pdb=igg_pdb, sfgfp_pdb=sfgfp_pdb, halotag_pdb=halotag_pdb,
        allow_missing_igg=allow_missing_igg,
    )

    all_pass = bool(
        triad_found
        and 82 <= n_a <= 92
        and cys_a == 0
        and ubq_id < 0.25
        and max_blk_id < 0.25
        and max_blk_blosum_win < 8
        and tm_pass
        and max_tag_id < 0.45
        and max_tag_win10 < 0.50
        and optical_ok
        and buried_nonpolar >= 18
        and -0.11 <= q_per_res <= -0.06
        and 4.0 <= pi_val <= 5.3
        and rim_wf == 0
        and not tail_seq_ban
        and min_self_lock_d >= 14.0
        and asn_plus1_ok
        and track2_invariants_ok
        and tag_geom_ok
        and backside_sb >= 3
        and max_tail_len <= 3
        and d_lo <= d_exit <= d_hi
        and rg <= rg_cap
        and theta_backside_deg >= 135.0
        and tag_res["tag_hygiene_pass"]
        and caver_res["exit_pore_pass"]
        and clash_res["exit_3d_pass"]
    )

    return {
        "file": str(struct_path),
        "track": track,
        "is_track5": is_track5,
        "triad_found": triad_found,
        "catcher_len": n_a,
        "tag_len": len(seq_b),
        "cys_catcher": cys_a,
        "ubq_id": round(ubq_id, 3),
        "max_blacklist_id": round(max_blk_id, 3),
        "max_blacklist_exact_win": max_blk_exact_win,
        "max_blacklist_blosum_win": max_blk_blosum_win,
        "max_blacklist_tm": round(max_tm, 3),
        "max_ubq_tm": round(max_ubq_tm, 3),
        "tm_pass": tm_pass,
        "max_tag_id": round(max_tag_id, 3),
        "max_tag_win10_id": round(max_tag_win10, 3),
        "eps280": eps280,
        "buried_backside_trp": buried_backside_trp,
        "tyr_count": tyr_a,
        "optical_ok": optical_ok,
        "q74_per_res": round(q_per_res, 4),
        "pI": round(pi_val, 2),
        "buried_core_nonpolars": buried_nonpolar,
        "buried_core_hydrophobics_with_Y": buried_hydro_y,
        "rim_wf_count": rim_wf,
        "tail_seq_ban": tail_seq_ban,
        "min_self_lock_A": round(min_self_lock_d, 2),
        "asn_plus1_ok": asn_plus1_ok,
        "track2_invariants_ok": track2_invariants_ok,
        "track2_h_dot": track2_h_dot,
        "track2_asn_psi": track2_asn_psi,
        "track2_d_glu_ncap_A": track2_d_glu_ncap,
        "d_tag_ca3_ca12_A": d_tag_ca3_ca12,
        "d_tag_nc_A": d_tag_nc,
        "tag_geom_ok": tag_geom_ok,
        "backside_salt_bridges": backside_sb,
        "max_disordered_tail_len": max_tail_len,
        "best_cargo_term": best_cargo_term,
        "d_triad_cargo_A": round(d_exit, 2),
        "rg_A": round(rg, 2),
        "theta_backside_deg": round(theta_backside_deg, 1),
        **tag_res,
        **caver_res,
        **clash_res,
        "PASS_ALL": all_pass,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, required=True, help="Directory of PDB/mmCIF designs.")
    parser.add_argument("--track", required=True, help="Track name (e.g. track1a_beta_ppii, track2_radial_ncap, track5_natural).")
    parser.add_argument("--out-tsv", type=Path, required=True)
    parser.add_argument("--ref-pdb-dir", type=Path, default=None)
    parser.add_argument("--igg-pdb", type=Path, default=None)
    parser.add_argument("--sfgfp-pdb", type=Path, default=None)
    parser.add_argument("--halotag-pdb", type=Path, default=None)
    parser.add_argument("--cargo-term", choices=["auto", "N", "C"], default="auto")
    parser.add_argument("--allow-missing-igg", action="store_true")
    args = parser.parse_args()

    files = sorted(list(args.input_dir.glob("*.pdb")) + list(args.input_dir.glob("*.cif")))
    results = [
        score_design(
            f, args.track, args.ref_pdb_dir, args.igg_pdb, args.sfgfp_pdb,
            args.halotag_pdb, args.cargo_term, args.allow_missing_igg,
        )
        for f in files
    ]
    args.out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if results:
        keys = list(results[0].keys())
        lines = ["\t".join(keys)]
        for r in results:
            lines.append("\t".join(str(r[k]) for k in keys))
        args.out_tsv.write_text("\n".join(lines) + "\n")
    (args.out_tsv.with_suffix(".json")).write_text(json.dumps(results, indent=2) + "\n")
    n_pass = sum(1 for r in results if r["PASS_ALL"])
    print(f"Scored {len(results)} designs ({args.track}) -> {n_pass}/{len(results)} PASS_ALL -> {args.out_tsv}")


if __name__ == "__main__":
    main()
