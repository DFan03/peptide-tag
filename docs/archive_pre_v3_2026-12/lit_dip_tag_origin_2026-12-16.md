# Literature & Sequence Provenance Audit: Origin of `DIPtag` / `split-DIPS` (`sDIP01–03`) & Cited Tag References

**Date:** `2026-12-16`  
**Author:** `Researcher` (Quote-Verified Literature Audit)  
**Trigger:** PI note checking whether `DIP-tag` was invented outside David Baker's group and tracing all references cited for the tag and its exact amino-acid sequence(s).

---

## 1. Executive Summary (Plain-English Findings)

1. **Milles & Baker (`2026`) DID coin and invent `DIPtag` / `DIPcatcher` / `split-DIPS` — there is no earlier `"DIP-tag"` paper:**  
   In bioRxiv preprint `10.64898/2026.08.13.744004` (*De novo design of autocatalytically forming intra- and intermolecular isopeptide bonds to construct rigid covalent protein assemblies*, posted Aug 14–18, 2026; `PMID: 42845701`, `PMCID: PMC13640782`), **Lukas F. Milles, David Baker, and UW colleagues** explicitly coin **DIPS** (*"**D**esigned **I**sopeptide bond forming **P**rotein**S**"*), **split-DIPS (`sDIPS`)**, **`DIPtag`** (`10–12 aa`), and **`DIPcatcher`** (`100–120 aa`), and declare UW inventorship in Competing Interests. Searches across **PubMed**, **EuropePMC**, **CrossRef**, **RCSB PDB**, and web indices returned **zero** prior covalent/isopeptide `"DIP-tag"` or `"DIPtag"` publications before `10.64898/2026.08.13.744004`.
2. **What Milles & Baker (`2026`) actually cited for the Tag/Catcher concept and *de novo* precursors (where published sequences DO exist):**  
   - **Split Tag/Catcher concept (`Refs 18–22, 41`, Mark Howarth lab):** Milles & Baker explicitly split their domains *"analogously to the Spytag/Catcher system (19, 41)"* — citing **Isopeptag** (Zakeri & Howarth *JACS* 2010), **SpyTag001/SpyCatcher001** (Zakeri et al. *PNAS* 2012), **SnoopTag/SnoopCatcher** (Veggiani et al. *PNAS* 2016), **SpyTag003/SpyCatcher003** (Keeble et al. *PNAS* 2019), and **DogTag/DogCatcher** (Keeble et al. *Cell Chem. Biol.* 2022). Notably, **DogTag** (`DIPATYEFTDGKHYITNEPIPPK`, `23 aa`) begins with `DIP...`, which can look like a `"DIP-tag"` acronym at a glance.
   - **First *de novo* isopeptide design + first *de novo* split Tag/Catcher (`Ref 26`, F. Akif Tezcan lab):** Milles & Baker cite Srisantitham, Walker, Markel, & Tezcan (*J. Am. Chem. Soc.* 2025, `147`, 12338–12346; DOI `10.1021/jacs.5c03319`; `PMID: 40138671`, `PMCID: PMC12065602`), who designed **`dnIPB-1`**, **`dnIPB-2`**, and **`dnIPB-3`** and **already split `dnIPB-1` and `dnIPB-2` into Tag + Catcher** (`15%` yield in `24 h` for `dnIPB-2` in `1.5 M` TMAO; `0%` for `dnIPB-1`), with full sequences deposited on RCSB PDB (`9MXW`, `9MXX`).
   - **60 native isopeptide PDB templates & `Ref 25` / `Ref 57`:** For the active-site motifs themselves, Milles & Baker extracted triads from `60` natural isopeptide crystal structures in the PDB (plus citing Kwon, Young, Squire, & E. N. Baker *Sci. Rep.* 2017, `Ref 25`, for transplanting a Lys–Asn bond into an Ig-like fold, and Matteo Ferla's 2018 PyRosetta blog, `Ref 57`).
3. **Sequence Availability Status (Strict Primary-Source Accounting):**  
   - **Available verbatim today:** All `5` intact Milles & Baker **DIPS** crystal structures on RCSB PDB (`9N2X`, `9N2Y`, `9N2Z`, `9N30`, `9NMZ`, all intramolecular Lys–Asn); both Tezcan **dnIPB** crystal structures (`9MXW`, `9MXX`) and their split boundaries; and all Howarth **SpyTag/SnoopTag/DogTag** sequences.  
   - **Still unreleased / gated:** The exact split **`sDIP01` (`DIPtag` with Asp on C-term strand), `sDIP02`, `sDIP03` (`DIPtag` with Lys on N-term strand), and `rsDIP03`** sequences reside only in **bioRxiv SI Table S1** (Cloudflare-gated) and a promised future Zenodo deposit (*"upon final publication"*); `PMC13640782` is an `8.7 KB` metadata stub without SI, and `github.com/bwicky/SAPP_DMX` holds only cloning vectors (`BW1001–BW1010`).

---

## 2. Quote-Verified Provenance from Milles & Baker (`10.64898/2026.08.13.744004`, `preprint_fulltext`)

Local raw corpus file: [`reference/lit_2026-12-10/fulltext/10.64898_2026.08.13.744004.txt`](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.64898_2026.08.13.744004.txt)

| Question | Location | Verbatim Quote | Verification |
|---|---|---|---|
| Who coined `DIPS`? | Results, p. 3 | `We refer to these _D_ esigned _I_ sopeptide bond forming _P_ rotein _S_ as DIPS throughout this paper.` | Verified in local fulltext |
| Who coined `DIPtag` & `DIPcatcher`? | Results, p. 5 | `In the split-DIPS (sDIPS) complex, the peptide we term DIPtag, the remaining binding domain DIPcatcher.` | Verified in local fulltext |
| What lengths are `DIPtag` and `DIPcatcher`? | Results, p. 5 | `The DIPtag peptide (10-12 amino acids) and DIPcatcher (100-120 amino acids)` | Verified in local fulltext |
| What are `sDIP01`, `sDIP02`, `sDIP03`? | Fig. 3E legend, p. 11 | `always as DIPcatcher/DIPtag sDIP01 (C-terminal beta sheet with ASP on tag), sDIP02 (N-terminal beta sheet with LYS on tag), sDIP03 (N-terminal beta sheet with LYS on tag)` | Verified in local fulltext |
| Who claims invention of these proteins? | Competing interests, p. 13 | `LFM, EBH, AC, YH, XL, AK, AKB, and DB are coinventors of an invention regarding the designed proteins presented here submitted by the University of Washington.` | Verified in local fulltext |
| What is cited for the split Tag/Catcher concept? | Introduction, p. 2; Results, p. 4–5 | `The SpyTag/Catcher family( _18_ - _22_ ) of covalent tagging systems were derived from splitting isopeptide forming domains into a peptide tag and remaining catcher domain` and `we split the domains into a peptide and a “catcher” domain, analogously to the Spytag/Catcher system( _19_, _41_ ).` | Verified in local fulltext |
| What is cited for prior *de novo* isopeptide design? | Introduction, p. 2 | `and more recently by scaffolding and designing structures around the isopeptide active site motif of the C-terminal Rrga Ig-like fold ( _26_ ).` | Verified in local fulltext |
| Where are `sDIP` sequences stored? | Supplementary Information & Data availability, p. 13 | `Supplementary Information containing Table S1 and Figures S1 to S15 is attached to this manuscript.` / `Source data, sequences, and design models will be made available on Zenodo upon final publication.` | Verified in local fulltext |

---

## 3. All References Cited by Milles & Baker (`10.64898/2026.08.13.744004`) on Tags & *De Novo* Isopeptide Systems

| Ref # | Source Type | Citation & DOI | What It Contributes |
|---|---|---|---|
| **18** | `peer_reviewed_fulltext` | Zakeri & Howarth, *J. Am. Chem. Soc.* **132**, 4526–4527 (2010) (`10.1021/ja100119w`) | First split isopeptide tag (**Isopeptag** from *S. pyogenes* Spy0128) |
| **19** | `peer_reviewed_fulltext` | Zakeri et al., *Proc. Natl. Acad. Sci. U.S.A.* **109**, E690–E697 (2012) (`10.1073/pnas.1115485109`) | **SpyTag001 / SpyCatcher001** (from FbaB CnaB2) |
| **20** | `peer_reviewed_fulltext` | Veggiani, Zakeri, & Howarth, *Trends Biotechnol.* **32**, 506–512 (2014) | Review of bacterial superglue Tag/Catcher systems |
| **21** | `peer_reviewed_fulltext` | Veggiani et al., *Proc. Natl. Acad. Sci. U.S.A.* **113**, 1202–1207 (2016) (`10.1073/pnas.1519214113`) | **SnoopTag / SnoopCatcher** (from *S. pneumoniae* RrgA, Lys–Asn) |
| **22** | `peer_reviewed_fulltext` | Keeble et al., *Cell Chem. Biol.* **29**, 339–350.e10 (2022) (`10.1016/j.chembiol.2021.07.005`) | **DogTag / DogCatcher** (loop-friendly RrgA split; `DogTag` starts with `DIP...`) |
| **41** | `peer_reviewed_fulltext` | Keeble et al., *Proc. Natl. Acad. Sci. U.S.A.* **116**, 26523–26533 (2019) (`10.1073/pnas.1909653116`) | **SpyTag003 / SpyCatcher003** (rapid accelerated kinetics) |
| **25** | `peer_reviewed_fulltext` | Kwon, Young, Squire, & E. N. Baker, *Sci. Rep.* **7**, 42753 (2017) | Intramolecular Lys–Asn isopeptide bond transplanted into an Ig-like fold (note: E. N. Baker = Ted Baker, Auckland, not David Baker) |
| **26** | `peer_reviewed_fulltext` | Srisantitham, Walker, Markel, & Tezcan, *J. Am. Chem. Soc.* **147**, 12338–12346 (2025) (`10.1021/jacs.5c03319`; `PMC12065602`) | **`dnIPB-1`, `dnIPB-2`, `dnIPB-3`** — first *de novo* RrgA-motif scaffolds + first *de novo* split Tag/Catcher (`dnIPB-2` `~15%` yield in `24 h` at `15 µM` + `1.5 M` TMAO) |
| **52** | `peer_reviewed_fulltext` | Bonnet et al., *Sci. Rep.* (2017) | Jo/In ("Bio Molecular Welding") split bacterial adhesin |
| **59** | `peer_reviewed_fulltext` | Dang et al., *Nat. Methods* **16**, 319–322 (2019) | **SNAC-tag** (Ni²⁺-mediated chemical cleavage tag used for crystallographic His-tag removal, not an isopeptide tag) |

---

## 4. Verified Primary-Source Amino Acid Sequences

### 4.1 Cited Howarth Split-Isopeptide Tags (`Refs 19, 21, 22, 41`, verified in `scripts/xval_optionA/xval_panel_n23.tsv`)

| Tag Name | Cited Ref | Length | Verbatim Tag Sequence (`1`-letter AA) | Reactive Residue |
|---|---|---:|---|---|
| **SpyTag001** | Ref 19 (`10.1073/pnas.1115485109`) | `13 aa` | `AHIVMVDAYKPTK` | `D7` (Lys–Asp) |
| **SpyTag003** | Ref 41 (`10.1073/pnas.1909653116`) | `16 aa` | `RGVPHIVMVDAYKRYK` | `D10` (Lys–Asp) |
| **SnoopTag** | Ref 21 (`10.1073/pnas.1519214113`) | `12 aa` | `KLGDIEFIKVNK` | `K9` (Lys–Asn) |
| **DogTag** | Ref 22 (`10.1016/j.chembiol.2021.07.005`) | `23 aa` | `DIPATYEFTDGKHYITNEPIPPK` | `N17` (Lys–Asn) |

### 4.2 Cited Tezcan *De Novo* Split-Isopeptide System (`Ref 26`, `10.1021/jacs.5c03319` + RCSB PDB `9MXW`, `9MXX`)

Split boundaries are explicitly stated in [`10.1021_jacs.5c03319.txt`](file://<HOME>/protein-design/peptide_tag/reference/lit_2026-12-10/fulltext/10.1021_jacs.5c03319.txt) (Result & Discussion, p. 12343 / line 357): *"with the tag portions consisting of the C-terminal β-hairpin containing the reactive Asn (residues 89–111 for dnIPB-1 and 129–155 for dnIPB-2) and the catcher portions containing the reactive Lys and catalytic Glu (residues 1–88 for dnIPB-1 and 1–128 for dnIPB-1)"* *(note: original manuscript text has a `dnIPB-1` typo on the second parenthetical, verified via sequence length `128 + 27 = 155 aa` on `9MXX`)*.

- **`dnIPB-1` intact (`PDB 9MXW`, `111 aa`, verified via `data.rcsb.org`):**  
  `SAGGTGEPKVYAPVTTGADGKLSLSVGGYKKTFTKVDAATKAPLAGAVFQVVEKDGDITLYELSSPAGYVPVTNKPIYNISTGEAFDSAAASVVKEDGQYYITNTAALAAA`
  - **Catcher (`1–88`, `88 aa`):** `SAGGTGEPKVYAPVTTGADGKLSLSVGGYKKTFTKVDAATKAPLAGAVFQVVEKDGDITLYELSSPAGYVPVTNKPIYNISTGEAFDS` (`Lys35`, `Glu62`)
  - **Tag (`89–111`, `23 aa`):** `AAASVVKEDGQYYITNTAALAAA` (`Asn104` = Tag `N16`; `0%` split yield)
- **`dnIPB-2` intact (`PDB 9MXX`, `155 aa`, verified via `data.rcsb.org`):**  
  `SAGMSPVEAAKAEAIAAGKGKLLREEWSEEKTTGEDGLLEIDLETGKKATFQKVDAETGKPLAGAVFRLYRFLFEENGEFVAERYVLVEVRSPEGYEPVVNTPIARITVTKDPETGKVTYEVEAVKNGASASLDEQPPSLDKTRKIYNKKAVKLP`
  - **Catcher (`1–128`, `128 aa`):** `SAGMSPVEAAKAEAIAAGKGKLLREEWSEEKTTGEDGLLEIDLETGKKATFQKVDAETGKPLAGAVFRLYRFLFEENGEFVAERYVLVEVRSPEGYEPVVNTPIARITVTKDPETGKVTYEVEAVKNG` (`Lys53`, `Glu89`)
  - **Tag (`129–155`, `27 aa`):** `ASASLDEQPPSLDKTRKIYNKKAVKLP` (`Asn148` = Tag `N20`; `~15%` split yield after `24 h` at `15 µM` in `1.5 M` TMAO)

### 4.3 Milles & Baker Intact DIPS Crystal Structures (`10.64898/2026.08.13.744004`, verified via `data.rcsb.org` & PDB coordinates)

*Important:* All `5` deposited PDBs are **intact single-chain intramolecular Lys–Asn DIPS** (not the split `sDIP01–03` pairs, which remain unreleased in SI Table S1). Note that `9N30` polymer entity sequence length is **`120 aa`** (correcting a `122 aa` typo in an earlier internal table).

| PDB ID | Construct | Length (`data.rcsb.org`) | Verified Crystal Triad (`Chain A` PDB coords) | Verbatim Sequence (`data.rcsb.org`) |
|---|---|---:|---|---|
| **`9N2X`** | `LM1841` (`DIP001`) | `143 aa` | `LYS7(NZ)–ASN141(CG) = 1.38 Å`; `GLU91(OE2)–NZ = 3.98 Å` | `KKITVNKTWAETLTFKSYSVSKFRNGKEVPLKPEDYSVSATANTDVTSFTVTAVLEDNETFVFKATFEKDGKTYELTITVTKTPDGVTVIERVSGYAPEFTSATLDGQPYTVTQTTWSSNGYNYASITLPAAENITVTIKNNK` |
| **`9N2Y`** | `LM1843` (`DIP003`) | `134 aa` | `LYS7(NZ)–ASN132(CG) = 1.37 Å`; `GLU56(OE2)–NZ = 4.10 Å` | `GQITIEKSFDGKFVGSKTITLQDRDFASYLEVTVDGKPVRVYFLFINNGNTLTLVETATASGYEANSMTDKTTGKKSEKIPEEKKQEIIDKYKEIAKEQGLPELDPETEHWTENLYSLTIDLDKNHTIKIDNKK` |
| **`9N2Z`** | `LM2363` (`DIP013`) | `118 aa` | `LYS8(NZ)–ASN114(CG) = 1.40 Å`; `GLU58(OE1)–NZ = 4.55 Å` | `SGTLTIEKSVDGEEKASITVDLAENVDKEFSVDVTVDGKKHTVKFVLRYENGKYYLIETATAEGYELASATLTDNATGETRELTITEYTENGKKYYKVELNPDPDKDYTLNLDNKKGG` |
| **`9N30`** | `LM2379` (`DIP014`) | `120 aa` | `LYS7(NZ)–ASN115(CG) = 1.42 Å`; `GLU60(OE2)–NZ = 2.87 Å` | `STKITVEKVLKVGDKTYTKTETFELKKGESKTFKFTFTVDGKTYTFTVEIKPTPDGFEVKEKPSQDKNFKLTSVSYTNNTTGEKETLELKYDEKENYNYATVKLKYNEDYTVTFKNEKGG` |
| **`9NMZ`** | `LM4150` (`DIP046`) | `128 aa` | `LYS9(NZ)–ASN100(CG) = 1.45 Å`; `GLU74(OE1)–NZ = 4.25 Å` | `SGKTINVTVNKTFYDGDTEIYTKTFNDTFTFSSYGETKSTTFTDSFTDPTTKETINYTITVSSTLLPGSLVVTVTETVSGNYKVDSITATYDGTNLTINITNKKTDDPNPDTKTETFTFPTSLPAGSG` |

---

## 5. Practical Takeaway for the Project

- If the PI wants the **Baker-group split `DIPtag`/`DIPcatcher` sequences (`sDIP01`, `sDIP02`, `sDIP03`, `rsDIP03`)**, they were **invented by Milles & Baker (`10.64898/2026.08.13.744004`)** and their exact split sequences exist **only** in the Cloudflare-gated bioRxiv Supplementary Information (`Table S1`) — so only a human/browser download of the `10.64898/2026.08.13.744004` SI file can retrieve them right now.
- If the PI was referring to the **cited predecessor papers** that inspired the tag/split architecture, their exact sequences are **already in hand**: Tezcan's *de novo* split **`dnIPB-2`** (`10.1021/jacs.5c03319`, `PDB 9MXX`, tag `ASASLDEQPPSLDKTRKIYNKKAVKLP`) and Howarth's **`DogTag`** (`DIPATYEFTDGKHYITNEPIPPK`, `10.1016/j.chembiol.2021.07.005`), **`SpyTag001/003`**, and **`SnoopTag`** (all already verified in our `N = 23` benchmark panel).
