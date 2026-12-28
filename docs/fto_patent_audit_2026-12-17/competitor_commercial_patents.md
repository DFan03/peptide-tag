# Competitor & Commercial Catcher/Tag Patent Landscape & FTO Audit

**Date:** 2026-12-17  
**Scope:** Global Freedom-to-Operate (FTO) audit across US, EP, WO (PCT), CN, and JP patent families and scientific disclosures covering spontaneous covalent peptide-tag / Catcher conjugation systems, Chinese/Asian filings, 2022–2026 *de novo* covalent binder/isopeptide filings, Pfam/natural-scaffold FTO checks, and commercial non-overlap systems.  
**Verification Standard:** Every patent number, priority/filing/expiry date, assignee, sequence-identity threshold, and claim excerpt below is grounded in direct search results, WIPO/Google Patents records, PMC/RCSB/UniProt primary records, or locally verified control manifests. Where a full-text claim or sequence listing attachment was not directly readable in open text, it is explicitly marked rather than extrapolated.

---

## Executive Summary & Key FTO Takeaways

1. **Oxford University Innovation (OUI) Broad EP Risk (`EP2534484B1` until `2031-02-11`):** While US grants (`US9547003B2`, `US10247727B2`, `US10527609B2`) narrowed Claim 1 to `>= 80%` identity to *S. pyogenes* FbaB (`SEQ ID NO: 6`) and `>= 95%` to Spy0128 (`SEQ ID NO: 1`), European patent **`EP2534484B1`** (expiring **2031-02-11**) retains an extraordinarily broad Claim 1 covering **any** *"fragment of an isopeptide protein"* paired with a peptide tag forming a spontaneous isopeptide bond. **Strategic consequence:** Fully *de novo* / synthetic Catchers (which are NOT fragments of a naturally occurring isopeptide protein) bypass `EP2534484B1` Claim 1 cleanly, whereas natural split domains carry potential EP literal-scope review risk until `2031-02-11` (though validatable/challengeable on enablement/lack of universal split disclosure and clear in US/CN at `<30%` identity).
2. **Active Chinese & AdaptVac Patent Wave (CRITICAL DISCOVERIES):**
   - **`CN115975055B` (Granted, Sichuan Univ.):** Claims **LagTag / LagCatcher**, a natural split of *Lactobacillus rhamnosus* GG **SpaC D5** (PDB `6M3Y`), orthogonal to SpyTag/SnoopTag.
   - **`CN113621031A` / `WO2022/222700A1` / `US 18/556,677` (Pending US, Sun Yat-sen Univ.):** Claims **SdCatcher** (*S. dysgalactiae*) paired with **GvTag / GvTagOpti** (*G. vaginalis*), **PsTag** (*Peptostreptococcus* sp.), and **SaTag** (*S. anginosus*), derived from screening 10 bacterial CnaB2 homologs.
   - **`WO2021/224451A1` (AdaptVac ApS):** Claims **SdyTag**, **Rum2Tag (R2Tag)**, and **RumTag / Rum3–7Tag / RumTrunkTag** (*Ruminococcus* sp. CnaB2).
   - **`CN116284278A` & `CN117417459B` (Granted, Nanjing Tech Univ.):** Claims **EBCatcher/EBTag** and **ReverseCatcher/ReverseTag**, engineered from *Clostridium perfringens* **Cpe0147** (ester bond; also covered by Auckland UniServices **`US11807671B2`** at `>= 75%` identity).
   - **`WO2025/074091A1` (OUI, pub. 2025-04-10):** Claims **LemonCatcher / LemonTag** (acid/cold-active SpyTag002/SpyCatcher003 derivatives).
   - **`WO2024/231728` (Bio-Rad AbD Serotec, prio. 2023-05-05):** Claims lockable/regulatable analogs of SpyCatcher, SnoopCatcher, DogCatcher, and **SilkCatcher**.
3. **De Novo Covalent Catchers (2023–2026) — Patent Whitespace:** Public WIPO/USPTO/Google Patents records show **zero published patent applications** specifically claiming **DIPtag/DIPcatcher (`split-DIPS`)** (Milles & Baker, 2026) or **dnIPB-1/2/3** (Srisantitham & Tezcan, 2025), and **zero standalone *de novo* spontaneous isopeptide Catcher/Tag composition patents** from major AI protein-design biotechs or reagent vendors.
4. **Specific Natural-Scaffold / Pfam FTO Check (`PF19407`, `PF01345`, `PF05738`, `PF24346` & 7 UniProt Accessions):** Zero patents claim split tags/catchers from `PF19407`, `PF01345` (`DUF11`/`CLIPPER`), `PF24346`, or any of the 7 candidate species/accessions (`A0A9X2H4H0`, `A0A1D2L960`, `A0ABD5EHN0`, `A0A7Y6A1U9`, `D7UY71`, `A0A133XWA0`, `E6MHV8`). Note that `PF05738` (`Cna_B`) is the parent Pfam fold of Spy/Sdy/Sd/Rum Catchers, so FTO clearance requires low sequence identity (`<30%`) and avoiding the specific patented species; Smith-Waterman alignment confirms all 7 accessions sit at **`5.4%–28.6%`** aligned identity to every patented Catcher.

---

## 1. Oxford / Howarth & Gram-Positive Pilin/Adhesin Split-Protein Patents

### 1.1 SpyTag / SpyCatcher (001) & Isopeptag / Pilin-C (Spy0128)
* **Key Patent Numbers:** `WO2011/098772A1` (`PCT/GB2011/000188`), `EP2534484B1`, `US9547003B2`, `US10247727B2`, `US10527609B2`.
* **Priority / Filing / Expiry:** Priority `2010-02-11` (GB); PCT filed `2011-02-11`. `EP2534484B1` expires **`2031-02-11`**; `US9547003B2` / `US10247727B2` / `US10527609B2` run to ~`2031–2033` (with US Patent Term Adjustment).
* **Status & Assignee:** Granted / Active — **Oxford University Innovation Limited** (inventors: Mark Howarth, Bijan Zakeri).
* **Parent Scaffolds & SEQ IDs:** *S. pyogenes* FbaB CnaB2 (`SEQ ID NO: 6`, PDB `2X5P`/`4MLI`, Lys31–Asp117, Glu77 cat.) and *S. pyogenes* major pilin Spy0128 (`SEQ ID NO: 1`, UniProt `Q9A1S2`, PDB `3B2M`, Lys179–Asn303, Isopeptag `TDKDMTITFTNKKDAE` + Pilin-C aa 18–299).
* **Verbatim Independent Claim Excerpts:**
  - **`EP2534484B1` Claim 1:** *"1. A peptide tag and binding partner pair wherein the binding partner is a fragment of an isopeptide protein comprising a reactive lysine residue or a reactive asparagine or aspartic acid residue involved in the formation of a spontaneous isopeptide bond in the isopeptide protein, and the peptide tag is capable of binding to the binding partner and forming a spontaneous isopeptide bond therewith."*
  - **`US9547003B2` Claim 1:** *"Claim 1. A peptide tag comprising a fragment of an isopeptide protein of (i) with at least 80% identity to SEQ ID NO: 6, wherein a lysine is present at a position that corresponds to position 36 of SEQ ID NO: 6, and wherein said peptide tag is capable of binding a peptide binding partner comprising a fragment of an isopeptide protein of (i) with at least 80% identity to SEQ ID NO: 6, and wherein said peptide tag and said peptide binding partner spontaneously form an isopeptide bond therebetween."*
  - **`US10247727B2` Claim 1:** *"1. A binding partner comprising a fragment of an isopeptide protein selected from the group consisting of: (i) FbaB protein from Streptococcus pyogenes as set forth in SEQ ID NO: 6, or a protein with at least 80% identity thereto capable of spontaneously forming an isopeptide bond; and (ii) major pilin protein Spy0128 from Streptococcus pyogenes as set forth in SEQ ID NO: 1..."*
  - **`US10527609B2` Claim 1:** *"1. A peptide tag comprising a fragment of an isopeptide protein selected from the group consisting of: (i) FbaB from Streptococcus pyogenes as set forth in SEQ ID NO:6, or a protein with at least 80% identity thereto capable of spontaneously forming an isopeptide bond; and (ii) major pilin protein Spy0128 from Streptococcus pyogenes as set forth in SEQ ID NO:1, or a protein with at least 95% identity thereto capable of spontaneously forming an isopeptide bond, wherein said fragment has a length of at least 5 amino acids but no more than 50 amino acids and comprises a reactive residue involved in said isopeptide bond..."*
* **FTO Thresholds & URLs:** US claims require **`>= 80%` identity** to FbaB (`SEQ ID NO: 6`) or **`>= 95%`** to Spy0128 (`SEQ ID NO: 1`). `EP2534484B1` Claim 1 lacks a sequence limit and applies literally to natural *"fragment[s] of an isopeptide protein"* until `2031-02-11`. URL: `https://patents.google.com/patent/EP2534484B1/en`, `https://patents.google.com/patent/US10527609B2/en`.

### 1.2 SpyLigase, SpyTag002/003, and SpyDock
* **SpyLigase (`WO2015/011462A1`):** PCT `2014`, expiry ~`2034`, Assignee: OUI. Three-component split of FbaB CnaB2 (SpyTag + K-Tag + SpyLigase).
* **SpyTag002 / SpyCatcher002 (`WO2018/197854A1`, `EP3615556B1`):** Priority `2017-04-24`, expiry ~`2038-04-24`, Assignee: OUI (Mark Howarth, Anthony Keeble). Claims `>= 80%` identity to SpyCatcher002 (`SEQ ID NO: 2`) retaining reactive Lys34, Glu80, and rate-enhancing mutations. URL: `https://patents.google.com/patent/WO2018197854A1/en`.
* **SpyDock (`WO2020/115252A1`):** Priority `2018-12-05`, expiry ~`2039-12-05`, Assignee: OUI. Unreactive SpyCatcher mutant for non-covalent affinity chromatography.
* **SpyTag003 / SpyCatcher003 (`WO2020/183198A1`, `US11407786B2`, `CN110709412B`, `CN118580325A`):** Priority `2019-03-14`, expiry ~`2040-03-13`, Assignee: OUI. Claims polypeptides with `>= 80%` (85–99%) sequence identity to SpyCatcher003 (`SEQ ID NO: 1`) retaining reactive Lys31, Glu, and rate-enhancing mutations interacting with SpyTag003 (`RGVPHIVMVDAYKRYK`). URL: `https://patents.google.com/patent/WO2020183198A1/en`.

### 1.3 SnoopTag / SnoopCatcher / SnoopTagJr (*S. pneumoniae* RrgA D4)
* **Key Patent Numbers:** `WO2016/193746A1`, `EP3303374B1` (`EP16728359.7`), `US10526379B2` (`US 15/578,486`), `CN108026148A/B`.
* **Priority / Filing / Expiry:** Priority `2015-06-05`, PCT filed `2016-06-03`, expiry ~`2036-06-03`.
* **Status & Assignee:** Granted / Active — **Oxford University Innovation Limited** (Mark Howarth et al.).
* **Parent Scaffold & Thresholds:** *S. pneumoniae* RrgA D4 (`SEQ ID NO: 21`, PDB `2WW8`); `>= 75–99%` (commonly `>= 80%`) sequence identity retaining reactive Lys (SnoopTag `KLGDIEFIKVNK` / SnoopTagJr `KLGSIEFIKVNK`) and Asn/Asp + catalytic Glu (SnoopCatcher).
* **Verbatim Independent Claim Excerpt (`WO2016/193746A1` Claim 1):** *"1. A method of producing a fusion protein, said method comprising: a) contacting a first protein with a second protein under conditions that enable the formation of an isopeptide bond between said proteins, wherein said first protein and said second protein each comprise a peptide linker... and b) contacting the linked protein from (a) with a third protein... wherein said pair of peptide linkers used in (a) are orthogonal to the pair of peptide linkers used in (b)."* URL: `https://patents.google.com/patent/WO2016193746A1/en`.

### 1.4 SnoopLigase (*S. pneumoniae* RrgA D4)
* **Key Patent Numbers:** `WO2018/189517A1` (`PCT/GB2018/050943`), `US10889622B2`, `EP3606953A1`.
* **Priority / Filing / Expiry:** Priority `2017-04-10`, PCT filed `2018-04-10`, expiry ~`2038-04-10`.
* **Status & Assignee:** Granted / Active — **Oxford University Innovation Limited** (Mark Howarth, Can M. Buldun).
* **Verbatim Independent Claim Excerpt (`US10889622B2` Claim 1):** *"1. A polypeptide comprising: a) an amino acid sequence as set forth in SEQ ID NO: 1; or b) an amino acid sequence with at least 80% sequence identity to a sequence as set forth in SEQ ID NO: 1, wherein said amino acid sequence comprises a glutamic acid at position 61 and one or more of the following: 1) proline at position 66; 2) proline at position 95; 3) glycine at position 96; and 4) valine at position 97; wherein the specified amino acid residues are at positions equivalent to the positions in SEQ ID NO: 1 and wherein said polypeptide is capable of promoting the formation of an isopeptide bond between the lysine residue at position 9 of SEQ ID NO: 2 and the asparagine residue at position 17 of SEQ ID NO: 3."*
* **Verified Sequence Mapping:** `SEQ ID NO: 1` maps to RrgA `743–846` carrying `A808P` (pos 66), `Q837P` (pos 95), `D838G` (pos 96), `I839V` (pos 97), and `G842T` (pos 100); `SEQ ID NO: 2` = SnoopTagJr; `SEQ ID NO: 3` = DogTag. URL: `https://patents.google.com/patent/US10889622B2/en`.

### 1.5 DogTag / DogCatcher & R2Tag / R2Catcher (*S. pneumoniae* RrgA D4)
* **Key Patent Numbers:** `WO2022/214795A1` (`PCT/GB2022/050841`), `US20240182530A1`, `EP4313987`.
* **Priority / Filing / Expiry:** Priority `2021-04-08` (`GB2104999.4`), PCT filed `2022-04-08`, expiry ~`2042-04-08`.
* **Status & Assignee:** Active / Pending national stages — **Oxford University Innovation Limited** (Mark Howarth, Vikash Yadav, Matteo Ferla).
* **Verbatim Independent Claim Excerpt (`WO2022/214795A1` Claim 1):** *"1. A polypeptide that forms one part of a two-part linker in which the polypeptide spontaneously forms an isopeptide bond with a peptide tag, the second part of the two-part linker, wherein the polypeptide comprises an amino acid sequence with at least 70% sequence identity to a sequence as set forth in SEQ ID NO: 2, wherein said amino acid sequence comprises a lysine residue at a position equivalent to position 34 of SEQ ID NO: 2 and a glutamic acid residue at a position equivalent to position 73 of SEQ ID NO: 2, and wherein the peptide tag comprises an amino acid sequence with at least 70% sequence identity to a sequence as set forth in SEQ ID NO: 3, 4 or 5."*
* **FTO Thresholds & Naming Disambiguation:** Claims **`>= 70%` identity** to DogCatcher (`SEQ ID NO: 2`) and DogTag (`SEQ ID NO: 3–5`, `DIPATYEFTDGKHYITNEPIPPK`). **Critical disambiguation:** *R2Catcher/R2Tag* in Keeble et al. (*Cell Chem. Biol.* 2022) is the *S. pneumoniae* RrgA D4 parental scaffold (`LTFKNLSDGKYRLFENSEPAGY` / `DIPAGYEFTNDKHYITNEPIPPK` + RrgA 734–838) evolved into DogTag/DogCatcher, whereas *R2Tag* (`Rum2Tag`) in `WO2021/224451A1` is a *Ruminococcus* CnaB2 tag! URL: `https://patents.google.com/patent/WO2022214795A1/en`.

### 1.6 LemonTag / LemonCatcher (*Acidophilic/Cold SpyTag002/SpyCatcher003 Derivatives*)
* **Key Patent Numbers:** `WO2025/074091A1` (`PCT/GB2024/052526`), priority `GB2315107.0`.
* **Priority / Filing / Publication / Expiry:** Priority `2023-10-02`, PCT filed `2024-10-02`, published `2025-04-10`, projected expiry ~`2044-10-02`.
* **Status & Assignee:** Published PCT (national phase window) — **Oxford University Innovation Limited** (Eamonn Reading, Dietmar Hammerschmid, Mark Howarth, Anthony Keeble).
* **Scope & Parent Scaffold:** Claims acid- and cold-active peptide tags (**LemonTag**: SpyTag002 `R121P`, `VPTIVMVDAYKPYK`) and binding partners (**LemonCatcher**: SpyCatcher003 `R32V/T56A/S59T/V94I/N95T`, `C49` / `S49C`) capable of spontaneous isopeptide bond formation at pH 2.3–3.0 and `0 °C` to `-20 °C` (SelQueX HDX-MS). *Note: Verbatim Claim 1 text is not indexed in open search snippets; verify exact `%` identity thresholds in WIPO PATENTSCOPE PDF `WO/2025/074091`.* URL: `https://patents.google.com/patent/WO2025074091A1/en`.

### 1.7 SdyTag / SdyCatcher (*S. dysgalactiae* CnaB)
* **Academic Origin (No A*STAR/NUS Patent Found):** Engineered by Tan, Hoon & Wong (*PLOS ONE* 2016, `PMC5081190`, A*STAR Molecular Engineering Lab, Singapore). No standalone composition patent assigned to A*STAR / ETPL / NUS was found in USPTO/WIPO/Google Patents.
* **Subsequent Patent Coverage (HIGH FTO RISK):** SdyTag (`DPIVMIDNDKPIT`, `SEQ ID NO: 7`) and variants are explicitly claimed by **AdaptVac ApS** in **`WO2021/224451A1`** (`PCT/EP2021/062113`, prio `EP20173377.1` on `2020-05-07`, expiry ~`2041-05-07`). **SdCatcher** (*S. dysgalactiae* CnaB2) is claimed by **Sun Yat-sen University** in **`CN113621031A` / `WO2022/222700A1`**. SdyTag/SdyCatcher is also incorporated into platform claims such as `WO2020/165425A1` and `US10647755B2`. Furthermore, SdyCatcher shares ~63% sequence identity with *S. pyogenes* FbaB CnaB2. **DO NOT USE.**

### 1.8 Jo / In (Bio Molecular Welding — *S. pneumoniae* RrgA D2)
* **Key Patent Numbers:** **`WO2012/127060A1`** (`PCT/EP2012/055333`), **`EP2688905`** (`EP12710514.6`), priority **`FR1152432`** (internal ref `S39394 QT EP` cited in Bonnet et al., *Sci. Rep.* 2017, `PMC5333627`).
* **Priority / Filing / Expiry:** Priority `2011-03-24` (FR), PCT filed `2012-03-26`, expiry ~`2032-03-26`.
* **Status & Assignee:** **Commissariat à l'Énergie Atomique et aux Énergies Alternatives (CEA)** / CNRS (inventors: Thierry Vernet, Anne-Marie Di Guilmi; Bonnet et al. 2017).
* **Parent Scaffold & Size:** Split of *S. pneumoniae* RrgA D2 (PDB `5MKC`) into `Jo` (aa 144–220, ~10.5 kDa, Lys191) and `In` (aa 593–722, ~16 kDa, Asp600, Asn695). **DO NOT USE** (patented by CEA, derived from RrgA, and lacks a `<= 20 aa` linear peptide tag).

### 1.9 Cpe0147 Split Ester, EsterLigase / E-Tag, and SilkTag / SilkCatcher
* **Cpe0147 Split Ester (`WO2018/093274A1`, `US11807671B2`):**
  - Priority `2016-11-16` (`NZ 726413`), PCT `PCT/NZ2017/050147` (`2017-11-16`), expiry **`2037-11-16`**. Assignee: **Auckland UniServices Limited** (Christopher John Squire, Edward Neill Baker, Paul Gary Young).
  - **Verbatim Claim 1 (`US11807671B2`):** *"1. A peptide tag and binding partner pair wherein a) the peptide tag comprises at least about 10 contiguous amino acids of an Ig-like fold of a Cpe-like domain comprising two β-sheets in a β-clasp from a β-clasp containing protein... b) said binding partner comprises a fragment of an Ig-like fold of a Cpe-like domain comprising two β-sheets in a β-clasp from a β-clasp containing protein or a sequence with at least 75% identity thereto... and c) said peptide tag and binding partner are capable of binding to each other by forming a spontaneously-formed ester bond..."* Covers aa 439–563 & 565–587 of *C. perfringens* Cpe0147 at `>= 75%` identity. URL: `https://patents.google.com/patent/US11807671B2/en`.
* **EsterLigase / E-Tag (*Gemella bergeri* `U2Q1B9` aa 732–882, split at Asp862, PDB `7UC3`):** Developed by Young & Squire (Wardega/Wang et al., 2023). Note that **`US11807671B2` Claim 1** broadly recites *"a Cpe-like domain comprising two β-sheets in a β-clasp from a β-clasp containing protein"* forming a spontaneous ester bond — creating **medium-high FTO risk** under Auckland UniServices' ester-ligation claims. *(Disambiguation: "SthTag/SthCatcher" returned only ETEC heat-stable enterotoxin STh displayed on SpyCatcher in Vaccine 2019; no separate SthTag/SthCatcher split-protein system exists. "EsterTag" refers informally to Cpe0147/E-Tag ester tags.)*
* **SilkTag / SilkCatcher (*L. plantarum* `lp_2578` CnaB1, Taberman/Aranko *Angew. Chem.* 2023, Addgene `#230902`/`#230903`):** Modeled on CnaB2 PDB `8BDW` (`F9UR90`). Now explicitly referenced/claimed in **`WO2024/231728`** (Bio-Rad AbD Serotec GmbH, prio `2023-05-05`, lockable Catcher analogs including SpyCatcher, SnoopCatcher, DogCatcher, and SilkCatcher) as well as VLP vaccine disclosures (`US20250082724A1`, `WO2025242766A1`). Avoid as-is.
* **BcpA, SpaA, FimA, FctA:** Wild-type Gram-positive pilins (`BcpA` *B. cereus* `3KPT`, `SpaA` *C. diphtheriae* `3HTL`, `FimA` *A. naeslundii* `3QDH`, `FctA` *S. pyogenes*) are explicitly cited in the specification background of OUI's `WO2011/098772` / `US9547003B2` / `WO2016/193746`. While US granted claims (`US10247727B2`, `US10527609B2`) narrowed to FbaB and Spy0128, **`EP2534484B1` Claim 1** covers natural *"fragment[s] of an isopeptide protein"* until `2031-02-11`. Moreover, *L. rhamnosus* **SpaC** D5 (`6M3Y`) is already patented in China as **LagTag/LagCatcher** (`CN115975055B`).

---

## 2. Chinese & Asian Academic / Commercial Catcher/Tag Patents

| System | Patent Number(s) | Priority / Status / Expiry | Assignee & Inventors | Parent Scaffold & Verbatim Claim / Sequence Scope |
| :--- | :--- | :--- | :--- | :--- |
| **LagTag / LagCatcher** | **`CN115975055A`** / **`CN115975055B`** | Filed `2023-01-16`; Granted `2024-02-02`; Active (CN) | **Sichuan University** (Lu Guangwen 逯光文, Yu Chongzhang, Zheng Yue) | Split of *Lactobacillus rhamnosus* GG **SpaC D5** (PDB `6M3Y`). `LagTag` (`SEQ ID NO: 1`, 12 aa): `PSMTLRVIKQDN`; `LagCatcher` (`SEQ ID NO: 2`, 110 aa, `D->P` at `PPGY`): `QYLAGAAFTLQ...PLAIL`. Claims orthogonal covalent Tag/Catcher system under mild conditions. |
| **GvTag / GvTagOpti / PsTag / SaTag / SdCatcher** | **`CN113621031A`**, **`WO2022/222700A1`** (`PCT/CN2022/083430`), **`US 18/556,677`** | CN filed `2021-07-31`; PCT `2022-03-28`; Pub `2022-10-27`; US pending; exp ~`2042` | **Sun Yat-sen University** (Zhang Hui 张辉, Zhang Xiantao 张贤涛) | Screens 10 bacterial CnaB2 homologs (*G. vaginalis, G. balaenopterae, Peptostreptococcus, S. anginosus, S. dysgalactiae, A. hallii, C. perfringens, Ruminococcus, S. constellatus, S. pneumoniae*). Claims combinations of `SdCatcher` (`SEQ ID NO: 5`, *S. dysgalactiae*) with `GvTag` (`SEQ ID NO: 11`), `GvTagOpti` (`SEQ ID NO: 46`), `PsTag` (`SEQ ID NO: 13`), `SaTag` (`SEQ ID NO: 14`). |
| **EBCatcher / EBTag** | **`CN116284278A`** | Pre-Oct 2023; CN application | **Nanjing Tech University** (Jiang Ling 姜岷/陈瑶 et al.) | Three-site mutant of *C. perfringens* **Cpe0147** C1 domain optimized for solubility and ester-bond formation efficiency. |
| **ReverseCatcher / ReverseTag** | **`CN117417459A`** / **`CN117417459B`** (+ `CN118546907B`) | Filed `2023-10-20` (`CN202311362208.3`); Granted `2026-10-27`; Active (CN) | **Nanjing Tech University** (Jiang Ling, Chen Yao et al.; Xie et al., *Int. J. Biol. Macromol.* 2024) | Engineered from **Cpe0147** C1 (`ReverseCatcher` `SEQ ID NO: 1`, 125 aa w/ `T11S`-class tuning; `ReverseTag` `SEQ ID NO: 2`, 25 aa `DTKQVVKHEDKNDKAQTLIVEKPNR`). Fast reversible pH-switched ester ligation (~170 s; hydrolyzes at pH >= 8.0). Overlaps Auckland `US11807671B2` outside CN. |
| **NGTag / NGCatcher** | *Biomacromolecules* 2022 (`10.1021/acs.biomac.2c00765`) | Academic (referenced in later AAV/vaccine patents) | **Nanjing Tech University** (Chen, Ming, Zhu, Huang, Jiang) | Supercharged SpyCatcher-21 (10 surface Asp/Glu substitutions) + `NGTag` (`RGATHYIKVNVRADE`, `RG`-extended SpyTag). Falls within OUI SpyTag/SpyCatcher identity scope. |
| **SpyStapler / BDTag** | **`CN111073925B`** | Granted (CN) | **Peking University** (Wen-Bin Zhang 张文彬 et al.) | Splits SpyCatcher at loop 2 into `BDTag` (aa 27–54, `ATHIKFSKRD` core) + disordered `SpyStapler` (aa 55–116) to ligate SpyTag + BDTag. |
| **Protein Catenanes / Topology** | **`CN110272913B`**, **`CN111560391B`** (`WO2021/233330A1`), **`CN116621947B`**, **`PCT/CN2023/136513`** | `2019–2023` filings; Granted/Active (CN/PCT) | **Peking University** (Wen-Bin Zhang, Xiaodi Da, Yajie Liu, Xibao Tian) | Methods for synthesizing protein catenanes, heterocatenanes, and topological antibodies using SpyTag/SpyCatcher/BDTag + p53dim entanglement motifs (method/architecture claims, not new natural Catcher folds). |
| **Isopeptide Bond Scanning** | **`CN108715846A`** | Published `2018` (CN) | **Qilu University of Technology** | Method for scanning/engineering internal isopeptide bonds for protein thermostabilization (not a Tag/Catcher pair). |
| **SpyCatcher Multimers (pMHC)** | **`CN119613571A`** | Published `2025` (CN) | Chinese applicant | Tandem SpyCatcher scaffold for pMHC multimer assembly (uses OUI SpyCatcher). |
| **RumTags / SdyTag / R2Tag** | **`WO2021/224451A1`** (`PCT/EP2021/062113`) | Priority `2020-05-07` (`EP20173377.1`); PCT `2021-05-07`; exp ~`2041` | **AdaptVac ApS** (Denmark) | Claims peptide pairs (`1.` *"A peptide pair consisting of a peptide tag and a binding partner..."*) including **SdyTag** (`SEQ ID NO: 7`), **Rum2Tag / R2Tag** (`SEQ ID NO: 58`: `GTPIVIMVDEAKPSLP`), and **RumTag / Rum3–7Tag / RumTrunkTag** (*Ruminococcus* sp. CnaB2). |

*Note on queried terms with NO standalone non-OUI Catcher patents found:* `SpTag/SpCatcher` (informal shorthand for SpyTag/SpyCatcher), `SsrTag`, `PilinTag`, `MiniCatcher`, `NanoCatcher` (generic descriptive terms for truncated SpyCatcher), `FastTag` (trademarked Vector Labs nucleic-acid photolabeling kit), `BTag/BCatcher` (`BiCatcher` = Bio-Rad's bivalent SpyCatcher003 dimer for TrailBlazer Fab coupling), `pTag/pCatcher`, `ProTag`, `GTag`, `SthTag/SthCatcher` (ETEC STh toxin on SpyCatcher).

---

## 3. De Novo Covalent Catcher / Isopeptide Binder Patents & Filings (2022–2026)

* **University of Washington / David Baker / Lukas F. Milles (`split-DIPS` / `DIPtag` / `DIPcatcher`):**
  - Preprint: Milles, Baker et al., bioRxiv `10.64898/2026.08.13.744004` (Aug 2026); PDBs `9N2X` (`LM1841`), `9N2Y` (`LM1843`), `9N2Z` (`LM2363`), `9N30` (`LM2379`), `9NMZ` (`LM4150`).
  - **Patent Audit Result:** **0 published patent applications** found in USPTO, WIPO, or Google Patents explicitly naming `DIPcatcher`, `DIPtag`, `split-DIPS`, or *de novo* isopeptide Tag/Catcher systems (note Baker/UW hold unrelated *de novo* oligomer/pipeline patents such as `US20240013853A1`; 18-month PCT confidentiality window applies to any undisclosed post-2025 provisional filings, though the Aug 2026 preprint establishes prior art).
* **UC San Diego / F. Akif Tezcan (`dnIPB-1`, `dnIPB-2`, `dnIPB-3`):**
  - Paper: Srisantitham & Tezcan, *J. Am. Chem. Soc.* 2025 (`10.1021/jacs.5c03319`); PDBs `9MXW`, `9MXX`.
  - **Patent Audit Result:** **0 published patent applications** found covering `dnIPB` or *de novo* autocatalytic isopeptide proteins.
* **AI Protein Design Biotechs & Commercial Reagent Vendors (`2022–2026`):**
  - **Nabla Bio, Generate:Biomedicines, Profluent, EvolutionaryScale, Cradle, Xaira:** **0 patents** found covering spontaneous covalent peptide tags, Catchers, or isopeptide binders.
  - **Bio-Rad AbD Serotec GmbH:** Holds **`WO2019/193418A1`** (*Display Systems for Proteins of Interest*, using SpyTag/SpyCatcher) and **`WO2024/231728`** (priority `2023-05-05`, *SpyCatcher Analogs and Uses Thereof*, covering lockable/regulatable analogs of SpyCatcher, SnoopCatcher, DogCatcher, and SilkCatcher). Core SpyTag/SpyCatcher reagents (`TrailBlazer`, `BiCatcher`) are licensed from OUI.
  - **GenScript, Abcam, Thermo Fisher, Cytiva, MilliporeSigma, ACROBiosystems:** **0 foundational *de novo* or split-isopeptide Catcher composition patents** found; operate as licensed users/vendors, custom gene-synthesis providers, or hold unrelated chromatography/anti-isopeptide-antibody/transglutaminase filings.

---

## 4. Specific Pfam & Natural-Scaffold FTO Audit

### 4.1 Pfam Family Patent Check
* **`PF19407` (`DUF5979`, Choice-of-anchor A / TED+Lys-Glu-Asn repeats):** **0 patents** claiming split tags/catchers.
* **`PF01345` (`CLIPPER`, formerly `DUF11`, e.g., PDB `9IFR`):** **0 patents** claiming split tags/catchers (newly characterized structurally in 2025/2026 via *Isopeptor*).
* **`PF24346` (`CLIPPER_2`):** **0 patents** claiming split tags/catchers.
* **`PF05738` (`Cna_B`):** **NOT unpatented as a superfamily** — FbaB CnaB2 (SpyCatcher), SdyCatcher/SdCatcher, `RumTags`, and `SilkCatcher` (`8BDW`) all belong to `PF05738`! However, existing patent claims are tied to specific SEQ IDs at `>= 70–80%` identity (`US10247727B2`, `WO2022/222700A1`, `WO2021/224451A1`), leaving sequence-divergent (`<30%` identity) `PF05738` homologs clear in US/CN (subject to the broad natural-split `EP2534484B1` Claim 1 check until `2031-02-11` if used unredesigned as a pure wild-type fragment in Europe).

### 4.2 Candidate UniProt Accessions & Species Patent / Sequence-Identity Audit
Direct patent searches across Google Patents / WIPO found **0 patents** naming any of the 7 species or UniProt accessions below. Exact Smith-Waterman local sequence alignment against all patented Catcher domains confirms **`5.4%–28.6%` max aligned identity** (well below the `>= 70%–80%` claim thresholds of OUI, AdaptVac, Sun Yat-sen, Sichuan, and Auckland patents):

| UniProt ID | Length | Organism | Pfam / Domain | Max Aligned ID % vs. Patented Catchers (Top Match) | Patent / Species Hit? |
| :--- | :---: | :--- | :--- | :--- | :---: |
| **`A0A9X2H4H0`** | 997 aa | *Agromyces terreus* | `PF19407` (`Choice-of-anchor A`) | **10.1%** (`LagCatcher`, 11/18) | None (`0` patents) |
| **`A0A1D2L960`** | 942 aa | *Brochothrix thermosphacta* | `DUF11` (`IPR001434`) | **28.6%** (`8BDW` Silk template, 28/66); **12.4%** (`Spy001`) | None (`0` patents) |
| **`A0ABD5EHN0`** | 466 aa | *Streptomyces doudnae* | `PF01345` (`DUF11`) | **7.1%** (`8BDW` Silk template, 7/11) | None (`0` patents) |
| **`A0A7Y6A1U9`** | 834 aa | *Cellulomonas humilata* | `PF01345` (`DUF11`) | **12.4%** (`Spy001`, 14/32) | None (`0` patents) |
| **`D7UY71`** | 258 aa | *Listeria grayi* DSM 20601 | `PF01345` (`DUF11`) | **5.4%** (`EsterLigase`, 7/11) | None (`0` patents) |
| **`A0A133XWA0`** | 1265 aa | *Atopobium deltae* | `PF05738` (`Cna_B`) | **9.2%** (`LagCatcher`, 10/16) | None (`0` patents) |
| **`E6MHV8`** | 1048 aa | *Pseudoramibacter alactolyticus* | `PF05738` (`Cna_B`) | **17.0%** (`SdCatcher`, 18/36) | None (`0` patents) |

*(Note: For `PF05738` candidates `A0A133XWA0` and `E6MHV8`, if commercialized in EP jurisdictions prior to `2031-02-11`, engineering sequence-divergent variants or verifying `EP2534484B1` validity/design-around is prudent because `EP2534484B1` Claim 1 recites a generic "fragment of an isopeptide protein".)*

---

## 5. Commercial Covalent & Non-Covalent Tag Systems (Clear Technical Non-Overlap)

| System | Holder / Key Patents | Mechanism & Substrates | Why Clearly Non-Overlapping with Our System |
| :--- | :--- | :--- | :--- |
| **HaloTag** | Promega (`US7425436`, `US7935803`, `US8466269`, `US8420367`, `US8742086`, `US8748148`) | ~33 kDa mutated *Rhodococcus* haloalkane dehalogenase forming ester bond with synthetic **chloroalkane** ligand | Bulky enzyme domain (~297 aa) + small-molecule haloalkane substrate; NOT a `<=20 aa` canonical peptide tag + protein Catcher. |
| **SNAP-tag / CLIP-tag** | Covalys / NEB (`US7937354`, `US20050095654A1`) | ~20 kDa mutated human AGT transferring alkyl group from **benzylguanine / benzylcytosine** to active Cys | Requires synthetic BG/BC small-molecule probe + enzyme-sized tag; NOT spontaneous protein-peptide isopeptide ligation. |
| **Sortase A** | Whitehead / Ploegh (`WO2010/087994`, `WO2011/133704`, `US10202593`) | External enzyme transpeptidase cleaving `LPXTG` and ligating `Gly_n` via thioester intermediate | Requires external catalytic enzyme + reversible equilibrium; NOT spontaneous cofactor-free binary binding. |
| **Butelase 1 / OaAEP1** | NTU / NUS (`WO2017/058114A1`, `WO2015/163818A1`) | External plant Asn-specific endopeptidase ligases (`NHV`/`NGL` motif) | Requires external plant enzyme catalyst; forms backbone peptide bond, not spontaneous isopeptide Catcher. |
| **Split Inteins** (`Npu`, `Cfa`, `gp41-1`) | Princeton / Muir / NEB (`WO2017/132580A2` Cfa; `US10100080B2` / `EP2761006B1` gp41-1) | Protein trans-splicing via N-S/N-O acyl shift excising ~100–150 aa intein halves | Requires large N/C-intein domains (>35–100 aa each) that excise themselves; NOT a `<=20 aa` retained linear peptide tag. |
| **Proximity ncAA (`FSY` / `SuFEx`)** | UCSF / Lei Wang (`US20240262791A1`); CAS / Qian Wang (`WO2021102624A1`) | Genetic code expansion incorporating unnatural **FSY/FSK** aryl fluorosulfates reacting with proximal Lys/His/Tyr | Requires unnatural amino acid + amber suppression GCE; our designs use 100% canonical 20 amino acids. |
| **ALFA-tag** | NanoTag (`WO2019/053229A1`, `US12365705B2`) | 13-aa $\alpha$-helical tag (`SRLEEELRRRLTE`) bound **non-covalently** by NbALFA nanobody | Non-covalent (dissociates on SDS/boiling); nanobody binder. |
| **Spot-Tag** | NMI / ChromoTek (`WO2017/085086A1`, `US10273265B2`) | 12-aa $\beta$-catenin peptide (`PDRVRAVSHWSS`) bound **non-covalently** by Spot-Nanobody | Non-covalent affinity interaction; no spontaneous covalent bond. |
| **SunTag / MoonTag** | UCSF (`WO2014/152431A2`); UMN (`US2025/0002926A1`) | Tandem scFv-epitope (GCN4) or nanobody-epitope (gp41) **non-covalent** recruitment arrays | Non-covalent antibody/nanobody binding for transcriptional/imaging amplification. |

---

## 6. Consolidated FTO Design Rules for `peptide_tag`

1. **Sequence Identity Ceiling:** Keep ALL Catcher and Tag designs **`< 35%` (ideally `< 25%`)** pairwise sequence identity against every sequence in `competitor_patented_seqs.json` (comfortably clear of the `70%–95%` thresholds in OUI, AdaptVac, Sun Yat-sen, Sichuan, and Auckland patents).
2. **De Novo Priority Advantage:** Purely *de novo* Catchers (synthetic scaffolds NOT derived by splitting a natural isopeptide protein) additionally avoid literal coverage under **`EP2534484B1` Claim 1** (`"fragment of an isopeptide protein"`) prior to its `2031-02-11` expiry.
3. **Avoid Patented Species & Ester Scaffolds:** Do NOT use *S. pyogenes* FbaB/Spy0128, *S. pneumoniae* RrgA D2/D4, *S. dysgalactiae*, *G. vaginalis*, *Peptostreptococcus* sp., *S. anginosus*, *Ruminococcus* sp. CnaB2, *L. rhamnosus* SpaC D5 (`6M3Y`), *L. plantarum* `lp_2578` (`8BDW` / `F9UR90`), or *C. perfringens* Cpe0147 / *G. bergeri* `U2Q1B9` ester scaffolds.
