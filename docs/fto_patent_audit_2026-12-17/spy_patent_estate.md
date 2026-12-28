# SpyTag / SpyCatcher & Oxford University Innovation Patent Estate Dossier

**Audit Date:** 2026-12-17  
**Scope:** Exhaustive, quote-verified patent & FTO audit of the entire **SpyTag / SpyCatcher / Oxford University Innovation (Isis Innovation / Mark Howarth)** patent estate, Spy-derivative technologies, VLP/SpyBiotech spinout filings, and **Bio-Rad Laboratories (`Bio-Rad AbD Serotec GmbH`)** commercial licensing and downstream patents across US, EP, WO, CN, JP, and major jurisdictions.  
**Companion Sequence Ledger:** [`spy_patented_seqs.json`](file://<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/spy_patented_seqs.json)

---

## Executive Summary & Key FTO Findings

1. **CRITICAL FINDING — `EP2534484B1` (Europe) Contains Unanchored Genus-Broad Split-Isopeptide Claims (Active until `2031-02-11`):**
   - Unlike the US patents (`US9547003B2`, `US10247727B2`, `US10527609B2`), where USPTO prosecution narrowed all claims strictly to **`Spy0128` (`>= 95%` identity to `SEQ ID NO: 1`)** and **`FbaB CnaB2` (`>= 80%` identity to `SEQ ID NO: 6`)**, the granted European patent **`EP2534484B1`** (no EPO opposition filed; active in GB, DE, FR, etc.) retained broad genus independent claims:
     - **Claim 1 (Method):** Covers producing a peptide tag (`5–50 aa`? Claim 2) and binding partner pair from **ANY** *"protein capable of spontaneously forming an isopeptide bond"*.
     - **Claim 2 (Composition of Matter):** Covers **ANY** peptide tag (`5–50 aa`) + binding partner (`>= 20 aa` fragment of said protein or `>= 70%` identity to said fragment) derived from **ANY** protein capable of spontaneously forming an isopeptide bond (where one carries Glu/Asp).
   - **Strategic Consequence:** Until `2031-02-11` in Europe, splitting a *natural wild-type* (or `>= 70%` identical) spontaneous isopeptide-forming protein carries literal infringement risk under `EP2534484B1` Claim 2, whereas a **synthetic *de novo* Catcher+Tag fold** (`< 70%` identity to any natural isopeptide protein) falls outside `EP2534484B1` Claim 2!

2. **Sequence Identity Cutoffs Across OUI Patents:**
   - **US Gen 1 (`US9547003B2`, `US10247727B2`, `US10527609B2`):** `>= 80%` identity to FbaB `CnaB2` (`SEQ ID NO: 6`) retaining `K15`/`D101`; `>= 95%` identity to `Spy0128` (`SEQ ID NO: 1`). Expiry: `2033-07-23` (`US9547003B2` w/ PTA), `2031-06-30` (`US10247727B2`), ~`2031-02-11` (`US10527609B2`). **No CN or JP national phase entries were filed for Gen 1.**
   - **Gen 2 (`WO2018/197854A1` family):** `>= 80%` identity to SpyCatcher002 (`SEQ ID NO: 2` / `SEQ ID NO: 101`) anchored to `K34, E80` + `>= 1` of 8 rate-enhancing mutations; US expiry `2038-09-11` (`US11873323B2` w/ PTA); EP expiry `2038-04-24` (`EP3615556B1`).
   - **Gen 3 (`WO2020/183198A1` family):** `>= 80%` identity to SpyCatcher003 (`SEQ ID NO: 1` / `SEQ ID NO: 2`) anchored to `K31, E77` + `>= 1` of `E91, D103, E108`; granted in US (`US12466861B2`), CN (`CN113767111B`), JP (`JP7707070B2`), AU (`AU2020234063B2`), pending EP (`EP3938380A1`). Expiry: ~`2040-03-13`.
   - **Spy-Derivatives:** `SnoopTag / SpyLigase` (`WO2016/193746A1`, `>= 70%`), `SpyDock` (`WO2020/115252A1`, `>= 80%`), `DogTag/DogCatcher` (`WO2022/214795A1`, `>= 80%`), `SpySwitch` (`WO2023/099876A1`, `>= 80%`), `DoubleCatcher` (`WO2025/046229A1`, `>= 70–80%`), `LemonCatcher` (`WO2025/074091A1`, `>= 80%`).

3. **Other Broad Method/Architecture Claims to Watch (Non-Sequence-Limited):**
   - **`WO2016/193746A1` / `US10526379B2` / `EP3303374B1` Claims 1 & 43:** Broadly claim *methods/uses of producing a fusion protein using **at least two orthogonal pairs** of isopeptide-bond-forming peptide linkers*. (Does NOT cover single-pair labeling like our Tag+Catcher.)
   - **`WO2025/046229A1` Claim 1 (`DoubleCatcher`):** Broadly claims *any bivalent polypeptide scaffold* with two spontaneous isopeptide peptide-binding domains + a protease-cleavable reversible blocking peptide. (Does NOT cover monovalent Catcher labeling.)
   - **`US11453883B2` Claim 1 (`Bio-Rad SpyDisplay`):** Broadly claims *two-vector phage display* (`pIII/pVI/pVII/pVIII/pIX` + antibody/Fab/scFv/sdAb) coupled covalently via any spontaneous/enzymatic tether-capture pair. (Covers phage display vectors only, NOT soluble protein labeling.)

4. **Correction to Prior Phase 0 Note:**
   - `WO2015/011462A1` is an unrelated subsea reel patent (*Aquatic Engineering and Construction Ltd*), **NOT** SpyLigase. SpyLigase/KTag was claimed by OUI inside **`WO2016/193746A1`** (`US10526379B2` / `EP3303374B1`, Claim 19(6)) and falls under Gen 1 FbaB `CnaB2` fragment claims (`>= 20 aa` / `5–50 aa`). **SpyStapler / BDTag** was developed and patented by **Peking University** (`CN111073925B`, `CN110272913B`), not OUI, though its CnaB2 fragments still overlap Gen 1 FbaB claims in US/EP.

---

## Master Patent Estate Matrix

| Family / System | Key Patent / Pub Numbers | Assignee(s) | Priority Date | Est. Expiry | Status | Sequence Identity Cutoff | Broad Non-Seq Claims? |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Gen 1: SpyTag / SpyCatcher (001) & Isopeptag** | **WO2011/098772A1**, **US9547003B2**, **US10247727B2**, **US10527609B2**, **EP2534484B1** *(no CN/JP)* | Oxford Univ. Innovation Ltd (formerly Isis Innovation) | `2010-02-11` | `2033-07-23` (US9547003 w/ PTA); `2031-06-30` (US10247727); `2031-02-11` (EP) | **Active / Granted** (EP unopposed) | US: `>= 80%` (FbaB SEQ 6), `>= 95%` (Spy0128 SEQ 1). EP/WO: `>= 70%` | **YES in EP2534484B1** (Claims 1–2 cover *any* spontaneous isopeptide protein split!). **NO in US.** |
| **Gen 2: SpyTag002 / SpyCatcher002** | **WO2018/197854A1**, **US11059867B2**, **US11873323B2**, **EP3615556B1**, **CN118580325A**, **KR102642896B1**, **AU2018258000B2**, **CA3060025C** | Oxford Univ. Innovation Ltd | `2017-04-24` | `2038-09-11` (US11873323 w/ PTA); `2038-04-24` (EP/WO) | **Active / Granted** (US, EP, KR, AU, CA); Pending CN118580325A | `>= 80%` to SEQ ID NO: 2 / 101 (+ K34, E80 + 1–8 muts); exact Markush SEQ ID NO: 1 for Tag | No (anchored to SEQ ID NOs) |
| **Gen 3: SpyTag003 / SpyCatcher003** | **WO2020/183198A1**, **US12466861B2**, **EP3938380A1**, **CN113767111B**, **JP7707070B2**, **AU2020234063B2** | Oxford Univ. Innovation Ltd | `2019-03-14` | `2040-03-13` | **Active / Granted** (US, CN, JP, AU); Pending EP | `>= 80%` to SEQ ID NO: 1 / 2 (+ K31, E77 + 1–3 of E91/D103/E108); SEQ ID NO: 3/5/6 Tag | No (anchored to SEQ ID NOs) |
| **SnoopTag / SnoopCatcher + SpyLigase / KTag** | **WO2016/193746A1**, **US10526379B2**, **EP3303374B1**, **JP6883529B2**, **KR102818627B1**, **CN116199733A**, **AU2016272543B2**, **CA2987821C** | Oxford Univ. Innovation Ltd | `2015-06-05` | `2036-06-03` | **Active / Granted** | `>= 70%` (SEQ ID NOs: 1, 2, 5, 6, 9, 10, 13, 14, 33, 34, 109) | **YES** (Claims 1 & 43: *any* 2 orthogonal isopeptide pairs for fusion assembly) |
| **SnoopLigase** | **WO2018/189517A1**, **US10889622B2** | Oxford Univ. Innovation Ltd | `2017-04-10` | `2038-04-10` | **Active / Granted** (US) | ~`70–80%` (RrgA D4 ligase) | Ligase-specific |
| **SpyStapler / BDTag** | **CN111073925B**, **CN110272913B** (plus Abera **WO2020/165425A1** use) | Peking University (Wen-Bin Zhang lab) | `2019` | ~`2039` (CN) | **Granted (CN)**; CnaB2 fragments overlap OUI Gen 1 | N/A (CnaB2 fragments covered at `>= 80%` US / `>= 70%` EP under Gen 1) | Tripartite stapler / catenane |
| **SpyDock (Spy&Go)** | **WO2020/115252A1**, **US12275762B2**, **EP3891172B1** | Oxford Univ. Innovation Ltd | `2018-12-05` | `2039-12-05` | **Active / Granted** (US, EP) | `>= 80%` to SEQ ID NO: 1 / 2 (+ E79A/G/S/N/T non-covalent) | No (anchored to SpyCatcher002 + E79X) |
| **DogTag / DogCatcher** | **WO2022/214795A1**, **US20240182530A1**, **EP4320140A1**, **CN117062828A**, **JP7931775B2**, **CA3214614A1**, **KR20230165919A** | Oxford Univ. Innovation Ltd | `2021-04-08` | `2042-04-01` | **Granted (JP)**; Pending US/EP/CN/CA/KR | `>= 80%` to SEQ ID NO: 1 / 2 (DogCatcher) & 18 / 19 (DogDock) | No (anchored to RrgA D4 / DogTag SEQ 3) |
| **SpySwitch** | **WO2023/099876A1**, **EP4441079B1**, **US20250002528A1**, **CN118632863A**, **KR20240111802A** | Oxford Univ. Innovation Ltd | `2021-11-30` | `2042-11-29` | **Granted (EP)**; Pending US/CN/KR | `>= 80%` to SEQ ID NO: 1 / 2 (+ E77X + H30, H84, H85) | No (anchored to SpyCatcher003 + His switch) |
| **DoubleCatcher / SpyMask** | **WO2025/046229A1** | Oxford Univ. Innovation Ltd | `2023-08-30` | `2044-08-28` | **Pending PCT** | `>= 70%` (domains SEQ 1–12); `>= 80%` (full scaffold) | **YES** (Claim 1: *any* bivalent scaffold w/ protease-cleavable mask) |
| **LemonTag / LemonCatcher** | **WO2025/074091A1**, **EP4771037A1** | King's College London & OUI | `2023-10-02` | `2044-10-02` | **Pending PCT/EP** | `>= 80%` to SEQ ID NO: 2 / 15 (+ non-basic R32 + cold/acid muts) | No (anchored to SpyCatcher003 + R32X) |
| **VLP / Plug-and-Display / SpyBiotech** | **WO2016/112921A1** (**US10526376B2**, **US11129882B2**); **WO2019/211630A2** (**US12433944B2**); **WO2021/084282A1**; **WO2022/234276A1**; **WO2025/109342A1** | Univ. Copenhagen (AP205) / SpyBiotech Ltd (exclusive VLP vaccine licensee) | `2015-01-15` / `2018-05-04` | `2036`–`2044` | **Active / Granted** (US) & Pending | VLP / MI3 / adenovirus capsid display via isopeptide tags | **YES** (VLP/capsid covalent antigen display) |
| **Bio-Rad: SpyDisplay / Periplasm / Fc / SpyLock** | **US11453883B2**, **US12188023B2**, **WO2019/193418A1**; **US11674164B2** (**WO2020/188350A1**); **WO2020/188356A1**; **WO2020/188346A1**; **US20240368234A1** (**WO2024/231728A3**) | Bio-Rad AbD Serotec GmbH | `2018-04-05` to `2023-05-05` | `2039-04-06` to `2044-05` | **Active / Granted** (`US11453883`, `12188023`, `11674164`) & Pending (`SpyLock`) | `>= 70%` / `>= 50%` (spec) for SpyTag/SpyCatcher in phage display, periplasm, Cys-lock | **YES** (`US11453883` Claim 1: *any* covalent phage display vector pair for antibodies) |

---

## 1. Generation 1: `SpyTag / SpyCatcher` (`FbaB CnaB2`) & `Isopeptag / Pilin-C` (`Spy0128`)

- **PCT Publication:** `WO2011/098772A1` (`PCT/GB2011/000188`), Priority: `2010-02-11` (`GB201002362D0`), Filed: `2011-02-11`, Published: `2011-08-18`. ([Google Patents](https://patents.google.com/patent/WO2011098772A1/en))
- **Assignee / Inventor:** Oxford University Innovation Ltd (originally Isis Innovation Limited); Inventor: Mark Howarth.
- **National/Regional Counterparts & Status (Verified via Google Patents Family):**
  - **US:**
    - `US9547003B2` (`US13/578,070`, filed `2011-02-11`, granted `2017-01-17`, **Active**, Anticipated Expiration w/ PTA: **`2033-07-23`**). ([URL](https://patents.google.com/patent/US9547003B2/en))
    - `US10247727B2` (`US15/359,796`, continuation filed `2016-11-23`, granted `2019-04-02`, **Active**, Anticipated Expiration: **`2031-06-30`**). ([URL](https://patents.google.com/patent/US10247727B2/en))
    - `US10527609B2` (`US16/274,908`, continuation filed `2019-02-13`, granted `2020-01-07`, **Active**, est. expiry `2031-02-11`). ([URL](https://patents.google.com/patent/US10527609B2/en))
  - **EP:** `EP2534484B1` (`EP11706621.7A`, filed `2011-02-11`, granted `2014-11-19`, **Active**, NO EPO opposition filed within 9-month window, validated in GB/DE/FR etc., expiry **`2031-02-11`**). ([URL](https://patents.google.com/patent/EP2534484B1/en))
  - **CN / JP:** **No CN or JP national phase counterparts exist** in the `WO2011/098772` patent family (`US (3), EP (1), GB (1), WO (1)` only).

### Verbatim Independent Claims & Broad Genus Audit

#### A. Europe (`EP2534484B1` — Active): **GENUS-BROAD NON-SEQUENCE-LIMITED CLAIMS**
> **EP2534484B1 Claim 1 (Method):** *"A method of producing a peptide tag and binding partner pair which are capable of binding to each other by spontaneously forming an isopeptide bond comprising the steps of: a) selecting a protein capable of spontaneously forming an isopeptide bond b) identifying the position of an isopeptide bond in said protein c) designing a binding partner from said protein, wherein said binding partner comprises one reactive residue involved in the isopeptide bond d) either designing a peptide tag from said protein or screening a peptide library using the binding partner of part c) to identify a peptide tag, wherein said peptide tag comprises the other reactive residue involved in the isopeptide bond and wherein either the peptide tag or the binding partner comprises a glutamic acid or aspartic acid residue and neither the peptide tag nor the binding partner comprise both reactive residues involved in the isopeptide bond and e) producing the peptide tag and binding partner pair."*

> **EP2534484B1 Claim 2 (Composition of Matter — BROAD GENUS):** *"A peptide tag and binding partner pair wherein a) said peptide tag is from 5-50 amino acids in length and comprises one reactive residue involved in an isopeptide bond in a protein capable of spontaneously forming an isopeptide bond; b) said binding partner (i) comprises a fragment of said protein wherein said fragment is at least 20 amino acids in length or comprises a sequence which has at least 70% identity to said fragment and (ii) comprises the other reactive residue involved in the isopeptide bond in said protein and c) said peptide tag and binding partner are capable of binding to each other by spontaneously forming an isopeptide bond and wherein either the peptide tag or the binding partner comprises a glutamic acid or aspartic acid residue and neither the peptide tag nor the binding partner comprise both reactive residues involved in the isopeptide bond."*

> **EP2534484B1 Independent Claims 6 & 8:** Claim 6 covers the peptide tag (`>= 70%` identity to residues 302–308 of `SEQ ID NO: 1` or a `5–50 aa` fragment of `SEQ ID NO: 6` retaining `Asp101`); Claim 8 covers the binding partner (`>= 70%` identity to residues 31–291 of `SEQ ID NO: 1` or `>= 20 aa` fragment of `SEQ ID NO: 6` retaining `Lys15`).

#### B. United States (`US9547003B2`, `US10247727B2`, `US10527609B2` — Active): **STRICTLY SEQ-ANCHORED**
> **US9547003B2 Claim 1 (Pair):** *"1. A peptide tag and binding partner pair wherein a) said peptide tag is a peptide fragment of an isopeptide protein, said tag having a length of at least 5 amino acids but no more than 50 amino acids, and comprises a first reactive residue involved in formation of an intramolecular isopeptide bond in an isopeptide protein, wherein said peptide tag is either unconjugated or is conjugated to a heterologous protein or peptide or to another molecule and wherein said isopeptide protein is selected from the group consisting of (i) major pilin protein Spy0128 from Streptococcus pyogenes as set forth in SEQ ID NO:1 or a protein with at least 95% identity thereto capable of spontaneously forming an isopeptide bond, or (ii) FbaB from S. pyogenes as set forth in SEQ ID NO:6, or a protein with at least 80% identity thereto capable of spontaneously forming an isopeptide bond; b) said binding partner (i) comprises a different fragment of an isopeptide protein as set forth in (a)(i) or (a)(ii) wherein said fragment is at least 20 amino acids in length and (ii) comprises a second reactive residue involved in the isopeptide bond in said isopeptide protein, wherein the binding partner does not include the first reactive residue of the peptide tag; and c) said peptide tag and binding partner are capable of binding to each other and forming an isopeptide bond between the first and second reactive residues."*

> **US10247727B2 Claim 1 (Conjugated Binding Partner / SpyCatcher alone):** Covers *"A binding partner comprising a fragment of an isopeptide protein selected from the group consisting of: (i) FbaB protein from Streptococcus pyogenes as set forth in SEQ ID NO: 6, or a protein with at least 80% identity thereto capable of spontaneously forming an isopeptide bond; and (ii) major pilin protein Spy0128 from Streptococcus pyogenes as set forth in SEQ ID NO:1, or a protein with at least 95% identity thereto..."* conjugated to a nucleic acid, protein, peptide, small-molecule organic compound, fluorophore, metal-ligand complex, polysaccharide, nanoparticle, nanotube, polymer, or combination thereof.

> **US10527609B2 Claim 1 (Conjugated Peptide Tag / SpyTag alone):** Mirrors `US10247727B2` for the peptide tag (`5–50 aa`, `>= 80%` identity to `SEQ ID NO: 6` or `>= 95%` to `SEQ ID NO: 1`) conjugated to a nucleic acid, protein, peptide, **antibody**, small-molecule organic compound, **fluorophore**, etc.

### Verified Gen 1 Sequences & SEQ ID NOs
- **`SEQ ID NO: 1` (`Spy0128`, 340 aa, GenBank `AAK33238.1`):** Reactive pairs `K179–N303` (`E258` catalyst) and `K36–N168` (`E117` catalyst). `Isopeptag` = residues `293–308` (`TDKDMTITFTNKKDFE`, with `F307A` solubility variant in `Isopeptag-MBP`); minimal claimed core `302–308` (`TNKKDFE`); `Pilin-C` = residues `18–299` (minimal claimed `31–291`).
- **`SEQ ID NO: 6` (`FbaB CnaB2`, 102 aa, verified verbatim from `US9547003B2` FIG. 9):**
  `MTIEEDSATHIKFSKRDIDGKELAGATMELRDSSGKTISTWISDGQVKDFYLMPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHIVMVDA` (`K15–D101` isopeptide bond, `E61` catalytic Glu).
  - `SpyTag001` (13 aa): `AHIVMVDAYKPTK` (D7 reactive = Asp101 of `SEQ ID NO: 6`).
  - `SpyCatcher001` (115 aa core w/o His-TEV leader): `AMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI` (`I6M`? note SpyCatcher001 has `E` at Asp18/Glu37 vs `I` in `2X5P`, `Y` at `M55Y`).
  - `SpyCatcher001 ΔN1ΔC1` (83–84 aa minimal core, Li et al. 2014): `DSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNG`.

---

## 2. Generation 2: `SpyTag002 / SpyCatcher002` (`WO2018/197854A1` Family)

- **PCT Publication:** `WO2018/197854A1` (`PCT/GB2018/051065`), Priority: `2017-04-24` (`GB201706430D0`), Filed: `2018-04-24`, Published: `2018-11-01`. ([Google Patents](https://patents.google.com/patent/WO2018197854A1/en))
- **Assignee / Inventors:** Oxford University Innovation Ltd; Inventors: Mark Howarth, Anthony Keeble.
- **Global Family & Status:**
  - **US:** `US11059867B2` (granted `2021-07-13`, Active) & `US11873323B2` (`US17/372,652`, granted `2024-01-16`, Active, Expiration w/ PTA: **`2038-09-11`**). ([URL](https://patents.google.com/patent/US11059867B2/en))
  - **EP:** `EP3615556B1` (granted `2021-06-09`, Active, Expiration: **`2038-04-24`**; validated `DK3615556T3`, `ES2887004T3`, etc.).
  - **CN:** `CN118580325A` (published `2024-09-03`, Pending divisional/application).
  - **Other Granted:** `KR102642896B1`, `AU2018258000B2`, `CA3060025C`.

### Verbatim Independent Claims (`US11059867B2` / `WO2018/197854A1`)
> **US11059867B2 Claim 1 (Two-part linker):** *"1. A two-part linker comprising a peptide and a polypeptide, wherein: a) said peptide comprises an amino acid sequence as set forth in SEQ ID NO: 1, wherein: (i) X at position 1 is arginine or no amino acid; (ii) X at position 2 is glycine or no amino acid; (iii) X at position 5 is histidine or threonine; (iv) X at position 11 is alanine, glycine or valine; and (v) X at position 14 is arginine or lysine, wherein when X at position 1 is no amino acid, X at position 2 is no amino acid; and b) said polypeptide comprises: i) an amino acid sequence as set forth in SEQ ID NO: 2; ii) a portion of (i) comprising an amino acid sequence as set forth in SEQ ID NO: 101; iii) an amino acid sequence with at least 80% sequence identity to a sequence as set forth in SEQ ID NO: 2, wherein said amino acid sequence comprises a lysine at position 34, a glutamic acid at position 80 and one or more of the following: 1) threonine at position 5; 2) proline at position 16; 3) arginine at position 40; 4) histidine at position 65; 5) proline at position 92; 6) aspartic acid at position 100; 7) glutamic acid at position 108; and 8) threonine at position 116, wherein the specified amino acid residues are at positions equivalent to the positions in SEQ ID NO: 2; or iv) a portion of (iii) comprising an amino acid sequence with at least 80% sequence identity to a sequence as set forth in SEQ ID NO: 101, wherein the amino acid sequence comprises a lysine at position 10, a glutamic acid at position 56 and one or more of the following: 1) arginine at position 16; 2) histidine at position 41; 3) proline at position 68; and 4) aspartic acid at position 76 ... and wherein said peptide and polypeptide are capable of spontaneously forming an isopeptide bond between the aspartic acid residue at position 10 of SEQ ID NO: 1 and the lysine residue at position 34 of SEQ ID NO: 2 or position 10 of SEQ ID NO: 101."*

- **Additional Independent Claims (`US11059867B2`):** Claim 10 (peptide `SEQ ID NO: 1` alone), Claim 12 (polypeptide `SEQ ID NO: 2` / `101` / `>= 80%` variant with `2+` of the 8 mutations), Claim 14 (process for conjugating), Claim 15 (kit).
- **Important FTO Note:** `SEQ ID NO: 1` Markush (`X1=R/-, X2=G/-, X5=H/T, D10, X11=A/G/V, X14=R/K`) already covers **SpyTag003** (`RGVPHIVMVDAYKRYK`) as well as **SpyTag002** (`VPTIVMVDAYKRYK` / `KGVPTIVMVDAYKRYK` `SEQ ID NO: 100`), and Gen 2 Catcher `>= 80%` claims include `P92` (`A89P`) and `D100` (`Q97D`), creating overlapping protection through 2038–2040.
- **No non-sequence-limited genus claims:** All claims are anchored to `SEQ ID NO: 1`, `SEQ ID NO: 2`, or `SEQ ID NO: 101` (`>= 80%` identity).

---

## 3. Generation 3: `SpyTag003 / SpyCatcher003` (`WO2020/183198A1` Family)

- **PCT Publication:** `WO2020/183198A1` (`PCT/GB2020/050652`), Priority: `2019-03-14` (`GB201903479D0`), Filed: `2020-03-13`, Published: `2020-09-17`. ([Google Patents](https://patents.google.com/patent/WO2020183198A1/en))
- **Assignee / Inventors:** Oxford University Innovation Ltd; Inventors: Mark Howarth, Anthony Keeble.
- **Global Family & Status:**
  - **US:** `US12466861B2` (Active, Granted — confirmed via Google Patents family & Alida Biosciences virtual patent marking; anticipated expiry ~`2040`).
  - **EP:** `EP3938380A1` (Published EP regional phase).
  - **CN:** `CN113767111B` (Granted CN invention patent).
  - **JP:** `JP7707070B2` (Granted JP patent).
  - **AU:** `AU2020234063B2` (Granted AU patent).

### Verbatim Independent Claims (`WO2020/183198A1`)
> **WO2020/183198A1 Claim 1 (Polypeptide):** *"1. A polypeptide comprising: i) an amino acid sequence as set forth in SEQ ID NO: 1; or ii) a portion of (i) comprising an amino acid sequence as set forth in SEQ ID NO: 2; iii) an amino acid sequence with at least 80% sequence identity to a sequence as set forth in SEQ ID NO: 1, wherein said amino acid sequence comprises a lysine at position 31, a glutamic acid at position 77 and one or more of the following: 1) glutamic acid at position 91; 2) aspartic acid at position 103; and 3) glutamic acid at position 108; wherein the specified amino acid residues are at positions equivalent to the positions in SEQ ID NO: 1; or iv) a portion of (iii) comprising an amino acid sequence with at least 80% sequence identity to a sequence as set forth in SEQ ID NO: 2, wherein the amino acid sequence comprises a lysine at position 10, a glutamic acid at position 56 and one or more of the following: 1) glutamic acid at position 70; 2) aspartic acid at position 82; and 3) glutamic acid at position 87; wherein the specified amino acid residues are at positions equivalent to the positions in SEQ ID NO: 2, and wherein said polypeptide is capable of spontaneously forming an isopeptide bond with a peptide comprising an amino acid sequence as set forth in SEQ ID NO: 3, wherein said isopeptide bond forms between the aspartic acid residue at position 10 of SEQ ID NO: 3 and the lysine residue at position 31 of SEQ ID NO: 1 or position 10 of SEQ ID NO: 2."*

- **Other Claims (`WO2020/183198A1`):** Claims 2–7 stack `P89, D97, T2, P13, R37, H62, E105, T113`; Claim 8 adds `G9, T19`; Claim 10 adds `K52Q, V63D, Y69S, T88L, E96P`; Claims 18–20 cover use, process, and kits with `SpyTag002`/`SpyTag003` (`SEQ ID NO: 5` or `6`).
- **Kinetic/Functional Language Check:** Claims do **NOT** claim an unanchored kinetic cutoff (e.g., *"any protein with $k_2 \ge 10^5\text{ M}^{-1}\text{s}^{-1}$"*). All claims are anchored to **`>= 80%` identity to `SEQ ID NO: 1` (`113 aa` SpyCatcher003) or `SEQ ID NO: 2` (`92 aa` truncated SpyCatcher003)**.
- **Verified Sequences (`MN433887.1`, `MN433888.1`):**
  - `SpyCatcher003` (`SEQ ID NO: 1`, 113 aa): `VTTLSGLSGEQGPSGDMTTEEDSATHIKFSKRDEDGRELAGATMELRDSSGKTISTWISDGHVKDFYLYPGKYTFVETAAPDGYEVATPIEFTVNEDGQVTVDGEATEGDAHT`
  - `SpyTag003` (`SEQ ID NO: 3`, 16 aa): `RGVPHIVMVDAYKRYK`

---

## 4. Spy-Derivative & Related Oxford / Howarth / VLP Patents

### 4.1 `SnoopTag / SnoopCatcher` + `SpyLigase / KTag` (`WO2016/193746A1` Family)
- **Family:** `WO2016/193746A1` (`PCT/GB2016/051640`, prio `2015-06-05`, filed `2016-06-03`), granted as `US10526379B2`, `EP3303374B1`, `JP6883529B2`, `KR102818627B1`, `AU2016272543B2`, `CA2987821C`, `CN116199733A`. Expiry: **`2036-06-03`**. ([URL](https://patents.google.com/patent/WO2016193746A1/en))
- **Correction on `WO2015/011462A1`:** `WO2015/011462A1` is an unrelated subsea reel patent. OUI claimed `SpyTag` + `KTag` (`SEQ ID NO: 33`: `ATHIKFSKRD`) + `SpyLigase` (`SEQ ID NO: 34`, GenBank `KJ401122.1`) inside `WO2016/193746A1` Claim 19(6) and as `>= 20 aa` / `5–50 aa` FbaB fragments under Gen 1 (`US9547003B2`, `EP2534484B1`).
- **BROAD METHOD CLAIM ALERT (`WO2016/193746A1` Claims 1 & 43):**
  > **Claim 1:** *"A method of producing a fusion protein, said method comprising: a) contacting a first protein with a second protein ... to form an isopeptide bond ...; and b) contacting the linked protein from (a) with a third protein ... wherein said pair of peptide linkers used in (a) are orthogonal to the pair of peptide linkers used in (b)."*  
  > **Claim 43:** *"Use of at least two orthogonal pairs of peptide linkers for the production of a fusion protein, wherein each pair of peptide linkers reacts to form an isopeptide bond."*
  - **FTO Impact:** Applies only to **multi-step orthogonal assembly of 3+ proteins using two orthogonal isopeptide systems** — does NOT restrict a single Tag–Catcher covalent labeling pair.
- **Sequence Claims:** Claim 19 & Claim 23 cover `>= 70%` identity to `SnoopTag` (`SEQ ID NO: 1`: `KLGDIEFIKVNK`), `SnoopCatcher` (`SEQ ID NO: 2`), `SpyTag` (`SEQ ID NO: 13`), `SpyCatcher ΔN1` (`SEQ ID NO: 14`), `KTag` (`SEQ ID NO: 33`), `RrgATag / DogTag` (`SEQ ID NO: 9 / 109`).

### 4.2 `SnoopLigase` (`WO2018/189517A1` / `US10889622B2`)
- **Family:** `WO2018/189517A1` (prio `2017-04-10`), granted `US10889622B2` (OUI; Mark Howarth & Can M. Buldun). Expiry ~`2038`. Protects the tripartite RrgA D4 ligase `SnoopLigase` (GenBank `MG867372.1`) catalyzing `SnoopTagJr`–`DogTag` ligation.

### 4.3 `SpyStapler / BDTag` (Peking University — NOT OUI)
- **Patents:** `CN111073925B` / `CN110272913B` (Wen-Bin Zhang / Xia-Ling Wu, Peking University, *JACS* 2018, DOI `10.1021/jacs.8b08250`; cited in Abera `WO2020/165425A1`).
- **Sequences & Gen 1 Overlap:** `BDTag` (`ATHIKFSKRDEDGKELAGATMELRD`, 25 aa) + `SpyStapler` (61 aa disordered CnaB2 core) + `SpyTag001`. Because `BDTag` (`25 aa`) and `SpyStapler` (`61 aa`) are fragments of `FbaB CnaB2` (`SEQ ID NO: 6`) `>= 20 aa`, their commercial use in US/EP also falls inside OUI Gen 1 (`US9547003B2`, `US10247727B2`, `EP2534484B1`).

### 4.4 `SpyDock / Spy&Go` (`WO2020/115252A1` Family)
- **Family:** `WO2020/115252A1` (`PCT/EP2019/083905`, prio `2018-12-05`, filed `2019-12-05`), granted `US12275762B2` & `EP3891172B1` (OUI; Mark Howarth & Irsyad Khairil Anuar). Expiry: **`2039-12-05`**. ([URL](https://patents.google.com/patent/WO2020115252A1/en))
- **Verbatim Independent Claim 1:** Covers polypeptides with **`>= 80%` identity** to `SEQ ID NO: 1` (115 aa `AMVTTLS...`) or `SEQ ID NO: 2` (92 aa), wherein catalytic Glu (`pos 79` of `SEQ ID NO: 1` / `pos 56` of `SEQ ID NO: 2`) is mutated to `A/G/S/N/T` (`E79A` in `SpyDock`, plus `S51C, A91P, Q99D, K110E` in Claim 6–7) for reversible non-covalent affinity purification of `SpyTag001/002/003` (`SEQ ID NOs: 3–5`).

### 4.5 `DogTag / DogCatcher` (`WO2022/214795A1` Family)
- **Family:** `WO2022/214795A1` (`PCT/GB2022/050841`, prio `2021-04-08`, filed `2022-04-01`), granted `JP7931775B2`, pending `US20240182530A1`, `EP4320140A1`, `CN117062828A`, `CA3214614A1`, `KR20230165919A`, `AU2022254857A1`, `BR112023020647A2`. Expiry: **`2042-04-01`**. ([URL](https://patents.google.com/patent/WO2022214795A1/en))
- **Verbatim Independent Claim 1:** Covers polypeptides with **`>= 80%` identity** to `DogCatcher` (`SEQ ID NO: 1`, 104 aa, GenBank `MZ365292.1` core; `K9, E70` + `>= 2` of 10 mutations) spontaneously reacting with `DogTag` (`SEQ ID NO: 3`: `DIPATYEFTDGKHYITNEPIPPK`, `N17` reactive) at internal loops or termini. Independent Claims 10–11 cover non-covalent `DogDock` (`E70X`).

### 4.6 `SpySwitch` (`WO2023/099876A1` Family)
- **Family:** `WO2023/099876A1` (`PCT/GB2022/053017`, prio `2021-11-30`, filed `2022-11-29`), granted **`EP4441079B1`**, pending `US20250002528A1`, `CN118632863A`, `KR20240111802A`. Expiry: **`2042-11-29`**. ([URL](https://patents.google.com/patent/WO2023099876A1/en))
- **Verbatim Independent Claim 1:** Covers polypeptides with **`>= 80%` identity** to `SEQ ID NO: 1` (113 aa, GenBank `ON131074.1`) or `SEQ ID NO: 2`, with `E77[A/G/S/N/T]` + `H30, H84, H85` (and Claim 7 adds `H28, H32, T59, E91, I94, D103, P111`) for pH 5.0 or 37 °C gentle elution of `SpyTag001/002/003`.

### 4.7 `DoubleCatcher / SpyMask` (`WO2025/046229A1`)
- **Publication:** `WO2025/046229A1` (`PCT/GB2024/052240`, prio `2023-08-30`, filed `2024-08-28`, pub `2025-03-06`). Expiry: **`2044-08-28`**. ([URL](https://patents.google.com/patent/WO2025046229A1/en))
- **BROAD ARCHITECTURE CLAIM ALERT:**
  > **Claim 1:** *"A bivalent polypeptide scaffold comprising: (a) a first peptide-binding domain linked to a second peptide-binding domain by a first linker domain; and (b) a blocking peptide linked to the first or second peptide-binding domain by a second linker domain comprising a proteolytic cleavage site, wherein: (i) the first peptide-binding domain ... is capable of spontaneously forming an isopeptide bond with the first cognate peptide; (ii) the second peptide-binding domain ... is capable of spontaneously forming an isopeptide bond with the second cognate peptide; and (iii) the blocking peptide binds selectively and reversibly to the binding site of the cognate peptide ... via the second linker domain."*
- **FTO Impact:** Claim 1 is **not restricted to SpyCatcher** — it covers *any* bivalent Catcher-Catcher scaffold using a protease-cleavable blocking peptide for stepwise bispecific assembly (Claim 4 uses `>= 70%` identity to `SEQ ID NOs: 1–12`). Does NOT affect monovalent Tag–Catcher labeling.

### 4.8 `LemonTag / LemonCatcher` (`WO2025/074091A1` / `EP4771037A1`)
- **Publication:** `WO2025/074091A1` (`PCT/GB2024/052526`, prio `2023-10-02`, filed `2024-10-02`, pub `2025-04-10`), `EP4771037A1`. Co-assigned to **King's College London** & **Oxford University Innovation Ltd** (Eamonn Reading, Dietmar Hammerschmid, Mark Howarth, Anthony Keeble). Expiry: **`2044-10-02`**. ([URL](https://patents.google.com/patent/WO2025074091A1/en))
- **Claim Scope:** `>= 80%` identity to SpyCatcher003 (`SEQ ID NO: 2/15`) with `K31, E77`, non-basic residue at position 32 (`R32V/T`), and mutations at positions `49, 56, 59, 94, 95` for cold/acidic (`-20 to 10 °C`, `pH 1.0–5.5`) HDX-MS capture.

### 4.9 `SpyTag-MI3 / VLP / Plug-and-Display` (`SpyBiotech` & Univ. Copenhagen)
- **University of Copenhagen / AdaptVac (`AP205` Plug-and-Display):** `WO2016/112921A1` (prio `2015-01-15`), `US10526376B2`, `US11129882B2`. Claims virus-like particles displaying antigens via spontaneous isopeptide tag-catcher conjugation.
- **SpyBiotech Limited (Oxford spinout, exclusive VLP/vaccine licensee from OUI):**
  - `WO2019/211630A2` / `US12433944B2` (*Vaccine composition*, prio `2018-05-04`, covers SpyTag/SpyCatcher + multimerization domains / `MI3` nanoparticles).
  - `WO2021/084282A1` (*Viruses with modified capsid proteins*, prio `2019-11-01`).
  - `WO2022/234276A1` / `EP4333864A1` (*Adenoviral vectors and vaccines thereof*, prio `2021-05-04`).
  - `WO2025/109342A1` (*Vaccines*, prio `2023-11-23`).
- **Academic/Other VLP Filings:** `WO2022/103891A1` (Caltech mosaic SpyCatcher003-mi3 nanoparticle vaccines).

---

## 5. Commercial Licensing Landscape & Bio-Rad Patents

### Licensing Structure (OUI → SpyBiotech, Bio-Rad, Alida Biosciences)
- **Oxford University Innovation (OUI)** retains ownership of the core SpyTag/SpyCatcher (001–003), SnoopTag, DogTag, SpyDock, SpySwitch, DoubleCatcher, and LemonCatcher IP and executes **field-segmented licensing**:
  - **Vaccinology / VLPs:** **Exclusive license** to Oxford spinout **SpyBiotech Limited** (co-founded by Mark Howarth and Sumi Biswas) for VLP/vaccine applications.
  - **Research Reagents, Diagnostics & Antibody Engineering:** **Non-exclusive / field-specific commercial licenses** granted to **Bio-Rad Laboratories (`Bio-Rad AbD Serotec GmbH`)** (and other tool licensees such as **Alida Biosciences**, whose virtual patent marking explicitly lists OUI's `US12466861B2` / `EP3938380` / `CN113767111B` / `JP7707070B2`).
- **Bio-Rad's Commercial Products Using OUI Licenses:**
  - **TrailBlazer™ Antibodies & Label Kits:** HuCAL recombinant Fabs/IgGs fused to `SpyTag` and covalently conjugated to `SpyCatcher` pre-labeled with **StarBright™ dyes, HRP, biotin, or FcCatchers/BiCatchers** (`1:1` site-specific labeling).
  - **Pioneer™ Antibody Discovery Platform:** Integrates **SpyDisplay** and **SpyLock / BiLockCatcher** for high-throughput Fab screening and 90-minute bispecific antibody assembly.

### Bio-Rad (`Bio-Rad AbD Serotec GmbH`) Proprietary Spy-Family Patents

| Patent / Pub Numbers | Title & Technology | Priority / Expiry | Status | Key Claim Scope & FTO Relevance |
| :--- | :--- | :--- | :--- | :--- |
| **US11453883B2**, **US12188023B2**, `US20260117235A1`, `WO2019/193418A1`, `EP3774926A1`, `CN111954683A` | **SpyDisplay:** *Display systems for proteins of interest* (Fab-SpyTag + pIII-SpyCatcher phage display) | Prio `2018-04-05`; US expiry `2039-04-06` (`US11453883`), `2039-05-28` (`US12188023`) | **Active / Granted** (`US11453883B2`, `12188023B2`) | **Claim 1 is broad over phage display:** Any two-vector system (`antibody/Fab/scFv/sdAb` + `phage pIII/pVI/pVII/pVIII/pIX`) coupled covalently via any spontaneous/enzymatic tether-capture pair. Dependent Claim 5 cites SpyTag/SpyCatcher (`>= 70%`, spec `>= 50%`). **No conflict with soluble antibody/enzyme labeling.** |
| **US11674164B2**, `WO2020/188350A1`, `JP7693553B2` | *Protection of SpyTag-containing periplasmic fusion proteins from protease Tsp and OmpT degradation* | Prio `2019-03-18` | **Active / Granted** (US, JP) | Covers *E. coli* periplasmic expression of SpyTag-POI fusions in `tsp-/ompT-` protease-deficient hosts. |
| `WO2020/188356A1`, `AU2020243436B2` | *Antigen binding fragments conjugated to a plurality of Fc isotypes and subclasses* | Prio `2019-03-18` | **Granted (AU)** / PCT | Modular coupling of SpyTagged Fabs to SpyCatcher-Fc panels. |
| `WO2020/188346A1`, `US20200299358A1` | *Antigen binding proteins* | Prio `2019-03-18` | Published | Recombinant antibody formats with SpyTag/SpyCatcher modules. |
| **US20240368234A1**, **WO2024/231728A3** | **SpyLock / BiLockCatcher:** *SpyCatcher analogs and uses thereof* (Hentrich et al., *Nat. Commun.* 2024) | Prio `2023-05-05`; est. `2044` | **Pending** (US/WO) | Engineered cysteine mutants of SpyCatcher/SnoopCatcher/DogCatcher/SilkCatcher reversibly inhibited by disulfide modification and unlocked by reducing agents (e.g., TCEP/DTT) for bispecific assembly. **0-Cys monovalent Catchers do not touch SpyLock.** |

---

## 6. Direct FTO Conclusions for `peptide_tag`

1. **Sequence Space to Stay Clear Of:** Maintain `< 70%` (ideally `< 30–35%` local and global) sequence identity against **all** entries in [`spy_patented_seqs.json`](file://<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/spy_patented_seqs.json) (`Spy0128`, `FbaB CnaB2`, `SpyCatcher001/002/003`, `SpyTag001/002/003`, `SnoopTag/Catcher`, `DogTag/Catcher`, `SpyDock`, `SpySwitch`, `SpyLigase`, `SnoopLigase`).
2. **Why *De Novo* Synthetic Folds Are Uniquely Protected in Europe (`EP2534484B1`):** Because `EP2534484B1` Claim 2 covers any `5–50 aa` + `>= 20 aa` (`>= 70%` identical) pair split from a natural *protein capable of spontaneously forming an isopeptide bond* until **`2031-02-11`**, **synthetic *de novo* Catcher+Tag pairs (`< 70%` identity to any natural isopeptide protein) are the cleanest FTO architecture globally (US, EP, CN, JP)**.
3. **Method/Format Carve-Outs:** Keep our product positioned as a **monovalent, 0-Cys, single-pair spontaneous covalent Tag–Catcher system** (avoiding: (i) two orthogonal isopeptide pairs in a single fusion synthesis per `WO2016/193746A1` Claim 1/43, (ii) protease-masked bivalent Catcher dimers per `WO2025/046229A1` Claim 1, (iii) two-vector covalent phage display per `US11453883B2` Claim 1, and (iv) disulfide-lockable Cys-Catcher bispecific assembly per `US20240368234A1`).
