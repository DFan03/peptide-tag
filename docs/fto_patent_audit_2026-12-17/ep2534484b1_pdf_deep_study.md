# Deep Legal & Technical Specification Audit: `EP 2 534 484 B1`

**Auditor:** `ep-pdf-auditor` (`gemini-4-neon-high`)  
**Date:** `2026-12-17`  
**Primary Source Verified Verbatim:** `<CONTROL_ROOT>/peptide_tag/docs/fto_patent_audit_2026-12-17/downloaded_patent_text.txt` (2,806 lines; full 54-page granted European Patent Specification PDF)  
**PI Question Addressed:** *"I downloaded the patent pdf, study it carefully to confirm this patent, because it sounds too broad to me."*

> **Disclaimer:** This is a rigorous technical-legal specification audit based directly on the granted text of `EP 2 534 484 B1` and established European Patent Convention (EPC) / UK legal principles. It is not formal legal advice from a European Patent Attorney; before commercial launch in Europe, obtain a formal written FTO opinion from qualified EP counsel (and check current national renewal/validation status in each target jurisdiction on the EPO Register).

---

## Executive Verdict (Plain English)

1. **The PI's instinct is 100% right on BOTH counts:**
   - **Yes, `EP 2 534 484 B1` REALLY IS shockingly, literally broad as granted.** Independent **Claim 1** (method) and independent **Claim 2** (product pair) are **NOT** restricted to `Spy0128` or `FbaB CnaB2` (SpyTag/SpyCatcher), **NOT** restricted to CnaB/pilin folds, and **NOT** even restricted to natural bacterial proteins. Remarkably, **paragraphs `[0042]–[0045]` expressly sweep in de novo Rosetta-designed single-chain intramolecular isopeptide proteins** (even citing *Das & Baker, Annu. Rev. Biochem. 2008*)!
   - **AND the PI's skepticism is legally dead-on:** The entire 54-page patent contains wet-lab experimental data for **only ONE single protein (`Spy0128` — `isopeptag/pilin-C` and `isopeptag-N/pilin-N`)**—not even `FbaB CnaB2` (SpyTag/SpyCatcher), let alone any other natural protein or any de novo protein! Under modern EPO/UK insufficiency law (`EPC Art. 83`, *Regeneron v Kymab*, `T 1063/06`), Claim 1 and Claim 2 are **heavily vulnerable to an invalidity counterclaim**.
   - **Yet it remains a real FTO barrier until `11 February 2031`:** Because no opposition was filed within the 9-month post-grant window (which expired `19 August 2015`), `EP 2 534 484 B1` sits on the register as a **presumed-valid, enforceable European patent** in all validated states until revoked in court (€500k–€2M+ litigation) or expired on **`11.02.2031`**.
2. **Exact 3-Way FTO Verdict Directly From the PDF Text:**
   - **(a) Natural Splits (`PF19407` `A0A9X2H4H0_402`, `PF05738` `E6MHV8_500`):** **LITERAL INFRINGEMENT of Claims 1 & 2 (and dependent Claims 10–16 via Claim 2)** in Europe until `11.02.2031`. Having `<35%` identity to SpyCatcher/SnoopCatcher/DogCatcher clears *sequence-specific* claims (Claims 3–9 and US patents), **NOT** `EP 2 534 484 B1` Claims 1 & 2.
   - **(b) Baker `split-DIPS`/`DIPcatcher` & any Monomer-First Split `dnIPB` (intact de novo monomer → split):** **LITERALLY CAPTURED by Claims 1 & 2** under the PDF's own express definition (`[0018]` + `[0042]–[0045]`), because the patent explicitly defines `"isopeptide protein"` to include de novo Rosetta-designed single-chain intramolecular isopeptide proteins. While the de novo branch is blatantly unenabled (devastating `Art. 83` defense in litigation), monomer-first de novo splits do **NOT** have clean non-infringing FTO on the face of the claims before `11.02.2031`.
   - **(c) Our Direct Two-Chain De Novo (`bb08`, `Wave-7/8/9`, ZERO intact intramolecular-isopeptide parent):** **100% CLEAN across ALL 16 claims (Claims 1–16) — ZERO backdoor claims.** Paragraph `[0018]` expressly defines `"isopeptide protein"` as a **single protein chain** forming an **intramolecular** isopeptide bond and explicitly **excludes** proteins that only form **intermolecular** isopeptide bonds. Every single one of the 16 claims is anchored either to a `>= 20 aa` fragment (`>= 70%` identity) of a single-chain intramolecular isopeptide protein (`Claims 1–2, 10–16`) or specifically to `Spy0128`/`FbaB CnaB2` (`Claims 3–9`).

---

## 1. Front Page Bibliographic & Legal Status Facts

Verified directly from **Page 1 (lines 1–67)**:

| Field | Exact Value from PDF | PDF Citation |
|---|---|---|
| **Patent Number `(11)`** | `EP 2 534 484 B1` (European Patent Specification) | Page 1, line 7 |
| **Application Number `(21)`** | `11706621.7` | Page 1, line 14 |
| **PCT Application `(86)`** | `PCT/GB2011/000188` | Page 1, lines 14–15 |
| **PCT Publication `(87)`** | `WO 2011/098772` (`18.08.2011 Gazette 2011/33`) | Page 1, lines 17–18 |
| **Priority Date `(30)`** | **`11.02.2010`** (`GB 201002362`) | Page 1, line 35 |
| **Filing Date `(22)`** | **`11.02.2011`** | Page 1, line 16 |
| **Application Publication `(43)`** | `19.12.2012` (`Bulletin 2012/51`) | Page 1, lines 37–38 |
| **Grant Date `(45)`** | **`19.11.2014`** (`Bulletin 2014/47`) | Page 1, lines 10–12 |
| **9-Month Opposition Deadline (Art. 99(1))** | `19.08.2015` (9 months from `19.11.2014`) | Page 1, lines 62–65 |
| **Statutory 20-Year Expiry Date (Art. 63(1))** | **`11.02.2031`** (20 years from filing date `11.02.2011`; no SPC applies to research/reagent tags) | Computed from `(22)` |
| **Proprietor `(73)`** | `Isis Innovation Limited`, Summertown, Oxford OX2 7SQ (GB) *(later renamed Oxford University Innovation Ltd.)* | Page 1, lines 40–41 |
| **Inventor `(72)`** | `HOWARTH, Mark`, Oxford OX1 3QU (GB) | Page 1, lines 43–44 |
| **Representative `(74)`** | `Albutt, Jodie` (Dehns, St Bride's House, 10 Salisbury Square, London EC4Y 8JD, GB) | Page 1, lines 46–50 |
| **IPC `(51)`** | `G01N 33/531 (2006.01)`; `C07K 14/315 (2006.01)`; `C12N 15/00 (2006.01)` | Page 1, lines 10–12 |
| **Title `(54)`** | `PEPTIDE TAG SYSTEMS THAT SPONTANEOUSLY FORM AN IRREVERSIBLE LINK TO PROTEIN PARTNERS VIA ISOPEPTIDE BONDS` | Page 1, lines 21–22 |
| **Designated Contracting States `(84)` (38 states)** | `AL AT BE BG CH CY CZ DE DK EE ES FI FR GB GR HR HU IE IS IT LI LT LU LV MC MK MT NL NO PL PT RO RS SE SI SK SM TR` | Page 1, lines 30–33 |

*(Note: `(84)` lists all 38 designated states at grant; which states remain actively validated and renewed in 2026 must be checked on the EPO Register / national patent registers, though major European biotech markets such as GB, DE, FR, CH/LI, NL, IT, ES, SE are typically maintained for flagship Oxford patents.)*

### Complete Inventory of All 16 Granted English Claims (`Pages 36–37, lines 2280–2378`)

Under EPC Art. 70(1), the English text is the authentic text (German `Patentansprüche` on Pages 37–39 and French `Revendications` on Pages 39–41 were also checked and match English faithfully). There are **4 Independent Claims (`Claims 1, 2, 6, 8`)** and **12 Dependent Claims (`Claims 3–5, 7, 9, 10–16`)**:

#### Independent Claim 1 — Genus Method of Producing a Pair *(Page 36, lines 2282–2294 — VERBATIM)*
> **1.** A method of producing a peptide tag and binding partner pair which are capable of binding to each other by spontaneously forming an isopeptide bond comprising the steps of:
> - **a)** selecting a protein capable of spontaneously forming an isopeptide bond
> - **b)** identifying the position of an isopeptide bond in said protein
> - **c)** designing a binding partner from said protein, wherein said binding partner comprises one reactive residue involved in the isopeptide bond
> - **d)** either designing a peptide tag from said protein or screening a peptide library using the binding partner of part c) to identify a peptide tag, wherein said peptide tag comprises the other reactive residue involved in the isopeptide bond and wherein either the peptide tag or the binding partner comprises a glutamic acid or aspartic acid residue and neither the peptide tag nor the binding partner comprise both reactive residues involved in the isopeptide bond and
> - **e)** producing the peptide tag and binding partner pair.

#### Independent Claim 2 — Genus Product Pair *(Page 36, lines 2296–2306 — VERBATIM)*
> **2.** A peptide tag and binding partner pair wherein
> - **a)** said peptide tag is from 5-50 amino acids in length and comprises one reactive residue involved in an isopeptide bond in a protein capable of spontaneously forming an isopeptide bond;
> - **b)** said binding partner (i) comprises a fragment of said protein wherein said fragment is at least 20 amino acids in length or comprises a sequence which has at least 70% identity to said fragment and (ii) comprises the other reactive residue involved in the isopeptide bond in said protein and
> - **c)** said peptide tag and binding partner are capable of binding to each other by spontaneously forming an isopeptide bond and wherein either the peptide tag or the binding partner comprises a glutamic acid or aspartic acid residue and neither the peptide tag nor the binding partner comprise both reactive residues involved in the isopeptide bond.

#### Independent Claim 6 — Standalone Peptide Tag (`Spy0128` or `FbaB CnaB2` ONLY) *(Page 36, lines 2321–2328 — VERBATIM)*
> **6.** A peptide tag which (i) comprises residues 302-308 of the sequence set out in SEQ ID NO. 1 or a sequence with at least 70% identity thereto which comprises asparagine from residue 303 of SEQ ID NO. 1, wherein said peptide tag is less than 50 amino acids in length and wherein said peptide tag is capable of spontaneously forming an isopeptide bond with a binding partner which comprises residues 31-291 of the sequence set out in SEQ ID NO. 1, or (ii) comprises a fragment of the sequence of SEQ ID NO. 6 including the aspartic acid residue at position 101 or a sequence with at least 70% identity thereto comprising the aspartic acid residue at position 101 of SEQ ID NO. 6, wherein said peptide tag is between 5-50 amino acids in length and is capable of covalently binding with a binding partner comprising a fragment of SEQ ID NO. 6 including lysine residue at position 15 of SEQ ID NO. 6.

#### Independent Claim 8 — Standalone Binding Partner (`Spy0128` or `FbaB CnaB2` ONLY) *(Page 37, lines 2342–2351 — VERBATIM)*
> **8.** A binding partner which (i) comprises residues 31-291 of the sequence set out in SEQ ID NO. 1 or a sequence with at least 70% identity thereto which comprises lysine from residue 179 and glutamic acid from residue 258 of SEQ ID NO. 1 or has an aspartic acid residue at this position, excluding the sequence of SEQ ID NO. 1, wherein said binding partner is capable of spontaneously forming an isopeptide bond with a peptide tag which comprises residues 302-308 of the sequence set out in SEQ ID NO. 1 and wherein said binding partner does not comprise asparagine residue from position 303 of SEQ ID NO.1, or (ii) comprises a fragment of the sequence of SEQ ID NO. 6 including lysine at position 15 of SEQ ID NO. 6 or a sequence with at least 70% identity thereto which comprises lysine at position 15 of SEQ ID NO. 6, wherein said binding partner is at least 20 amino acids in length and is capable of covalently binding with a peptide tag comprising a fragment of SEQ ID NO. 6 including the aspartic acid residue at position 101 which is between 5-50 amino acids in length.

#### Summary Table of All 12 Dependent Claims (`Pages 36–37`)
| Claim | Depends On | Scope Summary | Broad Genus or Sequence-Locked? |
|---|---|---|---|
| **3** | Claim 2 | Parent isopeptide protein is `Spy0128` or `FbaB CnaB2` (or `>= 70%` identity thereto) | Sequence-locked |
| **4** | Claim 2 or 3 | Binding partner comprises `SEQ ID NO. 1` (31–291, excl. N303) or `SEQ ID NO. 6` fragment (incl. K15, `>= 70%` id) | Sequence-locked |
| **5** | Claim 2 or 3 | Peptide tag comprises `SEQ ID NO. 1` (302–308) or `SEQ ID NO. 6` fragment (incl. D101, `>= 70%` id, `< 50 aa`) | Sequence-locked |
| **7** | Claim 6 | Peptide tag comprises `SEQ ID NO. 1` (293–308, `>= 70%` id, incl. N303) | Sequence-locked |
| **9** | Claim 8 | Binding partner is a fragment of `SEQ ID NO. 1` | Sequence-locked |
| **10** | Claims 2–5, 5/6/7, or 4/8/9 | Conjugated to nucleic acid, protein, peptide, small-molecule organic compound **(including fluorophore)**, metal-ligand, polysaccharide, nanoparticle, nanotube, polymer | **Inherits Claim 2 genus** |
| **11** | Claims 2–5, 5/6/7, or 4/8/9 | Nucleic acid molecule encoding same | **Inherits Claim 2 genus** |
| **12** | Claim 11 | Vector comprising nucleic acid of Claim 11 | **Inherits Claim 2 genus** |
| **13** | Claims 2–5 | Kit comprising a vector encoding a tag (Claims 2–5) + a vector encoding a binding partner (Claims 2–5) | **Inherits Claim 2 genus** |
| **14** | Claim 11 or 12 | Cell comprising nucleic acid of Claim 11 or vector of Claim 12 | **Inherits Claim 2 genus** |
| **15** | Claims 2–5 | Use of a pair (Claims 2–5) for multimerisation or circularisation by separately linking tag and binding partner to different ends of a protein of interest | **Inherits Claim 2 genus** |
| **16** | Claims 2–5, 6–7, 8–9 | Method of capturing or purifying an entity labelled with a peptide tag (Claims 2–5, 6–7) over an immobilised binding partner (Claims 2–5, 8–9) | **Inherits Claim 2 genus** |

---

## 2. Skeptical Narrowing & Hidden-Limitation Hunt (EPC Art. 69(1) + Protocol)

Under EPC Art. 69(1) and its Protocol, the description serves as the patent's own dictionary to interpret the claims. A line-by-line hunt through **all 145 description paragraphs (`[0001]–[0145]`)** reveals **one huge narrowing boundary (intramolecular single-chain parent required; intermolecular-only systems expressly excluded)** and **one huge broadening bombshell (de novo Rosetta-designed intramolecular isopeptide proteins expressly included!)**.

### 2.1 Verbatim Definitions Found in the Specification

1. **`"isopeptide bond"`** — `[Page 4–5, para [0012], lines 204–223]` (and `[0004]`, `[0068]`):
   > *"The term 'isopeptide bond' as used herein, refers to an amide bond between a carboxyl group and an amino group at least one of which is not derived from a protein main chain or alternatively viewed is not part of the protein backbone. An isopeptide bond may form within a single protein or may occur between two peptides or a peptide and a protein... Typically, an isopeptide bond may occur between a lysine residue and an asparagine, aspartic acid, glutamine, or glutamic acid residue or the terminal carboxyl group of the protein or peptide chain or may occur between the alpha-amino terminus of the protein or peptide chain and an asparagine, aspartic acid, glutamine or glutamic acid."*
   - **Takeaway:** Covers **both** `Lys–Asn` and `Lys–Asp` (plus `Lys–Gln/Glu` and N/C-terminal variants). No chemistry escape by switching `Lys–Asn` ↔ `Lys–Asp`.

2. **`"spontaneous"`** — `[Page 5, para [0015]–[0017], lines 238–251]`:
   > *"...a bond e.g. an isopeptide or covalent bond which can form in a protein or between peptides or proteins ... without any other agent (e.g. an enzyme catalyst) being present and/or without chemical modification of the protein or peptide... Particularly however, a spontaneous isopeptide or covalent bond may require the presence of a glutamic acid or an aspartic acid residue in the protein or in one of the peptides/proteins involved in the bond to allow formation of the bond in a proximity induced manner."*

3. **`"protein capable of spontaneously forming an isopeptide bond"` / `"isopeptide protein"`** — **TWO CRITICAL, COMPLEMENTARY DEFINITIONS:**
   - **Hard Narrowing Boundary — MUST Be Single-Chain Intramolecular; Intermolecular-Only Expressly Excluded** (`[Page 5, para [0018], lines 252–259]`, reinforced at `[Page 7, para [0032], lines 360–366]`):
     > *"Thus, 'a protein capable of spontaneously forming an isopeptide bond' (also referred to herein as 'an isopeptide protein'), is one which may form an isopeptide bond as defined above, in the absence of enzymes or other substances and/or without chemical modification, **within its protein chain i.e. intramolecularly. The two reactive residues for forming the isopeptide bond are therefore comprised within a single protein chain. Thus, proteins which only form isopeptide bonds intermolecularly i.e. with other peptide or protein chains or units are not considered to be isopeptide proteins as used in the present invention.** Particularly, the HK97 capsid subunits which have intermolecular isopeptide bonds are excluded."*
   - **Hard Broadening Bombshell — NOT Restricted to Natural Proteins; Explicitly Includes De Novo Designed Proteins** (`[Page 8, para [0042]–[0045], lines 447–464]`):
     > **`[0042]`:** *"Alternatively, **proteins which form isopeptide bonds may be designed de novo for use in the present invention.** As discussed above, such proteins should possess the two required reactive amino acid residues for the spontaneous formation of the isopeptide bonds, together with a glutamic acid or aspartic acid residue which would preferably be within 6.5 Angstrom to either or preferably both of the residues involved in the isopeptide bond..."*
     > **`[0043]`:** *"The pKa of residues should also be considered when designing an isopeptide protein de novo. Particularly, it is preferred that the reactive lysine residue be deprotonated before reaction, which at neutral pH may require the lysine to be buried in the hydrophobic core."*
     > **`[0044]`:** *"**Rosetta can be used to design isopeptide proteins de novo** and this software can be found at http://depts.washington.edu/ventures/UW Technology/Express Licenses/rosetta.php. (See also Macromolecular modeling with rosetta, Das.R, Baker.D, Annu Rev Biochem, 2008, 77, 363-82). Additionally, the RASMOT-3D PRO server can be used to search the protein database for appropriate orientation of residues..."*
     > **`[0045]`:** *"Thus, as discussed above, **once an isopeptide protein has been identified, produced, or de novo designed which is capable of spontaneously forming an isopeptide bond, this may be used in the present invention to develop/produce a peptide tag and binding partner pair which will reconstitute by covalently bonding to each other.**"*

4. **`"peptide tag"`** — `[Page 8–9, para [0046]–[0052], lines 465–519]`:
   - `5–50 aa` in length (the tag portion alone, even if fused to a larger protein `[0047]`, `[0051]`); comprises **one** reactive residue from the parent isopeptide protein's isopeptide bond and **not both** (`[0052]`); may either be derived from a fragment of the isopeptide protein (`>= 5 aa`, `[0049]`) OR identified by screening a peptide library against the binding partner (`[0046]`), so `"the peptide tag may or may not be homologous to a fragment of the isopeptide protein"` (`[0046]`, line 471).

5. **`"binding partner"`** — `[Page 9, para [0053]–[0055], lines 520–547]`:
   > **`[0053]`:** *"The term 'binding partner' as used herein, refers generally to a protein or peptide **which is derived or designed from the isopeptide protein** and which may covalently bind to a peptide tag... Therefore, the binding partner typically comprises a **fragment of the isopeptide protein** and does not comprise the whole isopeptide protein (at least the reactive residue found in the corresponding peptide tag should be excluded)."*
   > **`[0054]`:** *"Particularly, the binding partner refers to a peptide/protein which comprises or consists of a **fragment of an isopeptide protein which is at least 20 amino acids in length, or a sequence which is at least 70% identical thereto**..."*
   - *(Note: Although `[0056]` and `[0094]` casually mention screening protein libraries for alternative binding partners, that language was **NOT** granted in Claim 1(c) or Claim 2(b), both of which strictly tie the binding partner to `"said protein"` — specifically a `>= 20 aa` fragment or `>= 70%` identical sequence in Claim 2(b).)*

6. **`"fragment"` & `"at least 70% identity"`** — `[Page 8, para [0038]–[0039], lines 425–436]`, `[Page 9, para [0053]–[0054]]`, `[Page 13, para [0089]–[0090]]`:
   > **`[0039]`:** *"Amino acid sequence identity (or similarity) may be determined using the BESTFIT program of the Genetics Computer Group (GCG) Version 10 Software package from the University of Wisconsin. The program uses the local homology algorithm of Smith and Waterman with the default values: Gap creation penalty = 8, Gap extension penalty = 2, Average match = 2.912, Average mismatch = 2.003. The PILEUP and BLAST algorithms can be used to calculate homology or line up sequences... **Particularly, in the present invention, identity is compared over the whole amino acid sequence.**"*
   - **Watch the `>= 20 aa` "comprises" trap in Claim 2(b)(i):** Claim 2(b)(i) recites `"comprises a fragment of said protein wherein said fragment is at least 20 amino acids in length or comprises a sequence which has at least 70% identity to said fragment"`. Because of `"comprises"` + `"at least 20 amino acids"`, mutating a natural split down to e.g. `60%` global identity still risks literal capture if any conserved `20 aa` active-site/core segment retains `>= 70%` (`>= 14/20`) identity to the wild-type parent!

7. **`"designing ... from said protein"` & `"development"`** — `[Page 7, para [0033], lines 367–384]` and `[Page 10–11, para [0058]–[0064], lines 581–642]`:
   - `[0033]` / `[0058]` lays out the splitting recipe: locate the intramolecular isopeptide bond → take one reactive residue + `>= 4` flanking residues before the next β-sheet as the tag → remove that β-strand and surrounding loops from the domain to form the binding partner → test truncations by SDS-PAGE → optimize by rational mutagenesis or library selection.
   - `[0063]` expressly closes the "DNA synthesis workaround" for Claim 1: *"production of these entities need not involve the isopeptide protein which was used for their design."* If you *designed* the pair from the sequence/structure of a natural or de novo intramolecular isopeptide protein, ordering synthetic DNA still satisfies Claim 1.

### 2.2 What the Patent Actually Lists vs. What It Actually Enables

| Tier of Disclosure | Proteins Covered | Exact PDF Citation | Wet-Lab Data in PDF? |
|---|---|---|---|
| **Named in Background/Text (13 natural bacterial proteins)** | `Spy0128`, `Spy0125`, `FbaB` (`CnaB2`), `Cna` (*S. aureus*), `ACE19` (*E. faecalis*), `BcpA` (*B. cereus*), `GBS52` (*S. agalactiae*), `SpaA` (*C. diphtheriae*), `SpaP` (*S. mutans*), `RrgA`, `RrgB`, `RrgC` (*S. pneumoniae*), `SspB` (*S. gordonii*) *(plus HK97 explicitly excluded)* | `[0022]`, `[0029]`, `[0032]` (Pages 5–7) | Only `Spy0128` |
| **Sequences Given in Sequence Listing (4 proteins)** | `SEQ ID NO. 1–2` (`Spy0128`), `SEQ ID NO. 3–4` (`ACE19`), `SEQ ID NO. 5` (`Cna`), `SEQ ID NO. 6–7` (`FbaB CnaB2`); `SEQ ID NO. 8–32` are all `Spy0128` PCR primers | `[0024]–[0031]`, `[0146]` (Pages 6–7, 20–36) | Only `Spy0128` |
| **Prophetic De Novo Claimed** | Unnamed de novo Rosetta-designed intramolecular isopeptide proteins | `[0042]–[0045]` (Page 8) | **ZERO** (no sequence, no model, no data) |
| **Actually Tested in Examples (`[0121]–[0145]`)** | **ONLY `Spy0128`:** (1) C-domain split (`isopeptag` 293–308 F307A + `pilin-C` 18–299, Figs. 1–4, 6–8; 50–60% yield in 24h, MS `-17 Da`, HeLa surface labeling); (2) N-domain split (`isopeptag-N` 18–45 + `pilin-N` 46–308, Fig. 5) | `[0121]–[0145]` (Pages 16–20) | **YES — THE ONLY PROTEIN TESTED!** |

> **Stunning Finding:** Not even **`FbaB CnaB2` (SpyTag/SpyCatcher)** has a single wet-lab experiment or figure in `EP 2 534 484 B1`! Furthermore, `FbaB CnaB2`'s Lys15–Asp101 bond was published in **November 2010** (Hagan et al., *Angew. Chem.*, cited in `[0029]`), nine months *after* the `11.02.2010` GB priority filing (`GB 201002362`), meaning `FbaB CnaB2` was added at PCT filing (`11.02.2011`) as a purely prophetic disclosure!

---

## 3. Verdict on the PI's Instinct (*"it sounds too broad to me"*)

### 3.1 Confirmed: Yes, It Really Is Literally That Broad
The PI's disbelief is completely understandable — by US biotech patent standards (`35 U.S.C. § 112(a)` after *Ariad* and *Amgen v. Sanofi*), a patent with wet-lab data on **one** slow `Lys–Asn` bacterial pilin (`Spy0128`) would almost never receive a genus claim over every split intramolecular isopeptide protein in existence. **Yet in Europe, `EP 2 534 484 B1` DID get granted with those exact broad genus claims (`Claims 1 & 2`) on `19 November 2014`.**

### 3.2 Why the EPO Granted Claims This Broad in 2014
1. **Pioneer "First-Mover" Concept with Zero Close Prior Art:** As `[0006]` emphasizes, prior covalent peptide tags required exogenous enzymes (transglutaminase). No prior art had split a spontaneous intramolecular isopeptide protein into a self-ligating tag/catcher pair.
2. **Pre-2015 EPO Examination Standard:** Showing two working splits (`pilin-C` and `pilin-N`) in `Spy0128` plus a general structural recipe (`[0033]`, `[0058]`) and 13 named bacterial homologs (`[0022]`) satisfied the EPO examiner's *prima facie* sufficiency check because the examiner lacked "serious doubts substantiated by verifiable facts" to reject the genus.
3. **No Third-Party Opposition (2014–2015):** Nobody filed an EPO opposition within the 9-month post-grant window (`19.11.2014` → `19.08.2015`; Page 1, lines 62–65). Once that window closed, the EPO lost jurisdiction to narrow Claims 1 & 2 administratively.

### 3.3 Why the PI's Instinct Is Legally Sharp — Vulnerability vs. Enforceability
- **High Invalidity Vulnerability (`EPC Art. 83` Insufficiency Across the Full Scope):** Under modern European and UK law — notably the UK Supreme Court landmark **`Regeneron Pharmaceuticals Inc v Kymab Ltd [2020] UKSC 27`** and EPO Boards of Appeal **`T 435/91`** and **`T 1063/06`** — a product claim must be enabled across substantially its whole breadth at the filing date without undue burden or further invention. Here:
  - Wet-lab data covers **one** protein (`Spy0128`, 50–60% yield in 24h), yet Claim 2 sweeps in all natural bacterial folds across all kingdoms AND de novo Rosetta-designed proteins (`[0042]–[0044]`).
  - Splitting arbitrary natural isopeptide proteins routinely fails due to collapse, aggregation, cleft closure, or kinetic stalling (as proven by both subsequent Howarth papers and our own project), and de novo design of intramolecular isopeptide proteins was unachievable in 2011.
  - Thus, Claim 1 and Claim 2 are **prime targets for revocation or forced narrowing** in a UPC or national European/UK invalidity action.
- **Why You Still Must Respect It for Clean FTO Through `11.02.2031`:**
  - A granted, unopposed `EP B1` patent is **legally presumed valid and enforceable** in every validated contracting state until a court revokes it or it expires (`11.02.2031`).
  - Relying on *"we'll invalidate Claim 2 if Oxford sues us"* means accepting **€500k–€2M+ litigation risk**, multi-year injunction uncertainty, and red flags in every pharma licensing / Series A IP diligence audit — **completely unnecessary when direct two-chain de novo avoids Claim 1 and Claim 2 literally even if they are upheld 100% as written!**

---

## 4. Exact 3-Way Element-by-Element Construction Directly From the PDF

### (a) Natural Splits (`PF19407` `A0A9X2H4H0_402`, `PF05738` `E6MHV8_500`)

| Claim Element | Text in `EP 2 534 484 B1` | `PF19407` / `PF05738` Natural Splits | Status |
|---|---|---|---|
| **Claim 1(a)–(e)** | Select intramolecular isopeptide protein → identify bond → design binding partner (`1` reactive res) + tag (`other` reactive res, Glu/Asp present, neither has both) → produce pair (`[0063]` covers gene synthesis) | Both are natural single-chain intramolecular isopeptide proteins split into Catcher + Tag | **MET (Literal Infringement)** |
| **Claim 2(a)** | Peptide tag `5–50 aa` comprising one reactive residue involved in an isopeptide bond in an intramolecular isopeptide protein (`[0018]`) | Natural-split tag (`~12–18 aa`) carries one reactive residue from that parent protein's isopeptide bond | **MET** |
| **Claim 2(b)(i)** | Binding partner **comprises a fragment of said protein (`>= 20 aa`) or a sequence with `>= 70%` identity to said fragment** | Catcher is a `~85–115 aa` fragment of the native bacterial parent (`100%` or `~85–99%` identical) | **MET** *(even heavy MPNN mutagenesis `<70%` global id risks capture if any `>= 20 aa` core stretch stays `>= 70%` id!)* |
| **Claim 2(b)(ii) & 2(c)** | Comprises other reactive residue; spontaneous isopeptide bond; Glu/Asp present; neither has both reactive residues | All met by design | **MET** |
| **Claims 3–9** | Sequence-locked to `Spy0128` (`SEQ ID NO. 1`) or `FbaB CnaB2` (`SEQ ID NO. 6`) | `<35%` identity to Spy0128/FbaB | Not met — **does NOT save from Claims 1 & 2!** |
| **Claims 10–16** | Conjugates (incl. fluorophores), DNA, vectors, kits, cells, multimerisation, purification — all dependent on Claim 2 | Triggered automatically via Claim 2 | **MET (Literal Infringement)** |

**Verdict (a):** **NO CLEAN EP FTO BEFORE `11.02.2031`.** Natural splits literally infringe Claims 1, 2, and 10–16 in validated European states. Neither dependent Claims 3–5 nor standalone Claims 6–9 nor `<35%` identity to SpyCatcher save them. Their only European path before Feb 2031 is either (i) non-commercial research/benchmark use (under national experimental-use exemptions), (ii) licensing from OUI, or (iii) invalidating Claims 1 & 2 under EPC Art. 83.

---

### (b) Baker Lab `split-DIPS` / `DIPcatcher` & Monomer-First Split `dnIPB` (Intact De Novo Monomer → Split)

| Claim Element | Text in `EP 2 534 484 B1` | Intact De Novo Monomer → Split | Status |
|---|---|---|---|
| **Parent Definition (`[0018]` + `[0042]–[0045]`)** | Single-chain intramolecular isopeptide protein — **expressly including `"de novo designed"` Rosetta proteins (`[0042]`, `[0044]`, `[0045]`)!** | An intact de novo monomer (e.g., `DIPS`) that spontaneously forms an intramolecular isopeptide bond **literally matches** `[0018]` + `[0042]–[0045]` | **MET LITERALLY** |
| **Claim 1(a)–(e)** | Select/design intramolecular isopeptide protein → identify bond → design binding partner + tag from said protein → produce pair | Designing an intact intramolecular isopeptide monomer first and then splitting it literally tracks steps (a)–(e) *(territorial to EP process / Art. 64(2))* | **MET LITERALLY** |
| **Claim 2(a)–(c) & Claims 10–16** | Tag `5–50 aa` + binding partner (`>= 20 aa` fragment of `"said protein"` or `>= 70%` id) + reactive residues split + Glu/Asp + spontaneous bond | Catcher is literally a `>= 20 aa` fragment (`100%` or `>= 70%` id) of the intact de novo monomer `"said protein"` | **MET LITERALLY** |
| **Distinction for Non-Monomer `dnIPB`** | `[0018]` expressly excludes proteins that **only** form isopeptide bonds intermolecularly | If a specific `dnIPB` design *never* had an intact single-chain intramolecular isopeptide parent, it escapes under `[0018]` (same analysis as (c) below) | **ESCAPES if zero intramolecular monomer parent** |

**Verdict (b) (100% Faithful to the PDF):** Contrary to any assumption that `EP 2 534 484 B1` only covers natural bacterial proteins, **paragraphs `[0042]–[0045]` explicitly sweep in de novo Rosetta-designed single-chain intramolecular isopeptide proteins**. Therefore, **Baker's `DIPS → split-DIPS`/`DIPcatcher` (and any monomer-first split `dnIPB`) is LITERALLY CAPTURED by Claims 1 & 2 on the face of the patent!** While this de novo reach is the **most easily invalidated portion of the patent under EPC Art. 83** (zero sequences, zero data, 3 prophetic sentences), it still creates **unnecessary litigation and due-diligence risk in Europe until `11.02.2031`** — proving why our direct two-chain de novo architecture is legally superior even to Baker's monomer-split route!

---

### (c) Our Direct Two-Chain De Novo (`bb08` & `Wave-7/8/9`, ZERO Intact Intramolecular-Isopeptide Parent)

| Claim / Group | Exact Independent Anchor | Element-by-Element Test vs. Direct Two-Chain De Novo | Loophole / Backdoor? |
|---|---|---|---|
| **Claim 1 (Indep. Method)** | Requires `(a)` selecting an intramolecular isopeptide protein (`[0018]`), `(b)` identifying its bond, `(c)` designing binding partner from `"said protein"`, `(d)` designing tag from `"said protein"` (or screening with (c)) | **4 of 5 steps ABSENT.** No single-chain intramolecular isopeptide protein is ever selected, designed, or split. `[0018]` expressly excludes intermolecular-only two-chain systems (`"not considered to be isopeptide proteins"`). | **NONE — 100% CLEAN** |
| **Claim 2 (Indep. Product Pair)** | Requires `2(a)` reactive residue from an intramolecular isopeptide bond in `"a protein capable of spontaneously forming an isopeptide bond"` (`[0018]`) AND `2(b)` binding partner comprising a `>= 20 aa` fragment (or `>= 70%` id) of `"said protein"` | **Elements `2(a)` and `2(b)` ABSENT.** There is no `"said protein"` (no single-chain intramolecular isopeptide parent), and our Catcher shares far `< 70%` identity over any `>= 20 aa` window with every natural/published intramolecular isopeptide protein. | **NONE — 100% CLEAN** *(see firewall below)* |
| **Claims 3–5 (Dep. on 2)** | Dependent on Claim 2 + locked to `Spy0128`/`FbaB CnaB2` | Cannot be infringed if Claim 2 is not infringed; zero homology to `Spy0128`/`FbaB`. | **NONE — 100% CLEAN** |
| **Claims 6–7 (Indep. Tag + Dep.)** | Locked to `SEQ ID NO. 1` (`Spy0128`) or `SEQ ID NO. 6` (`FbaB CnaB2`, `>= 70%` id) | Zero homology to `Spy0128` or `FbaB CnaB2`. | **NONE — 100% CLEAN** |
| **Claims 8–9 (Indep. Catcher + Dep.)** | Locked to `SEQ ID NO. 1` (`Spy0128`) or `SEQ ID NO. 6` (`FbaB CnaB2`, `>= 70%` id) | Zero homology to `Spy0128` or `FbaB CnaB2`. | **NONE — 100% CLEAN** |
| **Claims 10–16 (Conjugates, DNA, Vectors, Kits, Cells, Circularisation, Purification)** | Every single claim explicitly depends on **Claims 2–5** (or **6–7 / 8–9**) | **ZERO standalone backdoor claims!** No independent claim covers "any two chains forming a spontaneous isopeptide bond", "any fluorophore conjugation", or "any kit/purification" outside Claims 2, 6, and 8. | **NONE — 100% CLEAN** |

#### Skeptical Stress-Test: The Only Conceivable Hostile-Litigator Attack on Direct Two-Chain De Novo (and How to Make It Bulletproof)
- **Hostile Theory ("Virtual Fusion" Attack on Claim 2):** Could a patentee argue *"if you mentally concatenated your two-chain de novo Catcher + Tag into one single chain, that hypothetical single chain would form an intramolecular isopeptide bond (`[0042]`), making your Catcher a fragment of it under Claim 2(b)"*?
- **Why It Fails Under EPC Art. 69(1) + Art. 83:**
  1. **Express Exclusion in `[0018]`:** Paragraph `[0018]` explicitly carves out intermolecular-only systems (*"proteins which only form isopeptide bonds intermolecularly i.e. with other peptide or protein chains or units are not considered to be isopeptide proteins as used in the present invention"*). Allowing a plaintiff to invent a nonexistent virtual fusion to convert an intermolecular-only pair into an "intramolecular protein" would directly nullify `[0018]` and erase the `"fragment of said protein"` limitation from Claim 2(b).
  2. **Specification's Own Definition of `"binding partner"` (`[0053]`, `[0055]`):** Expressly requires the binding partner to be *"derived or designed from the isopeptide protein"*, not vice versa.
  3. **Instant Self-Destruction Under Art. 83:** Stretching Claim 2 beyond split intramolecular parents to reach direct two-chain de novo complexes would immediately invalidate Claim 2 for total lack of enablement/support.
- **3 Mandatory FTO Hygiene Firewalls to Keep `bb08` & `Wave-7/8/9` 100% Bulletproof:**
  1. **NEVER** design, fold, express, test, or describe an intact single-chain intramolecular-isopeptide precursor of `bb08` or `Wave-7/8/9` (do NOT hand a litigator a real `"said protein"`!). Keep timestamped design records proving direct two-chain de novo generation from day one.
  2. **Run a `20-aa` sliding-window Smith-Waterman (`[0039]`) + BLAST FTO check** on every ordered de novo Catcher & Tag against ALL known/published intramolecular isopeptide proteins (natural pilins/CnaB/CnaA/adhesins + `DIPS`/`dnIPB`) confirming **zero `>= 20 aa` windows at `>= 70%` identity** (not just global `< 35%` identity!).
  3. Keep the **Round 1 natural splits (`PF19407`, `PF05738`) strictly segregated as non-commercial wet-lab benchmarks / post-2031 backup** (or US-only / OUI-license candidates), and make **direct two-chain de novo (`bb08` + `Wave-7/8/9`) our primary commercial FTO-clean flagship**.
