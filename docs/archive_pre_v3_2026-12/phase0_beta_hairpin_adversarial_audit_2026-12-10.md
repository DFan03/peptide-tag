# Phase 0 Adversarial Red-Team Audit: $\beta$-Hairpin Covalent Peptide-Tag + Single Universal Catcher (`peptide_tag`)

**Date:** 2026-12-10  
**Author:** Adversarial Scientist-Auditor (`Gemini 4 Neon High`)  
**Upstream Anchors:** [`AGENTS.md`](../AGENTS.md) · [`phase0_universal_exit_geometry_2026-12-10.md`](phase0_universal_exit_geometry_2026-12-10.md) · [`phase0_tag_catcher_physicochem_lessons_2026-12-10.md`](phase0_tag_catcher_physicochem_lessons_2026-12-10.md) · [`phase0_fto_and_landscape_2026-12-10.md`](phase0_fto_and_landscape_2026-12-10.md)  
**Primary Literature & Structures Audited Directly:** Keeble et al., *Cell Chem. Biol.* 2022 (`10.1016/j.chembiol.2021.07.005`, `PMC8878318`) · Costa et al., *Protein Sci.* 2025 (`10.1002/pro.70342`, PDB `9IFR`) · Srisantitham & Tezcan, *JACS* 2025 (`10.1021/jacs.5c03319`, PDB `9MXW`/`9MXX`) · Milles & Baker, *bioRxiv* 2026 (`10.64898/2026.08.13.744004`) · Buldun et al., *JACS* 2018 (`10.1021/jacs.7b13237`) · Young et al., *Chem. Commun.* 2017 (`10.1039/c6cc09899a`) · Fujii/Wakasa/Takagi PA-tag & MAP-tag (`6LZ4`) · Direct RCSB mmCIF coordinate + SASA audits (`4MLI`, `2WW8`, `9IFR`, `3KPT`, `4HSQ`, `3HTL`, `3QDH`, `3UXF`, `2WZA`, `3TXA`).

---

## Executive Verdict: `SECONDARY / CONDITIONAL SUB-ARM ONLY (~20–25% Max)` — Do NOT Make $\beta$-Hairpin the Primary Flagship (or 50% Co-Flagship)

The PI's intuition—*"a $\beta$-hairpin tag makes the Catcher always grab it from the same side, whether at a terminus or in a loop"*—is **geometrically brilliant in principle**, and it genuinely solves the **one** problem linear tags physically cannot solve (**internal loop insertions**). **However, brutal empirical and atomic-coordinate red-teaming exposes five severe liabilities that make $\beta$-hairpin a BAD choice as our primary flagship under our locked hierarchy (`Solubility & High-Yield Monomeric Expression > Maximum Catcher Miniaturization`, RT Kinetics = Pass/Fail):**

1. **Directly Hurts Priority #1 (Solubility & Expression Yield):** Excising a 2-strand hairpin from a `2WW8`-style (`DogCatcher`) or upstream CnaA (`β7–β8`) core exposes **`628–851 Å²` of apolar cleft surface (`1.6–2.2×` SpyCatcher's `394 Å²`)**. Even after 7 solubilizing mutations + phage evolution, `DogCatcher` yielded **only `6–8 mg/L`** (`R2Catcher`: `4 mg/L`, precipitated at `0.6 mM`) vs `15–30+ mg/L` for standalone `SpyCatcher003`. Meanwhile, `9IFR` (CLIPPER)'s intact isopeptide-null mutant `K715A` collapses $T_m$ from `~80 °C` to `~45 °C`, breaks thermal refolding, and becomes Proteinase K sensitive—a glaring `apo`-stability warning. *(Only CnaA **edge-sheet `β8–β9`** splits avoid the `1.6–2.2×` hydrophobic canyon, bringing `dHyd` down to `389–415 Å²`.)*
2. **Surrenders Our #1 Differentiator (`Maximum Catcher Miniaturization << 9.5 kDa`):** Because removing 2 strands demands a 7-strand surviving core, a soluble $\beta$-hairpin Catcher hits a hard physical size floor at **`~95–112 aa` (`~10.5–12.5 kDa`)**—**larger than minimal SpyCatcher $\Delta\text{N1}\Delta\text{C1}$ (`84–92 aa`, `9.1–9.5 kDa`)** (`dnIPB-1`'s `88 aa` hairpin Catcher gave `0%` covalent yield!). By contrast, our **1-strand linear Strand-A Catcher** cleanly reaches **`65–85 aa` (`7.5–9.5 kDa`)**.
3. **The "Zero-Linker Same-Orientation Everywhere" Claim Breaks on Most Non-RrgA CnaA Scaffolds:** Crystal-coordinate analysis proves `DogCatcher` (`2WW8 D4`, `θ_N = 152.5°`) is a special **CnaB-type (`Glu803`) `β6–β7` hairpin**, NOT a typical CnaA `β8–β9` split. In canonical non-RrgA CnaA `β8–β9` domains, native `Catcher-N` exits **laterally (`38°–95°`)** (`4HSQ D2 = 38.1°`, `3HTL D2 = 61.6°`, `3KPT D2 = 77.2°`)—still needing a `(GGS)2–3` linker for GFP—with **only `9IFR` (`108°–117°`)** clearing the opposite hemisphere natively. Moreover, `DogTag` itself is **23 aa (`> 20 aa` DOA limit!)** and required **`GGGGS` spacers on BOTH sides (`33 aa` total insertion!)** inside `sfGFP` and `Gre2p` loops (`Keeble 2022`).
4. **Major Kinetics Reality Check (Correcting a Persistent Myth):** `DogTag / DogCatcher`'s actual published rate constant is **$k_2 = 760 \pm 20\text{ M}^{-1}\text{s}^{-1}$** (NOT `2.3 × 10^4 M^-1 s^-1`—that `~2.0 × 10^4` figure belongs to linear `SpyTag002`!). That is **`~720×` slower** than `SpyTag003/SpyCatcher003` (`5.5 × 10^5 M^-1 s^-1`) and actually **FAILS** our `>= 80%` yield in `30 min @ 1 µM` gate at `1:1` equimolar (**`57.8%`**, $t_{80\%} = 87.7\text{ min}$; only passes with `2×` Catcher excess at `85.4%`). Worse, un-evolved hairpin splits start brutally slow (`R2Tag/R2Catcher` = `3 M^-1 s^-1`; `dnIPB-1` = `0%`; `dnIPB-2` = `15%` in 24 h + 1.5 M TMAO) compared to WT linear CnaB splits (`SpyTag001` = `1,400–1,700 M^-1 s^-1`).
5. **Linear Strand-A Already Solves 1-Catcher Universality for `>90%` of Real Targets (N-/C-Termini):** ONE ultra-compact `65–85 aa` linear Strand-A Catcher with **1 backside `+x` Cys (`106°–121°`)** for dyes + **`(GGS)3` (`9 aa`)** for GFP natively clears C-term `Target–Tag` at `147°–169°` AND clears N-term `Tag–Target` with the exact same molecule—with shorter tags (`13–15 aa`), **Lys-on-Tag** (`0` reactive-Asn CHO glycosylation risk), higher *E. coli* yield, and smaller Catcher MW!

> **Portfolio Allocation Recommendation (Revising [`phase0_universal_exit_geometry_2026-12-10.md`](phase0_universal_exit_geometry_2026-12-10.md)):** Downgrade $\beta$-hairpin from `40–50%` Co-Flagship to a **disciplined `20–25%` (`4–5` pairs) Internal-Loop Specialist Sub-Arm** built strictly on non-RrgA CnaA **`β8–β9` edge-hairpins** (`3KPT D2`, disulfide-free `DUF11`/`9IFR` homologs, `4HSQ D2`), while keeping **`75–80%` (`14–19` pairs)** on **Ultra-Compact Linear Strand-A Catchers (`65–95 aa`, `13–15 aa` Lys-on-Tag)**!

---

## Axis 1: Exhaustive Prior Art & Patent FTO Red-Team

### 1.1 Complete Landscape of Published $\beta$-Hairpin / $\beta$-Turn Peptide-Tag Systems (2014–2026)

| System & Primary Reference | Chemistry & Binding Mode | Tag Length & Sequence | Catcher / Binder Size | Reported Kinetics / Affinity & Solubility | Key Limitations & Patent Status |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **DogTag / DogCatcher**<br>Keeble et al., *Cell Chem. Biol.* 2022 (`10.1016/j.chembiol.2021.07.005`) | **Covalent isopeptide** (`Lys742–Asn854`, cat `Glu803`; *S. pneumoniae* `RrgA D4` `2WW8` `β6–β7` hairpin) | **23 aa** (`DIPATYEFTDGKHYITNEPIPPK`); flanked by `G5S` (`33 aa` total) in `sfGFP`/`Gre2p` loops | **104–105 aa** (`11.7–12.0 kDa` core) | $k_2 = \mathbf{760 \pm 20\text{ M}^{-1}\text{s}^{-1}}$ (term), $1.0 \times 10^3$ (`sfGFP` loop), $850$ (`Gre2p` loop); `98%` max yield; soluble to `1.8 mM`; **yield only `6–8 mg/L`** | **PATENTED** (`WO2022/214795A1`, `WO2018/189517A1`, OUI); `23 aa` exceeds our `20 aa` cap; cross-reacts with `SnoopCatcher`; `~720×` slower than `SpyTag003` |
| **SnoopLigase (`SnoopTagJr` + `DogTag`)**<br>Buldun et al., *JACS* 2018 (`10.1021/jacs.7b13237`) | **3-part covalent ligase** (`RrgA D4` split: `SnoopTagJr` 12 aa linear + `DogTag` 23 aa hairpin + `SnoopLigase`) | `12 aa` (`KLGSIEFIKVNK`) + **`23 aa` `DogTag`** | ~104 aa ligase (retains product!) | Requires `1.5 M TMAO` / glycerol crowding, `4 °C`, **~48 h**; inhibited by physiological NaCl | **PATENTED** (`WO2018/189517A1`, OUI); 3-component slow ligase—unusable for simple 1:1 antibody dye labeling |
| **dnIPB-1 / dnIPB-2 Split Hairpins**<br>Srisantitham & Tezcan, *JACS* 2025 (`10.1021/jacs.5c03319`, `9MXW`/`9MXX`) | ***De novo* RFdiffusion C-term $\beta$-hairpin isopeptide** (`Lys–Asn`, cat `Glu`) | **23 aa** (`dnIPB-1` `89–111`) / **27 aa** (`dnIPB-2` `129–155`) | **88 aa** (`dnIPB-1`) / **128 aa** (`dnIPB-2`) | **`dnIPB-1` (`88 aa`): `0%` yield!** `dnIPB-2` (`128 aa`): only `~15%` yield after `24 h, 37 °C, 1.5 M TMAO` | **Cautionary proof** that `88 aa` hairpin Catcher lacks pre-organization and pure *de novo* hairpins stall at RT |
| **Cpe0147 Split-Ester & EsterLigase (`E-Tag`)**<br>Young et al., *Chem. Commun.* 2017 (`4NI6`/`4MKM`); Wang et al., *Biosensors* 2023 (`7UC3`) | **Covalent Thr–Gln ester** (His–Asp/Glu triad; *C. perfringens* / *G. bergeri*) | **23 aa** (`DTKQVVKHEDKNDKAQTLVVEKP`) / **21 aa** `E-Tag` | **125–131 aa** (`13.5–14.2 kDa`) | Requires overnight `4 °C` + `20% glycerol` (`EsterLigase`); **ester hydrolyzes at pH > 8** | **PATENTED** (`WO2018/093274A1`, `US11807671B2`, Auckland UniServices); bulky Catcher + alkaline instability |
| **PA-tag / NZ-1**<br>Fujii et al., *Protein Expr. Purif.* 2014; Tamura-Kawakami/Takagi lab | **Non-covalent** rat mAb/Fab recognizing a tight **type II $\beta$-turn** (`P–G`) | **12 aa** (`GVAMPGAEDDVV`, human podoplanin) | **~50 kDa Fab / 150 kDa IgG** | $K_d \approx 0.40\text{–}0.49\text{ nM}$; cleanly inserts into integrin/semaphorin loops & $\beta$-hairpins | **Non-covalent** (fails SDS/boiling); huge ~50 kDa Fab binder; **human podoplanin sequence hits endogenous human protein!** |
| **MAP-tag (`MAP8`) / PMab-1**<br>Fujii et al. 2016; Wakasa et al. 2020 (PDB `6LZ4`) | **Non-covalent** rat mAb/Fab recognizing a **U-shaped hairpin loop** | **12–14 aa** (`GDGMVPPGIEDK`; minimal **`MAP8` = 8 aa**) | **~50 kDa Fab / 150 kDa IgG** | $K_d \approx 3.7\text{ nM}$; inserts cleanly into GPCR & FnIII loops/$\beta$-hairpins (cited in `Keeble 2022`!) | **Non-covalent**; bulky Fab/IgG reagent; mouse podoplanin origin |
| ***De Novo* $\beta$-Strand/Hairpin Traps**<br>Baker Lab (2024–2026) | **Non-covalent** RFdiffusion clefts trapping amyloidogenic $\beta$-strands/hairpins (`tau`, `TTR`, `FtsQBL`) | 10–18 aa $\beta$-motifs | ~80–130 aa miniproteins | nM non-covalent affinity | **Non-covalent**; target-specific amyloid traps, not modular covalent labeling tags |

### 1.2 Patent FTO Audit of `WO2022/214795` (DogTag/DogCatcher) & Related Families

- **Target Patent Family:** **WO2022/214795A1** (*"Polypeptides that interact with peptide tags at loops or termini and uses thereof"*; PCT Application `PCT/GB2022/050841`, priority `GB2104999.4` filed `2021-04-08`, published `2022-10-13`, estimated expiry `~2042`; Applicant: **Oxford University Innovation Limited**; Inventors: Mark Howarth, Vikash K. Yadav, Matteo P. Ferla).
  - **Key URLs & National/Regional Family Members:**
    - PCT: [`WO2022214795A1`](https://patents.google.com/patent/WO2022214795A1/en)
    - United States: [`US20240182530A1`](https://patents.google.com/patent/US20240182530A1/en)
    - Europe: `EP4320146` (regional phase of `PCT/GB2022/050841`), plus CN/JP national phases.
    - Companion OUI RrgA D4 filings: [`WO2016193746A1`](https://patents.google.com/patent/WO2016193746A1/en) (`SnoopTag/SnoopCatcher`, expiry `~2036`) and [`WO2018189517A1`](https://patents.google.com/patent/WO2018189517A1/en) (`SnoopLigase` + `DogTag`, expiry `~2038`).
- **Exact Claim Boundary Assessment (FTO Risk):**
  1. **`WO2022/214795A1` / `US2024/0182530A1` is SEQUENCE-ANCHORED to `RrgA` domain 4 (`DogCatcher`/`DogTag`), NOT a generic monopoly on all $\beta$-hairpin tags:** Independent composition-of-matter claims define polypeptides (Catcher) and peptide tags (Tag) via specific **SEQ ID NOs** derived from *S. pneumoniae* **RrgA domain 4** (`R2Catcher`, `R2CatcherB`, `DogCatcher`, `DogTag` `DIPATYEFTDGKHYITNEPIPPK`) plus variant scope defined by **sequence-identity thresholds (`>= 70–99%`, typically `>= 80%`)** conditioned on retaining the reactive catalytic triad (`Lys/Asn/Glu`) for spontaneous isopeptide bond formation. Fusion proteins, kits, and methods of use (including internal loop insertion) are dependent on/anchored to those claimed RrgA-derived polypeptides.
  2. **The Residual Patent Risk Is NOT `WO2022/214795`—It Is Broad Early Split-Isopeptide Claims (`WO2011/098772` / `US9547003B2` / `EP2534484B1`):** Original 2010-priority OUI patents (expiring `~2031` EP / `2033-07-23` US) attempted broad functional claims over split bacterial adhesin/pilin pairs forming spontaneous isopeptide bonds. Non-streptococcal, `< 20–25%` sequence-identity scaffolds (`9IFR`, `3KPT D2`, `4HSQ D2` sit at **`13.3–18.8%` id to DogCatcher** and **`20.4–23.0%` id to SpyCatcher**) **cleanly avoid `WO2022/214795`, `WO2018/189517`, `WO2016/193746`, `WO2020/183198`, and `WO2018/093274`**, AND sequence-divergent `SolubleMPNN`/`LigandMPNN` redesign (`< 20%` id to all patented Catchers) maximizes FTO safety—though formal patent-counsel FTO clearance against `US9547003B2` method/composition claims before 2031–2033 commercialization applies equally to **both** linear and $\beta$-hairpin splits.

---

## Axis 2: 3D Geometry Red-Team — "Does Catcher Really Catch It in the Exact Same Orientation Everywhere?"

### 2.1 Correcting Two Critical Structural Misconceptions (Direct Crystal Coordinates)

First, note a chemical-polarity fact: polypeptide synthesis is strictly `N→C`, so an internal loop only has **one** covalent polarity (`Host1–N→C(Hairpin)–Host2`), NOT two opposite-polarity loop inversions—what varies across internal loops is the **host loop entry/exit `Cα–Cα` span (`4–12 Å`)**, **sheet twist angle**, and **surface concavity**.

Second, direct atomic measurement of RCSB mmCIF files **corrects two major misconceptions** from earlier notes:

1. **Swapped Hairpin Base-Span Correction:** Contrary to the prompt's reversed figures, **`9IFR` CLIPPER (`6.4 Å` at 22 aa; `4.0 Å` at 24 aa; `8.1 Å` at 20 aa)** has the **tight** $\beta$-turn base, whereas **`2WW8` DogTag (`19.2 Å` full 22 aa; `13.1 Å` for 19 aa `839–857`; `5.9 Å` only for the trimmed 16-aa core `840–855`)** has the **WIDE** base because its C-terminal `PIPPK` tail peels away from the hairpin stem!
   - **Direct Experimental Consequence (Missed in Earlier Summaries!):** In Keeble et al. (2022), **DogTag was NOT inserted bare into `sfGFP` or `Gre2p` loops!** Every `sfGFP` and `Gre2p` loop construct used **`G5S` (`GGGGS`) flexible spacers on BOTH sides** (`GGGGSDIPATYEFTDGKHYITNEPIPPKGGGGS` = **`33 aa` total insertion**!) specifically to absorb DogTag's `13–19 Å` end-to-end span and lift the Catcher clear of the host barrel/Rossmann fold!
   - By contrast, true 9-strand CnaA `β8–β9` hairpins (`9IFR`: `4.0–8.1 Å`, `3KPT D2`: `5.9 Å`, `2WZA C3`: `5.7 Å`, `4HSQ D2` 25 aa: `4.4 Å`) match native `4–6 Å` $\beta$-turn geometry tightly enough to require **minimal (`0–2 aa` `GS`) spacers** in protruding turns.

2. **THE BIG GEOMETRIC MYTH BUSTED — Most Non-RrgA CnaA Hairpins Do *NOT* Put `Catcher-N` at the Opposite Pole (`150°`)!**
   - `2WW8` (`DogCatcher`) is actually a **CnaB-type domain (`Glu803` catalyst, `Lys742`–`Asn854`)** whose `DogTag` (`839–860`) excises the **upstream `β6–β7` hairpin**—putting `Catcher-N` (`K734`) at the exact opposite pole (`θ_min = 152.5°`, `d_min = 35.1 Å`).
   - In **canonical 9-strand CnaA domains (`Asp` catalyst)**, `Lys` (`β1`) bonds to `Asn` on the **penultimate strand `β8`** right next to the `β8–β9` hairpin stem! Therefore, excising the clean `β8–β9` hairpin leaves **`Catcher-N` (`β1`) exiting LATERALLY (`38°–95°`)**—NOT opposite!

| Crystal Scaffold & Split Topology | Catcher (`aa`) | Tag (`aa`) | Tag Base `Cα–Cα` Span | Native `Catcher-N` Worst-Case (`θ_min` / `d_min`) | Best Backside `+x` Dye Cys (`θ_min` / `d_min`) | Native 0-Linker `sfGFP` Across All 3 Placements? |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **`2WW8` DogCatcher** *(CnaB-type `β6–β7`; **PATENTED**)* | `105` | `22` (`19` core) | `19.2 Å` (`13.1 Å`) | **`152.5°` / `35.1 Å`** | `@795`: **`158.9°` / `29.9 Å`** | **YES** (at `Catcher-N`; needs `G5S` on Tag in loops!) |
| **`9IFR` CLIPPER** *(CnaA `β8–β9`; **FTO-clean**)* | **`97–98`** | `22` (`20`) | **`6.4 Å` (`8.1 Å`)** | **`116.5°` (`107.9°`) / `38.1` (`34.4`) Å** | `@78`: **`163.5°` / `29.8 Å`** | **YES** (extended N-tail `18–26` clears opposite hemisphere!) |
| **`3KPT D2` BcpA CNA2** *(CnaA `β8–β9`; **FTO-clean**)* | `112` | `22` (`20`) | **`5.9 Å`** (`11.4 Å`) | **`77.2°` / `17.9 Å`** *(lateral!)* | `@334`: **`164.4°` / `29.8 Å`** | **NO (0-aa clashes)** — needs `(GGS)2–3` linker on `Catcher-N`! |
| **`4HSQ D2` SpaD M-dom** *(CnaA `β8–β9`; **FTO-clean**)* | `113` | `22` (`20`) | `10.3 Å` (`14.0 Å`) | **`38.1°` / `9.8 Å` (CLASH!)** | `@249`: **`170.3°` / `28.4 Å`** | **NO (same-pole clash!)** — needs `(GGS)3–4` linker on `Catcher-N`! |
| **`3HTL D2` SpaA M-dom** *(CnaA `β8–β9`; **FTO-clean**)* | `128` | `20` | `18.7 Å` | **`61.6°` / `21.9 Å`** *(lateral!)* | `@263`: **`152.1°` / `24.1 Å`** | **NO** — needs `(GGS)3` linker + wide `18.7 Å` span |
| **`2WZA C3` SspB** *(CnaA `β8–β9`; Strep + Ca²⁺)* | `137` | `21` | **`5.7 Å`** | **`95.2°` / `27.7 Å`** *(equatorial)* | `@1332`: **`166.8°` / `47.3 Å`** | Marginal (`GSG` tight; `(GGS)2` clears cleanly) |
| **`4MLI` SpyCatcher** *(1-str CnaB `β7`; baseline)* | `82` | `12` | `33.7 Å` | `53.6°` / `16.9 Å` (CLASH C-term) | `@55`: `119.3°` / `18.8 Å` | Fails internal loops; `(GGS)3` clears N+C |
| **`3KPT D1` Strand-A** *(1-str CnaB `β1`; **FTO-clean**)* | **`86`** | **`14`** | `30.8 Å` | `Catcher-C`: **`168.5°` / `39.2 Å`** (C-term!) | `@200`: **`106.4°`** | Fails tight loops; **1 Catcher + `(GGS)3` clears N & C!** |

### 2.2 Subtle Edge Cases Where a $\beta$-Hairpin Tag STILL Clashes or Fails
1. **Recessed / Concave Enzyme Loops (Steric Body Tilt):** Even when the hairpin stem is only `5–6 Å` wide, the docked Catcher is still a `~25 × 35 Å` globular ellipsoid sitting at a fixed tilt angle (`~20°–40°` off the stem axis). Inside a shallow/recessed surface groove of an enzyme or IgG constant domain, the Catcher's belly collides with flanking helices/loops unless `GGGGS` spacers lift the hairpin `~10–15 Å` out into solvent—which negates the "zero-linker rigid orientation" dream and inflates the loop scar to `~28–33 aa`.
2. **Tight `4–6 Å` Host $\beta$-Turns vs Wide `10–19 Å` Hairpin Stems:** Inserting a `13–19 Å` hairpin base (like `DogTag` or trimmed `4HSQ D2`/`3HTL D2`) directly into a `4.5 Å` antibody/enzyme $\beta$-turn without `4–5 aa` flanking linkers forces the host $\beta$-strands apart, destabilizing the host domain or distorting nearby catalytic residues (note that even with `G5S` spacers, `Gre2p` enzyme activity varied up to **2-fold** across loops in `Keeble 2022`!).
3. **Dye Handle vs Genetic GFP Asymmetry:** Notice the clean bright spot in the table above: for **1:1 maleimide dye labeling**, EVERY CnaA `β8–β9` Catcher has a nearly ideal backside `+x` Cys (`150°–170°`, `24–47 Å`) across ALL placements (`N`, `C`, `Loop`). The orientation clash problem hits **specifically genetic `sfGFP` (`27 kDa`) fusions** on `Catcher-N` (`38°–77°` in `4HSQ D2`, `3HTL D2`, `3KPT D2`), forcing a `(GGS)2–3` flexible spacer—exactly the same `(GGS)3` solution that ALREADY makes our smaller `65–85 aa` linear Strand-A Catcher universal across N- & C-termini!

---

## Axis 3: The "2-Strand Removal" Catcher Solubility & Expression Penalty (PRIORITY #1 RED-TEAM!)

### 3.1 Exact Atomic SASA Proof: 2-Strand Removal vs 1-Strand Removal

Using exact Shrake–Rupley SASA directly on RCSB crystal coordinates (comparing the excised `apo` Catcher alone vs the `holo` Tag+Catcher complex), we measured the **newly exposed total surface (`ΔSASA`) and apolar/hydrophobic cleft area (`ΔSASA_hyd`, C+S atoms)** carved into the `apo` Catcher:

| System & Split Mode | Catcher (`aa`) | Tag (`aa`) | Newly Exposed `ΔSASA` (`Å²`) | Newly Exposed Apolar `ΔSASA_hyd` (`Å²`) | Ratio vs SpyCatcher (`394 Å²`) | `%` of Total `apo` SASA | WT `apo` Core `pI` | Empirical / Predicted Solubility Risk |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`4MLI` SpyCatcher** *(1-strand baseline)* | `82` | `12` | `741` | **`394`** | `1.00×` | `7.3%` | **`4.47`** | **GOLD STANDARD** (`> 1 mM`, `15–30+ mg/L`) |
| **`4HSQ D3` Strand-A** *(1-strand FTO-clean)* | `114` | `14` | `788` | **`387`** | `0.98×` | **`5.0%`** | **`4.64`** | **VERY LOW RISK** |
| **`3KPT D1` Strand-A** *(1-strand FTO-clean)* | `86` | `14` | `864` | **`426`** | `1.08×` | `6.7%` | **`5.27`** | **VERY LOW RISK** (`86 aa`!) |
| **`3HTL D3` Strand-A** *(1-strand FTO-clean)* | `113` | `14` | `972` | **`508`** | `1.29×` | `6.1%` | **`5.23`** | **LOW RISK** |
| **`2WW8` DogCatcher** *(2-str `β6–β7` hairpin)* | `105` | `22` | `919` | **`628`** | **`1.60×`** | **`8.8%`** | **`8.51`** *(WT `R2`)* | **PROVEN PENALTY:** WT `R2` `4 mg/L`, ppt `0.6 mM`; evolved `DogCatcher` **`6–8 mg/L`**! |
| **`4HSQ D2` upstream `β7–β8`** *(2-str core cut)* | `97` | `22` | `1,298` | **`668`** | **`1.70×`** | **`9.2%`** | `4.97` | **HIGH RISK** (cuts central core!) |
| **`3HTL D2` upstream `β7–β8`** *(2-str core cut)* | `112` | `22` | `1,238` | **`726`** | **`1.84×`** | **`9.3%`** | `4.88` | **HIGH RISK** (cuts central core!) |
| **`3QDH D2` upstream `β7–β8`** *(2-str core cut)* | `99` | `23` | `1,376` | **`851`** | **`2.16×`** | **`11.4%`** | **`9.24`** | **DOA TRAP** (`2.16×` canyon + basic `pI`!) |
| **`9IFR` CLIPPER `β8–β9`** *(2-str edge hairpin)* | `97` | `22` | `832` | **`389`** | **`0.99×`** | `6.4%` | **`6.35`** | **MODERATE–HIGH RISK:** low `dHyd`, **BUT `pI 6.35` + `K715A` $T_m$ crash `80→45 °C`!** |
| **`3KPT D2` CnaA `β8–β9`** *(2-str edge hairpin)* | `112` | `22` | `810` | **`415`** | **`1.05×`** | **`5.8%`** | **`7.04`** | **LOW–MOD RISK** *only after acidic resurfacing (`pI 7.04 → 4.8`)*; `112 aa` floor! |
| **`4HSQ D2` CnaA `β8–β9`** *(2-str edge hairpin)* | `113` | `22` | `811` | **`404`** | **`1.03×`** | **`5.6%`** | **`5.09`** | **LOW RISK** (naturally acidic + low `dHyd`, `113 aa` floor!) |
| **`2WZA C3` CnaA `β8–β9`** *(2-str edge hairpin)* | `137` | `21` | `1,001` | **`528`** | `1.34×` | `6.5%` | **`4.33`** | Low solubility risk, **but `137 aa` (`~15 kDa`) fails miniaturization!** |

### 3.2 Empirical Wet-Lab Reality Check: `DogCatcher` vs `SpyCatcher003` & `9IFR` Stability Warning

1. **`DogCatcher`'s Documented Expression Penalty (`Keeble 2022`):**
   - Native `R2Catcher` (`pI 6.6` tagged / `8.51` core; `dHyd = 628 Å²`) yielded **only `4 mg/L`** and **visibly aggregated/precipitated at `0.6 mM`**.
   - Even after **7 rational solubilizing mutations** (`D737E, N744D, N746T, N780D, K792T, A808P, N825D` $\rightarrow$ `R2CatcherB`, soluble `> 2 mM`), `R2CatcherB` initially displayed poorly on phage due to periplasmic misfolding/degradation risk, and the final evolved **`DogCatcher`** (`+ F802I, A820S, Q822R`, soluble to `1.8 mM` in PBS pH 7.5) **still yielded only `6–8 mg/L`** in *E. coli* ultra-yield baffled flasks (compared to `20–25 mg/L` for Tag-MBP, `15–35 mg/L` for sfGFP in the exact same protocol, and **`15–30+ mg/L`** for standalone `SpyCatcher003` / `~100 mg/L` for SpyCatcher003 fusions!).
   - Furthermore, Keeble et al. (2022) did **not** publish `apo` `DogCatcher` $T_m$ (DSC/nanoDSF), SEC-MALS monomer purity, or long-term shelf stability—whereas `SpyCatcher001–003` are thoroughly proven monomeric, high-yield, and shelf-stable across hundreds of labs.
2. **The `9IFR` CLIPPER `apo`-Stability Red Flag (`Costa et al., Protein Sci. 2025`, `10.1002/pro.70342`):**
   - Merely abolishing the intramolecular isopeptide bond in **intact** `9IFR` (`CLIPPER K715A`, keeping all 123 aa covalently chained!) **crashed $T_m$ by `35 °C` (`~80 °C → ~45 °C`), broke thermal refolding, sensitized the domain to Proteinase K at `20–50 °C`, and prevented crystallization!**
   - Physically severing and removing the entire `20–22 aa` `β8–β9` hairpin from `9IFR`—whose `apo` core also sits at neutral **`pI = 6.35`** right inside `R2Catcher`'s precipitation zone—will predictably yield a **marginally folded, low-$T_m$ (`< 40–45 °C`) `apo` Catcher** unless heavily stabilized by `SolubleMPNN`/PROSS core repacking + acidic supercharging!
3. **The Hard Catcher Size Floor (`~95–112 aa` vs `65–85 aa`):**
   - **Direct experimental proof (`Srisantitham & Tezcan, JACS 2025`):** Splitting a 23-aa $\beta$-hairpin out of `dnIPB-1` (`111 aa` intact) left an **`88 aa` Catcher** that produced **`0%` covalent yield** even at `15 µM, 37 °C, 1.5 M TMAO, 24 h` (the authors explicitly attributed failure to the `88 aa` Catcher being too small to pre-organize a 2-strand receptor pocket, whereas their `128 aa` `dnIPB-2` Catcher partially reconstituted).
   - **Bottom-Line Answer to Priority #1 vs Priority #2:** An FTO-clean CnaA **`β8–β9` edge-hairpin** Catcher (`dHyd ~ 390–415 Å²`) **CAN** achieve high monomeric solubility *after* heavy `SolubleMPNN` + acidic supercharging (`pI 4.5–5.3`), **ONLY** by respecting its **`~95–112 aa` (`10.5–12.5 kDa`)** 7-strand core floor. Trying to miniaturize a 2-strand hairpin Catcher into our flagship `65–80 aa` (`7.5–9.0 kDa`) regime triggers the exact `dnIPB-1` / `R2Catcher` folding & aggregation cliff!

---

## Axis 4: Free-Terminus $\beta$-Hairpin Tag Risks (Amyloid, Self-Association, Proteolysis & Length Floor)

### 4.1 Why Unconstrained $\beta$-Hairpins Are Intrinsically Higher-Risk Than Linear Hydrophilic Tags
When fused to an unconstrained N- or C-terminus (no host loop holding its ends), an amphipathic 2-strand $\beta$-hairpin (`H–P–H–P–turn–P–H–P–H`) presents **two naked $\beta$-edge strands with unsatisfied backbone NH/CO donors/acceptors** flanking a hydrophobic face—the textbook nucleation motif for **edge-to-edge dimerization, $\beta$-amyloid fibril assembly (`Aβ`, `TTR`), and self-assembling $\beta$-hairpin hydrogels (`MAX1`/`MAX8`)** (Richardson & Richardson, *PNAS* 2002).

### 4.2 How `DogTag` Avoided Amyloid — And Why Natural CnaA Hairpins Will NOT Unless Redesigned
- **`DogTag` (`DIPATYEFTDGKHYITNEPIPPK`, 23 aa) uses textbook Richardson negative design:**
  - Extremely hydrophilic (**`GRAVY = -0.952`**, only **`21.7%` hydrophobic**);
  - Net negative charge (**`Q7.4 = -2.17`, `pI 4.63`**) providing electrostatic self-repulsion;
  - **Four Prolines (`P3, P19, P21, P22` = `17.4%` Pro; `PIPPK` tail + `P3` cap)** acting as rigid backbone H-bond breakers that physically block lateral $\beta$-sheet stacking!
- **Audit of Real-World Published `DogTag` Deployments (`2022–2026`):**
  - **Successes:** Soluble high-yield expression in `DogTag-MBP` (`20–25 mg/L`), `sfGFP` loops (`15–35 mg/L`), `Gre2p` loops (`12–24 mg/L`, enzyme activity within `2×` of WT), `HaloTag7SS` (`α`-helix insertion, where `SpyTag003` was completely insoluble!), mammalian cell-surface `TRPC5` (`Keeble 2022`), *Drosophila* neuronal surface IgSF proteins `DIP-α`/`Dpr10` (**`FETCH`**, *PNAS* 2025), T7 RNA polymerase loop screening (**`SIMPLIFE`**, *bioRxiv* 2025), and dual-loop human major vault protein nanoparticles (`156` sites/vault, **bioRxiv 2026**).
  - **CRITICAL MISSING EVIDENCE / BLIND SPOTS:**
    1. **ZERO published CHO/HEK293 recombinant IgG or Fab expression titer, SEC-aggregate %, or proteolytic clipping benchmarks exist for `DogTag`** (unlike `SpyTag003`, which is commercially validated in Bio-Rad TrailBlazer Fabs/IgGs and characterized for `OmpT`/`Tsp` clipping in Hentrich et al., *Cell Chem. Biol.* 2021!).
    2. **Natural CnaA `β8–β9` hairpins are FAR more hydrophobic/sticky than `DogTag`:** Look at our measured crystal tag sequences—`9IFR` (`GRAVY -0.14`, `2 Cys`), `3UXF D2` (`GRAVY +0.25`, `2` `N-X-S/T`), `3QDH D2` (`GRAVY -0.09`), `2WZA C3` (`GRAVY -0.45`, `0` Pro). Dropping an un-engineered natural CnaA hairpin onto a free antibody terminus risks **edge-strand self-association, sticky hydrophobic patches, and low CHO titer** unless explicitly redesigned with `DogTag`-grade negative design (`GRAVY <= -0.50`, `>= 2` edge-breaking Pro/charged gatekeepers).
    3. **Reactive-Asn CHO Glycosylation Trap:** Unlike our flagship **Strand-A linear split** (which puts reactive **`Lys` on the Tag** and `Asn` safely on the *E. coli* Catcher), **EVERY CnaA `β8–β9` hairpin puts reactive `Asn` on the Tag!** While `9IFR` (`NKV`), `3KPT D2` (`NTA`? Wait: **`LNTAK` has `N383-T384-A385` — safe `A`, NOT `S/T`!**), and `4HSQ D2` (`NRA`) avoid a sequon at the reactive `Asn`, ANY downstream mutation or `Tag–Linker` junction creating `N-X-S/T` on a CHO-secreted IgG will trigger **bulky N-glycosylation that kills Catcher binding (`100%` DOA)**.

### 4.3 True Minimum Viable $\beta$-Hairpin Tag Length (`16–20 aa` Hard Floor)
- Model non-covalent hairpins (`Chignolin` 10 aa, `TrpZip` 12 aa) achieve folding only via dense aromatic `Trp/Tyr` zippers (aggregation magnets!) and bury `< 450 Å²`.
- **Direct Crystal Truncation Proof (`2WW8` DogTag & `9IFR` CLIPPER):**
  - `2WW8` `839–860` (`22 aa`): `base = 19.2 Å`, `dSASA = 919 Å²` (`PIPPK` tail protects `Asn854`).
  - `2WW8` `840–855` (`16 aa`, `PAGYEFTNDKHYITNE`): `base = 5.9 Å`, **but leaves reactive `Asn854` only 1 residue from the C-terminus (`N854–E855`)**—exposing the catalytic cage to bulk water and terminal fraying!
  - `9IFR` `115–136` (`22 aa`) $\to$ `116–135` (`20 aa`) $\to$ `117–132` (`16 aa`): cutting to `16 aa` **widens base `6.4 → 12.7 Å`**, drops `dSASA` **`832 → 686 Å²` (`-18%`)**, drops `dHyd` **`389 → 306 Å²` (`-21%`)**, and **collapses `Catcher-N` exit angle `116.5° → 65.9°`**!
- **Hard Physical Length Floor:** `6–7 aa` strand 1 (to bury the hydrophobic cage + lock $\beta$-register) + `2–4 aa` tight turn + `6–7 aa` strand 2 + `1–2 aa` Pro/polar stem caps = **`16–20 aa` absolute minimum (`18–20 aa` practical sweet spot)**—inherently **`4–7 aa` longer** than our `13–15 aa` linear Strand-A tags (and right up against our `AGENTS.md` `<= 20 aa` DOA ceiling!).

---

## Axis 5: Kinetics & RT-Reactivity Ceiling of $\beta$-Hairpin Pairs

### 5.1 Correcting the Rate Constant Fact (`760 M⁻¹s⁻¹`, NOT `2.3 × 10⁴ M⁻¹s⁻¹`!)
Primary data from Keeble et al. (*Cell Chem. Biol.* 2022, `10.1016/j.chembiol.2021.07.005`, PBS pH 7.5, `25 °C`):
- WT `R2Tag / R2Catcher`: **`k2 = 3 ± 0.1 M^-1 s^-1`**
- `DogTag / R2Catcher` (3 tag mutations): **`k2 = 30 ± 2 M^-1 s^-1`**
- Evolved **`DogTag / DogCatcher`** (after 7 solubility mutations + phage display):
  - Terminal (`AviTag–DogTag–MBP`): **`k2 = 760 ± 20 M^-1 s^-1`** (**`~720×` slower** than `SpyTag003/SpyCatcher003`'s `5.5 × 10^5 M^-1 s^-1`, NOT `24×` slower!)
  - Internal `sfGFP` loop A: **`k2 = 1.0 ± 0.08 × 10^3 M^-1 s^-1`** (beats `SpyTag003` in the same loop: `87 ± 8 M^-1 s^-1`)
  - Internal `Gre2p` loop B: **`k2 = 850 ± 12 M^-1 s^-1`** (beats `SpyTag003` in the same loop: `156 ± 14 M^-1 s^-1`)

### 5.2 Why $\beta$-Hairpins Are Slower — And Exact Math Against Our PI's Pass/Fail Gate
1. **Three Physical Bottlenecks Limiting Hairpin $k_2$:**
   - **Double-strand conformational folding barrier:** Organizing *two* antiparallel strands + a turn simultaneously into a cleft pays a higher entropic/register-search penalty ($k_1$ slower, $k_{-1}$ higher) than zipping one rigid linear strand.
   - **Loss of electrostatic steering:** To stay loop-friendly and neutral/non-sticky, `DogTag` is anionic (`Q7.4 = -2.17`) docking into anionic `DogCatcher` (`Q7.4 = -1.17`)—**like-charge repulsion** suppresses $k_1$ relative to `SpyTag003` (`+2.83`) + `SpyCatcher003` (`-15.08`).
   - **Evolution generation gap:** `DogCatcher` had only **1 phage evolution round** (`3 → 760 M^-1 s^-1`), whereas `SpyCatcher003` took **3 rounds** (`1.4e3 → 2.0e4 → 5.5e5`). So `10^4 M^-1 s^-1` is likely *physically possible* after directed evolution, **but un-evolved WT hairpin splits start catastrophically slow (`~3–30 M^-1 s^-1`)**—unlike WT linear CnaB splits (`SpyTag001` starts at `1,400–1,700 M^-1 s^-1`!).

2. **Exact Yield Math vs Our PI's Pass/Fail Gate (`>= 80%` yield in `30 min` at `1 µM`, RT, pH 7.4):**
   For irreversible second-order kinetics, 1:1 equimolar yield is $f_{1:1}(t) = \frac{k_2 C_0 t}{1 + k_2 C_0 t}$ ($t_{80\%} = \frac{4}{k_2 C_0}$), and `2×` Catcher excess (`[C]_0 = 2 µM, [T]_0 = 1 µM`) yield is $f_{2:1}(t) = 1 - \frac{1}{2 e^{k_2 C_0 t} - 1}$:

| Kinetic Benchmark (`k2`, `M⁻¹s⁻¹`) | `30 min` Yield @ `1 µM` (`1:1`) | Time to `80%` @ `1 µM` (`1:1`) | `30 min` Yield @ `1 µM` (`2×` Catcher) | `30 min` Yield @ `100 nM` (`1:1`, dilute IgG) | Verdict vs PI Gate (`>= 80%` in `30 min` @ `1 µM`) |
| :--- | ---: | ---: | ---: | ---: | :--- |
| **WT Hairpin `R2Tag/R2Catcher` (`3`)** | `0.5%` | `370 h` | `1.1%` | `0.05%` | **CATASTROPHIC FAIL** |
| **Evolved `DogTag/DogCatcher` (`760`)** | **`57.8%`** | **`87.7 min`** | **`85.4%`** | **`12.0%`** | **FAILS 1:1 (`57.8%`)**; barely passes only at `2×` excess! |
| **WT Linear `SpyTag001` (`1,500`)** | `73.0%` | `44.4 min` | **`96.5%`** | `21.3%` | Borderline 1:1; **STRONG PASS at `2×`** |
| **Minimum 1:1 Pass Floor (`2,222`)** | **`80.0%`** | **`30.0 min`** | **`99.1%`** | `28.6%` | **EXACT 1:1 PASS THRESHOLD** |
| **Linear `SpyTag002` (`2.0 × 10⁴`)** | **`97.3%`** | **`3.3 min`** | **`100.0%`** | **`78.3%`** | **DECISIVE PASS (even at 100 nM!)** |
| **Linear `SpyTag003` (`5.5 × 10⁵`)** | **`99.9%`** | **`7.3 s`** | **`100.0%`** | **`99.0%`** | Diffusion-limited gold standard |

> **Critical Wet-Lab Takeaway:** `10^4 M^-1 s^-1` IS a 100% PASS on our PI's gate—**but no covalent $\beta$-hairpin pair has ever achieved `10^4 M^-1 s^-1` yet**, and even evolved `DogTag/DogCatcher` (`760 M^-1 s^-1`) fails 1:1 `>= 80%` in 30 min at `1 µM`! Banking our entire Phase 1 wet-lab hit rate on un-evolved natural $\beta$-hairpin splits carrying a `3–30 M^-1 s^-1` starting rate would be classic **daydreaming over wet-lab success**.

---

## Axis 6: Top Unpatented Non-RrgA CnaA Hairpin Scaffolds & Mandatory Phase 1 Gates

### 6.1 Final Go / No-Go Verdict & Portfolio Fit
- **VERDICT:** **`CONDITIONAL GO AS SECONDARY INTERNAL-LOOP SUB-ARM ONLY (~20–25% = 4–5 pairs of a 16–24 pair Phase 1 order)` — `NO-GO` as Primary Flagship or 50% Co-Flagship.**
  - **75–80% Flagship (`14–19` pairs):** **Ultra-Compact Linear Strand-A Catchers (`65–95 aa`, `7.5–10.5 kDa`, `13–15 aa` Lys-on-Tag)** — delivers our #1 priority (high-yield monomeric solubility), our #1 differentiator (shrinking well below minimal SpyCatcher `9.5 kDa`), zero reactive-Asn CHO risk, higher WT RT kinetics, AND 1-Catcher universality across N- & C-termini via 1 backside `+x` Cys (dyes) + `(GGS)3` (GFP).
  - **20–25% Internal-Loop Specialist Sub-Arm (`4–5` pairs):** **Non-RrgA CnaA `β8–β9` Edge-Hairpin Catchers (`95–113 aa`, `18–20 aa` Tag)** — strictly targeting the niche where linear strands break (internal loops of enzymes/membrane proteins), promoted to wet-lab order **ONLY** if candidates clear ALL anti-amyloid, anti-canyon, and `50 ns` MD water-exclusion gates below (zero quota-padding!).

### 6.2 Top 4 Concrete Unpatented Non-RrgA CnaA `β8–β9` Hairpin Scaffolds (Crystal-Verified)

*(All 4 are strictly `β8–β9` edge-sheet splits to avoid the `1.6–2.2×` hydrophobic canyon of `β7–β8` cuts; `3TXA` [discontinuous 375-aa insert], `3QDH D2` [`dHyd = 851 Å²`, `pI 9.24`], and `3UXF D2` [`134 aa`, `2` `N-X-S/T`] are explicitly excluded.)*

| Rank | Scaffold & Organism (PDB) | Split (`Catcher` / `Tag` `aa`) | Hairpin Base `Cα–Cα` | `apo` `dHyd` (`%` SASA) | FTO `%` id (`Dog` / `Spy`) | Native `C_pI`, `Cys`, `Tag N-X-S/T` | Universal Exit (`Catcher-N` / Backside Cys) | Specific Engineering Fixes Required |
| :---: | :--- | :--- | ---: | ---: | ---: | :--- | :--- | :--- |
| **1** | **BcpA CNA2 (`D2`)**<br>*Bacillus cereus* (`3KPT`) | `269–381` (`112 aa`) / `382–403` (`22→20 aa`) | **`5.9 Å`** (`11.4 Å` @20) | **`415 Å²` (`5.8%`)** | **`17.0%` / `21.4%`** | `pI 7.04`, **`0/0` Cys**, **`0` `N-X-S/T`** (`LNTAK`) | `N`: `77.2° / 17.9 Å` (needs `(GGS)2–3`); **Back `@334`: `164.4° / 29.8 Å`** | Acidic resurfacing (`pI 7.04→4.8` via `SolubleMPNN`); tighten 20-aa stem to `<= 8 Å` + Pro/acidic Tag negative design; test `Lys–Asn` NAC water exclusion! |
| **2** | **CLIPPER (`DUF11`) + Disulfide-Free `Isopeptor` Homologs**<br>*A. silvestris* (`9IFR`) & Gram-negatives | `18–115` (**`97–98 aa`**) / `116–135` (**`20 aa`**) | **`6.4–8.1 Å`** | **`389–398 Å²` (`6.4%`)** | **`14.3%` / `20.4%`** | `pI 6.35`, **`0/2` Cys (`C130/C133`)**, **`0` `N-X-S/T`** (`NKV`) | **`N`: `107.9°–116.5° / 34.4–38.1 Å` (NATIVE PASS!)**; **Back `@78`: `163.5° / 29.8 Å`** | **CRITICAL:** Mine the **`~70%` naturally disulfide-free `DUF11` homologs** from `Isopeptor` FIRST (avoid breaking `9IFR`'s `CTTC` $\beta$-bulge!), heavily stabilize `apo` core against the `K715A` `80→45 °C` $T_m$ cliff (`SolubleMPNN`/PROSS), and lower `pI 6.35→4.8`! |
| **3** | **SpaD M-domain (`D2`)**<br>*C. diphtheriae* (`4HSQ`) | `184–297` (`113 aa`) / `298–317` (**`20 aa`**) | `10.3–14.0 Å` (`4.4 Å` @25) | **`372–404 Å²` (`5.1–5.6%`)** | **`13.3%` / `23.0%`** | **`pI 5.09` (acidic!)**, **`0/0` Cys**, **`0` `N-X-S/T`** *(at 20 aa; trims `NKT`)* | `N`: `37.6° / 9.5 Å` (needs `(GGS)3–4` for GFP); **Back `@249`: `170.3° / 28.4 Å`** | Trim `N319-K320-T321` sequon; redesign `β8–β9` turn/stem so 20-aa base sits `<= 8 Å`; use `(GGS)3` for GFP or backside `@249` Cys for dyes. |
| **4** *(Backup)* | **SspB C3** (`2WZA`, *S. gordonii*) or **SpaA D2** (`3HTL`, *C. diphtheriae*) | `137 aa` / `21 aa` (`2WZA`) or `128 aa` / `20 aa` (`3HTL`) | **`5.7 Å`** (`2WZA`) / `18.7 Å` (`3HTL`) | `528 Å²` (`6.5%`) / `457 Å²` (`5.8%`) | `21.9%` / `22.6%` (`2WZA`); `18.8%` / `22.7%` (`3HTL`) | **`pI 4.33–4.65`**, **`0/0` Cys**, **`0` `N-X-S/T`** | `N`: `95.2° / 27.7 Å` (`2WZA`); **Back `@1332`: `166.8° / 47.3 Å`** | Backup only: `128–137 aa` (`~14–15 kDa`) is bulky (fails miniaturization vs SpyCatcher); `2WZA` also carries *Streptococcus* genus proximity & $\text{Ca}^{2+}$ loops. |

### 6.3 Mandatory Anti-Amyloid & Anti-Canyon-Aggregation Gates (Required for EVERY Phase 1 $\beta$-Hairpin Candidate)

No $\beta$-hairpin candidate may advance to Phase 1 wet-lab ordering unless it passes **ALL** of the following hard gates (strictly tighter than linear tags):

1. **Anti-Amyloid & Free-Terminus Hygiene Gate (Tag):**
   - **Length:** **`16–20 aa` hard cap** (strictly `<= 20 aa` per `AGENTS.md` DOA #4).
   - **Hydrophilicity & Negative Design:** **`GRAVY <= -0.50`**, **`% Hydrophobic (ILVFWMA) <= 30%`**, net charge **`Q7.4` between `-2.5` and `+1.0`** (mildly anionic/neutral; zero polybasic `KR`/`RR`/`KK`), **`>= 2` Richardson edge-strand breaker residues (`Pro` or charged gatekeepers `D/E/K`)** capping the stem/outer $\beta$-edges, and **`0` uninterrupted alternating hydrophobic-polar (`H-P-H-P-H`) amyloid strips `>= 5 aa`**.
   - **Sequence Amyloid & CHO Hygiene:** **`Aggrescan` / `TANGO` / `Waltz` aggregation hotspot = `0`**; **`0` `N-X-S/T` sequons** (including across both `GSG–Tag` and `Tag–GSG` junctions!); **`0` `Cys`, `0` `Met`, `0` `NG`/`DG` isomerization motifs**.
   - **AF3 Self-Association Kill Gate (NEW):** Run **`2× Tag` homodimer AF3 (5 seeds)** — HARD BAN if **`tag_homodimer_ipTM >= 0.20` or `ipSAE >= 0.20`** (immediately catches free-terminus $\beta$-hairpin dimerization/fibril seeds!).
2. **Anti-Canyon-Aggregation & `apo`-Stability Gate (Catcher):**
   - **Canyon Size Cap:** Strictly `β8–β9` edge-hairpin splits with newly exposed apolar **`ΔSASA_hyd <= 450 Å²` (`<= 7.0%` of total `apo` SASA)**.
   - **Acidic Supercharging & Solubility:** **`pI = 4.4–5.3`** (`Q7.4 = -4` to `-11`), **`NetSolP-1.0 >= 0.72`**, **`CamSol intrinsic > +1.2`**, **`SAP <= 1.15× SpyCatcher003`**, `0` core `Cys` (+ 1 backside `+x` Cys at `θ_min >= 120°`, `rASA >= 0.40`).
   - **Structural `apo` Integrity & Anti-Homodimer:** `apo` AF3 `pTM >= 0.82`, `pLDDT >= 85`, **`apo 2×` homodimer (5 seeds) `ipSAE < 0.30` AND `ipTM < 0.25`** (HARD BAN!), plus **`50 ns × 2` `apo` MD core `RMSD <= 2.0 Å`** with `0` groove-collapse atoms `< 2.5 Å` of Tag centerline (specifically guards against `9IFR K715A`-style `apo` unfolding!).
3. **3-Placement Universal Steric & Kinetic Calibration Gate:**
   - **State C 3-Placement AF3 Proof:** Test the **EXACT SAME single `sfGFP–(linker)–Catcher`** (specifying minimal linker `GSG` for `9IFR` or `(GGS)2–3` for `3KPT D2`/`4HSQ D2`) across **(i) `Fab–Tag` (C-term), (ii) `Tag–Fab` (N-term), AND (iii) `Enzyme(internal-loop Tag)`** — assert `0` clashes (`< 2.2 Å`), `min_dist(Target, sfGFP) >= 10 Å`, `HEAD_POSE_DRIFT <= 1.5 Å` in all 3 placements, and hairpin base `Cα–Cα <= 8.5 Å` so tight loops do not require `G5S` (`33 aa`) bloat.
   - **Stage 3 MD Kinetic Floor:** Must beat `-ctl_stall` (`split-DIPS`) AND match/beat calibrated `+ctl_loop` (`DogTag/DogCatcher`) on **`50 ns × 2`** NAC dwell, mean cage waters (`< 0.5`), and `PROPKA3` `ΔpKa(Lys) <= -1.5`—with explicit recognition that natural hairpin splits may need 1 focused Phase 2 rate-evolution round if bench $k_2$ lands in the `10^2–10^3 M^-1 s^-1` range.
