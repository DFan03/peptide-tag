# Literature Synthesis: Apo Catcher Solubilization vs. Catalytic-Pocket Desolvation & Sprint 1/2 Method Verification

**Date:** 2026-12-16  
**Author:** `researcher` (`peptide_tag` swarm)  
**Scope:** Quote-verified biophysical synthesis on balancing apo Catcher monomeric solubility against hydrophobic water-exclusion around the `Lys–Asp/Asn + Glu` catalytic triad, plus verified `work`/`cloud` tool inventory and AF3 cleaved-precursor `pairedMsa` best practices.

---

## 1. Executive Actionable Rules for `peptide_tag` (Sprint 1 & Sprint 2)

1. **Spatial Partitioning Rule (Backside/Rim Polarity vs. Core Desolvation Gasket):**
   - **Solubilize ONLY the distal β-sheet face, N/C-terminal flanks, and solvent-exposed loops** with acidic/polar residues (`pI ~ 4.5–4.9`) plus strategic β-turn prolines (`A89P` in SpyCatcher003; `A808P` in DogCatcher).
   - **NEVER place polar/charged substitutions in the first-shell hydrophobic gasket** (`I90/F92` in SpyCatcher; `F802I` next to `Glu803` in DogCatcher; `R32V > R32T` next to `Lys31` in LemonCatcher; `Phe/Trp` at `Lys+2` in DIPS; `L39/F51/F67/L87/I146` + `Y96/D55/L62` lid anchor in `dnIPB-2`).
2. **Avoid Both Failure Extremes:**
   - **Under-solubilizing / over-hydrophobizing the open cleft -> Apo aggregation/homodimerization:** Seen in `R2Catcher` (`pI = 6.6`, aggregates at `0.6 mM`), `split-DIPS` (`76%` of `DIPcatcher` designs insoluble or oligomeric on SEC vs `4%` for `DIPtag`), and DIPS variants with extra `Phe/Trp` near the active site (recurring homodimerization).
   - **Over-hydrophilizing / under-packing the cleft -> `k_chem` water-trapping stall:** Seen in `dnIPB-3` (all triad residues intact, `AF2 pLDDT > 93`, yet `0%` IPB due to loose core packing/solvent access; rescued by shortening Linker 4 by `8 aa`), `LemonCatcher` (`R32V` hydrophobic residue next to `Lys31` outperformed polar `R32T` by `+52 ± 4%`), and `sDIP01–03` (tight binding on SEC at `1 h` but negligible RT bond formation, requiring `60 °C` or `~1 month` at `4 °C`).
3. **De Novo `bb08_s1` Cleft-Safe Backside Rule:** When designing the "cleft-safe backside" sibling of charge-balanced `az32`/`az21`, restrict polar/acidic solubilizing mutations strictly to residues whose Cβ/side-chain vectors point away from the Tag-binding cleft (`d_triad > 8–10 Å` and `0` contacts with Tag hydrophobic anchor residues), while preserving a continuous hydrophobic ring/lid around `Lys–Asp + Glu` (`waters_4A_nz <= 0.05`).

---

## 2. Quote-Verified Evidence Across Published Catcher/Tag Systems

| System & Source | Provenance | Solubilization & Pre-Organization Strategy | Desolvation Gasket / Hydrophobic Shell | Documented Failure Mode |
|---|---|---|---|---|
| **SpyCatcher001 -> 003**<br>Keeble et al. 2019 *PNAS* (`10.1073/pnas.1909653116`, `PMC6936558`); Li et al. 2014 *JMB* (`4MLI`/`4MLS`) | `peer_reviewed_fulltext` | Surface polarity (`T91E, Q97D, N103D, K108E`, `pI 4.5–4.9`) + loop rigidification (`A89P`) on N/C flanks & loops; HDX shows `17` fewer deuterons at `10 s`, monomeric `15.8 kDa` (SEC-MALS). | `I90` and `F92` make nonpolar contacts with `I113`/`M115` of SpyTag (adjacent to mutated `A89`/`T91`); core `F29, F75, I27, M44` (`4MLI`). | Original SpyCatcher had slower conformational rearrangement & minor self-reactivity (engineered out in 002/003). |
| **R2Catcher -> DogCatcher**<br>Keeble et al. 2022 *Cell Chem. Biol.* (`10.1016/j.chembiol.2021.07.005`, `PMC8878318`) | `peer_reviewed_fulltext` | `R2CatcherB`: 4 acidic surface mutations (`N744D, N780D, K792T, N825D`) + Rosetta fold-stabilizers (`D737E, N746T`) + β-turn `A808P`. Solubility jumped `0.6 mM -> >2 mM` (`DogCatcher` soluble to `1.8 mM`). | `DogCatcher` added `F802I, A820S, Q822R` — keeping hydrophobic `Ile802` immediately adjacent to catalytic `Glu803` (`Lys742–Asn854 + Glu803`). | Neutral `pI = 6.6` in `R2Catcher` caused aggregation at `0.6 mM`; mutating acidic residues caused severe insolubility at neutral pH. |
| **LemonCatcher**<br>2026 (`10.64898/2026.08.26.747387`) | `preprint_fulltext` | Acid-adapted SpyCatcher003/SpyTag002; unique `C49` on opposite face. | Mutating `R32` next to reactive `Lys31` to **hydrophobic `R32V`** improved reactivity by **`52 ± 4%`** over polar `R32T`. | Deleting C-terminal `KRYK` of `SpyTag002` caused a striking drop in amidation efficiency. |
| **dnIPB-1 / 2 / 3**<br>Tezcan lab 2025 *JACS* (`10.1021/jacs.5c03319`) | `peer_reviewed_fulltext` | Monomeric all-β scaffolds (`>20 mg/L`, AUC verified) with `<35%` seq identity to RrgA. | Core/shell hydrophobes (`L39, F51, F67, L87, I146`) + conserved protective-lid anchor (`Y96, D55, L62`). Loop `90–105` tolerates Ala *only* while anchored by `Y96/D55/L62`. | **`dnIPB-3` had `0%` IPB** despite intact triad & `AF2 pLDDT > 93` because a `28-aa` linker helix packed poorly, exposing the core to solvent (random-coil CD). Shortening linker by `8 aa` rescued folding & IPB. |
| **DIPS / split-DIPS (`sDIPS`)**<br>Milles & Baker 2026 (`10.64898/2026.08.13.744004`) | `preprint_fulltext` | Multi-state `ProteinMPNN` (bound + unbound open cleft, `AF2 pTM > 0.8`). `96%` (`153/159`) `DIPtag` fusions monodisperse. | `"closing" or "protective" bulky, hydrophobic (PHE, TRP) residue 2 amino acids downstream of the LYS residue` crucial for activity. | **Only `24%` (`42/172`) `DIPcatcher` monodisperse on SEC** (insolubility/oligomers); extra `Phe/Trp` near active site caused homodimerization; `sDIP01–03` bound on SEC (`1 h`) but stalled at RT (`60 °C` or `~1 mo` at `4 °C` needed). |

### Selected Verbatim Quotes (Locally Verified in `reference/` & `literature/`)
- **SpyCatcher003 (`PMC6936558`, Results):** *"The 2 key approaches in the design of SpyCatcher003 were loop stabilization and increasing surface polarity... I90 and F92 make key nonpolar interactions with I113 and M115 of SpyTag. I90 and F92 are also adjacent to A89 and T91 that are mutated in SpyCatcher003... Thus, we suggest that partial prerigidification of SpyCatcher003 reduces the entropic penalty to Tag binding, while favoring productive conformational changes during reaction with SpyTag."*
- **DogCatcher (`PMC8878318`, Results):** *"We noticed that the predicted pI of our R2Catcher construct was close to neutral (6.6), compared with 4.5–4.9 for the very soluble SpyCatcher family... Therefore, we introduced four mutations to make the surface charge of R2Catcher more negative: N744D, N780D, K792T, and N825D... R2Catcher started to aggregate at 0.6 mM, while R2CatcherB could be concentrated to >2 mM without observed aggregation."*
- **LemonCatcher (`10.64898/2026.08.26.747387`, Results):** *"Our first attempt was R32T substitution, since T is well tolerated in β-strands, and this mutation increased reactivity to ~20-25% within 120 minutes. However, the reactivity was improved further by 52 4% (mean change ± SD, n = 3), compared to R32T, by introduction of a hydrophobic residue here (R32V)"*
- **dnIPB-2/3 (`10.1021/jacs.5c03319`, Results):** *"autocatalytic IPB formation requires a well-structured, low-dielectric environment... Of particular mention among the IPB-null positions are Tyr96, Asp55, and Leu62, which are strictly conserved. These residues are responsible for the stabilization of a loop that forms a solvent-protective lid above the IPB... Curiously, in the AF-predicted structure, this intervening α-helix did not pack tightly against the β-sandwich core. This observation prompted us to hypothesize that IPB formation could have been impeded because of the improper folding of the protein core, and/or increased solvent access to the active site."*
- **split-DIPS (`10.64898/2026.08.13.744004`, Results):** *"The “closing” or “protective” bulky, hydrophobic (PHE, TRP) residue 2 amino acids downstream of the LYS residue was crucial to retain, or in some cases improve activity... only 42 of 172, (24%) of the DIPcatcher domains were soluble and showed monodisperse elution on SEC... Improving these designs by adding additional hydrophobic residues (PHE, TRP) near the active site lead to recurring aggregation, and especially homodimer formation"*

---

## 3. Verified `work` & `cloud` Tool Inventory (for Sprint 1 & 2 Upgrades)

Directly verified via SSH on `work` and `cloud` (`2026-12-16`):

- **`work` (CPU prep/scoring allowed; DO NOT touch `work` GPU 0):**
  - **Rosetta `2021.16.61629` C++ Binaries:** `/opt/soft/rosetta/rosetta_bin_linux_2021.16.61629_bundle/main/source/bin/InterfaceAnalyzer.mpi.linuxgccrelease`, `rosetta_scripts.mpi.linuxgccrelease`, `score_jd2.mpi.linuxgccrelease` (provides `packstat`, `sc_value`, `dG_separated`, `buns` — already used in `scripts/xval_sota/run_p1_water_xval.py` and `scripts/xval_optionA/run_kd_proxy_xval.py`).
  - **APBS + `pdb2pqr`:** `/opt/soft/schrodinger2024/utilities/apbs` + `pdb2pqr` in `<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python`.
  - **Python Packages:** `freesasa`, `Bio`, `openmm`, `scipy`, `pdb2pqr` (`mtgase_prep`); `prody` (`mpnn`); `mdtraj`, `biotite` (`complexa`); `tmol`, `biotite` (`rfd4`).
  - **NOT Installed:** **`pyrosetta` is NOT installed** on `work` or `cloud` — use Rosetta C++ binaries (`InterfaceAnalyzer` / `rosetta_scripts`) on `work` CPU.
- **`cloud` (4× RTX 4090):**
  - **NO Rosetta binaries, NO APBS, NO PyRosetta.**
  - **Python Packages:** `freesasa`, `Bio`, `openmm`, `scipy` (`/data/miniforge3/envs/mtgase_md/bin/python`); `prody` (`mpnn`); `mdtraj` (`openmm`); `tmol`, `biotite` (`rfd4`).
  - **Implication:** Any Rosetta `InterfaceAnalyzer` (`packstat`, `sc_value`) or `APBS` electrostatic complementarity step MUST run on **`work` CPU**, not `cloud`.

---

## 4. AF3 Cleaved-Precursor `pairedMsa` Best Practices (Sprint 2 `PF01345`)

Per official AlphaFold 3 input documentation (`google-deepmind/alphafold3/docs/input.md`) and heterodimer MSA benchmarks:
1. **Cleaved-Precursor `pairedMsa` Construction:** Split the full-length `PF01345` precursor MSA at the exact Catcher/Tag cleavage boundary so each row in Catcher's MSA aligns to its true orthologous Tag row (`>=75%` fragment coverage pruning to remove truncated fragments that bias open/incomplete clefts). Note that AF3's `pairedMsa` only activates when `num_unique_chains > 1` and pairs by UniProt taxon ID; DeepMind explicitly notes that manually pre-paired rows (with `--resolve_msa_overlaps=false` if needed) avoid taxonomy-parsing drops.
2. **Preventing Template/MSA Memorization on Engineered Mutants (`N88D`, `rimA`):**
   - **Set `"templates": []`** on all mutant runs so PDB templates of intact WT `PF01345` (`Lys–Asn`) cannot override engineered `N88D` (`Lys–Asp`) side-chain geometry.
   - **Pair every `pairedMsa` run with a mandatory shallow/query-only AF3 guard** (`"unpairedMsa": ""`, `"pairedMsa": ""`, `"templates": []`, or shallow `N <= 16` MSA). Only candidates that pass catalytic geometry (`Lys–Asp` + `Glu` alignment) and interface confidence in **both** cleaved-precursor `pairedMsa` **and** shallow/query-only AF3 should advance — ensuring engineered mutations are genuinely self-consistent rather than carried by WT evolutionary memory.
