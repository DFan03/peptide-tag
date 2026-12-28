# MASTER SPECIFICATION v2.1 (LOCKED) — De Novo Spontaneous Covalent Mini-Tag & Universal Catcher (`peptide_tag`)

**Date:** `2026-12-12` (UTC)  
**Status:** **LOCKED FOR EXECUTION** — Dual Fresh-Memory `Carbon High` Convergence (`FINAL VERDICT: AGREED` from [`audit_round2c_carbon_biophys_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round2c_carbon_biophys_2026-12-12.txt) and [`audit_round2c_carbon_wetlab_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round2c_carbon_wetlab_2026-12-12.txt))  
**Upstream Authority:** [`audit_round2b_neon_rebuttal_2026-12-12.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round2b_neon_rebuttal_2026-12-12.txt) · [`r2a_unified_synthesis_and_architecture_v2_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/r2a_unified_synthesis_and_architecture_v2_2026-12-12.md) · [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md)

---

## 0. Immutable Goal, Priority Hierarchy & Policy Locks

- **Mission:** Engineer a patent-free (**FTO-clean**), spontaneous covalent linear mini-tag (`<= 15–20 aa`, target `14–16 aa`) + **single universal compact Catcher** (`SpyTag/SpyCatcher` = minimal floor; HaloTag out of scope) enabling clash-free GFP/cargo fusion and `1:1` site-specific fluorophore conjugation across **N-terminal, C-terminal, and tight internal loops** (`HaloTag7SS D139–E140`, `sfGFP Loop A`, IgG1 `CH1`/`CH2`) without perturbing enzyme catalysis or antibody binding.
- **Locked Optimization Priority Order:** **`Solubility & High-Yield Monomeric Expression > Compact Catcher Size`**, with **RT Spontaneous Covalent Reactivity (`pH 7.0–7.4`, low `µM–nM`, `100%` SDS/boiling resistant)** treated as a **Pass/Fail gate** (`k2 >= 2.0e3 M^-1 s^-1` N/C and `>= 500 M^-1 s^-1` internal `HaloTag7SS` at Phase-1 W2).
- **Hard Operational Locks:** **AA-only** wet-lab gene orders (no codon-optimized DNA); **90% de novo / 10% FTO-clean natural split** portfolio; zero sustained compute on `<WORKSTATION>`/`Mac`; **zero Mac sync/rsync** unless PI explicitly directs.

---

## 1. Catalytic Mechanism, QM/MM, TI MD & Kinetic Calibration (Including `G1–G3-biophys`)

### 1.1 Three-Term Thermodynamic Rate Decomposition & Calibration Sets 1A / 1B
$$\Delta G^\ddagger_{\text{eff}}(\text{pH}) = \Delta G_{\text{bind}}(\text{MC}_{\text{rest}}) + \Delta G_{\text{prot}}(\text{MC}_{\text{rest}} \to \text{MC}_0, \text{pH}) + \left[E_{\text{QM}}(\text{TS}_{\max}) - E_{\text{QM}}(\text{MC}_0)\right]$$

- **Calibration Set 1A (Pure Unimolecular $k_{\text{chem}}$ & $\text{MC}_0 \to \text{TI}$ Contraction — ZERO $K_d$ Confounds):**
  - *Lys–Asp:* saturating `Spy003` ($k_{\text{chem}} \approx 0.2\text{–}0.5\text{ s}^{-1}$, $\sim 18.0\text{–}18.5\text{ kcal/mol}$), saturating `Spy001` ($\sim 0.01\text{ s}^{-1}$, $\sim 20.2\text{ kcal/mol}$), intact `CnaB2` WT vs `D556N` (slow `24 h`) vs `E516Q` (`0%`).
  - *Lys–Asn:* intact `Spy0128` Site B (`14.7 kcal/mol`) vs locked Site A (`31.4 kcal/mol`, Hu 2011), intact `FctB-iso` WT (`0%`) vs `V26F` (`100%`, `48 h`), saturating `DogTag/DogCatcher`, and RT-stalled `split-DIPS` ($\sim 24.4\text{ kcal/mol}$).
  - Pure QM barrier $[E_{\text{QM}}(\text{TS}_{\max}) - E_{\text{QM}}(\text{MC}_0)]$ is calibrated **STRICTLY on Set 1A**.
- **Calibration Set 1B (Composite Bimolecular $k_2$ & pH Ladder) + `[G2-biophys]` Briggs–Haldane Guardrail:**
  - *Controls:* `Spy003`, `Spy002`, `Spy001`, `Lemon` (`pH 2.5` vs `7.5`), `Sdy DANG short`, `SpyCatcher + SdyTag` (`1.0 M^-1 s^-1`), `Spy F75V/F92A + I3Y`, `Dog`, `R2`. (Exclude dead knockouts `D117A`/`LemonTag(PA)`/`SnoopTagJr+DogCatcher` from catalytic AUROC.)
  - **Mandatory `[G2-biophys]` Steady-State Rate Mapping:** Convert $(\Delta G_{\text{bind}}, \Delta G_{\text{prot}} + \Delta G_{\text{chem}})$ to predicted $k_2$ via the full **Briggs–Haldane** rate law rather than unbounded linear addition:
    $$k_2 = \frac{k_{\text{on}} \, k_{\text{chem}}}{k_{\text{off}} + k_{\text{chem}}}, \quad k_{\text{off}} = k_{\text{on}} \cdot (1\text{ M}) \cdot \exp\!\left(\frac{\Delta G_{\text{bind}}}{RT}\right)$$
    using $k_{\text{on}} \approx 10^6\text{ M}^{-1}\text{s}^{-1}$ (or Smoluchowski electrostatic $k_{\text{on}}$), capturing both the sticky $k_{\text{on}}$-committed regime (`Spy003`: $K_d \approx 10\text{ nM}$, $k_{\text{chem}} \approx 0.5\text{ s}^{-1} > k_{\text{off}} \approx 0.01\text{ s}^{-1}$) and rapid-equilibrium regime (`Spy001`, `Sdy`, `SpyCatcher+SdyTag`). Score $\Delta G_{\text{bind}}$ via `MM-GBSA/PBSA` + interfacial electrostatics and $\Delta G_{\text{prot}}(\text{pH})$ via `PROPKA/APBS` continuum cycles on MC snapshots.
- **`TI_ASP_4H` ($Q=0$) vs `TI_ASP_3H` ($Q=-1$) Resolution:** Adopt **`TI_ASP_4H`** (`Lys0 + Asp-COOH + Glu-COOH`, Hagan 2010 neutral triad) as primary `Lys–Asp` pathway; still execute the 4H vs 3H diagnostic on `4mli_holo` and `Spy003`, judged strictly by full $\Delta G_{\text{prot}}(\text{pH}) + [E_{\text{QM}}(\text{TS}_{\max}) - E_{\text{QM}}(\text{MC}_0)]$ plus `4MLI` crystal/hydration fidelity (`RMSD < 1.2 Å`, `waters_4A_lys <= 1`).

### 1.2 Force Field, TI Charges, Paired `MC_0 + TI` MD & Exit Channel
- **Force Field & `IPolQ` TI Charges:** Run all MD in **AMBER `ff19SB` + `OPC` 4-point water** (installed on `work` & `cloud`). **Drop `AM1-BCC`** on geminal `sp3` zwitterions. Derive `TI_ASP_4H` and `TI_ASN_5H` partial charges via constrained multi-conformer `DFT/PCM(ε=4)` optimization + **`IPolQ`** (`vacuum / PCM ε=4` ESP average matched to `ff19SB+OPC`) in `PySCF`/`GPU4PySCF` on capped TI fragments ($r_{\text{CN}} = 1.52\text{ \AA}$).
- **Paired `MC_0` + Covalent `TI` MD (`20 ns × 2` replicates each):** Pair neutral non-covalent `MC_0` MD (`Lys0 + Asx + Glu-COOH`) with covalent `TI` MD.
  - Require natural `MC_0` approach $P(d_{\text{CN}} \le 3.6\text{ \AA} \land 90^\circ \le \theta_{\text{BD}} \le 125^\circ) \ge 0.05$ (or umbrella contraction work $W(3.8 \to 2.0\text{ \AA}) \le 6.0\text{ kcal/mol}$) AND backbone $\text{RMSD}(\text{MC}_0\text{ vs TI}) \le 0.8\text{ \AA}$.
- **Exit-Channel Clearance Gate (`TI` MD):** `CAVER` / Voronoi bottleneck radius from Asx leaving `O`/`N` to bulk solvent must satisfy **$r_{\min} \ge 1.25\text{ \AA}$** OR adjacent buried $\text{H}_2\text{O}/\text{NH}_3$ cavity **$\ge 35\text{ \AA}^3$**.

### 1.3 QM/MM Protocol (`work` A100 `qm_dft` Env) + `[G3-biophys]` Link-Atom Charge Shift
- **Drop `--alpb` Ether & 1D Scans:** Run QM/MM on an **85–105 atom QM zone** (frozen `Cα–Cβ` link boundary + flat-bottom $r \le 4.2\text{ \AA}$ wall on $\le 3$ internal channel waters preserving Hagan's 3-water TS2 wire) embedded in Gaussian-blurred MM protein point charges within `14 Å` (`xtb --pcem`; `pyscf.qmmm.mm_charge` in `GPU4PySCF`; **ZERO `--alpb`**).
- **Mandatory `[G3-biophys]` `M1 → M2` Link-Atom Charge Shift:** Whenever severing `Cα–Cβ` bonds for the QM zone in `xtb --pcem` and `pyscf.qmmm.mm_charge`, **zero the MM point charge on the `M1` host `Cα` atom and redistribute it across bonded `M2` backbone atoms** (preserving integer MM shell net charge) so no bare MM point charge sits `~1.1 Å` from a capping `H_link` atom.
- **2D / NEB Reaction Path & DFT Refinement:** Anchor climbing-image NEB / 2D PES coupling $r(\text{C–X}_{\text{leave}})$ with antisymmetric proton-transfer coordinate $q_{\text{PT}}$ through the true closed-shell neutral `4H` gem-diol / `5H` 1,1-diaminoalkanol intermediate (eliminating `GFN2-xTB` zwitterion collapse). Refine TS2 at `GPU4PySCF wB97X-D3BJ/def2-SVP` and score `wB97X-D3BJ/def2-TZVP + MM` single points (`10` cluster-medoid TI snapshots on Set 1A & Phase-1 finalists; `5` medoids during Tier-B2 triage of top 15–25 bake-off designs).

---

## 2. `Hu 2011` `Glu` Anti-Over-Locking & Self-Isopeptide Lock Ban

1. **Spectator-Clamp Ban (`MC_0` & `TI` MD):** `mean_HB(Glu_OE1/OE2 ↔ non-triad atoms) <= 1.0` AND **zero persistent (`> 80%` occupancy) bidentate spectator clamps**.
2. **Disjunctive TI Shuttle Reach:** PASS if **EITHER** simultaneous dual-bridge $P[\min_{\text{O}\varepsilon} d(\text{O}\varepsilon, \text{Lys N}\zeta) \le 3.3\text{ \AA} \land \min_{\text{O}\varepsilon} d(\text{O}\varepsilon, \text{leave O/N}) \le 3.3\text{ \AA}] \ge 0.20$ **OR** sequential two-state toggle (each state $\ge 0.25$ occupancy with $\ge 3$ transitions per `20 ns` TI MD). Log circular $\chi_3$ dispersion $\sigma_{\text{circ}} = \sqrt{-2\ln|\langle e^{i\chi_3}\rangle|}$ strictly as a diagnostic.
3. **Apo pH 7.4 Anionic `Glu-COO-` Lock Gate (`310 K` Apo MD):** `P(Glu_OE ... helix_N1..N3 < 3.5 A) < 0.15` (Track 2) and zero persistent non-triad salt-bridge clamps.
4. **Intramolecular Self-Isopeptide Ban (`Spy002 GAMVDT` Guard):** Hard-ban `Lys` (Track 2) and `Asp`/Tag-mimics (Track 1) from Catcher residues `1–6`, `(N-5)–N`, and all protease scars (express scarless `His6-SUMO` Ulp1-cleaved). Require `min d(any non-triad Catcher Lys_NZ or N-term α-N [Track 2] / Asp_CG [Track 1], triad) >= 14.0 Å` across `50 ns` apo MD.

---

## 3. Architecture & Chemistry Specifications (Including `G1-biophys` & `G3-wetlab`)

### 3.1 Track 1 (45% = 18 Constructs) — `6+2+6` Equalized `Lys–Asp` U-Latch (`9` Arch 1A $\beta$-PPII + `9` Arch 1B $\beta$-Hairpin)
- **Catalysis & Enthalpy:** `Lys–Asp` (`TI_ASP_4H`, *trans*, `0` above-ring aromatic cap, lateral `Tag-Tyr` lid, neutral backbone-NH/polar oxyanion hole `> 8 Å` from any helix N-cap). Balanced **Arm 1 / Arm 2 enthalpy (`55/45` to `60/40`)** with **`0` buried unsatisfied Arm-2 backbone NH/CO atoms** in holo MD (`>= 3` Catcher `Asn/Gln/Asp` cradle H-bonds in Arch 1A; `4` cross-strand internal $\beta$-hairpin H-bonds in Arch 1B).
- **Tight-Loop & Basal Swivels:** Explicit unconstrained `GS/SG` swivels at pos `1–2` & `13–14` (or `1–3` & `14–16` in 16-aa tags), pinning inner latch base `d(CA_3, CA_12) = 4.5–5.5 Å` so outer `d(N,C) = 3.5–6.5 Å` with Host Exclusion Half-Space $\ge -1.5\text{ \AA}$.
- **Anti-Aggregation & Tag Hygiene:** Whole-Tag `GRAVY <= -0.4`, **max 5-aa sliding-window `GRAVY <= +0.60`**, and **`<= 2` contiguous `{V,I,L,F,Y,M}`** anywhere in Tag. Arch 1A allows `<= 2` non-aromatic *trans*-Prolines (turn + Arm-2 PPII; `0` `Y/F/W-P`, `PP`, `DP`); Arch 1B allows `<= 1` Pro with `4.5–5.2 Å` hairpin stalk.
- **Explicit-Water Apo-Tag MD (Replaces `pLDDT < 60`):** `50 ns` `310 K` `apo-Tag-1x` + `apo-Tag-2x` MD: `0` intermolecular $\beta$-sheet aggregation in `apo-Tag-2x`, intra-Tag hydrophobic collapse `< 20%`, open monomer `Rg >= 9.0 Å` (Arch 1A) or clean non-aggregating monomer hairpin (Arch 1B).

### 3.2 Track 2 (25% = 10 Constructs) — `Lys–Asn` Radial-Spine Helix-N-Cap (`82–92 aa` + `6+2+6` Micro-Pin Tag)
- **Radial-Spine Catalytic Helix:** $\hat{\mathbf{h}}_{N\to C}\cdot\hat{\mathbf{n}}_{\text{away}} \ge +0.70$, focusing `+0.5e` `N1–N3` macrodipole anti-collinearly on Catcher `Asn Oδ1` (`d(Lys,N1/2) >= d(OD1,N1/2) + 1.5 Å`, $\cos\theta \le -0.5$).
- **Mandatory N0 Cap & Glu Separation:** Neutral **`Ser` or `Thr` at `N0`/N-cap** intramolecularly H-bonding `N2/N3` in both apo and holo (leaving `N1` + macrodipole on `Asn Oδ1`). Enforce `d(Glu_OE1/OE2, N1..N3_N) >= 5.0 Å` in design and `P(Glu_OE ... N1..N3_N < 3.5 Å) < 0.15` in `310 K` apo pH 7.4 MD.
- **Anti-Self-Deamidation Locks & `[G1-biophys]` Control:**
  - Lock Catcher-Asn backbone $\psi \in [+120^\circ, +170^\circ]$ (`d(Asn+1_N, Asn_CG) >= 3.9 Å`); ban `{G,S,A,T,H,D}` at `Asn+1` (require **`{V,I,L}`**); require apo MD open-switch `d(Glu_OE, Asn_CG) >= 4.5 Å` and catalytic bridging-water occupancy `P(H2O bridging Glu_OE <= 3.2 Å AND Asn_CG <= 3.5 Å at BD 90–125°) < 0.02`.
  - **`[G1-biophys]` Relative Apo Hydrolysis QM/MM Sanity Check:** On top `~10` Track 2 finalists, require $\Delta\Delta E_{\text{hydrol}} = \Delta E_{\text{hydrol}}(\text{design}_{\text{apo}}) - \Delta E_{\text{hydrol}}(\text{SnoopCatcher}_{\text{apo}}) \ge -1.0\text{ kcal/mol}$ using **`SnoopCatcher_apo`** (`2WW8` minus N-strand `734–748`, carrying native apo `[Glu803, Asn854]`) — **NOT `DogCatcher_apo`** (which lacks catalytic Asn) — gated definitively in Stage W1 by `7-day 37 °C` LC-MS (`< 2%` `+0.984 Da`).
- **`V26F` Tag-Lys Clamp & PTM/Application Routing:** Clamp `Tag-Lys` (`pos 4–5`) `Cβ..Cε` in a `3.7–4.3 Å` hydrophobic corridor (`>= 70%` single extended rotamer in `MC_0` MD; `0` exposed Catcher-rim `W/F`). Ban `[I/V/L/F/Y]-K-X-[E/D]` (SUMO), `K-G`/`G-K`, `{H,D,K}` at $i\pm 1$ of `Tag-Lys`, and ALL `Arg` or secondary `Lys` in Track 2 Tag (`1` unique `Lys`, `0` `Arg`). Route **NHS/PFA-fixed & cytosolic/intracellular** applications to **Track 1**; position **Track 2** for `pH 7–9`, deamidation-free Tag, and extracellular/non-amine-fixed labeling.

### 3.3 Track 3 (20% = 8 Constructs), Eliminated Track 4 (`0%`), & Track 5 Natural Splits (10% = 4 Constructs)
- **Track 3 (`20%`):** `80–88 aa` open-saddle $\alpha/\beta$ roll (`Sahtoe` flanking steric-bumper helices) + `11–14 aa` linear/bulged Tag + `(GGS)3` (`9 aa`) spacer for N/C-term & wide loops (`>= 15 Å`).
- **Eliminated (`0%`):** **Arch 4** (`split-DIPS` genus collision + `76%` aggregation), `PF05738` (`CnaB`), `PF16570`/`2X9Z` (*S. pneumoniae* RrgB D3, `WO2025/242766` orbit), `PF17210` (*S. aureus* SdrD_B), and `A-ENA` (`0%` in Phase 1).
- **Track 5 Natural-Split Insurance (`10%`, `4` constructs):** Strictly non-streptococcal Gram-negative/archaeal `PF01345` (`CLIPPER`), `PF24346` (`CLIPPER_2`), and `PF19407` (`DUF5979`), resurfaced with core-protected `SolubleMPNN` + C-tail autoinhibition trim.

---

## 4. Fold Floor, Core-Protected MPNN, Universal Exit Geometry & `S49C` Shell (Including `G1–G2-wetlab`)

### 4.1 Size Floor, Core-Protected MPNN (`[G2-wetlab]`) & Thermal Stability
- **Catcher Length Window:** Primary **`82–92 aa`** (`~9.0–10.1 kDa`; `84–90 aa` in 4-arm bake-off parity); `78–81 aa` ultra-mini shots capped at `<= 15%` of final order (strictly conditional on passing every apo stability gate). Zero disordered N/C tails (`<= 3 aa` past terminal SSE).
- **`[G2-wetlab]` Exact MPNN Shell Masking:**
  - **Buried Apo Core (`apo rASA < 0.05`) + `4.5 Å` Catalytic Pocket + Twilight Boundary Shell (`0.05 <= apo rASA < 0.15`):** Design strictly with **`ProteinMPNN` / `LigandMPNN`** (enforcing `0` exposed cleft-rim `W/F` at `rASA >= 0.10`).
  - **Solvent-Exposed Surface (`apo rASA >= 0.15`):** Design with **`SolubleMPNN`** (`T = 0.1`, `0` rim `W/F`).
- **Core, Optical & Charge Invariants:** `>= 18` buried non-polar apo core residues (`rASA < 0.10`), apo core `packstat >= 0.70`, `>= 1` buried backside core `Trp` (`rASA < 0.10`, `> 12 Å` from cleft rim) OR `>= 3 Tyr` (`ε_280 >= 5,500 M^-1 cm^-1`), bounded net charge **`-0.11 <= Q7.4/N <= -0.06`** (`pI 4.5–5.2`, NEVER `<= -0.13`) stapled by `>= 3` backside intra-SSE salt bridges (`<= 4.0 Å`, `> 15 Å` from triad).
- **Apo Stability Gate:** C++ Rosetta `ref2015` per-residue score `>= 84-aa Spy001 dN1dC2` benchmark + `20 ns` **`350 K` (`77 °C`)** thermal-stress apo MD (`core CA-RMSD <= 2.2–2.5 Å`, `>= 85%` native SS).

### 4.2 Universal Backside Cargo Exit (`[G2-wetlab]`) & 3D IgG1 Clash Gate
- **Globular Exit Cone:** Standard `82–88 aa`: `d(triad -> cargo_terminus_CA) = 21–27 Å`, `Rg <= 13.5 Å`, backside cone $\theta \ge 135^\circ$. **`[G2-wetlab]` Length Scaling (`89–92 aa`):** permit **`Rg <= 13.8 Å`** and **`d = 20–28 Å`**.
- **Cargo Spacer & 3D Rigid-Body Clash Check:** Standardize genetic cargo fusions on `8–9 aa` **`(GGS)2GG`** / `GSAGSAAGS`. Verify zero rigid-body steric clash of `Catcher-(GGS)2GG-sfGFP` on full-length glycosylated human IgG1 (`PDB 1HZH` at `CH1`, `CH2` preserving `Asn297` glycan + `FcRn` site, and `HC`/`LC` C-termini), `HaloTag7SS D139–E140`, and `sfGFP Loop A`.

### 4.3 `S49C` Backside Single-Cys Radial Shell (`[G1-wetlab]`) & `0-Cys` Default SKU
- **0-Cys Phase-1 Default:** Ship all `40` Phase-1 base Catchers as **`0-Cys`**; introduce single-Cys strictly into Stage-W2 winners.
- **Geometric Gates:** $\theta \ge 115^\circ$, $d \ge 16\text{ \AA}$, $\text{rASA} \ge 0.45$, outward $\hat{\mathbf{v}}_{C\alpha\to C\beta}\cdot\hat{\mathbf{r}}_{\text{out}} \ge +0.60$, `>= 2` SSEs from triad, `0` adjacent core pores `< 5.0 Å`.
- **Radial Electrostatic Shell (`[G1-wetlab]`):** **`0 Lys < 7.0 Å`**, **`0 Asp/Glu < 5.5 Å`**, **`1 Arg or His at 5.5–7.0 Å` — PREFER `Arg` over `His` when both pass geometry** (so `+1e` stays 100% protonated during `pH 8.2` ring-opening hydrolysis), and **`>= 1 Ser/Thr < 6.0 Å`**, surrounded by outer acidic surface `D/E` (`7.0–11.0 Å`). Pair with poly-sulfonated maleimides (`AF488/555/647`, `Sulfo-Cy5`) via `TCEP`-free SEC-desalt + `pH 8.2 4 h` `+18 Da` hydrolysis SOP verified by LC-MS.

---

## 5. Monomericity, Zero-Familiarity-Bias Frontier Bake-Off Law & FTO (`G3-wetlab`)

### 5.1 Unified 4-Step Monomericity Calibration & Gating
- **Step 0 (Matched Single-Sequence Controls):** Run all `18` verified controls + trimmed `84-aa Spy001 dN1dC2` + `4` published `split-DIPS` sequences (Milles & Baker 2026 SI: `2` monodisperse RT-stalled + `2` homodimer/aggregated) in strict single-seq, template-free mode (`unpairedMsa=""`, `pairedMsa=""`, `templates=[]`) across **`AF3`** (`3 seeds × 5 samples`), **`Chai-1`**, and **`Boltz-2`**.
- **Gate M-A (Zero 3D Domain Swapping — Hard Kill):** Across all `apo2x`/`apo3x` samples, `Rg(protomer_in_apo2x)/Rg(apo1x) <= 1.10`, `Q_intra >= 0.85`, intra-protomer `CA-RMSD <= 1.8 Å`, `0` terminal 8-aa cleft insertion (`d_cat_self >= 6.0 Å`).
- **Gate M-B (Zero Non-Cleft Dimerization):** Template-free AF3 `ipSAE_noncleft < 0.20` and `PAE_min_noncleft > 10 Å`.
- **Gate M-C (Cleft Margin + 8-Second OpenMM `GBn2` MM-GBSA):** `ipSAE(holo) - ipSAE(apo2x_cleft) >= ROC midpoint` (`~+0.18 to +0.25`) AND consensus `ipTM(holo) - ipTM(apo2x) >= +0.12`; worst-case rigid `apo2x` pose in OpenMM `ff19SB+GBn2` (`0.15 M` salt, `< 8 s/design`) must score MM-GBSA $\Delta G_{\text{dimer}}$ less favorable than `R2`/`split-DIPS` controls, interface nonpolar SASA fraction `< 0.55`, and `>= 2` interfacial `Asp/Glu--Asp/Glu` clashes (`< 6.0 Å`).
- **Gate M-D (`310 K 50 ns` + `350 K 20 ns` Apo1x MD):** `hyd_SASA/res <= 14.0 Å^2`, max dynamic SAP/hydrophobic patch `<= 450 Å^2`, `cleft_CA_RMSF_max <= 2.8 Å`, plus `350 K` `20 ns` thermal survival.

### 5.2 PI's Zero-Familiarity-Bias Frontier Bake-Off Law (`W11-48` Compliance)
No older-generation tool may be defaulted to out of familiarity; both predictors and generators compete head-to-head on identical inputs and blind rubrics:
- **Part A — Scoring Bake-Off (`AF3` vs `Boltz-2` vs `Chai-1`):** Evaluate all `3` predictors template-free on the identical Step-0 control matrix (`apo2x` false-positive separation, `HaloTag7SS`/`sfGFP Loop A` AUROC, and pose reproducibility). Lock the top-2 orthogonal predictors (+ single-seq `ESMFold`) with empirically calibrated thresholds.
- **Part B — Symmetric 4-Arm `sp3-TI` Generative Bake-Off (`L = 84–90 aa`, `100` backbones × `8` seqs = `800`/arm = `3,200` total):**
  - **ZERO `sp2` Product Conditioning:** Condition ALL `4` arms on tetrahedral `sp3 TI` (`d(NZ-CG) = 1.52 Å`, `OD1` in oxyanion hole, leaving `OD2H/ND2H2` aimed at an explicit excluded-volume exit-cavity dummy atom/water, `Glu` bridging `NZ` & leaving group). Run a `5-min` `BoltzGen v0.3.2` YAML schema dry-test first; if `BoltzGen` YAML cannot encode 2-chain covalent `sp3`, condition `BoltzGen` arms on non-covalent `sp3-TS1` restraints (`d(NZ-CG) = 2.7–3.0 Å`, `BD = 100–115°`, intact leaving group + exit-cavity dummy atom) — **NEVER `1.33 Å` `sp2` product**. Remove all restraints at validation.
  - **Head-to-Head `2×2` Factorial (`BoltzGen v0.3.2` vs `RFD4-Proteina v0.0.3` × `BoltzIF`/`LigandMPNN`/`ProteinMPNN` + `SolubleMPNN` outer shell per §4.1):**
    - `Arm 1 (BG-IF)`: `BoltzGen` + `BoltzIF` (core/pocket/twilight `rASA < 0.15`) / `SolubleMPNN` (outer `rASA >= 0.15`, acidic bias, `0` rim `W/F`).
    - `Arm 2 (BG-LIG)`: `BoltzGen` + `LigandMPNN` (`4.5 Å` pocket with TI ligand context + core/twilight) / `SolubleMPNN` (outer `rASA >= 0.15`).
    - `Arm 3 (RFD4-PMPNN)`: `RFD4-Proteina` (`write_condition_spec_cifs.py` `0`-warning gated) + `ProteinMPNN` (core/pocket/twilight) / `SolubleMPNN` (outer `rASA >= 0.15`).
    - `Arm 4 (RFD4-LIG)`: `RFD4-Proteina` + `LigandMPNN` (`4.5 Å` pocket with TI ligand context + core/twilight) / `SolubleMPNN` (outer `rASA >= 0.15`).
  - **Strictly Orthogonal Gate-2 Refolding:** Score ALL `4` arms blindly on template-free single-seq `AF3` (`ipSAE`) + `Chai-1` + `ESMFold` (`holo CA-RMSD <= 1.5 Å`, `d_cat <= 3.5 Å` in `>= 2` predictors independent of generator; hold `Boltz-2` strictly as a diagnostic cross-check).
  - **Production Allocation:** Award **`70%`** of production GPU budget to the empirical highest-yield arm (pass rate × structural diversity per GPU-hour) and **`30%`** to the best orthogonal runner-up.

### 5.3 Hardened FTO Gates (`[G3-wetlab]`) & Final `44`-Construct Portfolio
- **Expanded Automated Blacklist:** `Spy001–003/Lemon/SpyLock`, `Snoop/SnoopJr/SnoopLigase`, `Dog/R2`, `Sdy`, `Silk` (`8BDW`/`WO2024/231728`), `Jo/In` & `Isopeptag` (`Spy0128`/`PF02604`), `KTag/SpyLigase`, `NGTag/NGCatcher` (`WO2025/242766`), `PilTag/Cpe0147`, Baker `DIPS/split-DIPS` (`9N2X–9NMZ` + SI), and human Ubiquitin (`1UBQ`: `< 25%` ID, `TM < 0.50`).
- **Automated Gate-1 FTO Thresholds (`[G3-wetlab]`):**
  - *De Novo Tracks 1–3 (`90%`):* Catcher global ID `< 25%`, max exact/BLOSUM-positive window `< 8 aa`, **Foldseek/TM-align `TM-score < 0.45` (hard kill `>= 0.50`)** vs `4MLI, 2WW8, 7A02, 2X5P, 8BDW, 9N2X–9NMZ`; Tag global NW ID `< 45%` & max 10-aa window `< 50%`.
  - *Track 5 Natural Splits (`10%`):* **Exempt from non-Ig `TM < 0.45` structural filter**; gated strictly by non-patented Pfam (`PF01345/PF24346/PF19407`) + non-streptococcal species lineage + Catcher global ID `< 25%` + max `< 8 aa` window + Tag `< 45%` global / `< 50%` 10-aa window ID.
- **Final Order (`44` AA-Only Constructs):** `40` `0-Cys` designs (`18` Arch 1 [`9` 1A + `9` 1B] + `10` Arch 2 + `8` Arch 3 + `4` Track 5) + `4` Golden Controls (`84-aa Spy001 dN1dC2`, `Spy003`, `DogCatcher`, `1` RT-stalled `split-DIPS`).

---

## 6. Unified 3-Stage Phase-1 Wet-Lab Funnel & Script Alignment Checklist

- **Stage W1 (Week 1 — Autonomous Apo Viability):** Scarless `His6-SUMO` (`Ulp1`) + parallel `His6-3C` at `37 °C`; pass `> 50 mg/L`, SEC at `100 µM` & `1.0 mM` (`>= 95%` monomer, `< 2%` void), nanoDSF apo `Tm >= 50 °C` (flag `48–50 °C`), `0%` `-17/-18 Da` self-lock by ESI-LC-MS, and `< 2%` `+0.984 Da` deamidation after `7 d` at `37 °C` (Track 2).
- **Stage W2 (Week 2 — Two-Concentration $K_M$ vs $k_{\text{chem}}$ Deconvolution):** React W1 survivors at **BOTH `1 µM:1 µM` AND `50 µM:50 µM`** (`pH 7.0–7.2` PBS, `25 °C`; `1, 5, 15, 60 min, 24 h`; plus `pH 6.0` & `8.5`) against `Tag-MBP` (N), `sfGFP-Tag` (C), `HaloTag7SS(D139-Tag-E140)` (verify soluble expression + chloroalkane activity), and `sfGFP Loop A`. Boil `10 min 98 °C` in `2% SDS + 6 M urea + 20 mM DTT`; verify `-18.015 Da` / `-17.031 Da` LC-MS + `0%` on `Asx→Ala` null. Pass floor: **$k_2 \ge 2.0\times 10^3\text{ M}^{-1}\text{s}^{-1}$ (N/C) AND $\ge 500\text{ M}^{-1}\text{s}^{-1}$ (`HaloTag7SS`)**.
- **Stage W3 (Weeks 3–4 — Single-Cys & ExpiCHO IgG1 on Top 4–6 Winners):** Mutate `Arg/His + Ser/Thr` (`0 D/E < 5.5 Å`) `S49C` & `(GGS)2GG-sfGFP` into W2 winners; verify `TCEP`-free `AF647`-maleimide `DOL 0.95–1.00`, `pH 8.2 4 h +18 Da` hydrolysis, `< 2%` `7 d 37 °C` human serum/BSA dye transfer, `< 15%` $k_2$ delta; verify `ExpiCHO` Trastuzumab IgG1 (`HC/LC C-term, CH1, CH2/CH3`) `>= 80%` WT titer, `>= 95%` CE-SDS, `0%` glycation/N-glycan, unaltered `HER2`/`FcRn` BLI, `2:1` monodisperse SEC-MALS.
- **Immediate `scripts/r2_calibration/` Alignment Before Launch:** Patch Round-2 scripts from v2.0 draft to v2.1 locked standard (`ff19SB+OPC`, DFT/`IPolQ` TI charges, `M1→M2` link charge-shift, `2D/NEB` + `GPU4PySCF`, `SnoopCatcher_apo` reference, Briggs–Haldane $k_2$ mapping, `84-aa Spy001 dN1dC2` + `4` `split-DIPS` controls, and `AF3` dry-test pTM calibration) before production calibration.
