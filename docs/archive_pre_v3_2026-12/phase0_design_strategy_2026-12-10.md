# Phase 0 Biophysical & Engineering Design Strategy (`peptide_tag`)

**Date:** 2026-12-10  
**Author:** `Scientist` (Biophysical & Strategic Design Lead)  
**Upstream Anchors:** [`AGENTS.md`](../AGENTS.md) · [`phase0_fto_and_landscape_2026-12-10.md`](phase0_fto_and_landscape_2026-12-10.md)  
**Status:** Ready for PI Review & Phase 1 Gate Approval

---

## Executive Biophysical Thesis & Locked PI Priority Hierarchy

**Locked Priority Order:**
> **1. Solubility & High-Yield Monomeric Expression**  $\;>\;$  **2. Compact Mini-Catcher Size (as small as physically sustainable without losing #1)**  $\;>\;$  **3. Clean PASS/FAIL RT Covalent Reactivity Gate** *(match/beat SpyCatcher baseline at 25–37 °C, pH 7.0–7.4 — do NOT chase exotic hyper-kinetics or fragile ultra-mini folds that destroy expression/solubility!)*  
> **Non-Negotiable Hard Gates Throughout:** **100% Clean Patent FTO (`< 20–25%` id)** · **Opposite-Direction (`~150–180°`) Reserved Cargo Linker** · **Zero CHO/Antibody Liabilities (`0` `N-X-S/T`, `0` `Met`, `0` `Cys`, `0` `RR/KR` in Tag)**.

**Why We Can Decisively Outperform SpyTag/SpyCatcher Without Chasing Fragile Moonshots:**
1. **100% Clean Patent FTO + Patentable Composition of Matter:** Zero overlap with OUI (Spy/Snoop/Dog/Isopeptag), Adaptvac (Sdy), CNRS (Jo/In), SilkTag, or Auckland (Cpe0147) patents (`< 20–25%` identity across non-streptococcal parent scaffolds + sequence-divergent redesign).
2. **Solving SpyCatcher's "Pole-S Steric Clash Trap":** Because SpyCatcher is a **C-terminal Strand-G split** of a parallel-strand CnaB fold, **both its N-terminus and C-terminus exit at the exact same pole (`Pole S`, $\theta_{\text{exit}} \approx 0\text{–}45^\circ$) as `Target–SpyTag`'s attachment point** — causing head-on steric clashes when bulky cargos like **GFP (~27 kDa)** are fused to SpyCatcher. Using an **N-terminal Strand-A split** (or a **circularly permuted Catcher** / **CnaA $\beta$-hairpin split**) puts the Catcher's reserved cargo linker natively at **`Pole N` ($\theta_{\text{exit}} \approx 160\text{–}180^\circ$ opposite)**, turning the Catcher body itself into a rigid `~28–36 Å` molecular spacer!
3. **Pragmatic, Solubility-Gated Miniaturization (`65–100 aa`, `~7.5–11 kDa` vs. SpyCatcher WT `113 aa` / SpyCatcher003 `12.3–15.6 kDa`):** First-principles surface-area-to-volume physics (Section 2) sets the **sweet-spot soluble lower bound at `~65–80 aa` (`~7.5–9.0 kDa`)**, with an exploratory floor near `~55–68 aa` (`~6.0–7.5 kDa`). Pushing below `~55 aa` triggers a sharp **solubility + water-leakage cliff**. Accordingly, we enforce **computational solubility & `apo` monomer expression predictors as Tier-1 hard gates BEFORE any size pruning**, and hedge wet-lab delivery with a **50% / 35% / 15% three-tier diversified portfolio (`16–24` AA-only constructs)**.
4. **Superior CHO / Antibody Developability:** Placing the **reactive `Lys` on the Tag** (and reactive `Asn`/`Asp` on the *E. coli*-expressed Catcher) eliminates N-glycosylation risk at the reactive site by construction, while eliminating SpyTag003's `Met` oxidation and `KRYK` dibasic furin/protease liabilities.

---

## 1. Honest Benchmark & Gap Analysis vs. SpyTag/SpyCatcher (001–003) & DogTag/DogCatcher

### 1.1 Kinetic Physics & Setting the Right PASS/FAIL Bar

Split-isopeptide ligation proceeds via a two-step binding-then-chemistry mechanism:

$$\text{Tag} + \text{Catcher} \xrightleftharpoons[k_{-1}]{k_1} [\text{Tag}\cdot\text{Catcher}]_{\text{non-cov}} \xrightarrow{k_{\text{chem}}} \text{Tag–Catcher}_{\text{cov}}, \qquad k_2 = \frac{k_1 \cdot k_{\text{chem}}}{k_{-1} + k_{\text{chem}}}$$

- **What drove SpyTag003/SpyCatcher003 to $5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$:** (1) long-range electrostatic steering (`+3/+4` Tag into acidic Catcher rim, boosting $k_1$), (2) a rigid, open, monomeric `apo` Catcher groove (zero unfolding or dimer-dissociation barrier), (3) a zero-slippage hydrophobic $\beta$-zipper (low $k_{-1}$), and (4) an anhydrous hydrophobic $\text{p}K_\text{a}$ cage ($\varepsilon_{\text{eff}} \approx 4\text{–}8$) maintaining sub-Ångström near-attack geometry ($k_{\text{chem}} \gg k_{-1}$).
- **Disciplined PASS/FAIL Kinetic Standard (No Over-Optimization Trap):**
  - SpyTag001 (`1.4 × 10³ M⁻¹s⁻¹`) is slow at `100 nM`, whereas **SpyTag002 (`2.0 × 10⁴ M⁻¹s⁻¹`)** already reaches `> 85%` yield in `~10–15 min` at `1 µM` and `~1–2 h` at `100 nM`.
  - **Phase 1 PASS/FAIL Gate:** **`k2 >= 10³–10⁴ M⁻¹s⁻¹` (`>= 80%` SDS-boiling-resistant covalent yield within `30 min` at `1 µM`, 25–37 °C, pH 7.4)** — matching/beating SpyCatcher001–002 at RT without sacrificing Catcher solubility or expression yield to chase 3-generation-evolved $5.5 \times 10^5$ numbers on Day 1. (If a Tier 1/2 lead hits cleanly at the bench, 1 focused electrostatic-steering round in Phase 2 can push $k_2$ toward $10^5\text{ M}^{-1}\text{s}^{-1}$.)

### 1.2 Competitive Gap Matrix

| Dimension | SpyTag003 / SpyCatcher003 | DogTag / DogCatcher | **`peptide_tag` Target Standard** |
| :--- | :--- | :--- | :--- |
| **Patent FTO** | Locked by OUI until `~2040` (`WO2020/183198A1`) | Locked by OUI until `~2042` (`WO2022/214795A1`) | **100% FTO-clean (`< 20–25%` id) + own patentable IP** |
| **Solubility & *E. coli* Monomer Yield** | High (WT/003 well-expressed, acidic pI ~4.8–5.0) | High (~11.6 kDa soluble monomer) | **PRIORITY #1:** `NetSolP >= 0.70`, `CamSol > +1.0`, `SAP <= 1.20×`, `0` `apo 2×` homodimer (`> 50 mg/L` monomeric target) |
| **Catcher Size** | `113–138 aa` (`12.3–15.6 kDa`; $\Delta\text{N1}\Delta\text{C1}$ `~84–92 aa` / `~9.5 kDa`) | `~104 aa` (`~11.6 kDa`) | **PRIORITY #2:** Tier 1 `80–100 aa` (`9–11 kDa`), **Tier 2 `65–80 aa` (`7.5–9 kDa`)**, Tier 3 exploratory `55–68 aa` (`6–7.5 kDa`) |
| **C-Term Tag (`Target–Tag`) Exit Vector** | **FAIL (`~0–45°`, Pole-S clash!)** — both Catcher N & C exit on the *same* pole as Target | Partial (`~90–140°` depending on terminus) | **PASS (`155–180°` opposite pole)** — zero steric clash even with direct `Catcher–GSG–sfGFP` fusion |
| **Tag Size & Internal Loop Tolerance** | 16 aa linear; **poor internal-loop tolerance** (`~38 Å` N–C span) | **23 aa** hairpin (`> 20 aa` cap); loop-friendly | **`13–15 aa` linear** (flagship N/C) + optional **`16–19 aa` $\beta$-hairpin** (universal N/C/internal loop) |
| **CHO / Antibody Sequence Hygiene** | Contains **`Met`** (oxidation) + **`KRYK`** (dibasic protease risk) | Contains `Asn` (safe `NEP`), 23 aa long | **`0` `N-X-S/T`, `0` `Met`, `0` `Cys`, `0` `RR/KR` dibasic motifs** (Lys-on-Tag preferred) |
| **RT Covalent Kinetics (pH 7.4)** | `5.5 × 10⁵ M⁻¹s⁻¹` (3-gen evolved) | `~10³ M⁻¹s⁻¹` (98% yield) | **Clean PASS/FAIL Gate:** `>= 80%` yield (`30 min` @ `1 µM`, 25–37 °C; $k_2 \ge 10^3\text{–}10^4\text{ M}^{-1}\text{s}^{-1}$) |

---

### 1.3 Critical 3D Topology & Opposite-Direction (`150–180°`) Exit-Vector Analysis

**This is a decisive structural advantage over SpyCatcher.** In a canonical 7-strand **CnaB-type** fold (`A–B–C–D–E–F–G`), N-terminal Strand `A` and C-terminal Strand `G` sit side-by-side in a **parallel** orientation (`South → North`) on the same $\beta$-sheet, while all intervening strands alternate poles (`A: S→N, B: N→S, C: S→N, D: N→S, E: S→N, F: N→S, G: S→N`).

- **SpyCatcher's Pole-S Clash Trap (Strand-G Split: Catcher = `A–F`, Tag = `G`):**
  - Because `F` ends at **`Pole S`** and connects via Loop `F–G` into the start of `G` at **`Pole S`**, **`Tag N-term (G_N)`, `Catcher N-term (A_N)`, AND `Catcher C-term (F_C)` ALL sit at `Pole S`!**
  - Therefore, whenever SpyTag is fused to the **C-terminus of a Target Protein (`Target–SpyTag`)** — the #1 standard orientation for recombinant Fab/IgG heavy chains, VHHs, and C-tagged enzymes — **BOTH SpyCatcher termini point straight back at the Target ($\theta_{\text{exit}} \approx 0\text{–}45^\circ$)**, colliding head-on if GFP (~27 kDa) is fused to either end of SpyCatcher!

```text
  [1] SpyCatcher (CnaB Strand-G Split)     [2] OUR FLAGSHIP: Strand-A Split         [3] UNIVERSAL: CnaA β-Hairpin Split
      *** POLE-S CLASH TRAP! ***               (CnaB or CnaA, Tag = Strand A)            (N-, C-, AND Internal-Loop!)

        Pole N (empty!)                       Pole N: Catcher N- & C-term               Pole N: Target Protein
         ┌───────────┐                                ↓   ↓  (160–180°)                  (N-term, C-term, OR Loop!)
         │   A   G   │  G = Tag               ╔═══════╩═══╩═══════╗                       ═══╗   ╔═══  (5–8 Å stem)
         │   ↑   ↑   │                        ║  B–F    G    (A)  ║  A = Tag                 ║   ║
         │  [Catcher]│                        ║  (Catcher)    ↑   ║  (carries Lys!)       ┌──▼───▲──┐
         └───┬───┬───┘                        ╚═══════════════╦═══╝                       │ Hairpin │  Tag (16–19 aa)
        Pole S:  │  Target–Tag (CLASH!)         Pole S:       ║                           │   Tag   │
         Catcher │  (Target & GFP collide       Target–Tag ───╝  (Target at Pole S;       │[Catcher]│
         N & C   ▼   at the SAME pole!)                          GFP exits Pole N!)       └────┬────┘
         GFP ───►◄── Target                                                               Pole S: Reserved Linker (165–180°)
                                                                                               ▼
                                                                                            [GFP / Cargo]
```

| Split Topology | Tag Length & Anchor Pole | Native Catcher Termini Pole | $\theta_{\text{exit}}$ for `Target–Tag` (C-term) | $\theta_{\text{exit}}$ for `Tag–Target` (N-term) | Internal-Loop Compatibility | Best Parent Scaffolds |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **CnaB Strand-G Split** *(SpyCatcher-like — AVOID native!)* | 13–16 aa (`N=S, C=N`) | **Both `Pole S`** | **`0–45°` (CLASH!)** | `155–180°` (PASS) | Poor (`~38 Å` N–C span) | Avoid unless circularly permuted! |
| **CnaB / CnaA Strand-A Split** *(Flagship Linear Split)* | **13–15 aa** (`N=S, C=N`; **carries Lys!**) | **Both `Pole N`** (`B_N` & `G_C`) | **`160–180°` (NATIVE PASS!)** | `0–45°` (flip via CP!) | Poor (`~35 Å` N–C span) | `3HTL` SpaA, `4HSQ` SpaD D2/D3, `3KPT` BcpA, `2F68` CnaB, `9IFR` CLIPPER |
| **Circularly Permuted (CP) Catcher** *(Pole-Programmable!)* | 13–15 aa linear | **Seals native N+C (`3–5 aa` turn); opens opposite loop!** | **`160–180°` (for Strand-G CP)** | **`160–180°` (for Strand-A CP)** | N/A (linear tag) | Any CnaB or CnaA Catcher (bonus: sealing N–C stabilizes `apo` fold!) |
| **CnaA $\beta$-Hairpin Split** *(Universal N/C/Loop Sub-Arm)* | **16–19 aa** (`N & C` both at `Pole N`, `5–8 Å` apart) | **Opposite `Pole S`** (native or via CP) | **`165–180°` (PASS!)** | **`165–180°` (PASS!)** | **EXCELLENT (`165–180°` PASS!)** | 9-strand CnaA: `9IFR` CLIPPER, `3KPT` BcpA CNA2, `2F68` Cna N1/N2, `Isopeptor` CnaA hits |

**Key Structural Takeaways:**
1. **Strand-A Split Wins Twice Automatically:** Excising Strand `A` from a CnaB/CnaA domain BOTH puts Catcher `B_N`/`G_C` natively at **`Pole N` (`160–180°` opposite `Target–Tag`)** AND places the **reactive `Lys` on the Tag** (zero reactive-Asn CHO glycosylation risk!).
2. **Circular Permutation Doubles as an `apo`-Stability Staple:** Because `A_N`/`F_C` (Strand-G Catchers) or `B_N`/`G_C` (Strand-A Catchers) sit only `~6–12 Å` apart on the same pole, sealing them with a tight `3–5 aa` turn and opening an opposite-pole loop (`C–D` or `E–F` / `B–C` or `D–E`) flips the exit vector by `180°` while suppressing `apo` terminal fraying.
3. **Internal Loops Demand a 9-Strand CnaA $\beta$-Hairpin:** Never excise a 2-strand hairpin from a 7-strand CnaB domain (the remaining 5 strands lose folding stability/solubility); excise a `16–19 aa` hairpin from a 9-strand CnaA domain so a full **7-strand Catcher core** stays intact!

---

## 2. First-Principles "Biophysical Minimum Catcher Size" Analysis (Adversarial Red-Team)

How small can a **soluble, high-yield monomeric, room-temperature spontaneous covalent Catcher** physically get before physics breaks?

### 2.1 Reference Size Benchmarks
- **Natural intact CnaA/CnaB single domains:** `~95–135 aa` (`~10.5–15.0 kDa`; e.g., `9IFR` CLIPPER intact = `123 aa` / `12.5 kDa`).
- **SpyCatcher WT / SpyCatcher003:** `~113–138 aa` (`~12.3–15.6 kDa`); **SilkCatcher (`8BDW`)**: `~99 aa` (`~11.0 kDa`).
- **Minimal trimmed SpyCatcher ($\Delta\text{N1}\Delta\text{C1}$, `4MLI`/`4MLS` lineage):** `~84–92 aa` (`~9.5–10.2 kDa`) — achieves full solubility and RT catalysis by removing disordered N/C tails while retaining the complete 6-strand CnaB core (`A–F`).

### 2.2 Three Physical Laws Setting the True Structural Lower Bound

A room-temperature spontaneous covalent Catcher cannot be shrunk arbitrarily like a non-covalent mini-binder (`35–50 aa` affibody/DARPin) because **three hard physical constraints** scale unfavorably below `~65 aa`:

1. **The Anhydrous Hydrophobic $\text{p}K_\text{a}$-Cage Volume Floor (`~20–25` Core Residues):**
   - Spontaneous RT isopeptide formation requires lowering local dielectric from $\varepsilon \approx 78$ to $\varepsilon_{\text{eff}} \approx 4\text{–}8$ (`< 0.5` water molecules within `4.0 Å` of `Lys Nζ···Asn/Asp Cγ`) so Lys deprotonates to neutral $-\text{NH}_2$ at pH 7.4.
   - Completely sealing a `~6 Å` catalytic triad from solvent on all sides requires a first-shell hydrophobic cage (`10–14` buried Val/Ile/Leu/Phe/Trp residues) PLUS a second-shell backing sheet (`~10–12` residues) to prevent breathing-mode water intrusion (`>= 8–9 Å` buried hydrophobic radius). Thinning the backing to a single monolayer (`< 5–6 Å`) lets 1–2 transient waters leak in $\implies$ **immediate `split-DIPS`-style RT stall!**
2. **The Minimal Rigid $\beta$-Sheet Cradle Floor (`~60–66 aa` for 6 Strands; `~50–55 aa` for 5 Strands):**
   - Complementing a `12–14 aa` linear Tag strand with zero register slippage requires strands of `~7–9 aa` separated by tight `2–4 aa` $\beta$-turns (`~10–11 aa` per strand+turn unit).
   - **6-strand Catcher cradle** (completes a classic 7-strand CnaB $\beta$-sandwich upon Tag binding): `6 × 10.5 aa` $\approx$ **`63–68 aa` minimum** (plus `2–6 aa` terminal/exit stubs $\implies$ **`65–75 aa`**).
   - **5-strand Catcher cradle or $\alpha+\beta$ mini-cage** (completes a 6-strand sandwich or helix-backed $\beta$-sheet): **`~55–65 aa`** — structurally feasible *only* with tight cooperative hydrophobic packing and near-zero loop overhang; below `~52–55 aa`, the Tag groove cannot span a full $\beta$-strand while still wrapping the triad!
3. **The Surface-Area-to-Volume ($A/V$) `apo`-Solubility Cliff *(THE DOMINANT FAILURE MODE!)*:**
   - The empty Tag-binding cleft exposes a **roughly constant hydrophobic strip (`~450–600 Å²`)** in the `apo` Catcher regardless of Catcher length!
   - As Catcher length shrinks, total solvent-accessible surface area (`SASA`) falls as $N^{2/3}$, so the **fractional hydrophobic groove exposure** spikes sharply — leaving fewer distal charged/polar residues to maintain monomeric solubility:

| Size Regime (Catcher Length / MW) | Architecture | Approx. Total `apo` SASA | Exposed Hydrophobic Groove Fraction | Hydrophobic Backing Thickness | `apo` Solubility & *E. coli* Monomer Risk | RT Catalytic Cage Integrity | Strategic Verdict |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **Tier 1: Workhorse (`80–100 aa`, `9.0–11.0 kDa`)** | Unpatented 6–7 strand CnaB/CnaA core (`ΔN/ΔC`-trimmed, native loops slightly shortened) | `~4,800–5,800 Å²` | **`~9–11%`** *(easily offset by polar/acidic exterior!)* | `~9–11 Å` (full double-sheet backing) | **VERY LOW RISK** (`> 50–100 mg/L` soluble monomer expected) | **HIGH** (native RT cage preserved intact) | **50% of Phase 1 wet-lab budget** — guarantees bench success! |
| **Tier 2: Compact Sweet-Spot (`65–80 aa`, `7.5–9.0 kDa`)** | Loop-pruned 6-strand CnaB / 7-strand CnaA + `SolubleMPNN` hyper-solubilized exterior (`< 20%` id, optional CP) | `~4,000–4,800 Å²` | **`~11–14%`** *(manageable with strong negative design + acidic surface `-6 to -10`!)* | `~8–9 Å` (compact full double-sheet) | **LOW–MODERATE** *(ONLY if strictly gated on `NetSolP`/`CamSol`/`SAP` + `2×` homodimer ban!)* | **MODERATE–HIGH** (protected by frozen first-shell cage + 50 ns MD water gate) | **35% of Phase 1 wet-lab budget** — optimal size/solubility/IP win! |
| **Tier 3: Ultra-Mini Edge (`55–68 aa`, `6.0–7.5 kDa`)** | Aggressively pruned 5-strand $\beta$-sandwich OR `RFD4-Proteina` $\alpha$-helix-backed $\beta$-cradle | `~3,400–4,100 Å²` | **`~13–17%`** *(approaching aggregation / `2×` homodimer cliff!)* | `~6–8 Å` (thin backing; breathing-water risk) | **MODERATE–HIGH** (must pass **every** solubility + `apo` MD + `2×` dimer gate or be dropped!) | **MODERATE** (higher risk of water leakage / `split-DIPS` stall) | **15% exploratory cap (`2–4` pairs max; `0` quota-padding!)** |
| **Red Zone (`< 52–55 aa`, `< 6.0 kDa`)** | Ultra-minimal 3–4 strand motif | `< 3,300 Å²` | **`> 18%`** *(severe inclusion bodies & edge-strand dimerization)* | `< 5 Å` (single-layer backing leaks bulk water) | **DOA** (insoluble / dimeric / unfolded `apo`) | **DOA** (RT catalytic stall) | **DO NOT ATTEMPT** in Phase 1 |

> **Bottom-Line Physics Conclusion:** **`~65–80 aa` (`~7.5–9.0 kDa`) is the true high-confidence biophysical sweet spot** — ~25–35% smaller than SpyCatcher WT (and even smaller than minimal SpyCatcher $\Delta\text{N1}\Delta\text{C1}$ `~84–92 aa`!) while retaining a full double-sheet water-excluding cage and high monomeric *E. coli* solubility. **`55–68 aa` (`6.0–7.5 kDa`)** is the absolute physical edge worth testing strictly as a capped (`<= 15%`) solubility-gated exploratory shot.

---

## 3. Root-Cause Diagnosis of `split-DIPS` (2026) RT Stall & Computational Guardrails

Milles & Baker's *de novo* `split-DIPS` (`DIPtag` + `DIPcatcher`, *bioRxiv* Aug 2026) bound tightly at RT yet required **60–80 °C heating** (or days at RT) to form the covalent bond. Four physical bottlenecks cause RT stall in split-isopeptide designs — and every one maps to a hard computational gate:

| # | Physical Bottleneck | Why It Kills RT Reactivity (25–37 °C) | Hard Computational Gate |
| :--- | :--- | :--- | :--- |
| **1** | **`apo` Insoluble Aggregation / Low Expression** *(Priority #1 Risk!)* | Exposed hydrophobic groove + poorly charged surface drives *E. coli* inclusion bodies or slow precipitation upon storage. | **Tier-1 Solubility & Expression Pre-Gate (BEFORE size pruning!):** **`NetSolP-1.0 >= 0.70`** (usability/solubility), **`CamSol intrinsic > +1.0`** (and structural surface patch score clean), **`Protein-Sol >= 0.55`**, **`SAP <= 1.15× SpyCatcher003`**, **`|pI − 7.4| >= 1.5`** (acidic Catcher pI `4.5–5.5` preferred). |
| **2** | **`apo` Groove Collapse & `2×` Homodimerization** | Flanking loops fold inward to hide the `~500 Å²` empty cleft ($\Delta G_{\text{open}} \sim +4\text{ kcal/mol}$), OR two `apo` Catchers pair across the open $\beta$-edge ($K_{d,\text{dimer}} \sim 100\text{ nM}$), trapping `>90%` in an inactive dimer at 25 °C. | **State A `apo` AF3 + `apo` MD + `2×` Homodimer Ban:** `apo pTM >= 0.80`, `apo pLDDT >= 85`, `apo→holo` core `Cα RMSD <= 1.5 Å`, **`0` collapsed heavy atoms `< 2.5 Å`** from Tag centerline; **`apo 2×` Homodimer (5 seeds): `homodimer_ipSAE < 0.30` AND `homodimer_ipTM < 0.25`** (HARD BAN!). |
| **3** | **Weak Docking / Register Slippage** | High $K_d$ or shifting $\beta$-strand register lets the Tag dissociate before catalysis fires ($k_{-1} \gg k_{\text{chem}}$). | **State B AF3 (5 unseen seeds) + MD:** `chain_pair_iptm >= 0.80`, `ipSAE_min >= 0.75`, `min PAE <= 4.0 Å`; complementary rim charge; **`20–50 ns` MD Tag backbone `RMSD <= 1.5 Å`**. |
| **4** | **Hydrophobic Cage Water Intrusion & NAC Drift *(Primary `split-DIPS` Killer!)*** | **Even `1–2` transient waters** within `4.0 Å` of `Lys Nζ···Asn/Asp Cγ` raise local $\varepsilon_{\text{eff}}$ from `~5` to `~30`, collapsing Lys $\text{p}K_\text{a}$ depression and inflating $\Delta G^\ddagger$ by `+5 to +8 kcal/mol` ($\implies 10^4\text{–}10^6\times$ slower RT $k_{\text{chem}}$). | **State B `50 ns` Unbiased MD (`dt = 2.0 fs`, ZERO HMR, `2/2` seeds, `20–50 ns` plateau):** (a) **NAC Dwell** (`d(Nζ–Cγ) <= 3.8 Å`, `85° <= θ_BD <= 125°`, `d(Cat O–Nζ) <= 3.3 Å`) $\ge$ calibrated DogTag/SpyTag003 floor; (b) **Mean Water Count `< 0.5`** (ideal `< 0.2`) within `4.0 Å` of reaction midpoint; (c) **Ensemble `PROPKA3` `ΔpKa(Lys) <= -1.5`**. |

**Chemistry Preservation Rule:** Most unpatented natural scaffolds (`9IFR`, `3HTL`, `4HSQ`, `3KPT`, `2F68`) use **`Lys–Asn` + catalytic `Glu/Asp`** (broad physiological pH 7.0–7.8 optimum since Asn is neutral!). Keep each parent scaffold's native triad intact; never blindly swap `Asn↔Asp` without re-optimizing the proton-transfer cage.

---

## 4. Pragmatic, Diversified Phase 1 Portfolio Plan (Wet-Lab Success Over Daydreaming)

Instead of betting the wet-lab budget on a single risky architecture, we structure Phase 1 as a **diversified, merit-only portfolio of `16–24` AA-only Catcher–Tag pairs** across **multiple orthogonal non-streptococcal FTO-clean scaffolds** and **three explicit risk/size tiers**:

### 4.1 Three-Tier Diversified Wet-Lab Allocation (`16–24` Total Pairs)

| Tier | Wet-Lab Budget Share (`Pairs`) | Target Catcher Size & FTO Distance | Engineering Strategy & Parent Scaffolds | Hard Entry Gates & Role in Portfolio |
| :--- | :--- | :--- | :--- | :--- |
| **Tier 1: Rock-Solid Workhorses** | **`~50%`** (`8–12` pairs across `4–6` distinct parents) | **`~80–100 aa` (`9.0–11.0 kDa`)**; **`< 25%` id** to all patented Catchers | Unpatented natural CnaB/CnaA splits (`9IFR` CLIPPER, `3HTL` SpaA, `4HSQ` SpaD D2/D3, `3KPT` BcpA, `2F68` CnaB, + top `Isopeptor` hits). Clean **Strand-A linear split** (`13–15 aa` Lys-bearing Tag, native `160–180°` exit) + `2–3` CnaA **$\beta$-hairpin** pairs (`16–19 aa`, universal N/C/loop). Light `ΔN/ΔC` trimming, rim electrostatic steering, `SolubleMPNN` surface polish, 1 distal Cys. | **Near-certain *E. coli* high-yield soluble expression + RT covalent capture.** Anchors Phase 1 wet-lab hit rate (`>= 70–85%` expected success) while already beating SpyCatcher on FTO, opposite-pole exit vector, CHO hygiene, and footprint! |
| **Tier 2: Compact Miniaturized + Sequence-Divergent AI Redesign** | **`~35%`** (`6–8` pairs across `3–4` distinct parents) | **`~65–80 aa` (`7.5–9.0 kDa`)**; **`< 20%` id** to patented Catchers AND **`< 45%` id** to WT parent | Take top Tier 1 backbones; **lock catalytic triad + `<= 4.5 Å` hydrophobic cage (`10–14` res)**; prune non-essential peripheral loops (`RFD4-Proteina` tight turns + optional **Circular Permutation**); redesign exterior via **Hybrid `LigandMPNN` (`<= 8 Å`) + `SolubleMPNN` (hyper-soluble acidic surface)** to maximize solubility at `65–80 aa`! | **Must pass ALL Tier-1 solubility/expression predictors (`NetSolP`, `CamSol`, `Protein-Sol`, `SAP`), `apo` pLDDT/PAE, `2×` homodimer ban, AND `50 ns` MD water gate BEFORE shrinking!** Delivers our flagship **compact `< 9 kDa` + strongest own-IP** winner. |
| **Tier 3: High-Upside Ultra-Mini Exploratory Shots** | **`~15%` cap** (`2–4` pairs max; **`0` quota-padding!**) | **`~55–68 aa` (`6.0–7.5 kDa`)**; **`< 20%` id** | Aggressive loop-pruned 5-strand $\beta$-cradles OR `RFD4-Proteina` $\alpha$-helix-backed mini-cages around the frozen natural triad + first-shell cage, heavily `SolubleMPNN`-solubilized. | **Strictly labeled EXPLORATORY.** Promoted **ONLY** if a candidate passes **every single Tier-1 solubility, `apo` monomer, `2×` homodimer, State C GFP-clash, and `50 ns` MD water-exclusion gate** — if `0` pass, reallocate those 2–4 order slots back to Tier 1/2! |

*Note on Pure De Novo Split-Isopeptide (Track 3 / `split-DIPS`-style from-scratch hallucination):* **Deferred to Phase 2 (`0%` of Phase 1 wet-lab budget)** until our Stage 3 MD gate proves clean separation between `SpyTag003`/`DogTag` (pass) and `split-DIPS` (fail). **Electrophile-armed/UAA Catchers (`FSY`/`PERx`), Thioester TEDs, and Split-Ester Domains (`Cpe0147`, `5U5O`, `8F9L`) are permanently rejected** (fail modular genetic `Catcher–GFP` fusion, IgG specificity, hydrolytic stability, and/or FTO).

### 4.2 Tier 1 Priority Natural Scaffolds (Unpatented, Non-Streptococcal First)
1. **Immediate Priority:** `9IFR` (**CLIPPER / DUF11**, *Acinetobacter silvestris*, Gram-negative, `123 aa` intact — maximal evolutionary & patent distance from streptococcal IP!), `3HTL`/`3HR6` (**SpaA**, *C. diphtheriae*, classic CnaB), `4HSQ`/`4HSS` (**SpaD D2/D3**, *C. diphtheriae* — exclude slow D1), `3KPT`/`3RKP` (**BcpA CNA1–3**, *B. cereus* — yields both CnaB Strand-A & CnaA $\beta$-hairpin), `2F68`/`1D2P` (**Cna**, *S. aureus* — verify `< 25%` id to FbaB first), plus **`Isopeptor` (2025) AFDB/PDB hits** filtered strictly for `<= 125 aa` single domains with `0` Cys and `< 20%` id to patented families.
2. **Secondary:** `3UXF` (*A. oris* FimP C-dom, mutate out native Cys), `3QDH` (*A. oris* FimA), `9LLW` (*E. faecalis* EbpC). *Deprioritize `2WZA` (SspB) & `3OPU` (SpaP) due to Streptococcus genus proximity and $\text{Ca}^{2+}$ binding.*

---

## 5. Quantitative Computational Funnel & Pass/Fail Gates (Phase 1 Ready)

### 5.1 Approved SOTA Tool Stack (`platinum-sci-director` & Global Rules Compliant)

| Pipeline Stage | Approved SOTA Tool | Compute Target | Retired / Forbidden Tools | Rule 6 Dossier Note |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0: Mining & FTO** | `Isopeptor` (2025) Zenodo CSVs + `EMBOSS needle/water` / `Biopython` | `work` (CPU) | — | Write `docs/tool_dossiers/isopeptor.md` before Stage 0 |
| **Stage 1: Split, CP & Miniaturization** | **`RFD4-Proteina v0.0.3`** (CP loop closure / loop pruning / Tier 3 scaffolding) + **Hybrid `LigandMPNN`** (`<= 8 Å` pocket) + **`SolubleMPNN`** (exterior, `--fixed_residues`) | `work` / `cloud` (4× 4090) | **`RFD3`, `BoltzGen`** (retired); unmasked surface `LigandMPNN` (`W11-49`: drives `2×` homodimer!) | Approved global stack (`check_annotated_cif.py` mandatory) |
| **Stage 1.5: Tier-1 Solubility & Expression Gate *(NEW PRIORITY GATE!)*** | **`NetSolP-1.0`** (ESM-based *E. coli* solubility/usability) + **`CamSol`** + **`Protein-Sol`** + **3D `SAP` / surface-patch audit** | `work` / `cloud` (CPU/4090) | Never promote designs by size or AF3 `ipTM` without passing solubility first! | Write brief `docs/tool_dossiers/solubility_suite.md` if installing locally on `work` |
| **Stage 2: 3-State Structural Oracle** | **Official `AlphaFold3 3.0.1`** (`5` unseen seeds, `ipSAE`, covalent product check) | `cloud` (4× 4090) / Colab `G4`/`A100` | **`Boltz-2`, `Protenix`** (`W11-30`: failed `-ctl` at `iptm=0.86`) | Approved global stack (`W11-38`, `W11-41`) |
| **Stage 3: RT Reactivity & `apo` Dynamics** | **GROMACS / OpenMM Explicit-Solvent MD** (`dt = 2.0 fs`, **ZERO HMR**, `50 ns × 2 seeds`) + **`PROPKA3`** | `cloud` (4× 4090) / Colab `G4`/`A100` | `dt = 4.0 fs` HMR; `10 ns` single-seed truncation (`enzyme-engineering` Law 3/4) | Approved global stack |

### 5.2 Mandatory Control-First Calibration Panel (Execute BEFORE Screening Any Novel Candidates!)

Per `enzyme-engineering` Law 1, **zero novel candidates may be ranked** until our exact pipeline runs on and separates **four real published benchmarks**:
1. **`+ctl_fast` (SpyTag003 / SpyCatcher003):** Must PASS solubility, AF3 State A/B, and Stage 3 MD NAC/water-exclusion gates — AND **MUST FAIL State C `Target–SpyTag003 + GFP–SpyCatcher003` ($\theta_{\text{exit}} < 60^\circ$ Pole-S clash!)**, validating our exit-vector steric detector.
2. **`+ctl_loop` (DogTag / DogCatcher):** Must PASS solubility, AF3, and Stage 3 MD (sets minimum viable RT-reactivity floor: $k_2 \sim 10^3\text{ M}^{-1}\text{s}^{-1}$, 98% yield).
3. **`-ctl_stall` (`split-DIPS` / `DIPtag` + `DIPcatcher`, Aug 2026):** Passes AF3 binding, **MUST FAIL Stage 3 MD** (via lower NAC dwell, higher cage water intrusion, or weaker `ΔpKa`). *If Stage 3 fails to separate `split-DIPS` from `DogTag`, STOP and recalibrate before ranking novel designs!*
4. **`-ctl_dead` (Catalytic-null `E77Q`/`D117A` + Scrambled-Tag `-ctl`):** Confirms catalytic-triad failure detection and AF3 negative-control specificity (`scrambled_iptm < 0.35`, `W11-30`).

### 5.3 Exact Stage-by-Stage Funnel & Quantitative Pass/Fail Gates

**3D Exit-Vector Metric ($\theta_{\text{exit}}$):** With $\mathbf{O}_C$ = Catcher $\beta$-sandwich core `Cα` COM, $\hat{v}_{\text{target}} = \text{unit}(\mathbf{r}_{\text{Tag,attach}} - \mathbf{O}_C)$, and $\hat{v}_{\text{cargo}} = \text{unit}(\mathbf{r}_{\text{Catcher,cargo}} - \mathbf{O}_C)$:
$$\theta_{\text{exit}} = \arccos\!\left(\hat{v}_{\text{target}} \cdot \hat{v}_{\text{cargo}}\right), \qquad d_{\text{spacer}} = \|\mathbf{r}_{\text{Catcher,cargo}} - \mathbf{r}_{\text{Tag,attach}}\|$$

| Stage | Compute Target | Operations & Exact Pass/Fail Hard Gates | Target Funnel Yield |
| :--- | :--- | :--- | :--- |
| **Stage 0: Mining, Topology & FTO Filter** | `work` (CPU) | Scan 10 curated PDBs + `Isopeptor` PDB/AFDB tables.<br>• **FTO:** `< 25%` global & local pairwise id vs. ALL patented systems (`Spy001–003`, `FbaB`, `Spy0128`, `Snoop`, `Dog`, `RrgA D2/D4`, `Sdy`, `Silk/8BDW`, `Cpe0147`, `EsterLigase`).<br>• **Chemistry & Size:** Amide isopeptide (`Lys–Asn`/`Lys–Asp`), intact domain `<= 135 aa`, `0` structural disulfides.<br>• **Topology:** Strand-A split (native $\theta_{\text{exit}} \ge 145^\circ$ for `Target–Tag`), CP-amenable CnaB, or 9-strand CnaA $\beta$-hairpin (`<= 20 aa`, N–C `<= 10 Å`). | `~2,000+` hits $\to$ **`15–20` independent `parent_backbone_id`s** |
| **Stage 1: Tiered Split, Miniaturization & SolMPNN Design** | `work` / `cloud` (4090) | Generate **Tier 1 (`80–100 aa`)**, **Tier 2 (`65–80 aa`, `< 20%` patented id & `< 45%` WT id)**, and **Tier 3 (`55–68 aa` exploratory)** via Hybrid `LigandMPNN` (`<= 8 Å`) + **`SolubleMPNN`** (hyper-soluble acidic exterior) + `RFD4-Proteina` loop pruning/CP.<br>• **Sequence Hygiene:** Tag `<= 20 aa`, **`0` `N-X-S/T`, `0` `Met`, `0` `Cys`, `0` `RR/KR`, `0` `NG`**; Catcher `0` core `Cys` (+ 1 distal Cys `rASA >= 0.40`, `>= 15 Å` from cleft, `>= 10 Å` from cargo pole). | `~2,000–3,500` sequences (capped per `parent_backbone_id` against pseudoreplication) |
| **Stage 1.5: Tier-1 Solubility & Expression Hard Gate *(BEFORE Size Ranking!)*** | `work` / `cloud` | **Priority #1 Hard Filter:**<br>• **`NetSolP-1.0` solubility `>= 0.70`** (and usability `>= 0.65`).<br>• **`CamSol` intrinsic `> +1.0`** AND **`Protein-Sol >= 0.55`**.<br>• **Theoretical `pI`:** `|pI − 7.4| >= 1.5` (acidic Catcher `pI 4.4–5.6` preferred; zero aggregation near physiological pH).<br>• **Surface Hydrophobicity:** Zero non-cleft hydrophobic patches (`> 3` contiguous exposed `V/I/L/F/W/Y` outside Tag groove); **any Tier 2/3 shrunk variant that drops below Tier-1 solubility thresholds is immediately KILLED!** | `~2,000–3,500` $\to$ **`~600–900` high-solubility candidates** |
| **Stage 2: Official `AF3` 3-State Structural Triage** | `cloud` (4090) / Colab `G4`/`A100` | **State A (`apo` Monomer + `apo 2×` Homodimer Pre-Gate, `W11-53` — Priority #1 Structural Gate!):**<br>• `apo pTM >= 0.80` (Tier 1/2; `>= 0.78` Tier 3), **`apo pLDDT >= 85`**, **`apo` mean `PAE <= 4.5 Å`**, `apo→holo` core `Cα RMSD <= 1.5 Å`, **`0` groove-collapse atoms `< 2.5 Å`** from Tag centerline, **`SAP <= 1.15× SpyCatcher003`**.<br>• **`apo 2×` Homodimer (5 seeds):** **`homodimer_ipSAE < 0.30` AND `homodimer_ipTM < 0.25`** (NON-NEGOTIABLE HARD BAN!).<br>**State B (`Tag + Catcher` Michaelis + Covalent Product, 5 unseen seeds):**<br>• `chain_pair_iptm >= 0.80`, `ipSAE_min >= 0.75`, `min PAE <= 4.0 Å`; static `d(Nζ–Cγ) <= 4.2 Å`, `d(Cat O–Nζ) <= 3.8 Å`, triad SASA `<= 10 Å²`; scrambled-Tag `-ctl` `iptm < 0.35`; covalent product `RMSD <= 1.0 Å`.<br>**State C (Full Steric-Fusion Proof: `[Fab/Enzyme–GSG–Tag] + [Catcher–GSG–sfGFP]`, 5 unseen seeds):**<br>• **$\theta_{\text{exit}} \ge 145^\circ$** (ideal `155–180°`), **$d_{\text{spacer}} \ge 28\text{ Å}$**, **`0` clashes (`< 2.2 Å`)** between Target & `sfGFP`, **`min_dist(Target, sfGFP) >= 10 Å`** in `5/5` seeds, **`HEAD_POSE_DRIFT <= 1.5 Å`**, `0` CDR/active-site occlusion. | `~600–900` $\to$ `~150` (State A) $\to$ `~60` (State B) $\to$ **`30–40` (State C)** |
| **Stage 3: Explicit-Solvent Unbiased MD Gate** | `cloud` (4090) / Colab `G4`/`A100` | Explicit TIP3P/OPC water, `150 mM NaCl`, `pH 7.4`, `300 K`, **`dt = 2.0 fs` (ZERO HMR)**. `10 ns × 2` kill screen $\to$ **`50 ns × 2` independent seeds** (`20–50 ns` plateau) + **`50 ns` `apo` Catcher MD**:<br>• **PASS/FAIL RT Reactivity:** NAC Dwell (`d(Nζ–Cγ) <= 3.8 Å`, `85° <= θ_BD <= 125°`, `d(Cat O–Nζ) <= 3.3 Å`) $\ge$ calibrated `+ctl_loop` floor (and strictly above `-ctl_stall` `split-DIPS`!) in `2/2` seeds; **Mean Cage Waters `< 0.5`** (ideal `< 0.2`); `PROPKA3` `ΔpKa(Lys) <= -1.5`.<br>• **`apo` Monomer Stability:** `50 ns` `apo` core `RMSD <= 2.0 Å`, zero groove collapse.<br>• **Pre-Order Proof (`enzyme-engineering` Law 6):** Compile visual MD Control Cross-Validation Proof + explicit classical-MD limitations note (fixed charge, no QM bond-making barrier). | `30–40` $\to$ **`16–24` merit-only finalists** (`~50%` T1 / `~35%` T2 / `<= 15%` T3; **`0` filler!**) |
| **Stage 4: Wet-Lab Phase 1 Shortlist & SOP** | Bench (**AA-only** gene orders!) | **Merit-only, AA-only order sheet** (`16–24` Catcher–Tag pairs; cleavable SUMO–His–Catcher, distal single-Cys Catcher, and **`Catcher–GSG–sfGFP`** direct fusion; paired with `Fab–Tag`, `Enzyme–Tag`, and head-to-head `SpyTag003/SpyCatcher003` + `DogTag/DogCatcher` controls).<br>• **Gate 1 — Expression & Monodispersity (Priority #1!):** Soluble *E. coli* titer (`>= 30–50 mg/L` target), single monomeric SEC peak (`>= 95%` monomer, `0` aggregate/dimer), `Tm >= 55 °C` (nanoDSF).<br>• **Gate 2 — RT Covalent PASS/FAIL:** SDS-PAGE boiling-resistant shift at `25 °C / 37 °C, pH 7.4` (`10 µM → 1 µM → 100 nM`; PASS: `>= 80%` yield in `<= 30 min` @ `1 µM`, $k_2 \ge 10^3\text{–}10^4\text{ M}^{-1}\text{s}^{-1}$).<br>• **Gate 3 — Functional Proof:** 1:1 maleimide dye labeling + `0` off-target crosslinking in `10%` FBS / IgG; `>= 95%` retained enzyme $k_{\text{cat}}/K_M$ & Fab $K_D$ with `Catcher–GSG–sfGFP` (head-to-head steric win vs `Target–SpyTag003 + GFP–SpyCatcher003`!); ExpiCHO `IgG–Tag` LC-MS `0%` Tag N-glycosylation. | **`4–8` validated leads** (spanning workhorse + `< 9 kDa` compact winners!) |

### 5.4 Mandatory Neon-Specified Dry-Test Gate for Phase 1 Code (Before Any GPU Launch!)

Before `Coder` launches any Phase 1 compute on `work`/`cloud`/Colab, pipeline scripts MUST pass these exact real-artifact dry tests (zero mocked `**kwargs` or synthetic toy dicts):
1. **3D Exit-Vector & Pole-Clash Validator (`test_exit_vector_real_pdb.py`):** Run on crystal PDB `4MLI` (`SpyTag/SpyCatcher`) and `3HTL` (`SpaA` Strand-A excision) — assert `4MLI` `Target–SpyTag` emits **`θ_exit < 60°` (FAIL — catches Pole-S clash!)**, `4MLI` `SpyTag–Target` emits **`θ_exit > 140°` (PASS)**, and `3HTL` Strand-A `Target–TagA` emits **`θ_exit >= 150°` & `d_spacer >= 28 Å` (PASS)**.
2. **FTO Sequence-Identity Gate (`test_fto_filter_real_seqs.py`):** Run `needle`/`water` alignment gate on `SpyCatcher003`, `SdyCatcher`, `DogCatcher`, `SilkCatcher (8BDW)`, and `9IFR (CLIPPER)` — assert all four patented/encumbered sequences are **HARD-REJECTED (`>= 25%` id)** while `9IFR` **PASSES (`< 25%` id)**.
3. **Solubility & Hygiene Gate (`test_solubility_and_hygiene.py`):** Verify `SpyCatcher003` passes `NetSolP`/`CamSol`/`Protein-Sol` baseline while an artificially hydrophobized `apo` mutant (5 polar→Val surface mutations) is **HARD-REJECTED**; verify `SpyTag003` flags `Met` + `KR` dibasic, `N-X-S/T` catches `linker–tag` junctions, and MPNN FASTA splitting uses `[:/]` (`W11-49`).
4. **MD Control Calibration Smoke Test:** Verify covalent-BFS PBC unwrapping (`max_covalent_bond_A < 2.5 Å`), NAC distance/angle/water extraction, and `dt = 2.0 fs` (no HMR) on `SpyTag003/SpyCatcher003` before launching the full 50 ns calibration panel.

---

## 6. Key Strategic Forks Requiring PI Approval Before Phase 1 Compute Launch

With the **Priority Hierarchy (`Solubility & High-Yield Monomeric Expression > Compact Size`, RT Reactivity = PASS/FAIL)** and **50% / 35% / 15% Diversified Portfolio** locked, only **two** quick decisions remain to launch Phase 1 (`Stage 0` mining + `Stage 2/3` calibration controls on `work`/`cloud`):

1. **Fork 1 — Tag Placement Mix Inside the 16–24 Pair Portfolio:**
   - **Option 1A *(Recommended — Dual-Format)*:** Allocate **`~75%`** to **C-terminal `Target–Tag` (`13–15 aa` linear Strand-A split, native `160–180°` exit)** + **`~25%`** to a **CnaA `16–19 aa` $\beta$-hairpin sub-arm** usable universally at N-terminus, C-terminus, AND internal loops (`165–180°` exit). *(Include CP variants of linear Catchers if N-terminal `Tag–Target` is equally required.)*
   - **Option 1B (Linear Termini Only):** Focus 100% of Phase 1 on `13–15 aa` linear Strand-A / CP Catchers for N- and C-terminal fusions (simplest, highest solubility & hit rate); defer internal-loop hairpins to Phase 2.

2. **Fork 2 — Patent / Own-IP Depth in Tier 2:**
   - **Option 2A *(Recommended — FTO + Patentable Composition of Matter)*:** Enforce Tier 2's strict dual distance gate (**`< 20%` id to all patented systems AND `< 45%` id to WT natural parents**) + miniaturized `65–80 aa` opposite-pole architecture so our Tier 2 winners are **independently patentable** (commercial kit/licensing value), while Tier 1 (`50%`) hedges Day-1 wet-lab expression and RT capture.
   - **Option 2B (Fastest FTO-Only Bench Path):** Relax Tier 2's `< 45%` WT-parent distance rule (allowing `60–85%` identity to unpatented WT parents while keeping `< 20–25%` to all patented systems) to further maximize solubility/hit rate at `65–80 aa`, accepting narrower composition-of-matter IP.
