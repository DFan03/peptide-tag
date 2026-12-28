# Round 1 De Novo Architecture Exploration: Breaking Out of Natural CnaA/CnaB Limits (`peptide_tag`)

**Date:** 2026-12-11  
**Author:** Lead Biophysical Scientist (`Gemini 4 Neon High`)  
**Project Anchor:** [`AGENTS.md`](../AGENTS.md) · [`phase0_neon_deep_read_mechanisms_2026-12-10.md`](phase0_neon_deep_read_mechanisms_2026-12-10.md) · [`phase0_beta_hairpin_adversarial_audit_2026-12-10.md`](phase0_beta_hairpin_adversarial_audit_2026-12-10.md) · [`phase0_tag_catcher_physicochem_lessons_2026-12-10.md`](phase0_tag_catcher_physicochem_lessons_2026-12-10.md)  
**Scope:** First-principles biophysical exploration of **5 genuinely distinct *de novo* tag + mini-catcher architectures** designed to solve the central geometric–thermodynamic paradox of spontaneous covalent labeling while keeping natural split scaffolds strictly as a minor wet-lab safety backup.

---

## 1. Quantitative Diagnosis of the Central Scientific Paradox

Our locked goal is a **100% FTO-clean *de novo* peptide tag (`<= 18–20 aa`) + ultra-compact single universal mini-catcher (`<< 9.5–12.3 kDa` SpyCatcher)** that satisfies the strict priority hierarchy:
1. **Priority #1:** High-yield monomeric solubility (`> 15–50 mg/L` *E. coli*, `> 1–2 mM`, zero aggregation/homodimerization, mammalian/antibody-clean Tag).
2. **Priority #2:** Maximum Catcher miniaturization (`~65–90 aa`, `7.2–9.8 kDa`) with **ONE universal Catcher** supporting clash-free dye/GFP attachment across **N-term, C-term, AND internal protein loops**.
3. **Pass/Fail Gate:** Room-temperature (`20–37 °C`), pH `7.0–7.4`, cofactor/TMAO-free spontaneous covalent capture matching or beating SpyCatcher baseline (`k2 >= 2.2 × 10^3` to `10^4 M^-1 s^-1`, i.e., `>= 80%` SDS/boiling-resistant yield in `30 min` at `1 µM`).

### Why Natural CnaA/CnaB Splits Force a Brutal 3-Way Trade-Off
Empirical evidence from primary literature (`SpyTag003`, `LemonCatcher`, `DogTag`, `CLIPPER`, `split-DIPS`, `dnIPB-1/2/3`) reveals **three coupled physical laws** behind the paradox:

1. **The Geometric Span vs. Hydrophobic Canyon Trade-Off:**
   - **Single extended $\beta$-strand (`SpyTag003`, `12–16 aa`):** Rise `~3.3 Å/aa` produces an N-to-C span of **`33–40 Å`**. Excising one strand carves a modest **`~394 Å²`** apolar cleft (`SpyCatcher ΔN1ΔC2`, **`84 aa`**, `> 110 mg/mL`, $k_2 = 5.5 \times 10^5\text{ M}^{-1}\text{s}^{-1}$). **Failure:** A `35 Å` rigid extended strand cannot span a native `4.5–8.0 Å` internal protein turn without ripping the host fold apart (`HaloTag7SS` **0% soluble expression**) or buckling out of $\beta$-register (`sfGFP` Loop A **`6,000×` rate collapse** to `87 M^-1 s^-1`).
   - **Natural 2-strand $\beta$-hairpin (`DogTag`, `23 aa` + `G5S` flanks = `33 aa` in loops):** Folds back so termini approach one another (`5.9 Å` core; `13–19 Å` with `PIPPK`), rescuing `HaloTag7SS` (`98%` yield) and `sfGFP`/`Gre2p` loops (`850–1,000 M^-1 s^-1`). **Failure:** Excising *two* 7-aa strands from a CnaB/CnaA core carves a **`628–851 Å²` hydrophobic canyon** (`1.6–2.2×` SpyCatcher, depressing evolved `DogCatcher` yield to **`6–8 mg/L`** and WT `R2Catcher` to `4 mg/L` / `0.6 mM` precipitation), pushes the minimal surviving core to **`95–112 aa` (`10.5–12.5 kDa`)** (`dnIPB-1` `88 aa` Catcher = **`0%`**), incurs a double-strand folding entropy penalty, and drops terminal $k_2$ **`~720×`** to `760 M^-1 s^-1` (`57.8%` at 1:1 `1 µM`, 30 min — *failing* our 1:1 gate!).
2. **The Chemical Activation Barrier Law ($\Delta G^\ddagger_{\text{chem}}$ — Why Static AF2 `d < 4.2 Å` Fails at RT):**
   - Spontaneous `Lys–Asn/Asp` amidation requires **simultaneous inverse protonation** inside a strictly anhydrous, low-dielectric (`ε_eff ~ 4–8`) microenvironment:
     - `Lys Nζ` must drop from bulk $\text{p}K_a \approx 10.5 \to \lesssim 7.0$ ($\Delta\text{p}K_a \le -3.5$, a `~4.8 kcal/mol` desolvation cost paid by hydrophobic burial + aromatic ring stacking `<= 5.0 Å`).
     - Catalytic `Glu/Asp` must rise from bulk $\text{p}K_a \approx 4.2 \to \gtrsim 7.0$ ($\Delta\text{p}K_a \ge +2.8$) to act as general acid/base polarizing `Asx Cγ=O` and protonating the leaving $-\text{NH}_2/-\text{OH}$.
     - Even **`1–2` transient water molecules** within `4.0 Å` of `Lys Nζ` clamp the triad in the unreactive salt-bridged `Lys-NH3+ / Glu-COO-` state.
     - Simultaneously, **`54–59%`** of natural IPDs retain a **dedicated polar leaving-group exit pocket `< 5.0 Å` from `Asx Oδ`** (`Isopeptor` 2025) so released $\text{NH}_3 / \text{H}_2\text{O}$ can escape without flooding `Lys Nζ`.
3. **The Thermodynamic Drive & "Tag-Mounted Lid" Laws:**
   - **Goldilocks `apo` Stability:** Fast natural Catchers (`SpyCatcher003`, `LemonCatcher`) sit at **`apo Tm = 51–56 °C`** and jump to **`holo Tm = 98–105 °C`** (**`+45–50 °C`**, $\Delta\Delta G_{\text{IPB}} \approx -18\text{ to }-25\text{ kJ/mol}$). Over-stabilized `apo` *de novo* Catchers (`split-DIPS`: `DIP001` $T_m > 95^\circ\text{C}$, intact Ala-knockouts stay folded) bind tightly on SEC at RT yet **stall chemically until `60 °C`** due to rigidified ground-state trapping / blocked breathing compliance.
   - **Tag-Mounted Lid Law:** Placing exposed `Phe/Trp` caps on the `apo` Catcher rim caused **`76%` (`130/172`) aggregation/homodimerization** in `split-DIPS`, whereas placing `Phe/Trp/Val` on the **Tag** (`K+2` cap, `LemonTag V114/V116`) accelerated catalysis while keeping the `apo` Catcher acidic (`pI 4.4–5.3`) and monomeric!

**Design Thesis:** To break out of CnaA/CnaB, a *de novo* architecture must **decouple (a) the Tag's N-to-C span, (b) the Catcher's exposed `apo` hydrophobic area, and (c) sub-Ångström anhydrous triad pre-organization**. Below we rigorously dissect **5 genuinely distinct *de novo* concepts**.

---

## 2. First-Principles Analysis of 5 Distinct De Novo Architectures

---

### Concept 1 — De Novo Compact $\alpha$-Helical / $3_{10}$-Helical Covalent Tag + Mini $\alpha$-Helical-Bundle Catcher (`ALFA-Tag` Meets Spontaneous Isopeptide)

#### Architectural Blueprint
- **Tag (`13–16 aa`):** Hydrophilic amphipathic $\alpha$-helix (`Pro`-capped like `ALFA-tag`, e.g., `P–[hydrophilic outer face]–[reactive Lys/Asx + buried hydrophobic ridge]–P`), net charge `-1` to `+1`, `GRAVY <= -0.8`, zero $\beta$-amyloid propensity.
  - **End-to-end span:** `1.5 Å/aa × 13–15 aa ≈ 19–22 Å` (**~half** the `38–40 Å` span of an extended $\beta$-strand). Proven by `ALFA-tag` to express cleanly at N-term, C-term, and exposed surface loops.
- **Catcher (`65–85 aa`, `7.2–9.4 kDa`):** Compact 3-helix or 4-helix de novo bundle forming a **concave helical docking cradle** along helices `H1–H2`, with a **backside radial cargo exit** (`150–180°` opposite the cradle) on `H3` for universal N/C/loop clearance.

#### Brutal First-Principles Physical Audit (Can an All-$\alpha$ Bundle Actually Catalyze RT Isopeptide Formation?)
*Precedent check:* Across all **69,718** monomeric single-domain IPDs mined in AFDB (`Costa et al. 2025`), **ZERO** are all-$\alpha$-helical; the sole reported helical IPB (`Remaut, Sleutel & Sogues 2025`) occurs in an intermolecular pilus $\alpha$-helical hairpin assembly. Why did evolution avoid monomeric all-$\alpha$ IPDs? Four severe physical barriers emerge:

1. **Inter-Helical Spacing & Rotamer Entropy Penalty (Severe Barrier #1):**
   - Paired $\beta$-strands sit **`4.7–4.9 Å`** apart (`Cα–Cα` across strands), placing `Lys` and `Asx` in direct short-range contact with **`6–10` rigid inter-strand backbone H-bonds** locking `Cα–Cβ` vectors to **`< 0.3 Å`** (zero axial slip!).
   - Canonical coiled-coil / helical bundles sit **`9.5–11.0 Å`** apart (helix-axis to helix-axis). Bridging `10 Å` forces `Lys` (`~6.4 Å` extended) + `Asx` (`~3.8 Å`) into fully stretched, high-entropy trans rotamers (`χ1–χ4` floppy) AND permits **`0.5–1.5 Å` axial helix sliding** and `5–10°` crossing-angle breathing during thermal motion—broadening the Bürgi–Dunitz near-attack distribution (`NAC` occupancy drops `10–100×`!).
   - *Only physical rescue:* Force an **ultra-tight antiparallel `GxxxG`/`AxxxA`-like helical crossing (`7.2–8.2 Å` axis spacing)** right at the catalytic triad, pinned axially by **buried polar `HBNet` hydrogen-bond networks** flanking BOTH sides of the triad (killing axial slip!).
2. **Water Exclusion in Concave Helical Grooves (Severe Barrier #2):**
   - Knobs-into-holes packing around cylindrical helices naturally creates **interstitial packing defects (`30–60 Å³` cavities)** that readily admit `1–2` bridging water molecules along the helix ridge. A single water molecule within `4.0 Å` of `Lys Nζ` collapses $\Delta\text{p}K_a$ and stalls RT catalysis.
   - *Only physical rescue:* Mount a **bulky `Trp/Phe` aromatic cap + `Val/Ile` plug on the Tag helix** (`i+3` / `i+4` relative to reactive `Lys`) that wedges tightly into the `H1–H2` seam, plus a `$3_{10}$-helix` local tightening (tighter `1.9 Å` radius, `3.0` residues/turn) directly around the triad to eliminate interstitial water voids.
3. **`apo` Folding-Coupled Drive vs. Molten-Globule Aggregation (Severe Barrier #3):**
   - Removing helix 4 from a 4-helix bundle typically yields either (a) a **molten-globule/homodimerizing hydrophobic groove** (just like `split-DIPS`!), or (b) an over-stable 3-helix bundle (`Tm > 85 °C`, common in de novo Baker bundles!) with **`0` folding-coupled thermodynamic drive** (`ΔTm < +10 °C`).
   - *Rescue:* Design a **4-helix cradle (`H1–H4`, `75–85 aa`)** where `H1–H4` forms a stable acidic `apo` scaffold (`Tm ~ 52–60 °C`, `pI 4.5–5.2`, polar `HBNet`-lined shallow groove) that undergoes a **`+30–40 °C` core-locking transition** when the amphipathic Tag helix completes the hydrophobic triad seal.
4. **Tight Internal Loop Limit (Honest Geometric Limit):**
   - Although `19–22 Å` beats `SpyTag003`'s `38 Å`, a `20 Å` rigid rod STILL cannot replace a `4.5 Å` tight $\beta$-turn (`HaloTag7SS`-class) without `~3–4 aa` flexible spacers (`20–24 aa` total insertion), whereas exposed surface loops (`12–18 Å` span) tolerate it cleanly.

- **Verdict on Concept 1:** **Highest scientific novelty & 100% clean FTO, ZERO amyloid risk, ideal compact size (`65–85 aa`), BUT HIGHEST CATALYTIC RISK.** Do **NOT** rely on static AF3/RFdiffusion geometry here—Concept 1 is strictly gated on proving **`< 0.2` waters at `Lys Nζ`, `>= 40%` NAC occupancy, and `ΔpKa(Lys) <= -2.5` in 100 ns explicit-solvent MD + QM/MM** before wet-lab synthesis!

---

### Concept 2 — De Novo "U-Clasp / $\beta$-$\alpha$ U-Hook" Tag (`14–18 aa`) + Shallow-Pocket Catcher (`75–88 aa`)

#### Why Natural $\beta$-Hairpin `DogTag` Failed—And How De Novo Topology Breaks the Coupling
`DogTag` failed on yield (`6–8 mg/L`), size (`105 aa`), and speed (`760 M^-1 s^-1`) ONLY because nature excised **two full 7-aa core $\beta$-strands (`23 aa`)**, carving a `628–851 Å²` canyon. **Nothing in physics requires BOTH arms of a U-shaped Tag to carve deep into the Catcher core!**

We define **two de novo U-Clasp sub-architectures** (`14–18 aa`, N-to-C span **`5.5–8.5 Å`** = true single-point universal geometry across N-term, C-term, AND tight internal loops!):

#### Sub-Concept 2A: Asymmetric Proline/Turn-Locked Mini-U-Clasp (`14–16 aa`)
- **Geometry:** `[5 aa catalytic β-strand]` $\to$ `[2–3 aa rigid Type-I' (Asn/Asp–Gly) or Type-II' (Pro–Gly) β-turn]` $\to$ `[4–5 aa surface-capping return strand]` + `[1–2 aa Pro/polar stem caps]`.
- **Key Innovation (Shallow `~380–440 Å²` Cleft):** ONLY Strand 1 docks deep into a **1-strand open $\beta$-edge cleft** on a compact `75–86 aa` Catcher (`ΔSASA_hyd ~ 380–430 Å²`, matching `SpyCatcher ΔN1ΔC2`!). Strand 2 does **NOT** displace a Catcher core strand—instead, it lies *across the top* of Strand 1 as the **Tag-mounted hydrophobic lid (`Phe/Tyr/Val` cap pointing down onto the catalytic triad)** while exposing a hydrophilic, Pro-capped outer face (`GRAVY <= -0.7`, zero amyloid edge!).
- **Risk:** Even a 4–5 aa return $\beta$-strand can still nucleate edge-to-edge dimerization on a free N/C terminus unless strictly capped with `Pro`/charged Richardson gatekeepers (`2× Tag` AF3 homodimer kill gate mandatory!).

#### Sub-Concept 2B: De Novo "$\beta$-$\alpha$ U-Hook" (`15–18 aa`) + Compact $\alpha/\beta$ Mini-Catcher (`75–88 aa`) — **FLAGSHIP DE NOVO BREAKTHROUGH**
- **Geometry:**
  1. **Arm 1 — Catalytic $\beta$-Strand (`5–6 aa`):** Carries reactive `Lys` (or `Asp`; `Lys`-on-Tag avoids CHO N-glycan sequons!) + `1–2` buried `Ile/Val` zipper plugs. Forms `5–6` rigid inter-strand backbone H-bonds to the Catcher's open $\beta$-edge—**preserving 100% of $\beta$-sheet sub-Ångström catalytic pre-organization!**
  2. **Corner — Tight Pre-Nucleated Turn (`2–3 aa`):** Rigid `Pro/Gly/Asn` corner reverses chain direction by `~160–180°`.
  3. **Arm 2 — Short Amphipathic Return $\alpha$-Helix / $3_{10}$-Helix (`6–8 aa`, 1.5–2 turns):** Runs antiparallel back over the top of Arm 1, placing the Tag's N- and C-termini **`6.0–9.0 Å` apart**!
- **Why Sub-Concept 2B Simultaneously Solves ALL FOUR Failure Modes:**
  1. **True Universal N/C/Internal-Loop Geometry:** `6–9 Å` N–C base span inserts cleanly into tight `4.5–8 Å` internal enzyme/antibody turns (`HaloTag7SS`-class!) with `0–1 aa` `GS` spacer (no `33 aa` `G5S` bloat!) AND presents the **exact same 3D orientation** at N-term, C-term, and loops!
  2. **Spy-Grade Catcher Solubility & Miniaturization (`75–88 aa`, `8.3–9.7 kDa`):** Because the Catcher only exposes ONE single-strand shallow $\beta$-edge groove (`ΔSASA_hyd ~ 380–440 Å²`) + a shallow polar helix-docking dimple (ZERO exposed `Phe/Trp` clusters on `apo` Catcher!), the `apo` Catcher stays compact, acidic (`pI 4.5–5.2`), monomeric (`> 2 mM`), and high-yield!
  3. **Eliminates Free-Terminus $\beta$-Hairpin Amyloid Risk:** Replacing the second naked $\beta$-strand with a short hydrophilic amphipathic $\alpha$-helix (`ALFA`-like outer face: `E/D/Q/K/R`, `GRAVY <= -0.8`) physically destroys continuous $\beta$-edge amyloid stacking!
  4. **Built-In Tag-Mounted Hydrophobic Lid + Dock-and-Lock Affinity Boost:** The inner hydrophobic face of the short return helix (`Phe/Trp/Val/Leu` at `i, i+3/i+4`) **clamps directly down over the `Lys–Asx–Glu` catalytic triad**, sealing out water (`< 0.1` waters!) *only upon docking*, while adding `~250–350 Å²` of extra binding surface that pushes non-covalent $K_d$ into the `10–100 nM` range!

#### Critical Thermodynamic Audit of Concept 2 (Honest Risks!)
1. **Entropic Cost vs. Self-Collapse Trap (`apo` Tag Equilibrium):**
   - A `15–18 aa` U-Hook cuts unfolded chain entropy by **`~25–35%` (`~2–3 kcal/mol`)** vs `23 aa` `DogTag`, and a `Pro/Gly` turn + intra-turn H-bond pre-populates the bent U-conformation (`~15–30%` in water).
   - **CRITICAL TRAP:** If Arm 2 (`Phe/Leu` lid) packs *too tightly* onto Arm 1 (`Val/Ile` plug) in unbound solution, the free Tag **self-collapses into a closed mini-hairpin/$\beta\alpha$-motif** that buries its own docking face—crashing $k_{\text{on}}$!
   - **Design Mitigation:** Keep the unbound Tag **marginally unfolded / open-U** (`apo` Tag single-sequence AF3 `pLDDT < 65`, zero tight self-burial of the reactive `Lys`/`Ile` face) while keeping ONLY the `2–3 aa` corner turn locally pre-biased (`Pro/Gly/Asn` Ramachandran lock).
2. **Short-Helix Folding Cooperative Floor (`6–8 aa`):**
   - A `6–7 aa` helix is barely `1.5–2` turns and requires strong N-cap (`Asp/Asn/Ser/Thr` forming an `i → i+3` backbone NH cap) and C-cap (`Gly/Pro`) motifs plus high intrinsic helix-forming residues (`Ala/Glu/Gln/Leu/Lys`) so it snaps immediately into a crisp helix upon Catcher contact without fraying into a disordered tail that leaks water into the triad.
3. **Catcher Backside Exit:** Wire the `75–88 aa` $\alpha/\beta$ Catcher (`β4–α2` or `β5–α1` fold) so its N/C cargo terminus and unique dye Cys sit strictly on the **opposite convex backside (`140–180°` from the U-Hook base)**!

- **Verdict on Concept 2B (`β-α U-Hook`):** **Strongest candidate to genuinely solve the ENTIRE central paradox (universal N/C/internal-loop + `~80 aa` soluble Catcher + fast RT $\beta$-sheet catalysis + zero amyloid).** Primary risk is tuning the `6–8 aa` return helix cap so it seals the triad dry without self-collapsing the free Tag.

---

### Concept 3 — De Novo "Open Pass-Through Saddle" Catcher (`65–85 aa`) + Short Linear or Bulged-Strand Tag (`11–14 aa`)

#### Architectural Blueprint
- **Why `SpyCatcher003` Clashes at Termini & Loops:** Natural CnaB $\beta$-sandwiches have closed ends (`β1–β2` and `β6–β7` loops wrap past the Tag ends) and terminal exits on the *same* pole as one Tag end (`SpyCatcher-N` sits only `53.6° / 16.9 Å` from `SpyTag-C`).
- **De Novo Topology (`β4–α2` or `β5–α1` Curved Open Saddle, `65–85 aa`, `7.2–9.4 kDa`):**
  - A **curved 4-to-5-strand mixed $\beta$-sheet** forms a **shallow, completely open-ended trough/saddle** where the Tag docks centrally across `~7–9` core residues (`11–14 aa` total Tag length).
  - **Zero Steric End-Walls:** Both ends of the saddle flare open into unobstructed solvent (`> 140°` open cone at both Tag-N and Tag-C!).
  - **Optional $\beta$-Bulge Kink (`13–15 aa` Tag):** Introducing a single engineered **classic $\beta$-bulge** (1 residue on the Catcher edge paired with 2 residues on the Tag) bends the Tag trajectory by **`~45–65°`** over the curved saddle, shortening its N-to-C span from `~38 Å` down to **`~22–26 Å`**—allowing it to sit smoothly on curved convex protein surfaces and exposed loops (`>= 12–15 Å` span) without the `6,000×` buckling penalty of a rigid straight rod!
  - **Strict Backside Radial Cargo Exit:** `1–2` tightly packed amphipathic $\alpha$-helices buttress the convex underside of the $\beta$-sheet (just like `dnIPB-2`'s stabilizing helix, `packstat >= 0.72`), and the Catcher is **circularly wired** so its genetic cargo-fusion terminus (or loop-insertion GFP exit) AND unique dye Cys emerge strictly from the **backside $\alpha$-helix apex (`90°` perpendicular to the Tag axis, `180°` radially opposite the Tag trough!)**.

#### First-Principles Physical Audit (`apo` Solubility, Triad Burial & Folding Drive)
1. **Can an Open Saddle Bury the Triad to `rASA < 0.05` & `0` Water?**
   - *Critical challenge:* Open-ended grooves leak solvent from BOTH open ends along the strand axis!
   - *Physical requirement:* The catalytic `Lys–Asx–Glu` triad MUST sit at the **deepest central nadir** of the curved $\beta$-sheet (residues `5–8` of a `12–14 aa` Tag), shielded laterally by (i) the underlying $\alpha$-helix hydrophobic core, (ii) **two flanking hydrophobic "dams" ON THE TAG** (`I/V` at `i-2` and `K+2` `Phe/Trp` aromatic cap at `i+2`!), and (iii) ONE hinged lateral Catcher lid loop (pinned by a `dnIPB-2`-class `Tyr–Asp–Leu` anchor triad!). That seals the central `6 Å` catalytic vault completely dry (`rASA < 0.05`) while leaving residues `1–3` and `11–14` completely free in open solvent!
2. **`apo` Open-Sheet Edge Aggregation Risk:**
   - Exposing an open 4-strand $\beta$-sheet risks edge-to-edge homodimerization.
   - *Mitigation:* Protect the non-docking $\beta$-edge with an inward-twisted β-bulge + charged/Proline negative-design caps; keep the docking edge strictly free of exposed `Phe/Trp` clusters (`SAP_rim < 1.0`) and supercharged acidic (`pI 4.5–5.2`); gate with **`apo 2×` homodimer AF3 (`ipTM < 0.25, ipSAE < 0.30`)**.
3. **Folding-Coupled Drive (`apo` $T_m$ Window):**
   - Unlike an 8-strand closed `split-DIPS` barrel (`Tm > 95 °C`), a compact `68–82 aa` `β4–α1/α2` saddle sits naturally in the **`apo Tm = 50–62 °C`** Goldilocks window (stable enough to be monomeric via the backing $\alpha$-helix, flexible enough to gain **`+30–40 °C`** upon Tag locking!).
4. **Honest Geometric Boundary:**
   - **100% universal for N-term, C-term, and exposed surface loops (`>= 12–15 Å` span)** with an ultra-short `11–14 aa` Tag and the **smallest possible Catcher (`65–80 aa`, `7.2–8.8 kDa`)**!
   - **Limitation:** Inside a truly recessed `4.5 Å` $\alpha$-helical or tight $\beta$-turn (`HaloTag7SS` `D139–E140`), a `22–26 Å` bulged strand STILL requires `2–3 aa` flanking linkers and remains geometrically inferior to Concept 2B's `6–9 Å` U-Hook.

- **Verdict on Concept 3:** **Top candidate for Ultra-Miniaturization (`65–80 aa`, `< 8.8 kDa`) + Zero-Clash N/C/Surface-Loop Universality + Highest *E. coli* Solubility.**

---

### Concept 4 — Thermodynamically Tuned `split-DIPS 2.0` (De Novo Redesign Fixing Milles & Baker 2026's Two Exact Defects)

#### Architectural Blueprint & De-Risking Rationale
Milles & Baker (*bioRxiv* 2026) ALREADY proved that *de novo* split isopeptide proteins (`RFdiffusion` / `ProteinMPNN` + AF2, orthogonal to `SpyTag003`, `58 mg/L` median intact yield) work experimentally—and our full-text forensic audit pinpointed the **exact two defects** that broke `split-DIPS`:
- **Defect 1 (`76%` Catcher aggregation/oligomerization):** Exposed `Phe/Trp` active-site caps placed on the `apo` Catcher rim + weakly charged surface (`DIP001 pI 5.37, Q7.4 = -1.22`).
- **Defect 2 (RT Stall — binds tightly on SEC at RT, reacts only at `60 °C` or `1 month` at `4 °C`):** Over-stabilized `100–140 aa` `apo` scaffold (`DIP001` $T_m > 95^\circ\text{C}$; intact Ala-knockouts stay folded!) destroyed the `+40–50 °C` folding-coupled thermodynamic drive, rigidified active-site breathing, and/or lacked a leaving-group `Oδ` exit pocket and `R32V`-style water seal at `25 °C`.

#### The 4 Exact `split-DIPS 2.0` Upgrades (100% FTO-Clean — Fresh *De Novo* Backbones `< 20%` Seq ID to All UW/Oxford Designs!)
1. **Deliberate Goldilocks `apo` Stability Engineering (`Tm_apo ~ 50–62 °C` $\to$ `Tm_holo ~ 95 °C`):**
   - Shrink the *de novo* split $\beta$-sandwich / helix-buttressed CnaB-like scaffold from `100–140 aa` down to **`72–86 aa`** (`Δβ0`-style open 1-sided docking edge), and explicitly avoid hyper-thermophilic over-packed `apo` cores (require `apo` MD mild dynamic breathing + large negative `apo -> holo` stabilization $\Delta\Delta G_{\text{bind+lock}}$!).
2. **Tag-Mounted `K+2` Aromatic Cap (`Phe/Trp`) + Strict `Lys → Glu → Asx` Register:**
   - Obey Milles & Baker's empirical Fig. S9 law (**strict N→C `Lys → Glu → Asx` parallel $\beta$-strand directionality**—swapping `Lys`/`Asx` gave `0%` IPB!).
   - Put reactive **`Lys` + `K+2` `Phe/Trp` aromatic cap + `I/V` hydrophobic plug ON THE `12–15 aa` TAG** (`sDIP02/03`-polarity, keeping reactive `Asn` safely on the *E. coli* Catcher with **zero CHO N-glycan sequon risk**!), while stripping ALL exposed `Phe/Trp` off the `apo` Catcher docking rim (`SAP_rim < 1.0`)!
   - Add an adjacent hydrophobic **`R32V`-class shielding residue** on the Tag/Catcher interface (`LemonCatcher` law) to clamp `Lys Nζ` water count to `< 0.1` at `300 K`!
3. **Acidic Catcher Supercharging (`pI 4.4–5.2`, `Q7.4 = -5` to `-10`) + Near-Neutral Tag (`-1` to `+1.5`, `0` dibasics):**
   - Directly eliminates `DIPcatcher`'s `76%` aggregation/homodimer failure and `R2Catcher`'s `0.6 mM` precipitation.
4. **Conserved Leaving-Group Exit Pocket (`< 5.0 Å` from `Asx Oδ`) + Backside Universal Cargo Exit (`140–180°`):**
   - Explicitly sculpt a small polar leaving-group (`NH3/H2O`) exit pocket beside `Asx Oδ` (seen in `54–59%` of natural IPDs!) so the tetrahedral intermediate does NOT require `60 °C` thermal fluctuations to expel `NH3`, and wire the de novo loops so Catcher-N/C + backside Cys clear both N- and C-terminal targets with ONE Catcher.

#### Honest Physical Assessment
- **Strengths:** Highest near-term *de novo* wet-lab probability of RT catalysis (`split-DIPS` already proved the catalytic geometry works; we are fixing its two diagnosed failure modes using our control-calibrated MD/pKa filters!).
- **Weakness:** Linear `12–15 aa` strand Tag (`~30–35 Å` span) solves **N-term and C-term** cleanly (`72–86 aa` mini-catcher), **NOT** tight `4.5 Å` internal loops (for internal loops, pair with Concept 2B!).

---

### Concept 5 — Beyond Classical Isopeptide: Alternative Canonical 20-AA Chemistries & Two-Stage "Dock-and-Lock" Decoupling

Can we beat spontaneous `Lys–Asn/Asp` isopeptide by changing either (a) the covalent chemistry or (b) the kinetic coupling mechanism? We test every 100%-canonical-20-AA candidate against our DOA gates:

| Mechanism | Bond & Chemistry | Fatal Physical / Practical Limit vs. Our DOA Gates | Verdict |
| :--- | :--- | :--- | :--- |
| **5A. De Novo $\text{Ca}^{2+}$-Free Thr–Gln Ester** | Ester (`Cpe0147`-like, His–Asp/Glu triad) | Esters are **`100–1,000×` more hydrolytically labile** than amides at pH `7.4–9.0` and under boiling SDS-PAGE (`Thr→Ser` self-hydrolyzes; `Cpe0147` requires 2 structural $\text{Ca}^{2+}$ ions and breaks in EDTA). | **DOA / REJECT** |
| **5B. Disulfide / Lys–Cys NOS / Thioester** | `S–S`, `N–O–S`, `C(=O)–S` | Cleaved by reducing buffers (`DTT`/`TCEP`, mandatory for 1:1 Cys-dye labeling!), requires $\text{H}_2\text{O}_2$ oxidant (`NOS`), or hydrolyzes/trans-thioesterifies in physiological buffer + Tris/amines. | **DOA / REJECT** |
| **5C. Split Inteins (`gp41-1`, `Ssp GyrB`)** | Native peptide bond via `Cys/Ser` N→S acyl shift | **Wrong topology for Tag+Catcher:** excises the intein (cannot leave a `Catcher–GFP` attached without trans-splicing a *synthetic* dye-peptide!), requires strictly N/C termini (**impossible in internal loops** without cleaving the host protein!), and uses redox-sensitive catalytic Cys. | **OUT OF SCOPE / REJECT** |
| **5D. Non-Ig Fold `Lys–Asn/Asp` Isopeptide** | Identical amide bond inside $\alpha/\beta$ folds (ferredoxin, SH3/OB-fold, cystatin, $\beta$-grasp) | **NO fundamental barrier** so long as 2 paired $\beta$-strands lock `Lys → Asx` register inside an anhydrous pocket backed by an $\alpha$-helix/sheet + lid anchor! (Directly validates **Concepts 2B & 3**!) | **VALIDATED ENABLER** |
| **5E. Two-Stage "Dock-and-Lock" (`Kd < 10 nM` Anchor + Catalytic Snap-Tail)** | Decoupled `15–18 aa` Tag: high-affinity non-covalent anchor (`8–10 aa`) + covalent `Lys–Asx` snap-strand (`5–6 aa`) | **Kinetic math breakthrough (see below!)**, **BUT** (i) if built as 2 separate modules, Catcher bloats to `> 130 aa`; (ii) **does NOT lower $\Delta G^\ddagger_{\text{chem}}$** if the catalytic sub-pocket is wet (`split-DIPS` already had tight $K_d$ and still stalled!). | **INTEGRATE INTO CONCEPT 2B!** |

#### Why Two-Stage "Dock-and-Lock" (5E) Is a Quantitative Force Multiplier When Fused Into Concept 2B
For two-step irreversible capture $T + C \underset{k_{-1}}{\overset{k_1}{\rightleftharpoons}} [T \cdot C] \xrightarrow{k_{\text{chem}}} T\text{–}C_{\text{cov}}$:
- At dilute antibody labeling concentrations (`[T] = [C] = 100 nM–1 µM`), when $k_{-1} \gg k_{\text{chem}}$, the apparent second-order rate is $k_2^{\text{eff}} = \frac{k_{\text{chem}}}{K_d}$.
- If a standard split pair has weak pre-covalent affinity ($K_d \approx 50\text{ µM}$, typical of un-evolved short $\beta$-strands), achieving $k_2^{\text{eff}} = 10^4\text{ M}^{-1}\text{s}^{-1}$ demands an extraordinarily optimized $k_{\text{chem}} = 0.5\text{ s}^{-1}$ (nearly `SpyCatcher003`-grade perfection on the first try!).
- By contrast, if a **Dock-and-Lock `β-α U-Hook` (Concept 2B + 5E)** uses its short amphipathic return helix + $\beta$-strand together to achieve **$K_d = 50\text{ nM}$** (`1,000×` tighter non-covalent residence time, $t_{1/2,\text{off}} \approx 15\text{ s}$ at $k_1 = 10^6\text{ M}^{-1}\text{s}^{-1}$), then even a **modest first-generation $k_{\text{chem}} = 5 \times 10^{-3}\text{ s}^{-1}$** ($t_{1/2,\text{chem}} \approx 2.3\text{ min}$) delivers **`k2_eff = 1.0 × 10^5 M^-1 s^-1`** — reaching **`> 90%` covalent conversion in `10 min` at `100 nM`**!
- **Crucial Red-Team Caveat:** This math ONLY works if $k_{\text{chem}} \ge 10^{-3}\text{ s}^{-1}$ at `25 °C` (`split-DIPS` had tight $K_d$ yet $k_{\text{chem}} \approx 10^{-6}\text{ s}^{-1}$, taking `17 days`!). Therefore, **Dock-and-Lock amplifies a working RT catalytic pocket (`k_chem ~ 10^-3 to 10^-2 s^-1`) by `100–1,000×`—it NEVER substitutes for anhydrous triad catalysis!**

---

## 3. Side-by-Side Biophysical Comparison & Weekend Prioritization Matrix

| Criterion (Weighted by PI Hierarchy) | **Concept 1:** All-$\alpha$ Helical Tag + Bundle Catcher | **Concept 2B:** `β-α U-Hook` Tag + Shallow $\alpha/\beta$ Catcher *(+5E Dock-and-Lock)* | **Concept 3:** Open Pass-Through Saddle Catcher + Short/Bulged Strand | **Concept 4:** Thermodynamically Tuned `split-DIPS 2.0` | **Concept 5A–C:** Non-Isopeptide Chemistries *(Ester / NOS / Intein)* |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **Tag Length & N–C Span** | `13–16 aa` (`19–22 Å`) | **`15–18 aa` (`6–9 Å`!)** | **`11–14 aa`** (`22–28 Å` bulged) | `12–15 aa` (`30–35 Å`) | `21–37 aa` (fails cap / loops) |
| **Catcher Size (`aa` / `kDa`)** | **`65–85 aa` (`7.2–9.4 kDa`)** | **`75–88 aa` (`8.3–9.7 kDa`)** | **`65–80 aa` (`7.2–8.8 kDa`)** | **`72–86 aa` (`8.0–9.5 kDa`)** | `100–131 aa` (bulky) |
| **Priority #1: `apo` Solubility & Expression Risk** | Moderate–High (helical groove dimerization; fixable via `HBNet` + acidic surface) | **Low–Moderate (`ΔSASA_hyd ~ 380–440 Å²`, 1-strand groove, acidic `pI 4.5–5.2`, zero amyloid)** | **Low (`ΔSASA_hyd ~ 380–420 Å²`, helix-backed, Pro/bulge edge cap)** | **Low–Moderate** (once Catcher `Phe/Trp` moved to Tag + `pI 4.4–5.2`) | Fails stability / hydrolysis |
| **Universal N / C / Internal Loop Clash Resolution** | N: PASS · C: PASS · Exposed loops: PASS · Tight `4.5 Å` turns: MARGINAL | **N: PASS · C: PASS · Exposed loops: PASS · Tight `4.5 Å` turns: PASS!** | N: PASS · C: PASS · Exposed loops: PASS · Tight `4.5 Å` turns: FAIL | N: PASS · C: PASS · Tight loops: FAIL | Fails loops / buffers |
| **RT Catalysis Feasibility ($\Delta G^\ddagger_{\text{chem}}$)** | **LOW–UNCERTAIN** (`9–11 Å` helix spacing, axial slip, water leaks; requires `GxxxG` `~7.8 Å` + `HBNet`) | **HIGH** ($\beta$-strand sub-Å pre-organization + helix lid water seal + nM Dock-and-Lock!) | **HIGH** ($\beta$-sheet central nadir + Tag hydrophobic dams + lid loop) | **HIGHEST DE NOVO** (proven chemistry; fixing `apo` $T_m$ + exit channel + `R32V` seal) | **DOA** (hydrolysis / redox / excision) |
| **Patent FTO Status** | **100% Clean** | **100% Clean** | **100% Clean** | **100% Clean** *(fresh `<20%` id backbones)* | Patented / DOA |
| **Recommended Phase 1 De Novo Role** | **Exploratory Moonshot (`10%`, strictly MD/QM-gated)** | **CO-FLAGSHIP #1 (`35–40%` — solves entire paradox!)** | **CO-FLAGSHIP #2 (`25–30%` — ultra-mini `65–80 aa` N/C/loop saddle)** | **DE NOVO ANCHOR (`20–25%` — highest RT-catalysis confidence)** | **REJECTED** *(retain 5E kinetic principle inside 2B!)* |

---

## 4. Key Open Biophysical Hypotheses to Test This Weekend (Before Generating a Single De Novo Sequence)

Before launching *de novo* backbone generation (`RFdiffusion` / `BindCraft` / `BoltzDesign` / `ProteinMPNN`), our weekend Control Calibration Experiment ([`r1_control_validation_matrix_2026-12-11.md`](r1_control_validation_matrix_2026-12-11.md)) MUST directly answer **three make-or-break questions**:
1. **Can our simulation stack reliably separate `split-DIPS` RT-stall from fast RT Catchers (`Spy003`/`Spy001`/`Lemon`/`Dog`)?** If not, we cannot rank *de novo* Concepts 1–4 for RT reactivity without adding `DFTB3`/`xTB` QM/MM or constant-pH MD!
2. **Which exact `apo` metrics catch `R2Catcher` precipitation, `split-DIPS` `76%` aggregation, `Proschel 3kptN` insolubility, and `dnIPB-3` high-pLDDT random-coil collapse?**
3. **Does our State C fusion/loop AF3 + strain protocol cleanly separate `HaloTag7SS–SpyTag003` (FAIL) from `HaloTag7SS–DogTag` (PASS)?** That exact test becomes the automated universal-geometry acceptance gate for Concepts 1, 2B, and 3!
