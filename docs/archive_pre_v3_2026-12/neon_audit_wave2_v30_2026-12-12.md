# Neon High Pre-Flight Code & Coordinate Audit — Wave-2 Architecture v3.0

**Date:** 2026-12-12
**Auditor:** Scientist (`gemini-4-neon-high`, zero GPU touch)
**Audited Files:**
- [`build_wave2_intact_specs.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave2_v30/build_wave2_intact_specs.py) + all 7 generated motif PDB/CIFs & YAMLs under `<DATA_ROOT>/peptide_tag/data/wave2_v30_specs/`
- [`multistate_mpnn_v30.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave2_v30/multistate_mpnn_v30.py) (verified against `LigandMPNN/score.py` & `model_utils.py`)
- [`score_wave2_v30.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave2_v30/score_wave2_v30.py) (verified against [`round4c_calibrations.json`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/round4c_calibrations.json))

## VERDICT: **HOLD — DO NOT LAUNCH GPU UNTIL ALL P0 BUGS BELOW ARE FIXED & DRY-TESTED**

Direct coordinate inspection of the 7 generated motifs on `work` and line-by-line source audits uncovered **8 P0 launch-blocking bugs** (5 geometric/coordinate bugs in `build_wave2_intact_specs.py`, 1 poly-ALA partition bug in `multistate_mpnn_v30.py`, and 2 scoring bugs in `score_wave2_v30.py`) plus **4 P1 hygiene/calibration fixes**.

---

## 1. Motif Coordinates & Spec Builder (`build_wave2_intact_specs.py`)

### Verified Passing Items
- **Chirality:** 100% L-amino acid across all 7 motifs (`det(N-CA, C-CA, CB-CA) = +2.48 to +2.49`, `0` D-residues).
- **Peptide bonds within continuous segments (`Tag`, `S_adj`, `H_back`, `H1`, `H2`):** `0` violations (`C-N` in `1.25–1.42 Å`).
- **Catalytic triad & NH3 dummies:** Exact `d(NZ, CG) = 2.85 Å`, `BD = 107.0°`, `d(OE, NZ) = 2.82 Å`; all 3 chemistries (`75.9% MC_4H_std`, `19.0% MC_4H_inv`, `5.1% MC_5H`) have `W/X/Y` as `NH3` atom `N` and `CAVER exit_r_min = 1.35–3.19 Å` (`>= 1.25 Å`).
- **Tag exit cones (`45° / 25 Å`):** `0` Catcher atoms in Tag N1/CL cones across all 7 motifs; `H_back` on Track 1 sits cleanly on backside (`dot = +1.000`, `16.9 Å` from Tag COM).
- **Portfolio allocation & BoltzGen insertion schema:** `158` RFD4 + `158` BoltzGen backbones (`75.9% std / 19.0% inv / 5.1% MC_5H`); `design_insertions` 1-based pre-insertion indexing and `file:` default `design_mask = False` verified against `boltzgen/data/parse/schema.py:2150–2315`.

### P0 Launch-Blocking Bugs

1. **[P0-1] Collinear Unphysical `A3(GLY)` Oxyanion Backbone Across ALL 7 Motifs + `1.845 Å` Clash with Tag:**
   - **Lines:** `build_wave2_intact_specs.py:463–468` (Track 2) & `535–542` (Track 1).
   - **Measured on disk:** `N, CA, C, O` are placed collinearly along `oxy_dir = core["u_od1"]`:
     - All 4 Track-1 motifs: `CA-C = 1.089 Å`, `C-O = 0.851 Å`, `∠N-CA-C = 180.0°`, AND `A3:GLY.N` clashes with `B7:ALA.CB` (`A28:ALA.CB`) at **`1.845 Å`** (`t1_intact_std`, `t1_uhairpin_std`).
     - All 3 Track-2 motifs: `N-CA = 1.301 Å`, `CA-C = 1.050 Å`, `C-O = 0.700 Å`, `∠N-CA-C = 179.9°`.
   - **Fix:** Construct `oxy_gly` with `_build_canonical_backbone()` (`N-CA=1.458`, `CA-C=1.525`, `C-O=1.231`, `∠N-CA-C=111.2°`), placing `N` at `core["od1"] + 2.90 * oxy_dir` and sweeping azimuth around `oxy_dir` so `min_dist >= 2.6 Å` to all non-bonded atoms.

2. **[P0-2] Physically Impossible `23.59 Å` Split-Junction Bridge (`E6:3`) on `t1_intact_std` & `t1_intact_inv`:**
   - **Lines:** `build_wave2_intact_specs.py:660, 681` (RFD4) & `774–792` (BoltzGen).
   - **Measured on disk:** `contig` links `A10-21 (H_back) -> E6:3 -> A22-35 (Tag)`. Actual measured gap:
     - `d(A21.C [H_back C] -> A22.N [Tag N]) = 23.59 Å` (`t1_intact_std`) and **`23.44 Å`** (`t1_intact_inv`).
     - A 3-aa insertion (`E6:3`, max extended span `~10.5 Å`) **cannot bridge `23.6 Å`**. Even `d(A9.C [S_adj C] -> A22.N) = 19.38 Å`, whereas **`d(A35.C [Tag C] -> A4.N [S_adj N]) = 4.63 Å`** (`std`) / **`4.59 Å`** (`inv`).
   - **Fix:** Reorder `intact_split` topology so the `3-aa` split junction bridges **`S_adj` directly to `Tag` across `4.5–7.5 Å`**:
     - Option A (cleanest, matches current antiparallel `S_adj` paired to `B9..B14`): place `Tag` at the **N-terminus** (`Tag -> E_cut:3 -> S_adj -> E_mid -> ... -> H_back`) where `d(Tag.C -> S_adj.N) = 4.6 Å`, and update `split_intact_to_complex()` to slice `B = a_res[:t_len]` and `A = a_res[t_len + n_turn:]`.
     - Option B: pair `S_adj` antiparallel to `Tag B1..B6` and order `... H_back, E5, S_adj, E6:3, Tag` so `d(S_adj.C -> Tag.N) <= 7.0 Å`.
     - Add hard assertion `d(bridge_C, bridge_N) <= 8.5 Å` in `build_wave2_motif()`, AND in `split_intact_to_complex()` verify post-split `triad_catcher_res` & `cat_tag_res` identities match `expected_catcher_aa` / `expected_tag_aa`.

3. **[P0-3] Catastrophic Clashes (`37–68` Heavy-Atom Clashes Down to `0.90 Å`) + Wrong Orientation (`h·n_away = ±0.416`) on ALL 3 Track-2 Motifs:**
   - **Lines:** `build_wave2_intact_specs.py:459–462`.
   - **Measured on disk:** `h1`/`h2` are placed with zero collision checks against `A1, A2, A3, Tag, W/X/Y`:
     - `t2_helix_std`: **37 clashes `< 2.4 Å`**, worst **`0.948 Å`** (`A1:LYS.CG`–`A9:ALA.CB`); `h1·n_away = +0.416`, `h2·n_away = -0.416`.
     - `t2_helix_inv` & `t2_mc5h_ctrl`: **68 clashes `< 2.4 Å`**, worst **`0.902 Å`** (`A1:ASP/ASN.N`–`A12:ALA.CA`, `A1.CA`–`A12.CA = 1.17 Å`).
   - **Fix:** Sweep `(offset_away, offset_lat, axial_shift, axis_tilt)` for `h1`/`h2` enforcing `min_dist >= 2.8 Å` against all atoms in `{A1, A2, A3, Tag, W, X, Y}` (zero clashes `< 2.6 Å`), `0` Tag exit-cone hits, `exit_r_min >= 1.25 Å`, and `h_radial·n_away >= +0.70` (or explicit radial backing helix behind the groove).

4. **[P0-4] Misaligned `S_adj <-> Tag` β-Sheet (`0` Ideal `2.7–3.1 Å` H-Bonds + `2.32–2.39 Å` Clashes) AND Intra-Tag U-Hairpin Clash (`1.922 Å`) on ALL 4 Track-1 Motifs:**
   - **Lines:** `build_wave2_intact_specs.py:174–178, 226–227, 518–525`.
   - **Measured on disk:**
     - Intra-Tag clash in `_build_surface_uhairpin_tag()`: `B4:ALA.O - B10:ALA.CB = 1.922 Å` in all 4 Track-1 motifs.
     - `_build_antiparallel_beta_partner()` minimizes `|d - 2.90|` over **all 6 residues** simultaneously (physically impossible in an antiparallel β-sheet where alternate residues face outward at `~4.8 Å`). Result: `0` H-bonds `< 3.15 Å` (only 4–5 bifurcated `3.18–3.25 Å` contacts, inflated to `12` by loose `cutoff = 3.65 Å` at line 520), plus backbone clashes `A9.O–B9.CA = 2.326 Å` and `A6.CA–B12.O = 2.392 Å`.
   - **Fix:**
     - Tune `_build_surface_uhairpin_tag()` turn dihedrals (canonical type I' `(+60,+30),(+90,0)` or type II' `(+60,-120),(-80,0)` with `GLY` at turn positions `B7, B8`) and assert `0` intra-Tag clashes `< 2.6 Å`.
     - Optimize `_build_antiparallel_beta_partner()` exclusively over the 3 paired H-bonding rungs `(0,5),(2,3),(4,1)` (or `(1,4),(3,2),(5,0)`), requiring **`6` true 1-to-1 backbone H-bonds in `2.75–3.15 Å`** (at `cutoff = 3.25 Å`) and `min_non_hb_dist >= 2.6 Å` (`0` clashes `< 2.4 Å`).

5. **[P0-5] Missing Universal Geometry Gate in `build_wave2_motif()`:**
   - **Fix:** Call a strict post-build geometry validator on every generated motif PDB/CIF asserting: `0` backbone bond/angle/chirality violations, `0` non-bonded heavy-atom clashes `< 2.4 Å`, `>= 6` true `S_adj <-> Tag` H-bonds `<= 3.25 Å` on Track 1, `d_bridge <= 8.5 Å` on `intact_split`, `0` Tag exit-cone hits, and `exit_r_min >= 1.25 Å`. Also run `boltzgen check` on all 7 representative BoltzGen YAMLs on `work` prior to GPU launch.

---

## 2. Multi-State `0.70 holo + 0.30 apo` MPNN (`multistate_mpnn_v30.py`)

### Verified Passing Items
- **`0.30 * logP_apo` bias SIGN IS CORRECT:** Verified directly in `<DATA_ROOT>/pd/tools/LigandMPNN/score.py:294–306` and `model_utils.py:445–447`. `score.py` saves `log_probs = log_softmax(logits)` (less negative = more favorable in apo); centering `row - mean(row)` makes apo-soluble polar/charged residues **positive** and hydrophobic residues **negative**; `run.py`/`model_utils.py` computes `softmax((total_logits + bias_t) / T)`. Thus `+(0.30/0.70) * centered_logP_apo` correctly REWARDS apo-soluble polar/charged residues and PENALIZES apo-disfavored residues.
- **`single_aa_score` `use_sequence` quirk verified:** In `model_utils.py:502–518`, default `--use_sequence 1` sets `order_mask[idx] = 0` (decoded first -> zero sequence context from poly-ALA backbone), so `score.py --single_aa_score 1` gives clean backbone-only apo marginals.
- **0-Cys, 0-Lys on `MC_4H_std` Tag, PTM bans (`B7` `GSNP`, `B4/B6` `HDKG`), and Stage-1->Stage-2 Zone 1/2 preservation (`zone12_idxs` check + `CVILMFW` rim check):** Properly wired.

### P0 & P1 Bugs

6. **[P0-6] Raw Poly-ALA Diffusion Backbone Distortion in `partition_residues_wave2()` (`multistate_mpnn_v30.py:191–227`):**
   - **Bug:** `partition_residues_wave2()` runs Shrake-Rupley `rASA_apo = SASA / MAX_ASA["A"]` and `min_d_tag < 5.0 Å` on the **unpacked poly-ALA backbone from RFD4**. Because `ALA` lacks `CG+` atoms (and all neighbor cavities are empty):
     1. True cleft-floor `ALA` residues have inflated `rASA_apo >= 0.40` and get dumped into **Zone 2 (`CVILMFW` banned!)**, destroying the hydrophobic pocket floor.
     2. True cleft-rim `ALA` residues (`CB-to-Tag = 5.0–6.8 Å`) fail `min_d_tag < 5.0` and get dumped into **Zone 3** (skipping `0.70/0.30` cleft-rim blending and Stage-1 holo co-design!).
   - **Fix:** For cleft proximity on poly-ALA/backbone inputs, use `min_d_cb_tag <= 6.8 Å` (or `min_heavy_d <= 5.5 Å`). For Zone 1 vs Zone 2 burial on backbone-only inputs, gate burial using **Cβ neighbor count (`n_CA_10A <= 13` = exposed rim vs `>= 14` = floor/core) or half-sphere exposure (`HSE-up`)** rather than raw `ALA` `rASA_apo >= 0.40`.

7. **[P1-1] Missing `G` in Zone-2 Bias Dict & Centering Over Omitted Residues (`multistate_mpnn_v30.py:123, 330, 334`):**
   - `omit_s1[rid] = "CVILMFW"` allows `G`, but line `334` only assigns bias to `"EDKRNQTSYHAP"`, leaving `G` at `0.0` while centering over all 20 AAs (including strongly negative `VILMFWC`).
   - **Fix:** Either ban `G` on β-rims (`"CVILMFWG"`) or include `G` in line `334`, and center `apo_logp` strictly over the allowed AA subset.

8. **[P1-2] Missing Programmatic Assertions in Stage-1 / Stage-2 Audit Loops (`multistate_mpnn_v30.py:434–444, 491–498`):**
   - Stage 1 checks Catcher triad (`expected_catcher_aa`) but **never verifies Tag catalytic residue (`cat_tag_res`)** (`B6=D` or `B5=K`).
   - Stage 2 checks `zone12_idxs` (which excludes `triad_catcher_res` skipped at line 202!) and never re-verifies Catcher triad or Tag sequence in `packed_s2`.
   - Neither stage enforces `>= 2` β-edge polar/charged gatekeepers (`EDKRQN`) on beta tracks or Tag amphipathicity (`GRAVY in [-0.50, +0.25]`, `>= 2` charged, `<= 3` contiguous hydrophobics).
   - **Fix:** Add explicit assertions for Catcher triad + Tag catalytic residue in BOTH stages, verify Chain B sequence inside `packed_s2`, and filter on `>= 2` β-edge gatekeepers + Tag hygiene before writing `final_designs`.

---

## 3. Comprehensive Scorer (`score_wave2_v30.py`)

### Verified Passing Items
- Goldilocks bounded caps (`BSA [1400,2350]`, `hydBSA [650,1100]`, `dHydC <= 500`, `dHydT >= 0.50*hydBSA`, `tagBurial [0.42,0.63]`, `max_apo_patch <= 400`, `apo_hyd/res <= 16`, `coreNP >= 10/12`, `percolating >= 8`, `45°/25 Å` cones, `CAVER >= 1.25 Å`, symmetric `max(TM_q, TM_t) < 0.38 / 0.30`) have clean sign/indexing math and correctly load `round4c_calibrations.json` floors (`halo=0.3781`, `gfp=0.2500`).

### P0 & P1 Bugs

9. **[P0-7] `rasa_apo_triad` / `rasa_holo_triad` Computed on Whole Residue (Including Backbone) Instead of Functional Atoms (`score_wave2_v30.py:686–687, 762–763`):**
   - **Bug:** Uses whole-residue `rasa_apo` and `rasa_holo_c` (which include backbone `N, CA, C, O`) AND takes `min(apo)` / `max(holo)` across both Catcher triad residues. A buried catalytic `NZ`/`OE1`/`OE2` (`SASA = 0.0 Å²`) on a β-strand with solvent-facing backbone `C=O` (`rASA_holo = 0.08`) is falsely killed by `rasa_holo_triad <= 0.05`.
   - **Fix:** Compute `rasa_apo_triad` and `rasa_holo_triad` strictly over **functional sidechain atoms** (`LYS: NZ, CE`, `GLU: CD, OE1, OE2`, `ASP: CG, OD1, OD2`, `ASN: CG, OD1, ND2`) divided by functional max ASA (or direct functional heavy-atom `SASA_holo <= 1.0–2.0 Å²`, `SASA_apo >= 15 Å²`, `delta_rASA >= 0.18`).

10. **[P0-8] `count_interchain_hbonds` Counts Repulsive `O-O` and `N-N` Pairs as H-Bonds (`score_wave2_v30.py:372–378`):**
    - **Bug:** `total_interchain_hbs` (used to gate Track 2 `>= 5`) increments for **every** interchain `(N/O, N/O)` pair `<= 3.50 Å`, including `O-O` carboxylate/carbonyl repulsions and `N-N` pairs, and `bb_hbs` lacks `C-O...N` angle or 1-to-1 matching.
    - **Fix:** Restrict `total_interchain_hbs` to valid donor–acceptor pairs (at least one atom is a donor: backbone `N`, `Lys NZ`, `Arg NE/NH1/NH2`, `Asn ND2`, `Gln NE2`, `His ND1/NE2`, `Ser OG`, `Thr OG1`, `Tyr OH`, `Trp NE1`, and the partner is an acceptor `O` or `His N`), and use 1-to-1 matching (or DSSP-energy `< -0.5 kcal/mol` using the `_dssp_hb` formula already in lines `293–306`!) for `bb_hbs`.

11. **[P1-3] Wrong `sfGFP LoopA` Anchor Residue (`25` = β-Strand 2) + Fixed Single Azimuthal Roll (`score_wave2_v30.py:458, 466`):**
    - **Bug:** Line `466` docks onto `sfgfp_pdb` residue **`25`** (interior of β-strand 2 on `2B3P`!), instead of the actual sfGFP LoopA insertion site (verify exact residue index against our `sAB_loop_gfp_spy003` construct, e.g. `172/173` or `157`), AND line `458` tests only ONE arbitrary roll (`[1,0,0]`) instead of taking the minimum clash count over azimuthal roll `0°..330°` (`30°` steps) around `out_n` (a 2-aa flexible `GS` linker rotates freely!).
    - **Fix:** Align `anchor_res` to the true sfGFP LoopA residue from `sAB_loop_gfp_spy003` and sweep azimuthal roll `0°..330°` (`30°` step), taking `min(clashes)`.

12. **[P1-4] Uncalibrated `score_af3_wave2_v30` `nontag_cargo_bsa <= 250` Falsely Kills `Spy003` + Missing 4th Tag FTO Check + Tightened `pI`/`q74` Hard Bounds:**
    - **Measured in [`round4c_calibrations.json`](file://<HOME>/protein-design/peptide_tag/results/controls_r2/round4c_calibrations.json):** Positive control `Spy003` scores `nontag_cargo_bsa = 1169.95 Å²` (HaloTag) and `473.67 Å²` (sfGFP) with `ipsae_nontag_cargo = 0.0` (two-sided BSA including `±2` linker residues). Line `887` (`nontag_cargo_bsa <= 250.0`) **kills Spy003 on both hosts**.
      - **Fix:** Exclude `±2` linker residues `(lo-2..hi+2)` from `host_nontag`, use one-sided `0.5 * (sa_h + sa_c - sa_hc)`, AND gate primarily on `ipsae_nontag_cargo <= 0.10` (true AF3 decoy docking) alongside calibrated `nontag_bsa_1sided` (verified to pass `Spy003`!).
    - **Missing 4th Tag FTO check (`score_wave2_v30.py:578–581`):** Add Round-4C's *"active-site-anchored positive-BLOSUM62 similarity < 50%"* against `BLACKLIST_TAGS`.
    - **Electrostatic hard bounds (`score_wave2_v30.py:770–771`):** Relax hard gate from `pI [4.0, 5.3]`, `Q/N [-0.11, -0.06]` back to Round-4C's `pI [3.8, 5.5]`, `Q/N [-0.12, -0.04]` (keep `[4.0, 5.3]` as soft ranking preference).

---

## 4. Mandatory Neon-Specified Dry Tests (Before Phase-B Smoke Launch)

After patching P0-1..P0-8 and P1-1..P1-4, `Coder` MUST run and return raw numbers for:
1. **7-Motif Coordinate Audit:** `0` backbone bond/angle/chirality violations (including `A3` `∠N-CA-C` in `108–114°`), `0` non-bonded heavy-atom clashes `< 2.4 Å` across all 7 motifs, `>= 6` true 1-to-1 `S_adj <-> Tag` H-bonds (`2.70–3.25 Å`) on all 4 Track-1 motifs, `d(bridge_C, bridge_N) <= 8.5 Å` on `t1_intact_std` & `t1_intact_inv`, `0` Tag exit-cone hits, `exit_r_min >= 1.25 Å`, and `boltzgen check` exit `0` on all 7 motifs.
2. **Scorer Positive/Negative Control Calibration:** Run `score_wave2_v30.py` on `4MLI` (Spy001), `9N2X` (split-DIPS aggregate fail), and `score_af3_wave2_v30()` on `sAB_loop_halo_spy003` & `sAB_loop_gfp_spy003` — confirm `4MLI` passes triad/interface/loop-AF3 checks while `9N2X` fails the Goldilocks upper caps (`dHydC > 500` / `tagBurial > 0.65` / `bbHBs >= 16`).

---

## 5. Crisp 12-Design Phase-B GPU Smoke Test (`work:0`, Pre-Scale Gate)

Run **12 backbones total** (`2` bb × `6` representative specs = `1` RFD4 + `1` BoltzGen per spec) on `work:0`, followed by `multistate_mpnn_v30.py --num-s1-seqs 4 --num-s2-seqs 1` (`48` sequences) and `score_wave2_v30.py`:

| # | Spec | Generator Split | What It Validates End-to-End |
|---|---|---|---|
| 1 | `t1_intact_std_L96` | 1 RFD4 + 1 BoltzGen | Intact-fold-then-split, `<= 8.5 Å` `E_cut:3` junction, `split_intact_to_complex()`, std `MC_4H`, 96 aa `α+β` |
| 2 | `t1_intact_std_L88` | 1 RFD4 + 1 BoltzGen | Compact 88 aa 2-layer `α+β` wedge (`coreNP >= 10`, `helix_frac >= 0.25`) |
| 3 | `t1_uhairpin_std_L96` | 1 RFD4 + 1 BoltzGen | 2-chain templated surface U-hairpin (`d_NC <= 15 Å`, co-directional exits), std `MC_4H` |
| 4 | `t1_intact_inv_L96` | 1 RFD4 + 1 BoltzGen | Collapse-immune inverted `MC_4H_inv` (`Asp+Glu` Catcher / `Lys` Tag) + intact split |
| 5 | `t2_helix_std_L96` | 1 RFD4 + 1 BoltzGen | Track 2 helical-groove `MC_4H` (`TM < 0.30`, clash-free cradle, non-β H-bond gate) |
| 6 | `t2_mc5h_ctrl_L96` | 1 RFD4 + 1 BoltzGen | Track 2 `MC_5H` (`Asn+Glu` Catcher / `Lys` Tag) exploratory ceiling |

**Scale-Up Pass Gate (must pass before launching full 320-bb Wave 2):**
- `12/12` backbones generate cleanly (`0` crashes, `0` chain-break/steric explosions, `100%` triad AA & geometry preserved after `split_intact_to_complex()`).
- `100%` of MPNN outputs preserve Catcher triad + Tag catalytic AA + `0-Cys` + `0-Lys` on `MC_4H_std` Tags + `0` `VILMFW` on Zone-2 rims + Zone 1/2 partition non-degenerate (`>= 15%` Zone 1 core/floor on poly-ALA inputs).
- At least `>= 3/6` specs yield `>= 1` `PASS_ALL` (or near-pass within 1 soft metric) design in `score_wave2_v30.py`, and `TM_max < 0.38` on Track 1 (`< 0.30` on Track 2).
