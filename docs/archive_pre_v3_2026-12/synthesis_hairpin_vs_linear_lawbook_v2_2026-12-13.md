# General Biophysical Lawbook (v2 — Control-Calibrated & Locked): β-Hairpin vs. Linear β-Strand/Loop Binding & Wave-4 Pre-Launch Patch Spec

**Date:** 2026-12-13  
**Version:** v2.0 (Incorporating all 4 Round 8C `Carbon High` control-calibrated blocking patches)  
**Author:** `Scientist` (`sci-r8d-lawbook`, `gemini-4-neon-high`)  
**Project:** `<HOME>/protein-design/peptide_tag/`  
**Supersedes:** [`synthesis_hairpin_vs_linear_lawbook_2026-12-13.md`](file://<HOME>/protein-design/peptide_tag/docs/synthesis_hairpin_vs_linear_lawbook_2026-12-13.md) (v1)  
**Audit Trail:** [`audit_round8c_lawbook_carbon_2026-12-13.txt`](file://<HOME>/protein-design/peptide_tag/docs/audit_round8c_lawbook_carbon_2026-12-13.txt) (`VERDICT: REVISE` -> resolved in full below) · [`rebuttal_round8c_v2_2026-12-13.txt`](file://<HOME>/protein-design/peptide_tag/docs/rebuttal_round8c_v2_2026-12-13.txt)  
**Primary Sources Verified:** Dossier A ([`lit_hairpin_vs_linear_A_natural_kinetics_2026-12-13.md`](file://<HOME>/protein-design/peptide_tag/docs/lit_hairpin_vs_linear_A_natural_kinetics_2026-12-13.md)), Dossier B ([`lit_hairpin_vs_linear_B_thermo_denovo_2026-12-13.md`](file://<HOME>/protein-design/peptide_tag/docs/lit_hairpin_vs_linear_B_thermo_denovo_2026-12-13.md)), local OA full texts under [`literature/hairpin_vs_linear/`](file://<HOME>/protein-design/peptide_tag/literature/hairpin_vs_linear/), Round 7B/7C specs, Wave-4 scripts under [`scripts/wave4_binder_first/`](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/), and real AF3/MD controls (`r2_af3/preds/`, `wave2B_v31/`, `4mli_holo_mc_4h`).

---

## Strict Provenance Legend
- **`[FT-LOCAL]`**: Verified directly from full-text OA XML/Markdown under `literature/hairpin_vs_linear/`.
- **`[ABS-LOCAL]`**: Full text paywalled/embargoed; claim strictly bounded to verbatim PubMed/PMC abstract verified locally.
- **`[SEARCH-ONLY]`**: Secondary search snippet only (HTTP 403/paywall); explicitly flagged, never treated as locally full-text verified.

---

## Executive Verdict (Locked for Wave-4 Launch)

1. **General Biophysical Truth:** Linear β-strand tags (`SpyTag003`, `HiBiT`, `GFP11`) dominate at **free termini** (`5.5×10^5 M^-1 s^-1`, `700 pM`) because extended chain ends avoid turn twist strain, **but suffer `7×` to `6,000×` collapse in tight internal loops** (`[FT-LOCAL: PMC8878318, PMC9239273]`). Conversely, **β-hairpin / U-turn tags (`DogTag`, `MAP8`) are geometrically invariant across termini AND `5.5–5.6 Å` tight loops** (`[FT-LOCAL: PMC8878318, PMC7585734]`).
2. **Unconstrained β-Hairpins Do NOT Inherently Fail:** Free β-hairpins fold on the `0.1–17 µs` timescale (`[FT-LOCAL: PMC3949483]`, `[ABS-LOCAL: Muñoz 1997, Eaton 2006]`), and free polar `Keap1–Nrf2 ETGE` hits **`K_d = 23 nM`** (`7 nM` w/ `E78P`, `100 mM NaCl`, `[FT-LOCAL: PMC3725505]`; note its `k_a1 = 3.45×10^6 M^-1 s^-1` `[SEARCH-ONLY: Fukutomi 2014]` reflects opposite-charge steering of `-4` `DEETGE` into Keap1's `+3/+4` basic Arg triad `R380/R415/R483`). Failure arises from four quantifiable causes: **(a) ms-scale apo Catcher cleft self-closure** (`k_on -> 10^2–10^4 M^-1 s^-1`, `[FT-LOCAL: PMC11288891]`), **(b) insufficient binding enthalpy to pay turn entropy** (short `~13–15 aa` excised nNOS lacking both GLGF `COO-` and flanking stabilization `[SEARCH-ONLY: Pedersen 2023]`, whereas a longer 27-aa nNOS extension retains weak native hairpin binding by NMR `[ABS-LOCAL: Wen 2000, PMID 10824095]`), **(c) like-charge electrostatic repulsion**, or **(d) terminal strand unzipping spiking `k_off`** (`[FT-LOCAL: PMC12813973]`).
3. **Wave-4 Pre-Launch Patch Status (4 Control-Calibrated Patches Locked):** Live `work:0` state confirms **ZERO production Stage-1 GPU work has run yet** (only smoke/dry tests), so patching Step-0 (`build_wave4_sfgfp_targets.py`, `< 5 s` CPU), Step-2 (`install_triad_on_binder.py`), and Funnel (`run_wave4_funnel.py`) discards zero production compute while closing all Round 8B/8C defects:
   - **Patch #1 (Control-Calibrated `AF3_apo1x` Cleft Openness & Apolar Patch Gate):** `pLDDT_holo >= 75 / pLDDT_apo >= 70` non-cleft core alignment -> `median cleft_rmsd_ord70 <= 2.0 Å` (`max <= 2.5 Å`), `median ord70_bb_clash_2p2A <= 2`, `0` new apo cross-cleft β-HBs, `median rASA_apo_pred_ord70(Catcher_cat_K_or_D) >= 0.05`, and `median max_contig_hyd_sc_patch_SASA <= 350 Å²` — empirically verified to pass `7/7` active controls (`0.32–1.88 Å`, `76–264 Å²`) and reject collapsed `dnIPB-1` (`5.92 / 6.59 Å`).
   - **Patch #2 (Upgraded Step-0 `T1–T4` + Step-2 `MC_4H_std`/`MC_4H_inv` Charge Gate):** Exact upgraded `T1–T4` templates preserving 100% Face A & turn geometry, hitting `q74_free = +0.798` (`q74_sc = +1.00`, `q_int = +1`) pre-triad, and hard-gating post-triad mature Tags across BOTH `MC_4H_std` (`-1` Asp) and `MC_4H_inv` (`+1` Lys) to `q74_sc in [-0.20, +1.20]` (`0 <= n_R+n_K-n_D-n_E <= 1`, `n_Arg <= 3`, `0 RR/RXR`, `0` non-cat Lys, `d(every_Tag_Arg, cat_Asp_or_Glu) > 5.5 Å`).
   - **Patch #3 (16-aa vs 18-aa Strand-Parity `Thr` & Face-B `E–R` Rules):** Turn-proximal pH-7.4-safe `Thr` locked strictly on outward Face B (`pos 7, 10` in 16-aa `T1/T2`; `pos 7, 12` in 18-aa `T3/T4`; NEVER buried Face-A `pos 6` in 16-aa or `pos 8, 11` in 18-aa; zero `-1/-1` Glu next to `E8-G9` turn). Pro-turn sub-arm deferred out of Wave-4; `50 ns` free-Tag MD scoped strictly to Top-6 as a diagnostic tie-breaker.
   - **Patch #4 (Top-6 Scrambled-Tag Specificity, Outer β-Edge Gatekeeper, & Untethered `MC_4H` MD):** Periodicity-preserving `AF3_1seq(Catcher + Tag_scrambled)` (`median ipSAE_scrambled < 0.30`, `ΔipSAE >= 0.25`) + deterministic outer non-Tag β-edge gatekeeper check on Top-6; `20 ns` untethered 2-chain `MC_4H` MD (`10 ns` kill switch; `core_hb_ret >= 70%`, `mean d_CA(2, N-1) <= 6.5 Å`, `mean d_NC <= 8.0 Å`, `d_nz_cg <= 4.5 Å`, `waters_4A(NZ) <= 1.0`) on Top-4 to Top-6, reserving heavy `sfGFP Loop-A` holo MD for Top-2 leads.

---

## Section 1: General Biophysical Truth — Linear β-Strand vs. β-Hairpin Across Protein Systems

### 1.1 Master Quantitative Benchmark Table

| System & Class | Topology | Free Terminus | Internal Loop / Constrained | Kinetics & Thermodynamics (`K_d`, `k_on`, `k_off`, `ΔH / -TΔS`) | Provenance |
|---|---|---|---|---|---|
| **SpyTag003 / SpyCatcher003** *(covalent adhesin)* | Linear 16-aa β-strand (`+3` net) | **`5.5 ± 0.6 × 10^5 M^-1 s^-1`** | **6,000× collapse:** `87 ± 8 M^-1 s^-1` (sfGFP Loop A); `156 ± 14 M^-1 s^-1` (Gre2p Loop B); insoluble in HaloTag7 | Complementary `+3` vs `-9` steering + free-end strand zipping; severe end-to-end strain in tight loops | `[FT-LOCAL: PMC6936558, PMC8878318]` |
| **DogTag / DogCatcher** *(covalent RrgA D4)* | 23-aa β-hairpin (`-1` to `-2` net) | `760 ± 20 M^-1 s^-1` (`98%` conv., `>1.8 mM` sol., `pI ~4.7`) | **Loop-invariant / 1.3× faster:** **`1.0 ± 0.08 × 10^3 M^-1 s^-1`** (sfGFP Loop A, `11.5× > Spy003`); `850 ± 12 M^-1 s^-1` (Gre2p Loop B); works in HaloTag7 & TRPC5 | Matches `~5–6 Å` anchor span; slower terminal speed reflects lack of positive-charge steering + lower `k_chem` | `[FT-LOCAL: PMC8878318]` |
| **HiBiT / LgBiT** *(split NanoLuc)* | Linear 11-aa β-strand | **`K_d = 700 pM`** (`SmBiT`: `190 µM`, `k_on=500`, `k_off=0.2 s^-1`) | **7×–50× loop penalty:** CLAG3 `+9/+27 aa` loop expansion boosts signal `7×/50×`; `4/5` HBV loops failed; polybasic loops block export | Extended strand strained in short loops; excessive positive charge (`>= +5`) disrupts membrane trafficking | `[ABS-LOCAL: Schwinn 2018, Dixon 2016]`; `[FT-LOCAL: PMC9239273, PMC11520284]` |
| **GFP11 vs. GFP10–11** *(split β-barrel)* | Single strand vs. 2-strand hairpin | Untethered `GFP10+11`: no binding `<= 1 mM`; tethered: `1 nM` (`EC50=13.5 nM`) | Loop-tethered **`GFP10–11` hairpin** complements rapidly ("reduced entropy of hairpin") | Hairpin loop tether eliminates bimolecular entropy penalty | `[FT-LOCAL: PMC3790201, PMC4802074]`; `[ABS-LOCAL: Cabantous 2005]` |
| **MAP8 / PMab-1 mAb** *(epitope tag)* | 8-aa **U-turn** (`13.5 Å` span, `661 Å²` BSA) | **`K_D = 3.7 nM`** (`k_a = 1.1×10^5`, `k_d = 4.2×10^-4 s^-1`) | **Zero-linker loop tolerance:** grafts cleanly into `5.5 Å` Fn10 FG loop & `5.6 Å` GPCR PAR1 ECL2 | Compact U-turn fits `5.6 Å` loops with zero host disruption | `[FT-LOCAL: PMC5206699, PMC7585734]` |
| **PDZ Linear vs. nNOS β-Finger** | Linear `-E-S/T-X-V-COO-` vs. internal β-hairpin | Linear C-term: `1–50 µM` (`0.40 µM` `PDZØ9`). Short excised `~13–15 aa` nNOS: **`>100 µM`** (27-aa extension retains weak NMR binding) | Intact nNOS (buried PDZ salt bridge) or **cyclic nNOS (`1.0–2.2 µM`)** restores binding | Small PDZ `ΔH` cannot pay hairpin entropy without `COO-` or flanking anchor; destabilization hits `k_off` first (post-TS contacts) | Linear: `[FT-LOCAL: PMC5046105]`; nNOS/27-aa/φ: `[ABS-LOCAL: PMID 10221915, 10824095, 11031113, 11352727, 22310047]`; cyclic `1–2.2 µM` vs `>100 µM`: `[SEARCH-ONLY: Pedersen 2023]` |
| **Keap1 – Nrf2 `ETGE`** *(polar hairpin)* | Polar β-hairpin (`DEETGE`, `-4` net vs Keap1 `+3/+4` Arg triad) | **WT 20-mer (`100 mM NaCl`):** **`23 ± 2 nM`** (`ΔH=-16.96`, `TΔS=-6.56`); **`E78P`:** **`7 ± 1 nM`** (`TΔS=-5.64`, saves `0.92 kcal/mol`). 7-mer: `3.34 µM -> 0.25–0.33 µM` (`E->P`) | Full-length Neh2 & rigid `IKKβ` hairpin (`0.5 Å` RMSD) bind; **16-mer salt-bridge-only FRET drops `100% -> 80% -> 40% -> ~0%` from `0 -> 50 -> 100 -> 150 mM NaCl`** | Opposite-charge steering drives `k_a1 = 3.45×10^6 M^-1 s^-1` (`K_D = 7.31 nM`); 1 µs MD circular variance `r^2 = 0.75` vs `ΔG` (`0.81` w/ hydropathy) | `[FT-LOCAL: PMC3725505, PMC3843635, PMC4668279]`; 2-step enthalpy: `[ABS-LOCAL: PMC4023822]`; SPR numbers: `[SEARCH-ONLY: Fukutomi 2014]` |
| **Poxvirus 018 : STAT1 SH2** *(linear vs cyclic hairpin)* | 20-aa β-hairpin | **Linear WT (`1`):** `533 ± 20 nM` ITC (`ΔH=-18.56`, `-TΔS=+10.10`); `73 nM` GCI (`τ = 48 s`) | Bicyclic `4`: `24 ± 15 nM` ITC; monocyclic `6`: `1.3 ± 1.1 nM` GCI | **Cyclization slows `k_off` `~30×`** (blocks C-strand unzipping in 1 µs MD) with unchanged/slower `k_on`; EEC (`ΔΔH > 0`) & lost STAT3 selectivity | `[FT-LOCAL: PMC12813973]` |
| **Sahtoe 2024** *(de novo β-traps)* | Two-domain α/β clamps (`100–140 aa`) | `36%` monomeric SEC; `K_d = 150 nM – 44 µM` (`CH15 -> CH15.1` `40 µM -> 100 nM`) | No `K_d` gap between single-strand vs. β-hairpin; `CH17` buried H-bond network gives selectivity | **Slow `k_on = 10^2–10^4 M^-1 s^-1`** (`k_off = 0.17–10^-4 s^-1`) from **ms-scale apo cleft self-closure (`β2–β3` / `β4` NMR, already predicted by AF2!)** | `[FT-LOCAL: PMC11288891]` |
| **Liu 2025 & β-Pairing RFD 2025/26** | Strand-conditioned α/β | SS-conditioning boosts pass rate **`>50×`** & affinity **`134×`** (`1.88 µM -> 14 nM`); SPR `137 pM – 101 nM` | `< 1%` hit rate on occluded edges; `KITbp` unpaired apo edge collapses to coil in AF2 | Requires explicit β-pairing conditioning & sufficient BSA (`842 Å² -> 0/649`, `PMC8092486`) | `[FT-LOCAL: PMC12367549, PMC12852815, PMC8092486]` |
| **BoltzGen 2025/26** | Protegrin β-hairpin & `5–20 aa` peptides | **`4/6` (`67%`) protegrin binders oligomerized in SEC!** Only `2/6` monomeric (`1.2 & 7.2 µM`) | Short peptides vs RagC stayed `µM`; **scrambled `Scr20` (`+6.5`, `55%` hyd) bound at `33.5 µM`** (`Rmax 451 RU`) | Exposes (1) open β-edge higher-order SEC oligomerization (`67%`) and (2) excess cationic/hydrophobic non-specific sticking | `[FT-LOCAL: PMC12697729]` |
| **BindCraft Short Peptides (Filius 2025)** | `10–20 aa` peptides | Helical MDM2: `7/15` (`65–165 nM`); WDR5-MYC: `6/9` (`219–650 nM`) | **Flat β-sheet PD-1/PD-L1: `0/12` (`0%`)**; WDR5-WIN loop: `0/10` | Short unconstrained peptides fail on flat β-sheets without deep cleft BSA | `[FT-LOCAL: PMC12723675]` |

### 1.2 The Four Governing Biophysical Laws for a Covalent β-Hairpin Tag/Catcher
1. **Apo Cleft Openness Law (`PMC11288891`):** Unbiased stereospecific `k_on` is `10^4–10^6 M^-1 s^-1` (`[FT-LOCAL: PMC5831536]`). Ms-scale apo cleft collapse (`β2–β3`/`β4` self-pairing) throttles `k_on` `100–1,000×` to `10^2–10^4 M^-1 s^-1`. Because AF2/AF3 predicts cleft collapse (`C34`, `dnIPB-1`), gating `AF3_apo1x` vs `AF3_holo` on ordered-core-aligned cleft RMSD, backbone occlusion, and apo patch SASA prevents slow-`k_on` traps pre-wet-lab.
2. **Balanced Electrostatic Steering Law (`PMC5831536`, `PMC3843635`, `PMC12697729`):** $k_a = k_{a0}\exp(-\Delta G_{\text{el}}^*/k_BT)$ (whereas fly-casting is `< 2×`, `[FT-LOCAL: PMC4807256]`). Approaching an acidic Catcher (`pI 4.2–5.2`, net `-6` to `-12`) with a `-3/-4` Tag imposes repulsive $\Delta G_{\text{el}}^* > 0$ (`q_Tag * q_Catcher ≈ +28`). Conversely, `>= 3–4` uncompensated Arg (`+3` to `+6.5`, e.g., `Scr20`) causes polycationic IgG/membrane/DNA sticking and blocks trafficking (`PMC9239273`), and salt-bridge-only interfaces collapse at `150 mM NaCl` (`PMC3843635`). **Optimal sweet spot:** Tag `q74_sc in [-0.20, +1.20]` (`0 <= n_R+n_K-n_D-n_E <= 1`, `n_Arg <= 3`, `0 RR/RXR`, `0` non-cat Lys) against acidic Catcher (`pI 4.2–5.2`), switching monopole interaction from `+28` (repulsive) to `0..-10` (non-repulsive + rim dipole steering) while anchoring salt-resistant `ΔG` via buried Face-A packing + `>= 6` intermolecular β-sheet backbone H-bonds.
3. **pH-7.4 Strand-Parity Turn Pre-Organization Law (`PMC11369966`, `PMC4277779`, `Ciani 2003`, `Kiehna & Waters 2003`):** Neutral β-branched **`Thr`** at outward Face-B turn-proximal sites (`Q4T`: `52% -> 79%`, `-0.74 kcal/mol`, pH-independent) is strictly superior to `Glu` at `pH 7.4` next to an `E-G` turn (avoiding `-1/-1` carboxylate clash, cf. `PTMA iso 1` `5×` penalty in `PMC3725505`). Cooperative cross-strand `Arg–Glu` base/mid staples (`-0.86 kcal/mol` for two NHB pairs) MUST sit strictly on **solvent-exposed Face B**, NEVER buried Face A (core NHB ion pairs fray termini, `Kiehna & Waters 2003`).
4. **Covalent Commitment (`k_2 = k_chem / K_d`) & Terminal Unzipping Law (`PMC12813973`):** For spontaneous isopeptide formation (`ΔG‡ ~ 23–25 kcal/mol` -> `k_chem ~ 0.01–0.5 s^-1 <= k_off`), $k_2 = k_{\text{on}} k_{\text{chem}} / (k_{\text{off}} + k_{\text{chem}}) \approx k_{\text{chem}} / K_d$. Blocking untethered C-strand unzipping slows `k_off` up to `30×` (`PMC12813973`), directly boosting covalent `k_2` at **free termini** (the strict worst case compared to macrocycle-like internal loops!).

---

## Section 2: Locked Control-Calibrated Wave-4 Code Patch Specifications (4 Patches)

All four Round 8C blocking patches are specified below at copy-paste-ready detail across [`build_wave4_sfgfp_targets.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/build_wave4_sfgfp_targets.py), [`install_triad_on_binder.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/install_triad_on_binder.py), and [`run_wave4_funnel.py`](file://<HOME>/protein-design/peptide_tag/scripts/wave4_binder_first/run_wave4_funnel.py).

---

### Patch #1: Control-Calibrated `AF3_apo1x` Cleft Openness & Apolar Patch Gate (`run_wave4_funnel.py`)

**Calibration Ground Truth (`work:<DATA_ROOT>/peptide_tag/r2_af3/preds/` & `wave2B_v31/`, 5/5 `AF3_apo1x` vs top `AF3_holo`):**

| Control | `cleft_rmsd_ord70` med / max (Å) | `ord70_bb_clash_2p2A` med / max | `rASA_apo_pred` raw (`K`/`E`) | `max_contig_hyd_sc_patch_SASA` (Å²) | Calibrated Verdict |
|---|---:|---:|---:|---:|---|
| `spy001_min` | `0.32 / 0.40` | `0.0 / 0` | `K11=0.099, E57=0.050` | `235.9` | **PASS** |
| `spy003` *(21-aa disordered N-tail)* | `1.02 / 1.15` | `1.0 / 2` | `K34=0.023*` (`ord70 >= 0.05`), `E80=0.046` | `76.1` | **PASS** |
| `dog` | `1.13 / 1.32` | `0.5 / 1` | `K12=0.181, E73=0.038` | `264.2` | **PASS** |
| `r2` | `0.96 / 1.15` | `0.0 / 0` | `K9=0.200, E70=0.053` | `256.6` | **PASS** |
| `dnipb2` | `1.88 / 1.98` | `0.0 / 0` | `K53=0.215, E89=0.030` | `95.8` | **PASS** |
| `w2B_bb06` | `0.79 / 0.84` | `1.0 / 1` | `K16=0.054, E77=0.056` | `239.1` | **PASS** |
| `w2B_bb02` | `0.66 / 0.79` | `0.0 / 1` | `>= 0.05` | `142.4` | **PASS** |
| **`dnipb1` *(TRUE COLLAPSE)*** | **`5.92 / 6.59`** (`all=13.44`) | — | — | — | **REJECT** |

*\*Note on `spy003 K34`: raw whole-protein `rASA=0.023` is occluded solely by SpyCatcher003's 21-aa disordered N-tail (`pLDDT < 70`); computing `rASA_apo_pred` on ordered `pLDDT_apo >= 70` atoms (`rASA_apo_pred_ord70`) matches `spy001_min` (`~0.10`) cleanly while keeping all ordered-domain values unchanged.*

**Exact Implementation Spec in `run_wave4_funnel.py`:**
1. Add `evaluate_apo_cleft_openness(holo_cif: Path, apo_cifs: Sequence[Path], catcher_cat_res1: int, holo_catcher_chain: str = "A", holo_tag_chain: str = "B", apo_catcher_chain: str = "A") -> Dict[str, Any]`:
   - Parse heavy atoms (`parse_structure_atoms`) and per-residue CA pLDDT (`parse_cif_atom_plddt_by_residue`) for top-ranked `holo_cif` and all 5 `apo_cifs`.
   - From `holo_cif`:
     - `d_holo_tag[r]` = min heavy-atom distance from Catcher residue `r` to any Tag heavy atom.
     - `cleft_res = {r : d_holo_tag[r] <= 6.0 and pLDDT_holo[r] >= 75.0}`
     - `core_res = {r : d_holo_tag[r] > 6.0 and pLDDT_holo[r] >= 75.0}`
     - `tag_core_bb` = `{N, CA, C, O}` heavy-atom coords of Tag residues `2 .. N-1` (1-based).
     - `holo_cleft_bb_hbs` = `{(r1, r2) : r1, r2 in cleft_res, r2 - r1 >= 4, min(d(N1, O2), d(O1, N2)) <= 3.5}`.
     - `holo_cleft_ca_dist[(r1, r2)]` = `||CA_holo[r1] - CA_holo[r2]||`.
   - For each `apo_cif` in `apo_cifs`:
     - `align_res = sorted(r for r in core_res if pLDDT_apo.get(r, 0.0) >= 70.0)` (if `< 12`, relax to `>= 60.0`). Kabsch-align `apo` onto `holo` over `CA[align_res]` and transform all `apo` heavy atoms.
     - `ord_cleft = sorted(r for r in cleft_res if pLDDT_apo.get(r, 0.0) >= 70.0)`.
     - **`cleft_rmsd_ord70`:** `sqrt(mean(||CA_apo_aligned[r] - CA_holo[r]||^2 for r in ord_cleft))`.
     - **`ord70_bb_clash_2p2A`:** count of aligned `apo` Catcher `{N, CA, C, O}` atoms from residues with `pLDDT_apo[r] >= 70.0` at distance `< 2.2 Å` from any atom in `tag_core_bb`. *(Drop the over-tight `<= 2 sc < 2.5 Å` cut.)*
     - **`new_apo_cross_cleft_bb_hbs`:** count of pairs `(r1, r2)` in `ord_cleft` (`r2 - r1 >= 4`, `(r1, r2) not in holo_cleft_bb_hbs`, `holo_cleft_ca_dist[(r1, r2)] >= 7.0 Å`) where aligned `apo` forms a new β-HB: `min(d(N1, O2), d(O1, N2)) <= 3.5 Å` AND `||CA_apo[r1] - CA_apo[r2]|| <= 5.8 Å`.
     - **`rASA_apo_pred_ord70`:** filter `apo` Catcher atoms to ordered residues (`pLDDT_apo[r] >= 70.0`), run `compute_fast_atom_sasa`, and return `sum(sasa_atoms(catcher_cat_res1)) / MAX_ASA[aa1]`. *(Whole-residue `rASA_apo_pred(E) >= 0.10` is permanently dropped.)*
     - **`max_contig_hyd_sc_patch_SASA`:** using `compute_fast_atom_sasa` on all `apo` Catcher atoms, select residues `r in cleft_res` with `aa1 in {"V","I","L","F","Y","M","W"}` whose sidechain-only SASA (`atom not in {"N","CA","C","O"}`) is `>= 5.0 Å²`. Connect any two such residues if min heavy-atom sidechain distance `<= 4.5 Å`; return the largest connected-component sidechain SASA sum (`0.0` if empty).
   - **Hard Stage-1 Pass Gate in `_select_stage2_survivors()`:**
     ```python
     cleft_ok = (
         cleft["cleft_rmsd_ord70_med"] <= 2.0
         and cleft["cleft_rmsd_ord70_max"] <= 2.5
         and cleft["ord70_bb_clash_2p2A_med"] <= 2.0
         and cleft["new_apo_cross_cleft_bb_hbs_med"] == 0
         and cleft["rasa_apo_pred_cat_med"] >= 0.05
         and cleft["max_contig_hyd_sc_patch_sasa_med"] <= 350.0
     )
     passed = (apo_ptm >= 0.78) and (max_ipsae >= 0.50) and (n_cat >= 2) and cleft_ok
     ```
   - Persist all 6 cleft metrics into `summary_wave4_stage1_af3.tsv` and `wave4_stage1_cleft_qc.json`.

---

### Patch #2 & Patch #3: Upgraded Step-0 `T1–T4` Templates, 16-aa vs 18-aa Strand-Parity Rules, & Step-2 `MC_4H_std`/`MC_4H_inv` Charge Gate (`build_wave4_sfgfp_targets.py`, `install_triad_on_binder.py`)

#### 2.1 Exact Strand-Parity Map (16-aa vs 18-aa — Zero Face-A Perturbation)

| Length & Templates | Turn (1-based / 0-based) | **Buried Face A** *(100% unchanged; NEVER turn-Thr/E-R biased)* | **Outward Face B** *(solvent-facing)* | **Locked Turn-Proximal `Thr`** *(pH-7.4 safe)* | **Base `Arg–Glu` Staple** | **Unlocked Mid-Strand Steering `Arg`** |
|---|---|---|---|---|---|---|
| **16-aa (`T1, T2`)** | `[8, 9]` / `(7, 8)` | `{2, 4, 6, 11, 13, 15}` *(NHB pairs; **NEVER mutate pos 6!**)* | `{1, 3, 5, 7, 10, 12, 14, 16}` *(HB pairs)* | **`{7, 10}`** *(0-based `[6, 9]`; avoids `E8` `-1/-1` clash)* | `(1:R, 16:E)` *(0-based `[0, 15]`)* | `T1`: `5:R, 14:R`; `T2`: `5:R` |
| **18-aa (`T3, T4`)** | `[9, 10]` / `(8, 9)` | `{2, 4, 6, 8, 11, 13, 15, 17}` *(**NEVER mutate pos 8 or 11!**)* | `{1, 3, 5, 7, 12, 14, 16, 18}` *(all 4 pairs NHB)* | **`{7, 12}`** *(0-based `[6, 11]`; exact `PMC11369966` `Q4T` `turn_1-2` NHB lock)* | `(1:R, 18:E)` *(0-based `[0, 17]`)* | `T3`: `5:R`; `T4`: `16:R` *(+ 2nd cooperative NHB `5:R–14:E`)* |

#### 2.2 Exact Locked `T1–T4` v2 Seed Sequences (Verified Programmatically)

| ID | Len | Turn | **Exact v2 Sequence** | Face A (unchanged) | `q74_free` | `q74_sc` | `q_int` | `n_R / n_E` | GRAVY | `n_hyd` | `max_bl` | `RR/RXR/RXXR` | `N-gly` / `Deg` |
|---|---:|---|---|---|---:|---:|---:|---|---:|---:|---:|---|---|
| **`T1`** | 16 | `E8-G9` (I') | **`RVTIRVTEGTQTIRYE`** | `V2,I4,V6,Q11,I13,Y15` | `+0.798` | `+0.999` | `+1` | `3 / 2` | `-0.694` | `5/5` | `2` | `0` | `0 / 0` |
| **`T2`** | 16 | `S8-G9` (I') | **`RITVRQTSGTVTIQYE`** | `I2,V4,Q6,V11,I13,Y15` | `+0.798` | `+0.998` | `+1` | `2 / 1` | `-0.462` | `5/5` | `3` | `0` | `0 / 0` |
| **`T3`** | 18 | `G9-T10` (II') | **`RYTVRITQGTVTIQVQTE`** | `Y2,V4,I6,Q8,V11,I13,V15,T17` | `+0.798` | `+0.998` | `+1` | `2 / 1` | `-0.367` | `6/6` | `2` | `0` | `0 / 0` |
| **`T4`** | 18 | `G9-S10` (II') | **`RVQIRQTTGSVTIEVRYE`** | `V2,I4,Q6,T8,V11,I13,V15,Y17` | `+0.798` | `+0.999` | `+1` | `3 / 2` | `-0.583` | `6/6` | `2` | `0` | `0 / 0` |

*Design Notes:* (a) `T1` (`3R/2E`) balances `E8` turn + `R1–E16` base staple; (b) `T2` & `T3` (`2R/1E`) minimize positive charge density (`n_Arg = 2`); (c) `T4` (`3R/2E`) tests dual cooperative NHB `Arg–Glu` staples (`R1–E18` + `R5–E14`, `Ciani 2003` `-0.86 kcal/mol`); (d) all 4 avoid C-terminal `R` (`0` carboxypeptidase B liability); (e) optional Pro-turn sub-arm is **deferred out of Wave-4** (0-Pro rule preserved).

#### 2.3 Exact Code Spec for `build_wave4_sfgfp_targets.py`

1. Replace `WAVE4_TEMPLATES` with the 4 exact v2 sequences above, adding parity metadata to each template dict (and writing them to `sfgfp_targets_manifest.json`):
   ```python
   WAVE4_TEMPLATES: List[Dict[str, Any]] = [
       {
           "template_id": "T1", "seq": "RVTIRVTEGTQTIRYE", "turn_type": "TypeIp_EG",
           "turn_idx0": (7, 8), "apical_idx0": list(range(3, 13)), "max_hyd": 5,
           "face_a_idx0": [1, 3, 5, 10, 12, 14], "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
           "turn_prox_thr_idx0": [6, 9], "staple_idx0": [0, 15], "unlocked_mid_arg_idx0": [4, 13],
       },
       {
           "template_id": "T2", "seq": "RITVRQTSGTVTIQYE", "turn_type": "TypeIp_SG",
           "turn_idx0": (7, 8), "apical_idx0": list(range(3, 13)), "max_hyd": 5,
           "face_a_idx0": [1, 3, 5, 10, 12, 14], "face_b_idx0": [0, 2, 4, 6, 9, 11, 13, 15],
           "turn_prox_thr_idx0": [6, 9], "staple_idx0": [0, 15], "unlocked_mid_arg_idx0": [4],
       },
       {
           "template_id": "T3", "seq": "RYTVRITQGTVTIQVQTE", "turn_type": "TypeIIp_GT",
           "turn_idx0": (8, 9), "apical_idx0": list(range(4, 14)), "max_hyd": 6,
           "face_a_idx0": [1, 3, 5, 7, 10, 12, 14, 16], "face_b_idx0": [0, 2, 4, 6, 11, 13, 15, 17],
           "turn_prox_thr_idx0": [6, 11], "staple_idx0": [0, 17], "unlocked_mid_arg_idx0": [4],
       },
       {
           "template_id": "T4", "seq": "RVQIRQTTGSVTIEVRYE", "turn_type": "TypeIIp_GS",
           "turn_idx0": (8, 9), "apical_idx0": list(range(4, 14)), "max_hyd": 6,
           "face_a_idx0": [1, 3, 5, 7, 10, 12, 14, 16], "face_b_idx0": [0, 2, 4, 6, 11, 13, 15, 17],
           "turn_prox_thr_idx0": [6, 11], "staple_idx0": [0, 17], "unlocked_mid_arg_idx0": [15],
       },
   ]
   ```
2. Add `compute_tag_sc_charge_74(tag_seq: str) -> float` (pure sidechain Henderson–Hasselbalch charge at pH 7.4, excluding N/C termini — matching fused internal-loop / capped Tags and preventing a `-0.2015` Tyr free-terminus artifact when `q_int == 0` under `MC_4H_std`!):
   ```python
   def compute_tag_sc_charge_74(seq: str, ph: float = 7.4) -> float:
       pka = {"D": 3.9, "E": 4.1, "H": 6.0, "C": 8.3, "Y": 10.1, "K": 10.5, "R": 12.5}
       q = sum(seq.count(a) / (1.0 + 10.0 ** (ph - pka[a])) for a in ("K", "R", "H"))
       q -= sum(seq.count(a) / (1.0 + 10.0 ** (pka[a] - ph)) for a in ("D", "E", "C", "Y"))
       return float(q)
   ```
3. Extend `validate_tag_developability(..., post_triad: bool = False)`:
   - Keep all existing checks (`0 C`, `0 P`, `0 W`, `n_Y + n_F <= 2`, `max_run <= 3`, `0 N-[^P]-[ST]`, `0 DG/NG/DS/DN/DP`).
   - Add charge & motif assertions:
     ```python
     n_arg, n_lys = tag_seq.count("R"), tag_seq.count("K")
     n_asp, n_glu = tag_seq.count("D"), tag_seq.count("E")
     q_int = n_arg + n_lys - n_asp - n_glu
     q74_sc = compute_tag_sc_charge_74(tag_seq)
     q74_free, _ = compute_charge_and_pi(tag_seq)
     assert n_arg <= 3, f"Tag n_Arg={n_arg} > 3: {tag_seq}"
     assert not re.search(r"RR|R.R", tag_seq), f"Forbidden RR/RXR motif in Tag: {tag_seq}"
     if allow_catalytic_lys and post_triad:
         assert n_lys == 1, f"MC_4H_inv mature Tag must have exactly 1 catalytic Lys: {tag_seq}"
     else:
         assert n_lys == 0, f"Non-catalytic Lys forbidden in Tag: {tag_seq}"
     if not post_triad:
         assert 0.0 <= q74_free <= 1.0 and 0.0 <= q74_sc <= 1.05, f"Pre-triad q74_free={q74_free:.3f}, q74_sc={q74_sc:.3f}: {tag_seq}"
         assert -0.75 <= gravy <= -0.20, f"Pre-triad GRAVY={gravy:.3f}: {tag_seq}"
     else:
         assert -0.20 <= q74_sc <= 1.20 and 0 <= q_int <= 1, f"Post-triad q74_sc={q74_sc:.3f}, q_int={q_int}: {tag_seq}"
         assert -1.20 <= gravy <= -0.20 and n_hyd >= 3, f"Post-triad GRAVY={gravy:.3f}, n_hyd={n_hyd}: {tag_seq}"
     ```
   - *(Note: post-triad `gravy >= -1.20` + `n_hyd >= 3` prevents false rejection if `cat_Asp` legitimately replaces Face-A `V6` on `T1` (`GRAVY = -1.175`, `n_hyd = 4`), while maintaining the `-0.20` hydrophobic cap and `>= 3` hydrophobic Face-A core.)*

#### 2.4 Exact Code Spec for `install_triad_on_binder.py`

In `run_hybrid_pocket_and_surface_mpnn(...)`:
1. **Distance-Guarded Base Staple & Parity-Safe Lock Set (`locked_t`):**
   - Extract `face_a_rel = set(tag_template_meta["face_a_idx0"])`, `face_b_rel = set(tag_template_meta["face_b_idx0"])`, `turn_rel = set(tag_template_meta["turn_idx0"])`, `tprox_rel = set(tag_template_meta["turn_prox_thr_idx0"])`.
   - Compute `d_r1 = min_dist(Tag[0] heavy, kr_ban_pts)` and `d_en = min_dist(Tag[-1] heavy, kr_ban_pts)`:
     - If `d_r1 > 5.5`: keep `R1–E_N` locked (`staple_rel = {0, len(t_rnums) - 1}`).
     - Else if `d_en > 5.5`: swap `Tag[0] -> GLU` and `Tag[-1] -> ARG` in `lmpnn_in` (rebuilding sidechains via `add_sidechain_from_backbone`) and lock `staple_rel = {0, len(t_rnums) - 1}`.
     - Else: unlock both (`staple_rel = set()`) so `omit_per_res` bans `R` within `5.5 Å` and LigandMPNN places neutral `Q/T/S`.
   - Set `locked_t = {t_cat} | {t_rnums[i] for i in (turn_rel | tprox_rel | staple_rel)}` (always ensuring `t_cat` retains its catalytic `ASP`/`LYS` identity).
2. **Fixed-Tag `MC_4H_inv` Rebalance (`joint_tag_codesign=False`, 10% arm):**
   - If `chem == "MC_4H_inv"` and `not joint_tag_codesign`: deterministically mutate `Tag[unlocked_mid_arg_idx0[0]]` (`R5 -> Q5` on `T1–T3`, `R16 -> Q16` on `T4`) in `lmpnn_in` before packing so fixed-Tag `MC_4H_inv` hits `q_int = +1` (`q74_sc = +1.00`).
3. **Chemistry-Aware Stage-1 LigandMPNN Per-Residue Bias (`bias_s1.json`) & Face-A Protection:**
   - On unlocked **Face-B** Tag residues (`idx_t in face_b_rel`, `rn not in locked_t`):
     - `omit_t = "CKPW"` (+ `"R"` if `d_kr <= 5.5`; + `"DE"` if adjacent to `T1` `E8-G9` turn, though `pos 7, 10` are already locked as `T`).
     - `bias_s1[f"B{rn}"]`:
       - **`MC_4H_std`** (if `d_kr > 5.5`): `{"R": 0.35, "T": 0.25, "Q": 0.15, "E": -0.25, "D": -0.60}`
       - **`MC_4H_inv`**: `{"E": 0.35, "Q": 0.25, "T": 0.25, "R": -0.65, "D": -0.40}`
   - On unlocked **Face-A** Tag residues (`idx_t in face_a_rel`, `rn not in locked_t`):
     - `omit_t = "CKPWDER"` (zero Face-B charge/Arg bias; preserves buried amphipathic Face-A hydrophobic/polar packing and prevents core NHB ion-pair fraying per `Kiehna & Waters 2003`!).
   - Pass `--bias_AA_per_residue str(bias_s1_json)` to `cmd_s1`.
4. **Post-MPNN Hard Validation Gate (on every packed `p2`):**
   - Assert `validate_tag_developability(t_seq, ..., allow_catalytic_lys=(chem == "MC_4H_inv"), max_hyd=tag_template_meta.get("max_hyd"), post_triad=True)`.
   - Assert **every** `Arg` in `t_seq` (chain B) has `min_dist(Arg_heavy, kr_ban_pts) > 5.5 Å`.
   - Assert turn-proximal Face-B `Thr` retention: `all(t_seq[i] == "T" for i in tprox_rel if t_rnums[i] != t_cat)`.
   - Record `tag_q74_sc`, `tag_q74_free`, `tag_q_int`, `tag_n_arg`, `min_d_tag_arg_cat_A` in `triad_mpnn_designs.json`.

---

### Patch #4: Top-6 Scrambled-Tag Specificity Control, Outer β-Edge Gatekeeper Check, & Stage-3 Untethered `MC_4H` MD (`run_wave4_funnel.py` + Stage-3 MD)

#### 4.1 Deterministic Outer Non-Tag β-Edge Gatekeeper Check (`run_wave4_funnel.py`, `< 0.1 s` CPU)
Add `check_outer_beta_edge_gatekeepers(apo_cif: Path, holo_cif: Path) -> Dict[str, Any]` called for all Stage-2 survivors (and logged for Top-6):
- Detect Catcher β-strand residues on `apo_cif` via backbone β-sheet H-bond network (`d(N_i, O_j) <= 3.5 Å` or `d(O_i, N_j) <= 3.5 Å`, `|i - j| >= 4`, contiguous runs `>= 3` residues).
- Classify an edge strand as **outer non-Tag** if its residues have β-HB partners on only **1** sheet side (all partner indices lie on a single strand segment) AND `min_dist(strand_heavy, holo_Tag_heavy) > 6.0 Å`.
- For each outer non-Tag β-edge strand `S`, verify negative design against `BoltzGen` 67% SEC oligomerization:
  - **Covered:** `>= 3` non-strand Catcher CAs (`|r - s| >= 5`) within `<= 8.0 Å` on the exposed side of `S`, **OR**
  - **Gatekept:** `>= 1` interior residue (`S[1:-1]` if `len(S) >= 4` else `S`) is in `{D, E, K, R, P}` with `rASA_apo >= 0.15`, OR exhibits a β-bulge (`|i_partner_next - i_partner_prev| > 2`).
- Require `uncapped_outer_beta_edges == 0` for Top-6 advancement (hard flag + sort penalty if `> 0`).

#### 4.2 Top-6 Periodicity-Preserving `Tag_scrambled` Specificity Control (`run_wave4_funnel.py`)
1. Add deterministic `make_periodicity_preserving_scramble(tag_seq: str, template_meta: Dict[str, Any], cat_tag_idx0: int, seed: int = 42) -> str`:
   - Keeps exact turn residues (`turn_idx0`) fixed and preserves **exact amino-acid composition** + **exact Face-A / Face-B amphipathic periodicity**.
   - Deterministically permutes `face_a_idx0` residues among `face_a_idx0` slots and `face_b_idx0` residues among `face_b_idx0` slots using `random.Random(seed)` until: (a) positional identity on Face A `<= 25%` and on Face B `<= 25%`, AND (b) the catalytic residue moves by `>= 2` sequence positions from `cat_tag_idx0`.
2. In `_build_top6_negative_and_tag2x_jobs(top6)`: append `1` `AF3_1seq` job (`eval_mode="tag_scrambled"`, `5` samples, `~15 s` on A100 -> `~90 s` total for Top-6) of `[( "A", c_seq ), ( "B", t_scr )]`. *(Skip redundant `AF3(Catcher + DogTag)`, already covered by FTO.)*
3. **Hard Top-6 Specificity Gate (written to `wave4_top6_summary.json`):**
   - `median(ipSAE_scrambled) < 0.30` **AND** `median(ipSAE_cognate_holo) - median(ipSAE_scrambled) >= 0.25`.

#### 4.3 Stage-3 MD Scope & Control-Calibrated Gates (`work` / `cloud` GPUs)

| Cohort | MD Protocol | Compute Cost | Purpose & Hard Pass Gates (Calibrated vs `4mli_holo_mc_4h` & `w2B_bb06`) |
|---|---|---|---|
| **Top-4 to Top-6 Stage-2 survivors** | **`20 ns` untethered 2-chain Catcher + free-Tag `MC_4H` MD** (`10 ns` early-abort kill switch if `d_nz_cg > 5.5 Å` or `core_hb_ret < 50%` over `5–10 ns`) | `~30 min/design` (`~39k` atoms) | **Strict worst-case terminal unzipping & catalytic test** (if untethered holds, macrocycle-like internal loop holds a fortiori). Gates over `10–20 ns`: **`core_intra_hairpin_bb_hb_retention >= 70%`** (`Tag[2..N-1]`), **`mean d_CA(Tag_2, Tag_{N-1}) <= 6.5 Å`** (`mean d_NC <= 8.0 Å`), **`d_nz_cg_mean <= 4.5 Å`**, **`waters_4A(NZ) <= 1.0`** (`4mli`: `3.75 Å`, `0.011`). |
| **Top-2 wet-lab leads ONLY** | **`20 ns` `sfGFP Loop-A` holo `MC_4H` MD** + **`20 ns` `310 K` apo Catcher MD** | `~90 min` + `~20 min` per lead | Confirms zero host-loop clash/perturbation (`nontag_bsa <= 150 Å²`) and dynamic apo cleft openness (`cleft_rmsd_ord70 <= 2.0 Å` over `10–20 ns`). |
| **Top-6 finalists (diagnostic)** | **`50 ns` free-Tag explicit-solvent MD** | `~3 min/tag` on `cloud` RTX 4090 | **Non-gating diagnostic tie-breaker** reporting `% native hairpin` and backbone dihedral stability (no uncalibrated `20 ns` circular-variance cutoff). |

---

## Section 3: Mandatory Neon-Specified Dry-Test Gate (Execute Before Production GPU Launch)

Per lab protocol, `Coder` MUST execute these three real-artifact dry tests and return raw measured numbers **before** starting production Stage-1 GPU runs:

1. **Dry Test A (`build_wave4_sfgfp_targets.py`, `< 5 s` CPU):**
   - Rebuild `sfgfp_T1..T4.pdb` + `sfgfp_targets_manifest.json` on `work`.
   - Assert exact sequences (`RVTIRVTEGTQTIRYE`, `RITVRQTSGTVTIQYE`, `RYTVRITQGTVTIQVQTE`, `RVQIRQTTGSVTIEVRYE`), 100% Face-A identity vs v1, `q74_free = +0.798 in [0.0, +1.0]`, `q74_sc in [+0.99, +1.00]`, `q_int = +1`, `GRAVY in [-0.75, -0.20]`, `0 RR/RXR`, `0 N-glycan/Deg`, `0` clashes `< 2.4 Å`, `d_NC <= 5.5 Å`, `axis_tilt <= 15°`, `d_min_apical_sfgfp >= 12.0 Å`, `sphere14_hits == 0`.
2. **Dry Test B (`install_triad_on_binder.py`, `< 30 s` CPU):**
   - Re-run `--dry-test-4mli` (poly-ALA stripped 4MLI): assert `(C:31, D:117, C:77)` remains in Top-5.
   - Unit-test `validate_tag_developability(..., post_triad=True)`: MUST PASS `T1_v2` with `Q11->D` (`q_int=0, q74_sc=-0.002, GRAVY=-0.694`), `T1_v2` with `V6->D` (`q_int=0, GRAVY=-1.175, n_hyd=4`), `T2_v2` with `V4->D` (`GRAVY=-0.944, n_hyd=4`), and `T2_v2` `MC_4H_inv` (`Q6->K, R5->Q`, `q_int=+1, q74_sc=+0.998, GRAVY=-0.425`); MUST REJECT `q_int = -1` (old `T1`), `q_int = +2` (uncompensated `MC_4H_inv`), `RR`/`RVR`, `n_Arg = 4`, `n_Lys = 2`, and `n_hyd = 2`.
   - Run real `T1_v2` & `T4_v2` MPNN dry-test on an existing Stage-1 smoke/dry backbone for BOTH `MC_4H_std` and `MC_4H_inv` (and fixed-Tag `MC_4H_inv`): assert every survivor satisfies `q74_sc in [-0.20, +1.20]`, `0 <= q_int <= 1`, `n_Arg <= 3`, `0 RR/RXR`, `d(every_Tag_Arg, cat_Asp_or_Glu) > 5.5 Å`, and turn-proximal Face-B `Thr` retained; plus inject a synthetic `d(R1, cat_Asp) = 4.0 Å` test asserting `R1<->E_N` swap or unlock triggers cleanly.
3. **Dry Test C (`run_wave4_funnel.py` Control Calibration, `< 20 s` CPU on `work`):**
   - Run `evaluate_apo_cleft_openness()` and `check_outer_beta_edge_gatekeepers()` directly on real AF3 CIFs (`5/5` `apo1x` + top `holo`) under `work:<DATA_ROOT>/peptide_tag/r2_af3/preds/` and `wave2B_v31/`:
     - **Assert 7/7 active controls PASS:** `spy003`, `spy001_min`, `dog`, `r2`, `dnipb2`, `w2B_bb06`, `w2B_bb02` (print full raw table of all 6 cleft metrics + outer β-edge count).
     - **Assert 1/1 collapse negative control FAILS:** `dnipb1` (`cleft_rmsd_ord70_med >= 5.0 Å`).
   - Unit-test `make_periodicity_preserving_scramble()` on `T1_v2..T4_v2`: assert exact AA composition preserved, turn fixed, Face-A/Face-B sets preserved, positional identity `<= 25%`, catalytic slot moved `>= 2` residues.

---

## Section 4: Optional Paywalled Papers (`<= 4` Non-Blocking Titles)
**Launch-Blocker Verdict:** **NONE.** (All 4 patches are grounded by locally verified OA full texts + real AF3/MD controls on disk.) Optional sharpening if PI has institutional access: (1) Fukutomi 2014 (`DOI: 10.1128/MCB.01191-13`, `ETGE` SPR table), (2) Karlsson 2012 (`DOI: 10.1016/j.jmb.2012.01.042`, nNOS φ-values), (3) Pedersen 2023 (`DOI: 10.1021/acs.jmedchem.2c01803`, cyclic nNOS ITC), (4) Ciani 2003 (`DOI: 10.1021/ja030074l`, Face-B NHB `E–K` salt-bridge cooperativity).
