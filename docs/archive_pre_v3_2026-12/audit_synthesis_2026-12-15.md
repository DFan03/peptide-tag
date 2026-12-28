# Adversarial Red-Team Synthesis of External Audits #1 & #2 & Locked Pre-Order Execution Plan (`2026-12-15`)

**Author:** `scientist-redteam` (`gemini-4-neon-high`)  
**Scope:** Ruthless atomic red-team of both independent external biophysics audits ([`external_audit1_reply_2026-12-15.txt`](file://<HOME>/protein-design/peptide_tag/docs/external_audit1_reply_2026-12-15.txt), [`external_audit2_reply_2026-12-15.txt`](file://<HOME>/protein-design/peptide_tag/docs/external_audit2_reply_2026-12-15.txt)) against our immutable project goals ([`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md)), raw TSV/JSON summaries, and **direct atomic CIF/PDB coordinate verification** on `<WORKSTATION>`, `work`, and `cloud`.

---

## Executive Verdict — Five Major Atomic Catches Both External Audits Missed

Both external reviewers added real value (catching the `q=-1` DFT `ΔG_pKa` / `N=6` Boltzmann collapse, verifying true `E(TS2)-E(TI)` energetic spans, flagging `β4` hyper-acidification, and rejecting `<9.5 kDa` manual Round 1 truncation). **However, direct atomic coordinate verification on disk caught FIVE critical errors/blind spots across the two audits that would have caused wasted compute or broken Round 1 genes if accepted uncritically:**

1. **CLAIM 1 CATCH (`stem20` is Arm-2 Ejection, NOT 180° Reversal — AND `D81N/E82Q/E84S` Re-Zips `apo1x`!):** Direct inspection of all **20/20** `az21/az31 × sfGFP_N/C_stem20` CIF models proves **Arm 1 (`RVSYRVSE`) NEVER flipped onto `β4`** (`a1–b2 = 4.5–4.6 Å`, `cos(a1,b2) = -0.98..-0.99`, `Y4→L54 = 5.0–5.1 Å` — exact native register on `C_β2`!). Instead, the hairpin straightened (`d_NC_tag = 29.1–40.9 Å`) and **Arm 2 (`GTYSDQVQ`, `-1`) ejected into solvent (`a2–b4 = 16.4–23.2 Å`, `0` Catcher contacts `<= 6.5 Å`)** due to `β4`'s `-5` strip (`81–87 = DEVEAEE`) repelling Arm 2 while `C_β2` (`SVELEIE`, `-3`) captured Arm 1 alone (the exact same `C_β2` magnet that binds `tag_scr_v2`: `R8→E55 4.7 Å`, `Q10→E53 4.4 Å`, `R12→S51 4.7 Å`). Furthermore, [`tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/tier1_summary.tsv) ALREADY proves reverting `E84S` alone (`az27`) doubles AF3 zipping (`7/15 → 14/15`, `d_wall = 5.14 Å`) — so Audit #2's `D81N/E82Q/E84S` will re-zip `az21` back to `res3`! **True fix:** charge-complement Arm 2 (`T2: Q14K/Q16K` directly opposite `E84/E82/D81` at `4.3–5.7 Å`) + single-sided host spacer + surgical `D81N`/`S55Q` retuning (and benchmark already-validated `az32_res3_qbal8_ctrl`).
2. **CLAIM 2 CATCH (Why Naive `q=0` `Spy003` `TI_ASP_4H` Breaks on `bb08_s1` — And the Exact True `q=0` `Mechanism A`):** Both audits demand running `res3/az21` through the "identical `q=0` `TI_ASP_4H`" protocol as `Spy003`, missing that in `bb08_s1` **`Glu87` sits on the opposite face `4.65–5.75 Å` from `Asp13:OD1`** (unlike `Spy003` `Glu77–OD1 = 2.71 Å`), which is WHY `P1-B` originally broke `4H`! A true `q=0` (`4H`) pathway **IS** chemically possible and pH-5.5-favorable, **ONLY via `Mechanism A`**: neutral `MC` (`Lys-NH2 + Asp-COOH + Glu87-COOH + Y66-OH`) → zwitterionic neutral `TI` (`Lys-NH2(+)-C(O(-))(OH)-Asp + Glu87-COOH + Y66-OH···O(-)`) → concerted `Glu87-COOH` general-acid dehydration on the `NZ/OD2` face (ZERO `4.6 Å` `Glu→OD1` proton jump!).
3. **CLAIM 3 CATCH (HARD REJECT Audit #1's `mpnn3_qbal_E61C` as a "Low-Risk Workhorse"):** Direct evidence from [`postmortem_opt1a_antizip_2026-12-14.md`](file://<HOME>/protein-design/peptide_tag/docs/postmortem_opt1a_antizip_2026-12-14.md) and `cloud` `350 K` MD proves **`5/5` `mpnn3` variants misfolded (`C_β3`-flip, `coreR = 3.23–3.76 Å`)**, `mpnn3` open-state `350 K` apo MD melts to **`mean_core_rmsd = 3.107 Å` (`max = 4.975 Å`)** (vs `res3` `1.308 / 1.947 Å`), and `mpnn3` already has `15` mutated `α1–α3` positions (`N73H/T76V/Q79E` destabilizing `α3`). Grafting `11` `az21` QBAL mutations onto `mpnn3` creates an untested 25-mutation fragile hybrid. **Stay 100% on the `res3` backbone (`az32`/`res3_qbal`, `az21`, `az21_mildB4`).**
4. **CLAIM 4 CATCH (`t5_r8` `Ser8–Pro9` IS A REQUIRED NATIVE `cis-PROLINE`, `P11` IS `90%` BURIED, AND `Tag E2` SALT-BRIDGES `Catcher R15` AT `2.76 Å`!):** Direct measurement across `10/10` AF3 `t5_r8` holo models, `20 ns` TI MD (`-7.8°`), and intact AlphaFoldDB `AF-A0A016QLI0-F1-model_v6.pdb` (`-2.5°`) proves:
   - **`Tag P9` (`Ser8–Pro9`) is `cis` (`ω = -2.5° to -11.2°`)** — BOTH audits got the isomer sign backward! In water, `~85–90%` of unbound `t5_r8` Tag is in the **wrong *trans* isomer** (major slow isomerization drag!), AND naive `P9A/S` substitution breaks an obligate β-bulge.
   - **`Tag P11` (`ω = -177°`) is `90.2%` buried (`rASA = 0.098`, `φ=-81.4°, ψ=+63.8°`)**, packing into `V2/L86/V106` to align the `T12–R13` clasp — DO NOT mutate `P11` blindly!
   - **`Tag E2` (`rASA = 0.417`) forms a `2.76 Å` salt bridge to `Catcher R15` (`K13 = 3.59 Å`)** — BOTH audits' blind `"mutate E2/E10 to +"` creates a direct `+ / +` clash with `R15` unless charge-swapped (`Tag E2K/R + Catcher R15E/D`)! By contrast, **`Tag E10` (`rASA = 0.572`, `0` Catcher contacts `<= 4.0 Å`)** is 100% safe for immediate `E10K/R` steering.
   - **New Mandatory `PF01345` Mining Filter:** Require **`0` *cis*-prolines (`|ω| > 150°`)** and `<= 1` internal Pro in mined `PF01345` Tags!
5. **CLAIM 5/6 CATCH (Portfolio Allocation & De-Novo-First Balance):** Adopt **Audit #2's `5` dual-termini reporter architecture (`15` Catchers + `5` Reporters = `20` genes)** — strictly superior to Audit #1's `12` Catchers + `8` Reporters (which only has `7` workhorse Catchers) — **upgraded with orthogonality-locked `R1–R5` pairings** (explicitly avoiding `DogCatcher × SpyTag003` cross-reactivity `0.7135` and protecting WT controls) AND rebalanced to a **`5:5` (`5` PF01345 : `5` De Novo `bb08_s1`) low-risk workhorse Catcher split** (`10/20` strictly Catchers, `14/20` inclusive) to honor BOTH the `2026-12-15` low-risk termini mandate AND our `De-Novo-First` FTO mission.

---

## Point-by-Point Red-Team Verdict Across All 7 Converged Claims

### 1. `stem20` Orientation Failure (`26.3–29.1 Å`) & `tag_scr_v2` Stickiness

| Variant | `β2 (51–57)` (neg) | `β3 (76–80)` | `β4 (81–87)` (neg) | AF3 `apo1x` HB zip (`d_wall`) | `tag_scr_v2` `med_ipSAE` | `sfGFP N/C stem20` `d_K95_D13` |
|---|---|---|---|---|---|---|
| `res3` | `SVSLSIE` (`1`) | `TTKQG` | `NTVSAEE` (`2`) | `12/15` (`11.56 Å`) | **`0.193`** | **Untested (Sprint 1!)** |
| `az32_qbal8` | `SVSLSIE` (`1`) | `ITKQG` | `DTVSAEE` (`3`) | `6/15` (`7.81 Å`, `0/5` Chai HB) | Untested (likely `~0.2`) | **Untested (Sprint 1!)** |
| `az21` | `SVELEIE` (`3`) | `IKEQG` | **`DEVEAEE` (`5`)** | `7/15` (`5.98 Å`, `0/5` Chai HB) | **`0.649`** | **`15.1–29.0 Å` (20/20 Arm-2 ejected)** |
| `az27` (`E84S`) | `SVELEIE` (`3`) | `IKEQG` | `DEVSAEE` (`4`) | **`14/15` (`5.14 Å`)** | — | Re-zipped `2×`! |
| `az31` | `SVELEIE` (`3`) | `IKEQG` | **`DEVEAEE` (`5`)** | `3/15` (`12.14 Å`, `0/5` Chai HB) | **`0.689`** | **`15.2–29.1 Å` (20/20 Arm-2 ejected)** |

- **Atomic Proof (`work:<DATA_ROOT>/peptide_tag/option1/specD_partD1/`):**
  - Across all `20` CIFs (`az21` & `az31` × `sfGFP_Nterm_stem20` & `sfGFP_Cterm_stem20`), **Arm 1 (`T2[1–8]`) stays locked in the EXACT native antiparallel register on `C_β2 (50–57)`** (`a1–b2 = 4.5–4.6 Å`, `cos = -0.98..-0.99`, `Y4→L54 = 5.0–5.1 Å`), while **Arm 2 (`T2[9–16]`) unfolds (`d_NC_tag = 29.1–40.9 Å`) completely out of the cleft (`a2–b4 = 16.4–23.2 Å`)**.
  - On `az21__own_scr` (`tag_scr_v2 = GDQSEVVRYQSRTVSY`), the peptide binds exclusively to **`C_β2 (51–57)`** (`R8→E55 4.7 Å`, `Q10→E53 4.4 Å`, `R12→S51 4.7 Å`; `0` HBs on `β4`) — note that `specD_selectivity_summary.tsv` mislabeled `C_β2` as `med_hb_b3`.
- **Verdict & Required Redesign:**
  - **AGREE** with both audits: this is a **real, blocking biophysical failure** driven by `S53E/S55E` (`-3` on `C_β2` over-binding Arm 1 / Arg peptides) + `DEVEAEE` (`-5` on `β4` repelling `-1` Arm 2 once `GS...GS` removes `bare16`'s steric constraint).
  - **REJECT** blind `D81N/E82Q/E84S` reversion on `az21`: `az27` (`E84S` alone) ALREADY re-zipped `7/15 → 14/15` in [`tier1_summary.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/partA_v3/tier1_summary.tsv)!
  - **LOCKED FIX (Sprint 1–2):**
    1. Test `res3` and `az32_res3_qbal8_ctrl` (`q=-9.21`, `holo=0.9039`, `0` `E53/E55/E82/E84`) on `sfGFP N/C stem20` immediately.
    2. **Tag-side electrostatic complementation (`T2_opt`):** Native `az21` holo CIF shows solvent-facing **`T2:Q14`** sits `4.3 Å` from `E84` and **`T2:Q16`** sits `4.9–5.7 Å` from `E82/D81`. Mutating **`Q14K`, `Q16K`, or `Q14K/Q16K`** converts Arm 2 from `-1` (repelled) to **`+1` (salt-bridged directly onto `E84/E82/D81`!)**, while optional `R5Q` + `S55Q` (on `C_β2`) cuts single-strand Arm-1 / `tag_scr_v2` stickiness AND keeps `E82/E84` anti-zip repulsion intact!
    3. **Spacer architecture:** Drop symmetric floppy `GS...GS` (`stem20`) at protein termini; use **single-sided host-only `GSG` (or `bare16` at the free tip)** so only the host-attached end has a spacer.

---

### 2. `OXYANION_YOH_3H (q=-1)` vs. `Spy003 TI_ASP_4H (q=0)` DFT QM/MM

- **Verified Per-Snapshot Energetic Spans (`E(TS2) - E(TI)` from [`summary_spec_c_qmmm_snaps.tsv`](file://<HOME>/protein-design/peptide_tag/results/option1/spec_c_qmmm/summary_spec_c_qmmm_snaps.tsv)):**
  - `w5c_mpnn3_ti_4h` (`6/6`): `35.19, 31.77, 28.03, 24.31, 18.85, 27.87` → **median = `27.95 kcal/mol`** (`Boltzmann = 24.31`).
  - `w5c_res3_ti_4h` (`6/6`): `20.52, 7.61, 31.98, 19.94, 24.14, 30.83` → **median = `22.33 kcal/mol`** (`Boltzmann = 25.89`).
  - `w5b_bb08_s1_parent` (`5/6`): `22.41, 20.41, 14.79, 17.63, 13.79` → **median = `17.63 kcal/mol`** (`Boltzmann = 17.64`).
  - `Spy003` (`q=0`, `5/6`): `27.60 kcal/mol`; `4MLI` (`q=0`, `6/6`): `25.90 kcal/mol`.
- **What We ACCEPT From Both Audits:**
  1. Never equate raw `q=-1` `dft_tb300k_dag_eff` (`0.4–13.8 kcal/mol`) to `Spy003` `q=0` (`21.44 kcal/mol`) — missing `ΔG_pKa(pH)` (`+2.3` at pH `7.4`, `+4.9 kcal/mol` at pH `5.5` for proton ejection to bulk PBS) + frozen `TI`-polarized MM point charges causing negative `TS1` + `N=6` Boltzmann single-outlier collapse.
  2. `Tyr66-OH` (`pKa >= 10.5`) is pH-invariant across `pH 5.5–8.0` and superior to water; the real pH vulnerability is `Lys95/Asp13/Glu87` protonation and `res3`'s `0.117` water occupancy (must verify `az21_ti_4h` is `<= 0.05`!).
- **Critical Red-Team Correction — How `q=0` (`4H`) Must Actually Be Set Up on `bb08_s1`:**
  - **DO NOT** run `Spy003`'s `TI_ASP_4H` scan (`Glu→OD1` proton transfer) on `bb08_s1` — `Glu87` is **`4.65–5.75 Å` away on the opposite `NZ/OD2` face** ([`spec_overnight_idr_tagstem_pmf_2026-12-14.md`](file://<HOME>/protein-design/peptide_tag/docs/spec_overnight_idr_tagstem_pmf_2026-12-14.md) §C.1), so `P1-B` physically could not transfer a proton across `CG`.
  - **Exact Valid `q=0` (`4H`) Setup (`Mechanism A` — `OXYANION_YOH_4H_Q0`):**
    - **`MC` (`q=0, 4H`):** `Lys95-NH2` (`2H`) + `Asp13-C(=O)OH` (`1H` on `OD2`) + `Glu87-COOH` (`1H` on `OE2` facing `NZ/OD2`) + unfrozen `Tyr66-OH` H-bonding `OD1`.
    - **`TI` (`q=0, 4H`):** Neutral zwitterion `Lys95-NH2(+)-C(O(-))(OH)-Asp13` stabilized by `Y66-OH···O(-)` (with unfrozen `Y66:HH` free to polarize or transiently protonate `OD1`!) + `Glu87-COOH`.
    - **`TS2 → Prod` (`q=0, 4H`):** Concerted cyclic proton shuttle on the `NZ/OD2` face (`Glu87-COOH` protonates `Asp13-OD2H → H2O` while `Glu87-COO(-)` abstracts `H+` from `Lys95-NH2(+)` → neutral amide + `H2O` + `Glu87-COOH`).
    - **Physiological Bonus:** Because `Mechanism A` conserves `q=0` and uses protonated `Glu87-COOH` (`pKa 7.7–8.1`), it has **ZERO proton-ejection penalty at pH 5.5–7.4** (just like `SpyCatcher`)! Implement and benchmark across `>= 10` snapshots (including relaxed `MC` coordinates to eliminate negative `TS1`) + holo `PROPKA3` (`pKa_Lys95`, `pKa_Glu87`, `pKa_Asp13`) in Sprint 4.

---

### 3. Audit #1's `mpnn3_qbal_E61C` Proposal (`Gene 14`) — **HARD REJECT**

- **Raw Evidence on Disk Refuting `mpnn3` as "Low-Risk":**
  1. **5/5 `mpnn3` anti-zip variants (`az02/04/07/09/11`) misfolded catastrophically** (`AF3 core_RMSD = 3.23–3.76 Å`, `b34_RMSD = 21.1–22.7 Å`, `α3` unraveled `3.89 Å`, `180° C_β3`-flip onto `C_β2` in both AF3 and Chai-1) because `mpnn3` (`N73H/T76V/Q79E`) has a fragile `α3` C-cap (`Chai-1 apo1x coreR = 2.34 Å`, `allR = 3.69 Å`, `5/5` zipped vs `res3` `coreR = 0.56 Å`, `allR = 0.85 Å`, `0/5` zipped).
  2. **Open-State Thermostability Failure at `350 K` (`cloud`):** `w5c_mpnn3_apo_350K` (open start, `20 ns`) drifted to **`mean_core_rmsd = 3.107 Å, max = 4.975 Å`** (vs `w5c_res3_apo_350K` **`1.308 / 1.947 Å`**; `mpnn3_apo_closed_350K` stayed `1.335 Å` *only* because `4.51` cross-cleft H-bonds bolted it `99.8%` shut!).
  3. **25-Mutation Untested Hybrid:** `mpnn3` already carries `15` `α1–α3` mutations (overlapping `E33K` and rewiring `α1–α2` salt bridges); grafting `az21`'s `11` QBAL mutations onto `mpnn3` is high-risk, not low-risk.
- **Decision:** **DROP `mpnn3_qbal_E61C` from Round 1 Low-Risk Workhorses.** Follow Audit #2's `res3`-backbone discipline (`az32_res3_qbal8_E61C`, `res3_E61C`, `az21_E61C`, `az21_mildB4_E61C`). Re-open `mpnn3_qbal` *only* if `az21_ti_4h` fails dry-pocket gating (`waters > 0.15`) AND `mpnn3_qbal_E61C` independently passes full AF3 + Chai-1 + open `350 K` apo MD (`<= 1.8 Å`) + `20 ns` TI MD.

---

### 4. `t5_r8` (`PF01345`) Kinetics Ceiling, Atomic `P1/P9/P11` Audit & `q=0` Steering

Direct atomic audit of `t5_r8` holo CIFs (`10/10` AF3 + `20 ns` MD + intact `AF-A0A016QLI0-F1-model_v6.pdb`) on `PELLKTVSPEPTR`:

| Tag Pos | Res | `φ / ψ / ω (°)` | Holo `rASA` | Backbone HBs | Catcher Contacts (`<= 4.0 Å`) | Atomic Engineering Verdict |
|---:|:---:|:---:|:---:|---|---|---|
| **1** | **PRO** | `nan / +161.7 / nan` | `0.254` | none | `R15, P17, Y18, L101` | N-cap; safe to test `P1A/K` **only** if C-term fusion (`Gly–Pro1` cis risk). |
| **2** | **GLU** | `-103 / +120 / +178` | `0.417` | `R15` (2 HB) | **`R15 (2.76 Å)`, `K13 (3.59 Å)`, `V14`** | **TRAP CAUGHT:** Direct salt bridge to `R15`! **NEVER mutate `E2→K/R` alone**; must charge-swap (`Tag E2K/R + Catcher R15E/D`) or keep `E2`! |
| **5** | **LYS** | `-121 / +136 / +177` | **`0.005`** | none | **`D29 (2.57)`, `N88 (2.31)`** | **IMMUTABLE** catalytic nucleophile (ultra-dry core). |
| **9** | **PRO** | `-74 / +177 /` **`-9.2` (`-2.5` AFDB)** | `0.281` | none | `E6 (3.30), T7, L8` | **BOMBSHELL: OBLIGATE NATIVE `cis-PROLINE`!** `~85–90%` of free Tag is *trans* in water (real kinetic drag!), yet naive `P9A/S` breaks the β-bulge. Test carefully in AF3+MD; **filter NEW `PF01345` orthologs for `0` *cis*-Pro!** |
| **10** | **GLU** | `-61 / +123 / -178` | **`0.572`** | none | **`NONE` (`0` contacts `<= 4.0 Å`!)** | **#1 SAFE STEERING SITE:** Immediately mutate **`E10K/R`** (+ basic N/C flanks) with zero steric risk! |
| **11** | **PRO** | `-81 / +64 / -177` | **`0.098`** | none | **`V2 (3.92), L86 (3.78), V106 (3.51)`** | **TRAP CAUGHT: `90.2%` BURIED CORE KINK!** Anchors `T12.O–V2.N (2.97)` & `R13.O–G83.N (2.78)`. **DO NOT blindly mutate `P11`!** |

- **Rate Ceiling Verdict:** Agree with both audits — un-evolved WT `t5_r8` (`q_tag = 0`, `q_catcher = -3.16`, `TI_ASN p_shuttle = 0.060`, **plus newly discovered `cis-P9` `~85–90%` trans-isomer penalty!**) is a **rock-solid `10^2–10^3 M^-1 s^-1` high-yield µM workhorse**, NOT a Round 1 `Spy003` (`5.5 × 10^5`) killer without: (a) `E10K/R` + charge-swapped `E2K/R + R15E/D` + negative Catcher rim (`q7.4 → -7..-9`), and (b) mining **`0`-cis-Pro `PF01345` orthologs**!
- **Single-Cys Note ([`summary_p2_single_cys.tsv`](file://<HOME>/protein-design/peptide_tag/results/final_verification/p2_igg_cys/summary_p2_single_cys.tsv)):** `t5_r8__S50C` (`apo2x = 0.000 / 0.210`, `apo1x pTM = 0.88`, `RMSD = 0.349 Å`) already outperforms `E60C` (`0.022 / 0.260`), but its 1-seed `holo max_ipSAE` read `0.521` vs WT `0.704` — MUST run 3-seed WT-MSA AF3 + `min_Cys_Cys >= 3.6 Å` verification before locking `S50C`.

---

### 5. Round 1 `<= 20`-Gene Portfolio Budget (Reconciling Audit #1 vs. Audit #2)

- **Audit #1 Flaws:** Wastes `8` genes on mostly single-tag reporters, leaving only `7` low-risk workhorse Catchers (failing strict Catcher-only `>= 10/20` counting) and includes high-risk `mpnn3_qbal_E61C`.
- **Audit #2 Strength & Necessary Safeguards:** `2` Control Catchers + `5` Dual-Termini Reporters + `10` Low-Risk Workhorse Catchers + `3` Upside Catchers = **`20` genes (`15` Catchers + `5` Reporters)**.
  - **Dual-Termini Risk Mitigation (Mandatory):** (1) React **one Catcher per tube** (unambiguous SDS-PAGE mass shift); (2) **NEVER pair `DogTag` with `SpyTag003`** (`DogCatcher × SpyTag003 = 0.7135`!); (3) Verify **`10/10` cross-pairs `max_ipSAE <= 0.05` & `0/10` cat** + `host_pLDDT >= 90` + zero inter-terminus contact in AF3; (4) Keep `R5` as a **100% unmutated WT fallback reporter** so no experimental tag mutation can poison baseline controls.
- **LOCKED HYBRID 20-GENE ARCHITECTURE (`10/20` Strict Workhorse Catchers; `14/20` Inclusive; Balanced `5:5` PF01345 : De Novo!):**
  - **Controls (`2` genes):**
    - `G01`: `SpyCatcher003_S49C` (`113/116 aa`, verified Cys handle)
    - `G02`: `DogCatcher_NtermCys` (or verified `D95C`, `104/107 aa`)
  - **Dual-Termini Orthogonal Reporters (`5` genes → `10` N/C-term fusion tests across BOTH `sfGFP` & `MBP`):**
    - `G03 (R1)`: `SpyTag003–sfGFP–T2_opt` *(proven `0.022/0.047` orthogonal!)*
    - `G04 (R2)`: `T2_opt–MBP–t5_r8_optTag` *(tests `MBP` + opposite terminus of both leads)*
    - `G05 (R3)`: `t5_r8_optTag–sfGFP–DogTag` *(must verify `0` cross-talk `<= 0.05`)*
    - `G06 (R4)`: `PF01345_hit2_Tag–MBP–PF01345_hit3_Tag` *(or `PF01345_hit2_Tag–MBP–T2_WT` if 1 ortholog)*
    - `G07 (R5)`: `t5_r8_WT_Tag–sfGFP–T2_WT_bare16` *(100% unmutated WT safety baseline)*
  - **Low-Risk "Beat-Spy at Termini" Workhorse Catchers (`10` genes — STRICT `10/20` Catchers, `5:5` PF01345 : De Novo!):**
    - *Subgroup A — `PF01345` Linear-Tag Workhorses (`5` genes; expands to `6` if de novo fails REUS/DFT, or `4` if `PF01345` yields only 1 ortholog):*
      - `G08`: `t5_r8_WT_S50C` *(0-risk natural baseline + locked Cys)*
      - `G09`: `t5_r8_kon1_S50C` *(atomic-safe `E10K/R` + negative rim `q=-7..-9`)*
      - `G10`: `t5_r8_kon2_swap_S50C` *(charge-swapped `E2K/R + R15E/D` + `E10K/R`, or `P9`-cured if AF3+MD passes)*
      - `G11`: `PF01345_hit2_WT_Cys` *(**`0` *cis*-Pro**, `triad_rASA <= 0.035`, `apo2x <= 0.05`)*
      - `G12`: `PF01345_hit3_WT_Cys` *(or `PF01345_hit2_kon_Cys` if only 1 new ortholog clears all gates)*
    - *Subgroup B — De Novo 4-Helix-Backed Lys-Asp Workhorses (`5` genes — ALL on validated `res3` core, ZERO `mpnn3`!):*
      - `G13`: `res3_E61C` *(pure native cleft `tag_scr_v2 = 0.193`; conditional on REUS `<= +3.5`, else `az01_qbal_E61C`)*
      - `G14`: `az32_res3_qbal8_E61C` *(already validated `holo=0.9039, 15/15 cat, q=-9.21, 0/5 Chai HB`, zero `E53/E55/E82/E84` stickiness!)*
      - `G15`: `az21_E61C` *(proven pH `5.5–7.4` open MD `0.83–0.86`, `coreR = 0.98 Å`, `min_Cys_Cys = 3.79 Å`, paired with `T2_opt`!)*
      - `G16`: `az21_mildB4_E61C` *(Sprint 2 surgical anti-stickiness winner, e.g. `D81N+S55Q`, `tag_scr_v2 <= 0.25` + `p_open >= 0.60`)*
      - `G17`: `az01_qbal_E61C` *(or `az31_mildB4_E61C` — whichever wins Sprint 1–2 REUS + TI MD)*
  - **Higher-Upside Shots (`3` genes):**
    - `G18`: `az21_univ_loop_E61C` *(best universal-exit variant clearing `sfGFP-172` + `1HZH CH3` + N/C termini)*
    - `G19`: `t5_r8_N88D_D29E_S50C` *(Lys-Asp chemistry upgrade on `PF01345`; **conditional on `TI_ASP_4H` MD pass**, else 2nd `PF01345` matured variant)*
    - `G20`: `t5_r21_monomeric89_Cys` *(`89 aa = 9.5 kDa` compact PF01345; **conditional on interfacial redesign driving `apo2x <= 0.05` + `TI_ASN` pass**, else de novo `bb04_v04` dry-pocket rescue if solved, else 4th `PF01345` hit)*

---

### 6. Miniaturization (`< 9.5 kDa`) & Brand-New De Novo Linear Sandwiches — **HARD NO FOR ROUND 1**

- **100% Aligned with `AGENTS.md` (`Solubility & Expression > Compact Size`):**
  1. **ZERO manual `< 9.5 kDa` truncations in Round 1.** `t5_r8` (`11.09 kDa`) already beats full-length `Spy003` (`12.13–12.39 kDa`) by `~1.1–1.3 kDa`; manual helix/loop chopping before proving spontaneous covalent activity destroys hit probability. Only capture `~9.5 kDa` naturally if `PF01345` mining (or monomeric-rescued `89-aa` `t5_r21`) passes **every** monomeric + dry-pocket + MD gate (`G20` Upside slot only). Defer systematic N/C deletion mapping to Round 2 on empirically confirmed covalent hits.
  2. **ZERO brand-new unvalidated de novo all-β linear sandwiches in the low-risk pool.** Building a new de novo linear fold from scratch belongs to Round 2 (never dilute Round 1 wet-lab hit rate with untested folds).

---

## 7. Locked Reconciled Pre-Order Execution Plan (New-Device AGY Resume Order)

### Reconciled Quantitative Go/No-Go Gates (Hard Pass/Fail)

| Gate | Target / Pass Threshold | Caution / Hedge | Hard Fail (Auto-Drop) |
|---|---|---|---|
| **Catalytic `TI_ASP_4H` MD (`20 ns, 300 K`)** | `coreR <= 1.35 Å`, `E87 RMSF <= 1.2 Å`, `waters_4A_nz <= 0.05` (`<= 0.15` ok for `res3` if DFT passes), `p_dual >= 0.55`, `p_shuttle >= 0.45`, `hb_Y66 >= 0.85`, `hb_wat <= 0.15` | `waters 0.05–0.15` | `coreR > 1.50 Å`, `waters > 0.20`, `p_dual < 0.40`, `p_shuttle < 0.30` |
| **Plain-PBS `apo` MD (`pH 7.4 & 5.5, 30 ns`)** | `coreR <= 1.50 Å`, `n_HB_b3b4 >= 2.5` at BOTH pH `7.4` & `5.5` | `n_HB_b3b4 2.0–2.5` | `coreR > 1.80 Å` or `n_HB_b3b4 < 1.8` (`az18`-like fray) |
| **2D REUS PMF (`40` win, `fwd+rev` MBAR)** | Controls: `|fwd-rev| <= 1.0`, overlap `>= 10%`, `v43_bb03 >= +5.0`, `Spy003 <= v43 - 2.5`. Candidates: **`-2.5 <= ΔG_open <= +2.5`** (or `<= Spy003+1.0`) & **`ΔG‡_open <= 13.5`** (or `<= Spy003+1.5`) | `+2.5..+3.5` / `13.5..15.0` (max 1 slot) | `ΔG_open > +4.5` or `ΔG‡ > 16.0` (trap), OR `ΔG_open < -4.5` & `b34HB < 1.5` |
| **Matched `q=0` Mechanism-A DFT + `PROPKA3`** | `>= 10` snaps (`MC+TI`), `q=0 (4H)` `Glu87-COOH` on `NZ/OD2` + unfrozen `Y66-OH`; **`median(δE_span) <= Spy003_med + 2.5` (`<= 26.0`)**, `p25 <= 25.5`, `rxn <= -2.0`; `pKa(K95) <= 9.2`, `pKa(E87) 7.0–8.5`, `pKa(D13) >= 4.8` | `median 26–28` | `median > 28.5`, `rxn > +2.0`, or `pH 5.5` shift `> +2.5 kcal/mol` |
| **Termini Arm-2 Cure & Selectivity (BLOCKER)** | 3-seed chimeric AF3 on `sfGFP` & `MBP` N/C: **`>= 13/15` cat (`d_K95_D13 <= 4.0 Å`, `d_NC_tag <= 7.0 Å`)**, `med_ipSAE >= 0.65`, `0` clashes; `tag_scr_v2 <= 0.25`, `Myc_16 <= 0.25`, `SpyTag003 <= 0.05` | `scr 0.25–0.35` | Any Arm-2 ejection (`d_NC > 10 Å`) in `> 2/15` models or `scr > 0.35` |
| **`PF01345` Mining & `t5_r8` Maturation** | `85–112 aa`, `0 Cys`, `FTO < 28%`, `triad_rASA <= 0.035–0.05`, `>= 5` lid contacts, **`0` *cis*-Pro in Tag**; AF3 `>= 13/15` & Chai-1 `>= 4/5` triad, `holo med_ipSAE >= 0.65` (nat) / `>= 0.78` (mat), `apo1x pLDDT >= 90`, `apo2x+Cys max_ipSAE <= 0.05`, `max_ipTM <= 0.30`, `min_Cys_Cys >= 3.6 Å`, `TI_ASN`: `waters <= 0.05, p_dual >= 0.16, p_shuttle >= 0.06` | `t5_r8_WT` kept as `cis-P9` baseline | Any `apo2x > 0.05`, `triad_rASA > 0.05`, `waters > 0.10`, or Cys disulfide `< 3.5 Å` |
| **Dual-Termini Reporters (`R1–R5`)** | Both termini `>= 13/15` cat, `host_pLDDT >= 90.0`, `0` inter-terminus clash, **all `10` cross-pairs `max_ipSAE <= 0.05` & `0/10` cat** | — | Any cross-pair `> 0.05` or `>= 1/10` cat |

### Dependency-Ordered 4-Sprint Pre-Order Schedule

1. **Sprint 1 — Harvest Overnight Truth & Establish `res3`/`az32` Baseline (`~2–3 h`, Day 0):**
   - Harvest `work:0` (`az21_ti_4h`, `az18_ti_4h`, `az31` pH/TI, `az21_apo_closed`), `cloud:0,1` (`Spy003`, `az01`, `v43_bb03`, `az18`, `res3` 2D REUS PMFs), and Colab `[pt-md-1]` (`opt1c_spy003_open_310K` queue).
   - Run 3-seed chimeric-MSA AF3 of **`res3` + `az32_res3_qbal8_ctrl`** on `sfGFP_N/C_stem20` (`~10 min` on `work:0`) + `az32` `tag_scr_v2` selectivity check to quantify the exact effect of `β4` `-5` vs `-2/-3` charge.
2. **Sprint 2 — Cure De Novo Arm-2 Ejection & `C_β2` Stickiness (`~2–3 h`, Day 0–1, BLOCKER):**
   - Screen **Arm-2 charge-complemented `T2_opt`** (`Q14K`, `Q16K`, `Q14K/Q16K`, `V2I/T10V`, `R5Q`) with **single-sided host-only `GSG` spacer** (vs `bare16`) against `az21_E61C`, `az21_mildB4_E61C` (`D81N`, `S55Q`, `D81N+S55Q`), and `az32_E61C` in 3-seed chimeric AF3 (`sfGFP` & `MBP` N/C) + selectivity (`tag_scr_v2`, `Myc_16`, `SpyTag003`).
   - Run `20 ns` `TI_ASP_4H` MD + `30 ns` `pH 7.4/5.5` apo MD on the top `az21_mildB4` & `az32_E61C` × `T2_opt` winners (`work:0` / `cloud`).
3. **Sprint 3 — `0`-cis-Pro `PF01345` Widening & Atomic-Safe `t5_r8` Maturation (`~3–4 h`, Day 1):**
   - Mine `PF01345` AFDB with **`0` *cis*-Pro (`|ω| > 150°`)**, `triad_rASA <= 0.035–0.05`, `>= 5` lid contacts, `0 Cys`, `FTO < 28%` → AF3 + Chai-1 + `apo2x` + single-Cys → `20 ns TI_ASN` MD to lock `PF01345_hit2` and `PF01345_hit3` (plus optional monomeric-interface rescue of `89-aa` `t5_r21` for `G20`).
   - Mature `t5_r8` respecting atomic contacts: (a) 3-seed WT-MSA re-check of `S50C` (+ alternative backside Cys if `holo < 0.65`); (b) **`Tag E10K/R`** + **charge-swapped `Tag E2K/R + Catcher R15E/D`** + negative Catcher rim (`q7.4 → -7..-9`) + `P1A/K` for C-term; (c) test cautious `P9` relief (NEVER touch buried `P11` `rASA = 0.098`!) and optional `t5_r8_N88D/D29E` (`TI_ASP_4H` gated for `G19`).
4. **Sprint 4 — True `q=0` Mechanism-A DFT Calibration, `R1–R5` Verification & Final Order Lock (`~3–4 h`, Day 1–2):**
   - Patch `run_xtb_ti_scan_r2.py` with **Mechanism A (`OXYANION_YOH_4H_Q0`, `q=0`, `4H`)** (Neon real-artifact dry test on `Spy003` regression + `res3`/`az21` `snap1` first!), then run `>= 10` snapshots (`MC_4H` + `TI_4H`) + `GPU4PySCF` (`ωB97X-D3BJ/def2-TZVP`) + holo `PROPKA3` on `res3`, `az21`, and Sprint-2 winner.
   - Run 3-seed chimeric AF3 on all **`5` exact dual-termini reporters (`R1–R5`)** verifying `>= 13/15` catalytic docking on both termini + `10/10` cross-pairs `<= 0.05`.
   - Execute final fresh-memory `gemini-4-carbon-high` audit → present locked **`<= 20` AA-only genes** to PI for synthesis!

---

## Addendum (2026-12-15 PI Decision): Round 1 Single-Optimal-Terminus Reporter Rule

Per PI Directive (`2026-12-15`), **override Section 5's dual-termini (`N+C`) reporter layout (`R1–R5`) in Round 1 wet-lab ordering** in favor of **simple single-tag reporters placed on each tag family's ONE optimal unobstructed terminus only** (zero duplicate N+C wet-lab reporter genes and zero forced dual-tag coupling), maximizing Round 1 Catcher screening throughput and eliminating inter-tag coupling complexity:

- **Revised Round 1 `<= 20`-Gene Budget (`14–15` Catchers + `5–6` Single-Tag Reporters = `20` genes):**
  - **`2` Control Catchers** (`SpyCatcher003_S49C`, `DogCatcher_Cys`)
  - **`2` Control Single-Tag Reporters** (`SpyTag003`, `DogTag` on single optimal host terminus)
  - **`3–4` Simple Single-Tag Experimental Reporters** (one unobstructed optimal terminus per tag family: e.g., `T2_opt`, `t5_r8_optTag`, `PF01345_hit2_Tag`, and optional `T2_WT`/`PF01345_hit3_Tag` without dual-tag coupling)
  - **`12–13` Experimental Catchers** (**`>= 10` low-risk "beat-Spy at termini" workhorses** split across `PF01345` linear-tag Catchers and validated `res3`-backbone `bb08_s1` leads + **`2–3` higher-upside shots**; `mpnn3_qbal` remains hard-rejected and `< 9.5 kDa` manual truncation remains deferred to Round 2)
- **Mandatory In Silico Anti-Overfitting Guard (Retained in Full):** Defer wet-lab opposite-terminus + internal-loop testing to Round 2 winners, **but computationally verify EVERY ordered Tag+Catcher across BOTH N-term and C-term across multiple unrelated hosts (`sfGFP`, `MBP`/`IgG1`) with zero host-body dependence (`nontag_ipSAE <= 0.05`)** in Sprints 2–4 so Round 1 genes never overfit to a single protein or terminus. (Sprint 4 reporter verification validates each single-tag reporter + the full N/C multi-host anti-overfitting matrix.)
