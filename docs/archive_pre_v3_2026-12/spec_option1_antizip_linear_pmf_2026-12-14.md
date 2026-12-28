# Locked Scientific & Dry-Test Specification — Option 1: Staged Anti-Zip, Track-5 Linear Backups, Bidirectional Apo MD & Corridor 2D REUS PMF

**Date:** `2026-12-14`  
**Author:** `Scientist` (`sci-opt1`, `gemini-4-neon-high`)  
**Status:** `LOCKED — CODER-READY`  
**Scope:** Executable blueprint for PI-approved **Option 1** across `work:0` (A100 80GB) and `cloud:0,1` (2× RTX 4090; `cloud:2,3` untouched).  
**Primary Ground-Truth Evidence Inspected Directly on Disk:**
- `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_{mpnn3,res3,res1}_*__{holo,apo1x}/`
- `work:<DATA_ROOT>/peptide_tag/wave5c_v52/chai1/preds/w5c_arm2B_s1_{mpnn3,res3,res1}_*__apo1x/`
- `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/tB_B2_s3_T_inv_2_v04__{holo,apo1x}/`
- `work:<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_{holo,apo}_{spy003,dog}/`
- `cloud:<DATA_ROOT>/peptide_tag/r2_md/{wave5c_superstar_inputs,v43_bb03_inputs,bb04_inputs,inputs,run_gpu0_wave5c_chain.sh}`
- `<HOME>/protein-design/peptide_tag/results/wave5c_v52/wave5c_final_portfolio.tsv`
- `<HOME>/protein-design/peptide_tag/results/track5_natural_backup/{pfam_candidates_v21.tsv,summary_track5_af3.tsv}`

---

## Executive Queue & Compute Allocation Summary

| Track / Stage | Target GPU | Est. Wall Time | Dependency / Priority |
|---|---|---|---|
| **PART A:** 12 Anti-Zip `bb08_s1` Mutants (AF3 + Chai-1) | `work:0` (A100) | `~1.5–2.5 h` (Tier 1) + `~1.5 h` (Tier 2 survivors) | Start immediately after `P1-B` DFT finishes (`~45–75 min`) |
| **PART B:** 14 Unfolded Track-5 Linear Backups (`t5_r9..t5_r22`) | `work:0` (A100) | `~1.5 h` (Tier 1 `14×3`) + `~1.0 h` (Tier 2 top 4–6) | Run right after Part A Tier 1 (or interleaved on `work:0`) |
| **PART C:** Stage (i) Bidirectional Unbiased `apo` MD (`dt = 2.0 fs`) | `cloud:1` (+ freed `cloud:0`) | `~8–12 h` total across 2× RTX 4090s | Start on `cloud:1` as soon as `w5_s3_inv2_ti_4h_rep1` finishes (`~2.1 h`) |
| **PART D:** Stage (ii) Corridor 2D REUS PMF (`4 fs HMR`) | `cloud:0,1` (2× RTX 4090) | `~10–12 h` per system (`40` win × `20 ns`) | Trigger for Stage (i) hysteresis systems + mandatory controls (`v43_bb03`, `Spy003`, `bb04_v04`, `Dog`) |

> **Immediate `cloud:0` Queue Optimization (`run_gpu0_wave5c_chain.sh`):** **DROP all 4 pending `w5c_res1` jobs** (`w5c_res1_mc_4h`, `w5c_res1_ti_4h`, `w5c_res1_apo` 310K/350K) from `cloud:0`. Atomic ensemble audit proved `res1` (`V86T/A91E`) is `15/15` AF3 + `5/5` Chai-1 (`100%`) zipped shut in `apo1x` (`d_wall = 4.55–7.47 Å`, up to `7` cross-HBs) and is strictly dominated by `mpnn3`, `res3`, and Part A anti-zip variants. Dropping `w5c_res1` recovers **`~6–7 h`** on `cloud:0` for Stage (i)/(ii).

---

## PART A — Fast `work:0` Batch: Opposing `C_β2 / C_β4` Anti-Zip Mutants on `bb08_s1`

### A.1 Verified Parent Sequences & Atomic Structural Map (1-Based Residue Indices)

> **CRITICAL TAG SEQUENCE CHECK:** Both `w5c_arm2B_s1_mpnn3_E86_Q91_T2` (`mpnn3`) and `w5c_arm2B_s1_res3_E86_Q91_T2` (`res3`) use catalytic Tag **`T2` (`T_std_2`) = `RVSYRVSEGTYSDQVQ` (`16 aa`, catalytic `D13`)** — verified directly in `wave5c_final_portfolio.tsv` and all AF3 holo CIFs. Do **NOT** use the pre-catalysis `t0` tag `RVSYQVSEGTYRVQVQ` (lacks `D13`).

- **Parent `mpnn3` (`106 aa`, `0-Cys`, `pI = 3.88`, `q7.4 = -23.16`, `0` N-glycan sequons):**
  `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAEVERDDENSVSLSIEVSQEIADKYKEYMEEHFEVTKEGNTVSAEESKEQFIEKIRKFVEILKES`
- **Parent `res3` (`106 aa`, `0-Cys`, `pI = 4.04`, `q7.4 = -16.21`, `0` N-glycan sequons):**
  `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVSLSIEVSQEIADKYKEYMEENFETTKQGNTVSAEESKEQFIEKIKKFVEILKES`
- **15 sequence differences (`mpnn3 / res3`):** `3:E/K, 13:E/N, 21:E/Y, 25:K/Q, 29:E/K, 33:K/E, 38:L/K, 41:S/D, 43:E/K, 45:E/T, 46:R/K, 73:H/N, 76:V/T, 79:E/Q, 97:R/K`.
- **Exact Secondary-Structure Elements (verified from `mpnn3` holo CIF `seed-101_sample-0`):**
  - `α1`: `2–13` | `α2`: `17–34` | **`D37` Cys-handle site (`GOLD_RK`):** `37` (`d(D37, cleft) = 7.6–27.5 Å`, `d(D37, triad) = 21.6–24.4 Å`)
  - **`C_β1`:** `41–46` (antiparallel to `C_β2`: `40/41↔57, 43↔55, 45↔53, 47/48↔50/51`)
  - **`C_β2`:** `51–57` (`50:N, 51:S, 52:V, 53:S, 54:L, 55:S, 56:I, 57:E, 58:V`; solvent-facing odd positions `51, 53, 55, 57` face `Tag_S1` `R5, Y4/R5, S3/R1, R1`; core-facing even positions `52, 54, 56, 58` pack onto `α2` `F24/L27/L31`)
  - `α3`: `60–73` (**catalytic oxyanion `Y66`**)
  - **`C_β3`:** `77–79` (`76:V/T, 77:T, 78:K, 79:E/Q`, turn `80:G, 81:N`; H-bonded to `C_β4`: `77↔84, 79↔81/82`)
  - **`C_β4`:** `82–87` (`82:T, 83:V, 84:S, 85:A, 86:E, 87:E`; solvent-facing even positions `82, 84, 86` face `Tag_S2` `Q14/Q16, Q14, T10/Y11`; core-facing odd positions `83, 85, 87` pack onto `α3`/`α4` and **catalytic `E87`**)
  - `α4`: `89–105` (**catalytic nucleophile `K95`**, `Q91` H-bonds `K95`/`E87`)
- **Catalytic Triad & Immutable Active-Site Residues (NEVER mutate):** `Y66`, `A85` (`3.39 Å` to `K95:NZ`), `E87`, `Q91`, `K95`, `D37` (preserve as `D` in 0-Cys Catcher so `D37C` installs cleanly).

### A.2 Atomic Map of ALL THREE Closed-Apo Zip Registers (`mpnn3` & `res3`) vs. Holo

Direct inspection of all `15` AF3 + `5` Chai-1 `apo1x` models revealed that `C_β4` does **NOT** zip in only one register — it slides across **three distinct antiparallel registers** (evading single-point repulsion like `V86E` by shifting `+2` or `+4` residues!):

- **Register 0 (deepest zip, `d_wall = 5.14–5.78 Å`, `4–5` HBs: `54↔85, 56↔83, 58↔81`):** `mpnn3` AF3 `seed-101_sample-0`, `seed-202_sample-4`, `5/5` Chai-1; `res3` AF3 `seed-202_sample-4`.
- **Register +2 (mid-shifted zip, `d_wall = 7.38–7.86 Å`, `3–4` HBs: `52↔85, 54↔83, 56↔81`):** `mpnn3` AF3 `seed-101_sample-2`, `seed-202_sample-0/1/2/3`; `res3` AF3 `seed-101_sample-0/2`, `seed-202_sample-1/2`.
- **Register +4 (tip-shifted zip, `d_wall = 11.36–12.79 Å`, `2–5` HBs: `50↔85, 52↔83, 54↔81`):** `mpnn3` AF3 `seed-101_sample-4`, `seed-303_sample-0`; `res3` AF3 `seed-101_sample-1/4`, `seed-202_sample-0/3`, `seed-303_sample-0/4`.

Exact `Cα–Cα / Cβ–Cβ / min_heavy` distances (`Å`) for the key opposing solvent-facing pairs (all `>= 13.4 Å` apart in holo, `<= 6.5 Å` in closed apo):

| `C_β2–C_β4` Pair | Face (`H`) | Holo (`CA/CB/hvy`) | Reg 0 `c0` (`CA/CB/hvy`) | Reg +2 `c2` (`CA/CB/hvy`) | Reg +4 `c4` (`CA/CB/hvy`) | `CB → min_cat` (`Y66/E87/K95/D13`) | Holo Tag Neighbor (`CB → atom`) |
|---|---|---|---|---|---|---|---|
| **`S53 – E86`** | `SOLV/SOLV` | `13.6 / 13.8 / 13.3` | **`5.2 / 4.8 / 3.3`** | `8.5 / 8.1 / 6.7` | `14.0 / 14.8 / 12.4` | `S53: 11.21 Å` / `E86: 5.61 Å (E87)` | `S53→R5 (6.49 Å)` / `E86→T10 (3.67 Å)` |
| **`S55 – S84`** | `SOLV/SOLV` | `13.4 / 13.2 / 12.4` | **`4.3 / 4.4 / 2.9`** | `8.7 / 9.7 / 7.4` | `14.8 / 15.8 / 12.6` | `S55: 12.08 Å` / `S84: 6.70 (D13), 7.79 (K95), 8.72 (E87)` | `S55→R1 (3.77 Å)` / `S84→Q14 (4.64 Å)` |
| **`E57 – T82`** | `SOLV/EDGE` | `14.2 / 14.9 / 11.6` | **`4.1 / 4.6 / 3.7`** | `8.9 / 10.5 / 7.4` | `14.9 / 16.2 / 12.7` | `E57: 14.59 Å` / `T82: 11.12 Å` | `E57→R1 (5.28 Å)` / `T82→Q14/Q16 (4.84 Å)` |
| **`S53 – S84`** | `SOLV/SOLV` | `13.8 / 12.3 / 12.3` | `7.0 / 6.0 / 6.0` | **`4.5 / 4.8 / 4.5`** | `8.9 / 9.8 / 7.5` | `S53: 11.21 Å` / `S84: 7.79 Å (triad)` | Both point straight UP into solvent |
| **`S55 – T82`** | `SOLV/EDGE` | `14.0 / 13.1 / 11.5` | `6.7 / 5.9 / 4.4` | **`4.6 / 5.3 / 3.9`** | `8.7 / 9.6 / 7.2` | `S55: 12.08 Å` / `T82: 11.12 Å` | `S55E` attracts `Tag R1`; `T82E` faces `Q14/Q16` |
| **`S51 – S84`** | `SOLV/SOLV` | `16.9 / 14.9 / 14.9` | `13.1 / 12.3 / 11.7` | `7.5 / 6.9 / 4.3` | **`4.7 / 4.7 / 4.6`** | `S51: 14.25 Å` | Avoid `S51E` (`4.13 Å` from `D47` on `C_β1`) |
| **`S53 – T82`** | `SOLV/EDGE` | `16.5 / 14.4 / 13.1` | `12.6 / 11.5 / 9.9` | `6.7 / 5.6 / 4.0` | **`4.2 / 4.4 / 3.7`** | `S53: 11.21 Å` / `T82: 11.12 Å` | Blocks **Reg +4** head-on (`4.2 Å CA`) |

### A.3 First-Principles Negative-Design Rules Derived From Atomic Inspection

1. **Polarity Lock (Why Opposing `(-)/(-)` Beats `(+)/(+)`):** `E57` on `C_β2` salt-bridges `Tag R1` (`2.96 Å`) and cannot be flipped positive without destroying holo binding. Placing `K`/`R` on `T82` or `N81` would form a **zip-stabilizing salt bridge to `E57` (`4.1–5.5 Å` in Reg 0)**! Conversely, placing negative `E` on **`S53E, S55E`** (paired with `E57`) and **`T82E, S84E`** (with/without `E86`) is **electrostatically favored in holo** (attracts `Tag R1/R5` on `C_β2`, faces neutral `Q14/Q16` on `C_β4`) and creates **2–3 simultaneous like-charge collisions across ALL THREE registers (`0`, `+2`, `+4`)**!
2. **Mandatory Intra-Sheet Rescue on `mpnn3` (`E43K / E45T / E79K`):** In holo, `S55` sits `4.91 Å CB` from pos `43` (`E43` in `mpnn3`, `K43` in `res3`), `S53` sits `5.38 Å CB` from pos `45` (`E45` in `mpnn3`, `T45` in `res3`), and `T82` sits `4.73 Å CB` from pos `79` (`E79` in `mpnn3`, `Q79` in `res3`). Therefore:
   - On `res3`, `S55E` forms a stabilizing intra-sheet salt bridge with existing `K43`, and `Q79K + T82E` creates a **`C_β3–C_β4` hairpin-locking salt-bridge staple (`K79–E82`, `4.73 Å CB`, `Δq = 0`)** that prevents `C_β3` melting!
   - On `mpnn3`, every variant MUST co-mutate **`E43K + E45T + E79K`** — eliminating intra-sheet repulsion AND shifting `mpnn3` net charge by **`+5`** toward neutral!
   - Do **NOT** mutate `T77K` (would create a `K77-K78-K79` polybasic triplet); keep `T77` neutral (H-bonds `S84E` cleanly).
3. **Explicit Active-Site `E87` pKa & Clearance Audit (`E86` vs `E86Q/T`; `S84E` vs `S84Q`):**
   - `E86` (`CB → E87:CD = 5.61 Å`) sits directly adjacent to catalytic `E87`. Variants **`az03–az09, az12`** explicitly mutate **`E86Q` or `E86T`** to eliminate `E86–E87` electrostatic coupling, tested head-to-head against `E86`-retained **`az01, az02, az10, az11`**.
   - `S84` points straight UP into solvent away from the catalytic core (`CB → E87:CD = 8.72 Å`, `K95:NZ = 7.79 Å`, `Y66:OH = 9.80 Å`, `Tag D13:CG = 6.70 Å`). Variants **`az06–az09`** additionally keep `S84` neutral (`S84Q`), enforcing strict `>= 11.1 Å` clearance for all new charges (`S53E, S55E, T82E`).
4. **Hydrophobic `C_β3–α3` Knob-into-Hole Buttressing (`T76I/V76I` ± `M70L`):** Pos `76` (`T76` in `res3`, `V76` in `mpnn3`) packs directly against `α3` (`M70: 5.47 Å CB`, `F74: 5.75 Å CB`) and `C_β4` (`V83: 5.17 Å CB`, `A85: 4.80 Å CB`). Installing `T76I/V76I` (± `M70L`) anchors `C_β3–C_β4` mechanically to `α3` in the open state.
5. **Hard Invariants Enforced on All 12 Variants:** `L = 106 aa`, **`0-Cys`**, **`0` Pro on `C_β4` (`82–87`)**, **`0` `KKK`/`EEE` homopolymer runs**, **`0` cryptic N-glycan sequons (`N-X-[S/T]`)**, `D37`/`Y66`/`A85`/`E87`/`Q91`/`K95` untouched.

### A.4 Locked 12 Anti-Zip Variants (Verified Exact Full AA Sequences)

All 12 variants pair with Tag **`T2` = `RVSYRVSEGTYSDQVQ`**.

| Variant ID | Parent | Mechanism Group | Exact Mutations (1-Based) | `pI` | `q7.4` | Verified Full 106-aa Sequence |
|---|---|---|---|---|---|---|
| `az01_res3_combE_K79` | `res3` | G1: `(-)/(-)` comb + `K79–E82` staple (`E86` kept) | `S53E/S55E/Q79K/T82E/S84E` | `4.00` | `-19.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAEESKEQFIEKIKKFVEILKES` |
| `az02_mpnn3_combE_K79` | `mpnn3` | G1: `(-)/(-)` comb + `K43/K79` staples (`E86` kept) | `E43K/E45T/S53E/S55E/E79K/T82E/S84E` | `3.96` | `-22.16` | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEVTKKGNEVEAEESKEQFIEKIRKFVEILKES` |
| `az03_res3_combE_E86Q` | `res3` | G2: Comb + `E86Q` (`E87` pKa-neutral) | `S53E/S55E/Q79K/T82E/S84E/E86Q` | `4.02` | `-18.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFETTKKGNEVEAQESKEQFIEKIKKFVEILKES` |
| `az04_mpnn3_combE_E86Q` | `mpnn3` | G2: Comb + `E86Q` (`E87` pKa-neutral) | `E43K/E45T/S53E/S55E/E79K/T82E/S84E/E86Q` | `3.98` | `-21.16` | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEVTKKGNEVEAQESKEQFIEKIRKFVEILKES` |
| `az05_res3_combE_E86T_I76` | `res3` | G2: Comb + `E86T` + `T76I` `α3` anchor | `S53E/S55E/T76I/Q79K/T82E/S84E/E86T` | `4.02` | `-18.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEATESKEQFIEKIKKFVEILKES` |
| `az06_res3_farcat_T82E_S84Q` | `res3` | G3: Strict `>=11 Å` new-charge clearance (`S84Q/E86Q`) | `S53E/S55E/T76I/Q79K/T82E/S84Q/E86Q` | `4.04` | `-17.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVQAQESKEQFIEKIKKFVEILKES` |
| `az07_mpnn3_farcat_T82E_S84Q` | `mpnn3` | G3: Strict `>=11 Å` new-charge clearance (`S84Q/E86Q`) | `E43K/E45T/S53E/S55E/V76I/E79K/T82E/S84Q/E86Q` | `4.00` | `-20.16` | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYMEEHFEITKKGNEVQAQESKEQFIEKIRKFVEILKES` |
| `az08_res3_wedgeQY_T82E` | `res3` | G4: Polar/aromatic steric wedge (`Q53/Y55/Q84`) + `T82E` | `S53Q/S55Y/Q79K/T82E/S84Q/E86Q` | `4.10` | `-15.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVQLYIEVSQEIADKYKEYMEENFETTKKGNEVQAQESKEQFIEKIKKFVEILKES` |
| `az09_mpnn3_wedgeYQ_T82E` | `mpnn3` | G4: Aromatic/charge steric wedge (`Y53/E55/Q84`) + `T82E` | `E43K/E45T/S53Y/S55E/E79K/T82E/S84Q/E86Q` | `4.02` | `-19.17` | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVYLEIEVSQEIADKYKEYMEEHFEVTKKGNEVQAQESKEQFIEKIRKFVEILKES` |
| `az10_res3_buttress_IL_combE` | `res3` | G5: Deep `C_β3–α3` hydrophobic buttress (`M70L/T76I`) + comb | `S53E/S55E/M70L/T76I/Q79K/T82E/S84E` | `4.00` | `-19.21` | `DEKLEEILEKLENAETIEEYYEAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYLEENFEITKKGNEVEAEESKEQFIEKIKKFVEILKES` |
| `az11_mpnn3_buttress_IL_combE` | `mpnn3` | G5: Deep `C_β3–α3` hydrophobic buttress (`M70L/V76I`) + comb | `E43K/E45T/S53E/S55E/M70L/V76I/E79K/T82E/S84E` | `3.96` | `-22.16` | `DEELEEILEKLEEAETIEEYEEAFKELAEYLLKEFPDLVKSAKVTRDDENSVELEIEVSQEIADKYKEYLEEHFEITKKGNEVEAEESKEQFIEKIRKFVEILKES` |
| `az12_res3_qbal_combE_E86Q` | `res3` | G6: Charge-balanced backside (`α1/α2`) + comb + `E86Q/T76I` | `E6K/E15Q/E19Q/E22K/S53E/S55E/T76I/Q79K/T82E/S84E/E86Q` | `4.24` | `-12.21` | `DEKLEKILEKLENAQTIEQYYKAFQELAKYLLEEFPDKVKDAKVTKDDENSVELEIEVSQEIADKYKEYMEENFEITKKGNEVEAQESKEQFIEKIKKFVEILKES` |

### A.5 Tiered AF3 + Chai-1 Validation Funnel & Locked Pass Gates (`work:0`)

Reuse existing Wave-5C template-free AF3 (`"templates": [], "pairedMsa": ""`, seeds `[101, 202, 303]` × 5 samples = `15` models) and Chai-1 (`5` models) pipelines (`scripts/wave5c_v52/{arm1_benchmark_af3.py,run_chai1_wave5c.py,run_p2_dimeric_igg_and_cys.py}`):

- **Tier 1 (All 12 Variants, `~1.5–2.0 h` on `work:0`):**
  1. AF3 3-seed (`15` models): `apo1x`, `holo` (+ `T2`), `apo2x` (`36` jobs).
  2. Chai-1 (`5` models): `apo1x`, `holo` (`24` jobs).
- **Tier 1 Hard Pass Gates (ALL must hold to promote to Tier 2):**
  - **Anti-Zip Gate (PRIMARY):** **`0/15` AF3 `apo1x` zipped** AND **`0/5` Chai-1 `apo1x` zipped**, where zipped is defined as `n_HB_cross_NO(49..59 vs 80..89, <= 3.5 Å) >= 2` OR `d_wall(51..57 vs 82..87) < 11.0 Å` (and median `apo1x d_wall >= 12.5 Å`, `apo1x med pTM >= 0.65`, `med pLDDT >= 75`). *(Soft rescue tier if 0 hits reach `0/15`: accept `<= 1/15` AF3 + `0/5` Chai-1 for Stage (i)/(ii) MD verification.)*
  - **Holo Affinity & Catalytic Geometry Gate:** AF3 `holo max_ipsae >= 0.88`, `med_ipsae >= 0.86`, `max_iptm >= 0.90`, **`15/15` (`5/5` per seed) catalytic triad pass** (`d(K95:NZ, D13:CG) <= 4.0 Å`, `d(E87:OE*, D13:OD*) <= 3.5 Å`, `d(Y66:OH, D13:OD*) <= 3.8 Å`, `BD angle in [35°, 115°]`), and Chai-1 `holo` preserves open cleft & `Cα` RMSD `<= 2.0 Å` (or note Chai-1 known `bb08_s1` holo blind spot and gate Chai-1 primarily on `apo1x` openness + `apo2x`).
  - **Monomeric `apo2x` Gate:** AF3 `apo2x max_ipsae < 0.30` AND `max_iptm < 0.25` (strictly targeting `<= 0.10`).
  - **`E87` Electrostatic / pKa Check:** Run `PROPKA` (or `pdb2pqr`/electrostatic shift check) on top holo models; require `|ΔpKa(E87) vs mpnn3_holo| <= 0.8 pH units` (and confirm `E86Q`/`E86T` vs `E86` effect quantitatively).
- **Tier 2 (Top 2–4 Tier-1 Winners, `~1.0–1.5 h` on `work:0`):**
  - Full 5-host universal-exit AF3 suite (`sfGFP-172` with `GGGGS` flanks, `sfGFP-22`, `HaloTag7SS`, `1HZH CH3_S428`, `1HZH HC_C` — require `0` clashes, `sfGFP/Halo/CH3 ipsae_tag >= 0.70`, `HC_C >= 0.60`, `nontag <= 0.05`) + single-Cys **`D37C`** AF3 check (`holo` + `apo2x` `ipSAE < 0.20`, `0` disulfide, `GOLD_RK` solvent exposure).
  - Top 1–2 Tier-2 winners automatically enter **Part C Stage (i) & Part D Stage (ii)** on `cloud`.

### A.6 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Part A)

Before launching GPU inference on `work:0`, `Coder` MUST run and report raw measured numbers for all 4 tests on real structures:
1. **Sequence & Constraint Integrity Test:** Assert all 12 assembled JSONs have `len(A) == 106`, `len(B) == 16`, `B == "RVSYRVSEGTYSDQVQ"`, `'C' not in A`, `'P' not in A[81:87]`, `A[36]=='D'`, `A[65]=='Y'`, `A[84]=='A'`, `A[86]=='E'`, `A[94]=='K'`, `templates == []`, `pairedMsa == ""`, and `0` `N[^P][ST]` sequons.
2. **Real-Artifact Positive/Negative Anti-Zip Scorer Calibration:** Run the exact anti-zip scoring function on real CIFs already on `work`:
   - `mpnn3` AF3 `apo1x` (`15` models) MUST report **`9/15` zipped** (or `10/15` including `seed-303_sample-0` with `2` N-O pairs `<= 3.5 Å` — report exact count using fixed `N-O <= 3.5 Å` threshold: **`10/15`** for `mpnn3`, **`12/15`** for `res3`, **`15/15`** for `res1`, **`0/15`** for `bb04_v04`)!
   - `mpnn3` Chai-1 `apo1x` (`5` models) MUST report **`5/5` zipped (`d_wall = 5.14–5.58 Å`)**, while `res3` Chai-1 `apo1x` MUST report **`0/5` zipped (`d_wall = 12.30–19.90 Å`)** and `bb04_v04` Chai-1 `apo1x` MUST report **`0/5` zipped (`d_wall = 15.24–17.28 Å`)**.
3. **Register-Shift Coverage Unit Verification:** Using real `mpnn3` `c0` (`seed-101_sample-0`), `c2` (`seed-202_sample-2`), and `c4` (`seed-101_sample-4`) coordinates, assert that the scorer detects `>= 2` opposing mutated-pair clashes (`CB–CB <= 6.0 Å`) across ALL THREE registers for `az01..az05, az10..az12` and `>= 1` for `az06..az09`, while all opposing pairs are `>= 12.3 Å` in real `mpnn3` holo (`seed-101_sample-0`).
4. **1-Job GPU Smoke Test (`work:0`):** Run `az01_res3_combE_K79__apo1x` (1 seed) through AF3 and Chai-1; confirm non-zero exit-0 CIF output, valid JSON parse, and `d_wall`/`n_HB_cross` logged cleanly.

---

## PART B — Fast `work:0` Batch: Remaining 14 FTO-Clean Track-5 Linear-Tag Backups

### B.1 Exact Reconciliation of `pfam_candidates_v21.tsv` (22 Rows) vs. `summary_track5_af3.tsv` (8 Folded)

Direct cross-check of `<HOME>/protein-design/peptide_tag/results/track5_natural_backup/pfam_candidates_v21.tsv` against `summary_track5_af3.tsv` shows that the **8 already-folded candidates (`t5_r1..t5_r8`) came from scattered TSV rows `{1, 2, 5, 6, 7, 8, 11, 13}`** (1-based data rows):
- Already folded: `Row 1 (A0A0A2X7A7_458 = t5_r1)`, `Row 2 (A0A0C1DEH7_107 = t5_r5)`, `Row 5 (A0A016QLI0_593 = t5_r2)`, `Row 6 (A0A073K9F7_24 = t5_r7)`, `Row 7 (A0A016QLI0_478 = t5_r8, #1 natural backup!)`, `Row 8 (A0A0G3GTT5_894 = t5_r3)`, `Row 11 (A0A0C1EZ10_229 = t5_r4)`, `Row 13 (A0A0D0GJQ2_433 = t5_r6)`.

The **exact 14 remaining unfolded candidates (`t5_r9..t5_r22`)** are ALL `N_tag` (`13-aa` linear N-terminal tag carrying `Lys`), **`0-Cys`**, `ASN/ASP` isopeptide triad, `pI = 4.22–4.78`:

| Assigned ID | TSV Data Row | Pfam | UniProt (`dom_start`) | `L_c / L_t` | Exact Local 1-Based Triad (`Tag` / `Catcher`) | AFDB `d_NZ_CG` (`Å`) | `triad rASA` | `idC / idT` (`strict`) | `pI` | `N-glyc` (`C/T`) | Notes / Cluster |
|---|---|---|---|---|---|---|---|---|---|---|---|
| **`t5_r9_A0A0D0GDP5_217`** | `3` | `PF01345` | `A0A0D0GDP5` (`217`) | `103 / 13` | `Tag:K6`, `Cat:D26/N89` | `3.63` | **`0.027`** | `0.246 / 0.188` (**`True`**) | `4.22` | `4 / 0` | **TOP PRIORITY** (strict FTO, very dry triad) |
| **`t5_r10_A0A0C5BIR9_631`** | `4` | `PF01345` | `A0A0C5BIR9` (`631`) | **`90 / 13`** | `Tag:K5`, `Cat:D26/N82` | `3.56` | `0.105` | `0.245 / 0.154` (**`True`**) | `4.30` | **`0 / 0`** | **TOP PRIORITY** (strict FTO, ultra-compact `90 aa`, `0` N-glyc!) |
| **`t5_r11_A0A016QLI0_204`** | `9` | `PF01345` | `A0A016QLI0` (`204`) | `109 / 13` | `Tag:K5`, `Cat:D26/N102` | **`2.98`** | **`0.023`** | `0.266 / 0.250` (`False`) | `4.74` | `2 / 0` | **TOP PRIORITY** (same organism/gene family as `#1` winner `t5_r8`, ultra-dry `rASA=0.023`!) |
| **`t5_r12_A0A016QLQ3_546`** | `10` | `PF01345` | `A0A016QLQ3` (`546`) | `108 / 13` | `Tag:K6`, `Cat:D27/N88` | `3.43` | **`0.025`** | `0.250 / 0.261` (`False`) | `4.56` | `4 / 0` | **HIGH PRIORITY** (*D. phoenicis*, ultra-dry `rASA=0.025`) |
| `t5_r13_A0A0C1RIV2_536` | `12` | `PF01345` | `A0A0C1RIV2` (`536`) | `113 / 13` | `Tag:K5`, `Cat:D35/N100` | `2.99` | `0.074` | `0.294 / 0.250` (`False`) | `4.34` | `4 / 0` | Dry triad; near `30%` FTO ceiling (`0.294`) |
| `t5_r14_A0A066WSJ8_328` | `14` | `PF24346` | `A0A066WSJ8` (`328`) | `92 / 13` | `Tag:K8`, `Cat:D35/N76` | `2.95` | `0.119` | `0.289 / 0.231` (`False`) | `4.78` | `2 / 0` | Repeat cluster A (`328`/`460`, `92 aa`) |
| `t5_r15_A0A066WSJ8_592` | `15` | `PF24346` | `A0A066WSJ8` (`592`) | `88 / 13` | `Tag:K8`, `Cat:D30/N72` | `3.06` | `0.125` | `0.273 / 0.312` (`False`) | `4.61` | `2 / 0` | Repeat cluster B (`592`/`711`/`830` + `WS34_44`; `r15` & `r22` share identical Catcher, Tag `M7V`) |
| `t5_r16_A0A0C5BIR9_763` | `16` | `PF01345` | `A0A0C5BIR9` (`763`) | **`87 / 13`** | `Tag:K5`, `Cat:D26/N81` | `3.38` | `0.126` | `0.267 / 0.385` (`False`) | `4.38` | **`0 / 0`** | Ultra-compact `87 aa`, `0` N-glyc (note Tag `idT=0.385` — verify exact blacklist alignment!) |
| `t5_r17_A0A066WS34_44` | `17` | `PF24346` | `A0A066WS34` (`44`) | `88 / 13` | `Tag:K8`, `Cat:D30/N72` | `2.90` | `0.134` | `0.273 / 0.312` (`False`) | `4.61` | `2 / 0` | Cluster B homolog (`88 aa`) |
| `t5_r18_A0A066WSJ8_460` | `18` | `PF24346` | `A0A066WSJ8` (`460`) | `92 / 13` | `Tag:K8`, `Cat:D35/N76` | `3.20` | `0.139` | `0.281 / 0.231` (`False`) | `4.45` | `2 / 0` | Cluster A repeat (`92 aa`) |
| `t5_r19_A0A073K967_340` | `19` | `PF01345` | `A0A073K967` (`340`) | `90 / 13` | `Tag:K5`, `Cat:D26/N85` | `2.95` | `0.142` | `0.271 / 0.312` (`False`) | `4.26` | `0 / 1` | Compact `90 aa` |
| `t5_r20_A0A066WSJ8_830` | `20` | `PF24346` | `A0A066WSJ8` (`830`) | `88 / 13` | `Tag:K8`, `Cat:D30/N72` | `3.01` | `0.145` | `0.289 / 0.312` (`False`) | `4.61` | `2 / 0` | Cluster B repeat (`88 aa`) |
| `t5_r21_A0A073K724_469` | `21` | `PF01345` | `A0A073K724` (`469`) | `89 / 13` | `Tag:K5`, `Cat:D27/N84` | `2.86` | `0.153` | `0.273 / 0.231` (`False`) | `4.55` | `1 / 0` | Compact `89 aa` |
| `t5_r22_A0A066WSJ8_711` | `22` | `PF24346` | `A0A066WSJ8` (`711`) | `88 / 13` | `Tag:K8`, `Cat:D30/N72` | `3.02` | `0.158` | `0.273 / 0.312` (`False`) | `4.61` | `2 / 0` | Identical Catcher to `t5_r15` (Tag `M7V` only; share MSA cache) |

### B.2 Tiered AF3 Folding & Triage Funnel (`work:0`)

Extend `scripts/r2_calibration/run_af3_track5_backup.py` (template-free AF3, `"templates": [], "pairedMsa": ""`, **2 seeds `[101, 202]` × 5 samples = `10` models**, reusing `<DATA_ROOT>/peptide_tag/r2_af3/msa_cache`) into a **2-tier funnel**:

- **Tier 1 (All 14 Candidates, `42` AF3 jobs, `~1.2–1.5 h` on `work:0`):**
  - Run `holo` (Catcher + Tag), `apo1x` (Catcher monomer), and `apo2x` (Catcher homodimer) for all 14 (`t5_r9..t5_r22`).
  - **Tier 1 Hard Pass Gates:**
    1. `holo`: `max_ipsae >= 0.72` (target `>= 0.78`), `max_iptm >= 0.75`, catalytic triad geometry **`>= 8/10` models** with `d(Tag_K:NZ, Cat_N:CG) <= 4.0 Å` AND `d(Cat_D:OD*, Cat_N:ND2/OD1) <= 3.8 Å` AND `d(Cat_D:OD*, Tag_K:NZ) <= 4.2 Å`.
    2. `apo1x`: `med_ptm >= 0.80`, `med_plddt >= 85`, **`0` apo-closure trap** (rigid-Tag backbone clashes `< 2.5 Å` `<= 15`, no N/C-terminal autoinhibitory β-strand zipping with `>= 4` HBs into the Tag cleft).
    3. `apo2x` (Domain-Swap / Homodimer Gate): **`max_ipsae < 0.30` AND `max_iptm < 0.25`** (strictly prefer `< 0.15`, beating `t5_r8`'s `0.16`!).
    4. **Dry-Triad & Patch Hygiene:** Buried triad `mean_triad_rASA <= 0.10` in AF3 holo, `0-Cys`, `pI` in `4.1–5.5` (non-sticky), largest contiguous exposed hydrophobic patch `<= 350 Å²`, FTO `max_blacklist_catcher_id < 0.30` AND `max_blacklist_tag_id <= 0.35` (exclude `t5_r16` if Tag identity `0.385` aligns to any patented Spy/Dog/Snoop motif).
- **Tier 2 (Top 4–6 Tier-1 Survivors, `~1.0 h` on `work:0`):**
  - Run **End-Tag + Loop + Antibody Fusion Checks** (note: `N_tag` linear backups excel at **N-terminal / C-terminal** Spy-style labeling; evaluate both end-tags AND internal loops!):
    1. `sfGFP_Nterm` (`Tag-GGSGG-sfGFP` + Catcher) & `sfGFP_Cterm` (`sfGFP-GGSGG-Tag` + Catcher),
    2. `sfGFP_LoopA` & `HaloTag7SS` (`D139–E140`),
    3. `1HZH_HC_C` (`IgG1 HC C-term-GGSGG-Tag` + Catcher).
  - Run `score_universal_exit_and_cys.py` to identify `>= 1` `GOLD_RK` solvent-exposed backside Cys-conjugation handle (like `t5_r8`'s `S50C/E60C`), followed by `apo2x` single-Cys check.
  - **Selection Goal:** Promote the **top 1–2 dry, monomeric, `0`-clash linear backups** alongside `t5_r8_A0A016QLI0_478` into `cloud` explicit-water `apo` + `MC/TI_ASN` catalysis MD (`100 ns` / `20 ns`).

### B.3 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Part B)

1. **Exact 14-Row Reconciliation Test:** Parse `pfam_candidates_v21.tsv` and `summary_track5_af3.tsv`; assert `len(all_rows) == 22`, `len(already_folded) == 8`, `len(remaining) == 14`, and exact set equality against the 14 `(uniprot, dom_start)` pairs in Table B.1 (zero overlap with `t5_r1..t5_r8`).
2. **Exact Local Triad Mapping Test:** For all 14 rows, programmatically assert `tag_seq[k_in_tag - 1] == 'K'`, `catcher_seq[e_in_cat - 1] == 'D'`, `catcher_seq[n_in_cat - 1] == 'N'`, `'C' not in catcher_seq`, `'C' not in tag_seq`, and `len(catcher_seq) + len(tag_seq) == eff_end - eff_start + 1`.
3. **Real-Artifact Scorer Calibration on `t5_r8` vs `t5_r2`:** Run the Part B triage script directly on existing `summary_track5_af3.tsv` + `r2_track5_af3` CIFs; assert `t5_r8_A0A016QLI0_478` **PASSES** Tier 1 (`holo iptm=0.77`, `apo ptm=0.88`, `apo2x iptm=0.16`, `d_NZ_CG <= 3.5 Å`) while `t5_r2_A0A016QLI0_593` **FAILS** Tier 1 (`holo iptm=0.32`, `apo2x iptm=0.35`).
4. **1-Candidate Smoke Test (`work:0`):** Run `t5_r10_A0A0C5BIR9_631` (`90 aa`, `0` N-glyc, `strict=True`) through `holo + apo1x + apo2x` (1 seed) and verify clean TSV/JSON summary generation.

---

## PART C — Stage (i) Bidirectional Unbiased `apo` MD on `cloud` (`dt = 2.0 fs`)

### C.1 Purpose & Force-Field Lock
Eliminate single-direction starting-structure hysteresis before spending REUS compute. All Stage (i) unbiased trajectories MUST use **`AMBER ff19SB + 4-site OPC water + 150 mM NaCl`**, **NO HMR (`dt = 2.0 fs`, rigid H-bonds `HBonds`)** so both populations AND spontaneous opening/closing kinetics are physically unperturbed (`LangevinMiddleIntegrator`, `gamma = 1.0 ps⁻¹`, `MonteCarloBarostat` at `1.0 bar`, PME cutoff `1.0 nm`, `10 Å` cubic padding; save DCD frames every `50 ps` = `1,000–2,000` frames per `50–100 ns` run).

### C.2 Exact Verified Starting CIF/PDB Paths & Run Matrix

Stage all inputs into `cloud:<DATA_ROOT>/peptide_tag/r2_md/opt1_stage1_apo_inputs/` (verifying exact `t=0` `d_wall` and `n_HB_cross` on disk before launch):

| System ID | Direction | Exact Source CIF/PDB on `work` / `cloud` | Verified `t=0` `d_wall` / `n_HB_NO` | Protocol (`310 K` & `350 K`) | Status / Priority |
|---|---|---|---|---|---|
| `mpnn3_apo_open` | Open → ? | `cloud:<DATA_ROOT>/peptide_tag/r2_md/wave5c_superstar_inputs/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_model.cif` (`seed-303_sample-4`) | `16.69 Å` / `0` | `310 K`: `2× 100 ns` (rep1 queued on `cloud:0` as `50 ns` → extend to `100 ns` + add rep2); `350 K`: `50 ns` | **P0** |
| `mpnn3_apo_closed` | Closed → ? | `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x/seed-101_sample-0/w5c_arm2B_s1_mpnn3_E86_Q91_T2__apo1x_seed-101_sample-0_model.cif` (Reg-0) | **`5.36 Å` / `5`** | `310 K`: `2× 100 ns`; `350 K`: `50 ns` | **P0** (NEW, completes bidirectional `mpnn3`!) |
| `res3_apo_open` | Open → ? | `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x/seed-303_sample-1/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x_seed-303_sample-1_model.cif` (holo-like open) | `13.64 Å` / `0` | `310 K`: `2× 100 ns`; `350 K`: `50 ns` | **P0** (NEW, completes bidirectional `res3`!) |
| `res3_apo_closed` | Closed → ? | `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x/seed-202_sample-4/w5c_arm2B_s1_res3_E86_Q91_T2__apo1x_seed-202_sample-4_model.cif` (Reg-0; note staged `res3__apo1x_model.cif` on `cloud:0` is Reg+2 `7.50 Å / 4 HB`) | **`5.59 Å` / `3`** (`7.50 Å / 4` on `cloud:0`) | `310 K`: `1× 100 ns` (Reg-0) + existing `cloud:0` Reg+2 `50 ns`; `350 K`: `50 ns` | **P0** (real `res3` closed AF3 model exists — no `res1`-threading needed!) |
| `bb04_v04_apo_open` | Open → ? | `work:<DATA_ROOT>/peptide_tag/wave5c_v52/arm1/af3_3seed/preds/tB_B2_s3_T_inv_2_v04__apo1x/seed-101_sample-0/tB_B2_s3_T_inv_2_v04__apo1x_seed-101_sample-0_model.cif` | `17.07 Å` / `0` | `310 K`: `2× 100 ns`; `350 K`: `50 ns` | **P0** (NEW, verifies co-#1 lead `bb04_v04`!) |
| `v43_bb03_apo_open` | Open → ? (ctrl) | Strip chain `B` (`Tag`) from `cloud:<DATA_ROOT>/peptide_tag/r2_md/v43_bb03_inputs/rfd4_v43_H2_Ip_EG_v2_L102_340x__bb03__surfMPNN__holo_seed-101_sample-2_model.cif` | `14.64 Å` / `0` | `310 K`: `1× 50 ns` (Closed `6.03 Å` `50 ns 310K + 20 ns 350K` ALREADY DONE!) | **P1** (control bidirectional check) |
| `spy003_apo_closed` & `open` | Closed & Open (ctrl) | Closed: `work:<DATA_ROOT>/peptide_tag/r2_af3/preds/af3_apo_spy003/seed-101_sample-0/af3_apo_spy003_seed-101_sample-0_model.cif`; Open: strip chain `B` from `cloud:<DATA_ROOT>/peptide_tag/r2_md/inputs/af3_holo_spy003_best.cif` | `6.17 Å / 7` & `26.68 Å / 0` | `310 K`: `1× 50 ns` each; `350 K`: `50 ns` (closed) | **P1** (fast-autoinhibited control) |
| `dog_apo` | Open (ctrl) | ALREADY DONE (`cloud:<DATA_ROOT>/peptide_tag/r2_md/gpu0_apo/dog_apo_{310K,350K}`, `50 ns + 20 ns`, `p_open=0.985/0.938`) | `15.64 Å` / `0` | Reuse existing trajectory (re-score with Stage (i) CV logger) | **DONE** |

*(Plus `best_antizip_apo_open` & `best_antizip_apo_closed` [threaded onto `mpnn3_c0` if AF3 produces `0/15` closed!] once Part A finishes.)*

### C.3 Exact Per-Frame CVs Logged (`cv_timeseries.tsv` + `summary.json`)
Log EVERY `50 ps` frame using the exact residue lists defined in **Table D.2**:
1. **`d_wall` (`Å`):** Centroid `Cα` distance `||COM(wall1_CA) - COM(wall2_CA)||`.
2. **`n_HB_cross_all_registers` (unitless, continuous + discrete `n_NO_lt35`):** Exact smooth switching sum from §D.1 over ALL cross-cleft backbone `(N, O)` pairs (`hb_set1 × hb_set2`, both directions) — captures Reg 0, Reg +2, and Reg +4 simultaneously.
3. **`core_RMSD` (`Å`):** Kabsch-aligned `Cα` RMSD of `core_CA_set` relative to the holo reference (`chain A`).
4. **`C_β3–C_β4` integrity (`bb08_s1` only):** (a) `n_HB_b3b4` (smooth switching sum over `76..80 × 81..86` backbone `N–O`), (b) `n_contacts_b3_a3` (heavy-atom pairs `<= 4.5 Å` between `76..80` and `α3` `60..74`), (c) `tilt_b4_deg` (angle between `C_β4` axis `CA[82]→CA[87]` in current frame vs holo reference after `core_CA_set` alignment).
5. **`N_water_cleft`:** Count of OPC water oxygen (`O`) atoms within `4.5 Å` of cleft-floor heavy atoms (`bb08_s1`: `52, 54, 56, 58, 66, 70, 83, 85, 87, 92, 95`; `bb04_v04`: `20, 44, 46, 69, 71, 79, 81`).
6. **`rigid_Tag_bb_clashes`:** Count of Catcher heavy atoms `< 2.5 Å` from the `holo`-aligned Tag backbone (`N, CA, C, O`) after `core_CA_set` alignment.

### C.4 Stage (i) Immediate Triage Rules
- **DIRECT PASS (skip Stages ii–iii):** Closed-start opens spontaneously (`d_wall >= d_holo - 1.5 Å`, `n_HB_cross <= 0.5`) within `100 ns` at `310 K` AND Open-start stays `p_open >= 0.80` (`0` zipping).
- **DIRECT BOLTZMANN (skip Stages ii–iii):** Both directions interconvert `>= 3` times at `310 K` → compute direct `p_open` and `ΔG_open = -RT ln[p_open/(1 - p_open)]`.
- **HYSTERESIS (MANDATORY Stage ii REUS):** Open stays open AND closed stays closed over `100 ns` at `310 K` → barrier `> 6 kcal/mol`, thermodynamic sign unknown → advance immediately to **Part D Stage (ii)**.
- **RAPID COLLAPSE:** Open collapses to closed (`n_HB_cross >= 3`) within `100 ns` AND closed never opens at `310 K` → likely `ΔG_open > 3 kcal/mol`; advance to Stage (ii) only for `mpnn3`/`res3` diagnostic quantification.

### C.5 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Part C)
1. **`t=0` Input Verification Test:** Load all staged CIFs (`mpnn3` open/closed, `res3` open/closed, `bb04_v04` open, `v43_bb03` open, `Spy003` open/closed); assert `d_wall` and `n_HB_cross` match Table C.2 within `±0.15 Å` / `±0.5`, and verify stripped-holo structures (`v43_bb03_open`, `spy003_open`) contain `0` Tag atoms (`N_res == 102` and `116` respectively).
2. **Retrospective Trajectory Scorer Test (Real MD DCD):** Run the Stage (i) CV logger on finished `cloud` MD trajectories (`v43_bb03_apo` 310 K & `bb04_pretriad_apo` 310 K); assert `v43_bb03_apo` gives `mean d_wall in [5.8, 6.2] Å`, `n_HB_cross >= 5.5`, `p_open == 0.0`, while `bb04_pretriad_apo` gives `mean d_wall in [14.5, 16.5] Å`, `n_HB_cross <= 0.2`, `p_open >= 0.95`.
3. **`100 ps` OpenMM `dt = 2.0 fs` Smoke Test on `cloud`:** Run `100 ps` (`50,000` steps, `dt = 2.0 fs`, `ff19SB + OPC`, NO HMR) on `mpnn3_apo_closed`; assert `0` NaN, `T = 310 ± 10 K`, `density = 0.99–1.02 g/cm³`, throughput `>= 400 ns/day` on RTX 4090, and valid `cv_timeseries.tsv` output.

---

## PART D — Stage (ii) Corridor 2D REUS PMF `W(d_wall, n_HB_cross_all_registers)` Blueprint

### D.1 Exact Mathematical Collective Variables & OpenMM `8.6.1` Native Force Implementation

Implement natively in **OpenMM `8.6.1`** (already verified installed in `/data/miniforge3/envs/mtgase_md/bin/python` on `cloud` — zero PLUMED compilation needed!) using `CustomCentroidBondForce`, `CustomBondForce`, `RMSDForce`, and `CustomCVForce`:

1. **CV1 — Wall-to-Wall Distance `d_wall` (`nm` in OpenMM, reported in `Å`):**
   $$d_{\text{wall}} = \left\| \frac{1}{|W_1|} \sum_{i \in W_1} \mathbf{r}_{i,\text{C}\alpha} - \frac{1}{|W_2|} \sum_{j \in W_2} \mathbf{r}_{j,\text{C}\alpha} \right\|$$
   Implemented via `CustomCentroidBondForce(2, "distance(g1, g2)")` with equal unit weights on `Cα` atoms of `W1` and `W2`.
2. **CV2 — Register-Agnostic Cross-Cleft H-Bond Coordination `n_HB_cross_all_registers` (unitless):**
   $$n_{\text{HB}} = \sum_{i \in H_1} \sum_{j \in H_2} \left[ s\!\left(r_{N_i, O_j}\right) + s\!\left(r_{O_i, N_j}\right) \right], \qquad s(r) = \frac{1 - (r / r_0)^6}{1 - (r / r_0)^{12}} = \frac{1}{1 + (r / r_0)^6}$$
   with **`r_0 = 0.33 nm` (`3.30 Å`)** (`n = 6, m = 12`; note the exact algebraic simplification `1 / (1 + (r / r_0)^6)` has **zero removable `0/0` singularity at `r = r_0`**, smooth exact analytical derivatives everywhere, `s(2.9 Å) = 0.68`, `s(3.3 Å) = 0.50`, `s(4.5 Å) = 0.14`, `s(6.0 Å) = 0.027`). Implemented via `CustomBondForce("1.0 / (1.0 + (r / 0.33)^6)")` over ALL `(N_i, O_j)` and `(O_i, N_j)` pairs (`i ∈ H1, j ∈ H2`), wrapped inside `CustomCVForce`.
   - **Zero-Bias Sanity Note:** Because every `(i, j)` pair across `H1 × H2` is included (e.g., `11 × 10 × 2 = 220` pairs for `bb08_s1`), `n_HB` automatically tracks Reg 0, Reg +2, Reg +4, and any off-register cross-cleft β-bridge without biasing toward a single register.
3. **2D Harmonic Umbrella Bias (`CustomCVForce`):**
   $$U_{\text{umb}}(d_{\text{wall}}, n_{\text{HB}}) = \frac{1}{2} k_d \left(d_{\text{wall}} - d_0^{(w)}\right)^2 + \frac{1}{2} k_n \left(n_{\text{HB}} - n_0^{(w)}\right)^2$$
   Default force constants: **`k_d = 1,500 kJ mol⁻¹ nm⁻²`** (`3.58 kcal mol⁻¹ Å⁻²`) and **`k_n = 25 kJ mol⁻¹`** (`5.98 kcal mol⁻¹` per unit `n_HB`); increase locally to `k_d = 2,500 kJ mol⁻¹ nm⁻²`, `k_n = 40 kJ mol⁻¹` only if a barrier window shows `< 15%` neighbor overlap.
4. **Flat-Bottom Autonomous Core-RMSD Restraint (`RMSDForce` inside `CustomCVForce`):**
   $$U_{\text{core}}(\text{RMSD}_{\text{core}}) = \frac{1}{2} k_{\text{core}} \max\!\left(0,\; \text{RMSD}_{\text{core}} - r_{\text{cut}}\right)^2, \qquad r_{\text{cut}} = 0.30\text{ nm}\;(3.0\text{ Å}), \quad k_{\text{core}} = 5,000\text{ kJ mol}^{-1}\text{ nm}^{-2}$$
   Prevents umbrella bias from unfolding the autonomous hydrophobic core while applying **strictly zero force (`U_core = 0`)** throughout normal thermal fluctuations (`RMSD_core <= 3.0 Å`).
5. **Flat-Bottom Lateral Corridor Restraint (`k_corr`):**
   Keep trajectories inside the physical opening corridor without constraining the MFEP: apply a soft upper wall **`k_corr = 2,000 kJ mol⁻¹ nm⁻²`** ONLY above `d_wall > d_max_corr` (`2.0 nm` for `bb08_s1`/`bb04_v04`/`v43_bb03`, `2.6 nm` for `Spy003`, `2.2 nm` for `Dog`) so the outer strand cannot peel `> 20 Å` off into solvent.

### D.2 Exact Verified 1-Based Residue Lists for ALL 6 Systems

Every range below was verified directly on the real holo & apo CIFs (`apo vs holo core_CA_RMSD = 0.39–1.37 Å`):

| System | `L_c` | `W1` (`d_wall` `Cα`) | `W2` (`d_wall` `Cα`) | `H1` (`n_HB` `N,O`) | `H2` (`n_HB` `N,O`) | `core_CA_set` (Flat-Bottom RMSD Ref = Holo A) | `d_holo` / `d_closed` (`Å`) | Auxiliary Orthogonal CVs |
|---|---|---|---|---|---|---|---|---|
| **`bb08_s1_mpnn3`** | `106` | `51–57` (`C_β2`) | `82–87` (`C_β4`) | `49–59` | `80–89` | `2–48, 60–74, 89–105` (`79` res; core RMSD `1.37 Å`) | `13.71` / `5.36` | `n_HB_b3b4` (`76–80` vs `81–86`), `N_water_cleft`, `rigid_Tag_bb_clashes` |
| **`bb08_s1_res3` & Part A Best Anti-Zip** | `106` | `51–57` (`C_β2`) | `82–87` (`C_β4`) | `49–59` | `80–89` | `2–48, 60–74, 89–105` (`79` res) | `13.76` / `5.59` | Identical to `mpnn3` |
| **`bb04_v04`** (`tB_B2_s3_T_inv_2_v04`) | `102` | `43–46` (`C_β3`) | `78–81` (`C_β5`) | `41–48` | `76–83` | `3–40, 49–75, 85–100` (`81` res; core RMSD `1.07 Å`) | `14.26` / `17.07` (apo open) | `N_water_cleft`, `rigid_Tag_bb_clashes` |
| **`v43_bb03`** (Neg. Trap Control) | `102` | `3–7` (`C_β1`) | `95–101` (`C_β7`) | `1–9` | `93–102` | `12–91` (`80` res; core RMSD `0.85 Å`) | `14.64` / `6.03` | `N_water_cleft`, `rigid_Tag_bb_clashes` |
| **`Spy003`** (Pos. Autoinh. Control) | `116` | `4–9` (`V4–S9` lid) | `31–37` (`C_β1`) | `3–10` | `29–38` | `23–109` (`87` res; core RMSD `1.31 Å`) | `26.68` (`>14.0` open) / `6.17` | `N_water_cleft`, `rigid_Tag_bb_clashes` |
| **`Dog`** (Pos. Open-Cradle Control) | `107` | `10–16` (`C_β1`) | `78–84` (opp. loop) | `8–17` | `76–86` | `7–75, 87–102` (`85` res; core RMSD `1.29 Å`) | `12.74` / `12.06` (apo open) | `N_water_cleft`, `rigid_Tag_bb_clashes` |

### D.3 2D Corridor Window Grid, Bidirectional Seeding, REUS & MBAR Analysis

1. **Thermodynamically Exact `4 fs HMR` Speedup:** Use `ff19SB + OPC + 150 mM NaCl` with **`hydrogenMass = 3.0 amu`, `dt = 4.0 fs`** (`310 K`, `LangevinMiddleIntegrator`, `MonteCarloBarostat`). Equilibrium configurational partition function $Z = \int e^{-\beta U(\mathbf{r})} d\mathbf{r}$ is strictly mass-independent, giving `~950 ns/day/GPU` (`~1.9 µs/day` across `2× RTX 4090s`).
2. **Corridor 2D Window Grid (`40` Windows Total per System):**
   Instead of wasting compute on unphysical corners (e.g., `d_wall = 17 Å` with `n_HB = 6`), place **`40` windows strictly along the physical 2D opening corridor** `(d_0, n_0)` in 3 overlapping bands:
   - **Closed Basin & Unzipping Saddle (`d_wall ∈ [5.0, 10.5] Å`, `24` windows):** `8` `d_wall` slices (`5.2, 6.0, 6.8, 7.6, 8.4, 9.2, 10.0, 10.8 Å`) × `3` `n_HB` levels following the corridor (`high-HB`, `mid-HB`, `low-HB`, spacing `Δn_HB = 1.2–1.5`; e.g., at `d = 5.2–6.8 Å`: `n_0 ∈ {5.5, 4.0, 2.5}`; at `d = 7.6–9.2 Å`: `n_0 ∈ {4.0, 2.5, 1.0}`; at `d = 10.0–10.8 Å`: `n_0 ∈ {2.5, 1.2, 0.2}`).
   - **Transition / Register-Slip Region (`d_wall ∈ [11.5, 13.5] Å`, `8` windows):** `4` `d_wall` slices (`11.5, 12.2, 12.9, 13.6 Å`) × `2` `n_HB` levels (`{1.5, 0.2}`).
   - **Open Binding-Competent Basin (`d_wall ∈ [14.3, 18.5] Å`, `8` windows):** `8` `d_wall` slices (`14.3, 14.9, 15.5, 16.1, 16.7, 17.3, 17.9, 18.5 Å`) × `1` `n_HB` level (`n_0 = 0.0`).
   - *(For `Spy003`, extend the open-basin 1D tail `14.5 → 22.0 Å` in `1.0 Å` steps; `40` windows total.)*
3. **Bidirectional Forward + Reverse Seeding & Hysteresis Gate (MANDATORY):**
   - Generate **Forward seeds (`Closed → Open`)** via `5 ns` gentle Steered MD pulling from `closed_apo` to `open_apo`, AND **Reverse seeds (`Open → Closed`)** via `5 ns` gentle Steered MD from `open_apo` to `closed_apo`.
   - Run **two independent `10 ns/window` REUS halves** (`40 × 10 ns = 400 ns` Forward-seeded + `40 × 10 ns = 400 ns` Reverse-seeded = **`800 ns` total = `~10–11 h` on `2× RTX 4090s`**), discarding the first `2 ns/window` as equilibration.
   - **Replica-Exchange Protocol (REUS):** Attempt nearest-neighbor Metropolis exchanges in `(d_0, n_0)` space every **`2 ps`** (alternating even/odd neighbor pairs along `d_wall` and `n_HB` diagonals), targeting **`20–40%`** acceptance rate. Run `20` windows per RTX 4090 using `2` persistent OpenMM worker processes per GPU (`4` workers across `2` GPUs, CUDA MPS enabled, cycling contexts or batched workers with `setState()` in memory).
   - **MBAR Reconstruction & Hysteresis Gate:** Install `pymbar` in `mtgase_md` (or use verified self-consistent MBAR solver checked against `pymbar`) on all `800 ns` (`1 ps` CV samples) to reconstruct 2D `W(d_wall, n_HB)` with `200`-block bootstrap uncertainties. **MANDATORY CONVERGENCE GATE:**
     $$\left|\Delta G_{\text{open}}^{\text{fwd}} - \Delta G_{\text{open}}^{\text{rev}}\right| \le 1.0\text{ kcal/mol}$$
     AND monitor `n_HB_b3b4` and `N_water_cleft` across fwd vs rev halves; if hysteresis `> 1.0 kcal/mol`, extend REUS to `20 ns/half` (`1.6 µs` total) before making a Red/Green call.

### D.4 Basin-Integrated Free Energies, Calibration Anchors & Green/Yellow/Red Decision Gates

**MANDATORY Basin Integration** (NEVER use single-point minima, which omit open-state conformational entropy):
- **Open Binding-Competent Basin $\mathcal{O}$:** `d_wall >= d_holo - 1.5 Å` (for `Spy003`: `d_wall >= 13.5 Å`) **AND** `n_HB_cross <= 0.5` **AND** mean bin `rigid_Tag_bb_clashes <= 10`.
- **Closed Basin $\mathcal{C}$:** `d_wall <= 8.5 Å` **AND** `n_HB_cross >= 2.0`.
- **Exact Observables (`RT = 0.616 kcal/mol` at `310 K`):**
  $$\Delta G_{\text{open}} = -RT \ln \frac{\iint_{\mathcal{O}} e^{-W(d,n)/RT}\,dd\,dn}{\iint_{\notin \mathcal{O}} e^{-W(d,n)/RT}\,dd\,dn}, \qquad \Delta G^{\ddagger}_{\text{open}} = W_{\text{saddle}}(\text{MFEP}) - W_{\min}(\mathcal{C})$$

**Mandatory Calibration Control Anchors (run first / in parallel through identical Stage ii pipeline):**
1. **`v43_bb03` (Negative Closed-Trap Control):** MUST read **`ΔG_open >= +6.0 kcal/mol`**, `ΔG‡_open >= 12.0 kcal/mol`.
2. **`Spy003` (Positive Fast-Autoinhibited Control, `k_2 = 5.5 × 10⁵ M⁻¹ s⁻¹`):** MUST read **`ΔG_open <= +2.5 kcal/mol`** and **`ΔG‡_open <= 7.0 kcal/mol`**. *(If `Spy003` reads `> +3.0 kcal/mol`, HALT immediately and diagnose CV / `ff19SB+OPC` β-HB offset before rejecting any design!)*
3. **`bb04_v04` & `Dog` (Positive Constitutively Open Controls):** MUST read **`ΔG_open <= 0.0 kcal/mol`** (`p_open >= 0.50`).

**Quantitative Go / No-Go Decision Gates (targeting `k_2 >= 2 × 10³ M⁻¹ s⁻¹` at pH 7.0–7.4, nM–µM):**
- **GREEN / GO (Advance directly to wet-lab / holo catalysis validation; SKIP Stage iii):**
  `ΔG_open <= +1.5 kcal/mol` (`p_open >= 0.08`) **AND** `ΔG‡_open <= 7.0 kcal/mol` **AND** `|ΔG_fwd - ΔG_rev| <= 1.0 kcal/mol`.
- **YELLOW / CONDITIONAL (Trigger Stage (iii) persistent-GPU `dt = 2.0 fs` 2D WESTPA+haMSM or MFEP Path-CV Unimolecular FFS on `cloud:0,1`):**
  `+1.5 < ΔG_open <= +3.0 kcal/mol` (`0.008 <= p_open < 0.08`) **AND** `ΔG‡_open <= 9.5 kcal/mol`. Stage (iii) passes ONLY if measured `k_open >= 1.0 s⁻¹` AND holo catalysis `P_NAC >= 0.50`. *(Stage iii persistent-GPU architecture: `2–3` persistent OpenMM workers per RTX 4090 under CUDA MPS, `dt = 2.0 fs` NO HMR, in-memory `context.setState()` reset `< 0.5 ms`, `tau = 20–50 ps`, MAB 2D binning on `(d_wall, n_HB_cross)` + `n_HB_b3b4` in haMSM.)*
- **RED / NO-GO (Reject or structurally re-anchor; DO NOT run Stage iii FFS/WESTPA):**
  `ΔG_open > +3.5 kcal/mol` (`p_open < 0.003`) **OR** `ΔG‡_open > 11.0 kcal/mol` (unless `Spy003` control calibration fails).

### D.5 Mandatory Neon Real-Artifact Dry Tests for `Coder` (Part D)

Before launching any `10–12 h` REUS production run on `cloud`, `Coder` MUST execute and report raw numbers for ALL 5 real-artifact dry tests:
1. **CV Mathematical & Analytical Gradient Verification on Real CIFs (`mpnn3_c0` & `mpnn3_open`):**
   - Evaluate OpenMM `CustomCVForce` (`d_wall`, `n_HB_cross`, `core_RMSD`) on real `mpnn3` closed (`seed-101_sample-0`) and open (`seed-303_sample-4`) coordinates; assert OpenMM `d_wall` matches independent NumPy computation to **`< 1e-5 nm`** (`5.36 Å` vs `16.69 Å`), `n_HB_cross` matches independent NumPy `sum 1/(1+(r/3.3)^6)` to **`< 1e-5`** (closed `>= 4.5`, open `<= 0.3`), and `core_RMSD` matches Kabsch NumPy to **`< 1e-4 nm`** (`1.37 Å` and `0.39 Å`, giving `U_core == 0.0 kJ/mol` since both `< 3.0 Å`).
   - Verify OpenMM analytical CV forces match central finite differences (`δ = 1e-5 nm`) on 10 randomly selected `C_β2`/`C_β4` atoms to relative error **`< 1e-4`** (proving zero discontinuity or missing pair bug!).
2. **Flat-Bottom Wall Activation Test:** Artificially scale `core_CA_set` coordinates of `mpnn3` by `1.15×` (`core_RMSD > 3.5 Å`) and displace `C_β4` to `d_wall = 22.0 Å`; assert `U_core > 0` and `U_corr > 0`, whereas on native `mpnn3_open` (`core_RMSD = 0.39 Å`, `d_wall = 16.69 Å`), `U_core == 0.0` AND `U_corr == 0.0`.
3. **4-Window Mini-REUS Exchange & Overlap Dry Run (`50 ps/window`, `4 fs HMR` on `cloud`):** Run 4 adjacent `mpnn3` corridor windows (`d_0 = 5.2, 6.0, 6.8, 7.6 Å`, `n_0 = 5.0, 4.2, 3.4, 2.6`) with `2 ps` REUS swaps; assert: (a) `0` NaN/energy explosions at `4 fs HMR`, (b) empirical replica-exchange acceptance rate in **`15–65%`** (non-zero swaps actually occur!), (c) adjacent CV histograms overlap cleanly, and (d) measured throughput `>= 800 ns/day/GPU`.
4. **Synthetic Known-PMF MBAR Recovery Test:** Generate synthetic Boltzmann samples across the exact `40`-window 2D corridor grid from an analytical double-well potential `W_true(d, n)` with known `ΔG_open = +2.20 kcal/mol` and `ΔG‡_open = 7.50 kcal/mol`; run the exact production MBAR + basin-integration script and assert recovered `ΔG_open` is within **`±0.15 kcal/mol`** of `+2.20 kcal/mol` and `ΔG‡_open` within **`±0.25 kcal/mol`** of `7.50 kcal/mol`.
5. **All-6-System Topology & Residue-Index Dry Build:** Build solvated OpenMM topologies (`ff19SB + OPC + 150 mM NaCl`) for all 6 systems in Table D.2; assert exact atom-index resolution (`len(W1_CA)`, `len(W2_CA)`, `len(H1)*len(H2)*2`, `len(core_CA_set)` match Table D.2 with zero missing atoms/terminal-atom KeyErrors).
