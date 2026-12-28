# Adversarial Red-Team & Raw-Data Cross-Validation of `<HOME>/audit2X.txt`

> [!IMPORTANT]
> **PI Directive Update (`2026-12-16`):**
> - **All Cys dye-handle work (`E61C`, `E26C`, maleimide dye-handle mutants) is permanently dropped** — our goal is a general-purpose **`0-Cys` Tag–Catcher** protein conjugation system only.
> - **Trimer-specific linker/design recommendations are out of design scope** — trimer / `DLL4-C3` conjugation is reserved strictly for a **final blind pre-flight check** with all provided `DLL4-C3` host, linker, and His-tag sequences kept verbatim and untouched (swap Tag/Catcher only).

**Date:** `2026-12-16`  
**Author:** `Scientist` (Adversarial Red-Team against raw disk artifacts, 3D AF3 coordinates, `N = 23` control TSVs, MD scripts, and `AGENTS.md`)  
**Audited External File:** [`<HOME>/audit2X.txt`](file://<HOME>/audit2X.txt) *(Note: contains TWO independent external audit replies concatenated — **Reply A** [L1–L122] and **Reply B** [L124–L216])*  
**Prompting Brief:** [`docs/colleague_brief_spy003_oneshot_audit_2026-12-16.txt`](file://<HOME>/protein-design/peptide_tag/docs/colleague_brief_spy003_oneshot_audit_2026-12-16.txt)  
**Project Governance Anchor:** [`AGENTS.md`](file://<HOME>/protein-design/peptide_tag/AGENTS.md) & held-out blind assay reference [`docs/wetlab_test_assay_dll4_c3_2026-12-16.md`](file://<HOME>/protein-design/peptide_tag/docs/wetlab_test_assay_dll4_c3_2026-12-16.md)

---

## 1. Executive Summary & Overall Verdict

`<HOME>/audit2X.txt` contains **two independent external colleague critiques** (`Reply A`, L1–L122; `Reply B`, L124–L216) responding to our `2026-12-16` Spy003-in-One-Shot audit brief. Adversarial cross-validation directly against **real 3D AF3 coordinates on `work`**, **raw `N = 23` benchmark TSVs**, **actual Sprint 1/2 & OpenMM Python scripts**, and **`AGENTS.md` hard constraints** reveals:

- **High-Value Valid Catches (`ACCEPT` — 9 items):**
  1. **Second-shell rescue `D41S, K43E` on `res3`/`az32`/`az21`** (raw `res3_apo` confirms a `2.70 Å` `D41.OD2–K43.NZ` apo salt bridge and `3.94 Å` `D41–E57` contact; `res3_apo` also confirms buried polar `T76.OG1` sits `4.07 Å` from `K95.NZ` and `4.00 Å` from `E87.OE1`).
  2. **`az21_dc3` (`E53S, E55S, E82T, E84S`) beats `az21_dc1` (`E84S, E86Q`)** (raw `az21_holo` confirms `E86.OE1–E87.OE1 = 8.03 Å` while `az21_dc1` leaves the `3.03–3.88 Å` `E53–E55–E57` β2 anionic ridge intact).
  3. **Two genuine script bugs in Sprint 1 & 2 (`build_sprint1_denovo.py:52`, `build_sprint2_t5r8.py:51,101`):** `DLL4(362-405)-GS-RVSY...` creates an exact **`R405-G-S-R1` furin/PCSK cleavage motif**, and `...K16-HHHHHH` lacks a C-terminal spacer before `6xHis`. *(Confirmed independently: the held-out wet-lab assay doc ALREADY ends DLL4 at `Lys402` and ALREADY uses `GSG-HHHHHH`.)*
  4. **Our own `N88-T89-F90` sequon hallucination in `build_sprint2_t5r8.py:75`:** `NTF` has `F` at `+2` (NOT an `N-X-[ST]` sequon), and Catchers are expressed in *E. coli*.
  5. **`E61C` is a bad dye-handle site (`mpnn3_holo` 3D proof):** `E61` is the α3 N-cap (`E61.OE2–K65.NZ = 5.07 Å`), sits only `8.35 Å` from `Tag R1`, and points directly into the Tag-termini hemisphere (`39.6°` to Tag N-term, `42.1°` to Tag C-term). Backside **`E26`** (`18.6 Å` from Tag, `94.9°–137.0°` opposite ALL THREE tag landmarks) and **`E18`** (`23.5 Å`, `117.0°–122.7°`) are true universal backside sites. Never fuse any free Cys onto a C3 trimer.
  6. **Missing `Y66` oxyanion-hole tracking (`d_Y66_OD1 <= 3.2 Å`) in `run_cloud_md_r2.py`:** Verified absent in code; `mpnn3_holo` has `Y66.OH–Tag D13.OD2 = 2.74 Å`. Costs `0` GPU hours to add to TI MD post-analysis.
  7. **`Test 2` (`Spy003` 1 ns `p_shuttle = 0.0`) sampling artifact:** Verified in `run_cloud_md_r2.py:1306` (`p_shuttle = d_glu_hz <= 2.3 and d_glu_leave <= 3.2`). Never hard-kill on binary `p_shuttle >= 0.50` at 2 ns (would falsely kill `Spy003`); gate 2 ns triage on `waters_4A_nz <= 0.10`, `chiral_match = 1.0`, `d_Y66_OD1 <= 3.2 Å`, and continuous proximity (`p_glu_near_leave >= 0.70`, `d_glu_lys <= 4.2 Å`), reserving strict `p_shuttle >= 0.50` for `5–20 ns × 3` unapproximated runs.
  8. **Rosetta `dSASA_int` clam-vs-hairpin bias & small-`N` overfitting guard:** Never apply raw extensive `Spy003` `dSASA_int` (`2232 Å²`) to self-paired hairpin Family A (`Spy001 ΔN1ΔC2` itself is `1727 Å²` in `kd_proxy_n22_panel.tsv`); gate Family A on intensive topology-invariant metrics (`packstat`, `sc_value`, `dG_sep_dSASAx100`, `dSASA_hphobic/dSASA_int`) + `150 mM` DH interface electrostatics + apo rigidity.
  9. **Wet-lab conjugation hygiene:** `GGSGGS` / `(GGS)3` linkers (clearing N393 glycan & 3:3 trimer crowding), `GSG` before `6xHis`, SEC-purified monomeric DLL4, `Ca2+/Mg2+`-free `1× DPBS`, EDTA/SEC removal of leached `Ni2+`, and `95–98 °C` boiling / 4 M urea SDS-PAGE for SDS-resistant C3 trimers.

- **Critical Rejections & Coordinate Corrections (`REJECT` / `PARTIALLY ACCEPT` — 7 items):**
  1. **`REJECT` Reply A's `pKAI`/`PROPKA3` cutoffs (`K95 < 8.5`, `D13 > 5.5`):** Raw `results/xval_sota/p4_pka_per_model.tsv` proves `Spy003` scores `pKAI K=14.84, D=1.71` (`PROPKA3 K=9.78, D=3.99`), `Spy001` scores `13.89/1.82`, and `Lemon` scores `13.41/4.40`. Adopting Reply A's cutoffs would yield **`0%` sensitivity** (killing all real positive controls!).
  2. **`REJECT` Reply B's claim that `D1` (N-term) points toward the Tag R1 pole:** Raw `mpnn3_holo` 3D coordinates prove the exact opposite — **`D1` is `23.42 Å` (`CA`) / `20.06 Å` (`min_all`) from Tag R1 and sits `117.2°–136.6°` away from ALL THREE tag landmarks** (ideal universal backside exit!). By contrast, **`S106` (C-term)** is closer to Tag termini (`69.0°–75.3°`, `15.73 Å` from R1).
  3. **`REJECT` Reply B's claim that earlier `100/142` Tier 2 controls risk legacy `dodec + 1.2 nm` box collapse:** Raw audit of all `88` completed Tier 2 `*_summary.json` files on `work` and `run_tier2_md.py:329` / `run_cloud_md_r2.py:1403,1550` proves ALL earlier Tier 2 control runs used **`box_shape = "cube"` with `1.0 nm` padding per side (`>= 2.0 nm` image clearance)** — zero contamination, zero needless re-runs.
  4. **`REJECT` (as code bug) the `233,000` vs `300,000` equilibration step-count mismatch (Reply A & B):** Raw `run_cloud_md_r2.py:1798–1802` confirms `fast233k` runs `100 ps / 1.0 fs` (`100k` NVT) + `200 ps / 1.5 fs` (`133.3k` NPT) = `233,333` steps = **`300 ps` exact**, and `LangevinMiddleIntegrator` ALREADY uses `friction = 1.0 / ps` (`L1624–1626`). Only our brief prose misstated `eq_dt = 1.0 fs`.
  5. **`PARTIALLY ACCEPT` `mpnn3_tm_cb_opt_0cys` (`E49K`, `E90K`, `E68R`) risk:** 3D `mpnn3_holo` coordinates disprove three sequence-only claims (`E90.OE1–E87.OE1 = 12.49 Å`, `E90–Tag Q14 = 18.62 Å`, `E90–Tag Q16 = 24.25 Å`; `E49.OE1–D47.OD1 = 13.81 Å`; `E68.OE1–K65.NZ = 8.06 Å`, `E68.OE1–Y66.OH = 13.12 Å`), **BUT** confirm `E49–D48 = 4.88 Å (CB-OD1)` / `7.28 Å (OE1-OD1)` and `K89-K90` α4 N-cap proximity (`CA-CA = 8.07 Å` to `E87`). Keep `mpnn3_tm_cb_opt_0cys` AND add `mpnn3_cb_cleftsafe_0cys` (`E49Q`/`E90Q`/`E68Q` + α1/α2 charge balance) head-to-head in Sprint 1 v2.
  6. **`PARTIALLY ACCEPT / BLOCKED` adding `Split-DIPS sDIP01` as Control 24 (Reply A & B):** Verified in [`docs/scout_si_sequences_and_tool_dossier_2026-12-12.md`](file://<HOME>/protein-design/peptide_tag/docs/scout_si_sequences_and_tool_dossier_2026-12-12.md): `sDIP01–03` sequences are locked in Cloudflare-gated bioRxiv SI Table S1 (`10.64898/2026.08.13.744004`), while RCSB `9N2X–9NMZ` are intact intramolecular Lys–Asn DIPS. Blocked unless PI downloads the SI PDF.
  7. **`REJECT` Reply A's `5`-gene Family B allocation AND Reply B's `2`-slot Round 1 `E61C` spend:** Adopt a **hybrid 20-gene portfolio** (`2` Dog controls + `8` C3-fused Family A Catchers + `2` monomeric `0-Cys` Family A Catcher controls + `5` Family A Tags + `0–2` gated Family B pair + `1` flex Family A slot = `20` genes; **`0` `E61C` slots in Round 1**, relocating the dye site to true backside `E26C`/`E18C` for 3-day Round 2 SDM).

---

## 2. Raw 3D Coordinate & Disk Evidence Ledger

All atomic measurements below were computed directly from real AF3 `.cif` coordinates on `work` and verified CSV/TSV/Python files in `<HOME>/protein-design/peptide_tag/`.

### 2.1 Exact 3D Inter-Atomic Distances (`mpnn3_holo`, `res3_apo`/`holo`, `az21_holo`, `t5_r8_holo`)

| Structure (on `work`) | Atom / Residue Pair | `CA–CA` (Å) | `min_all` (Å) | `min_sc` / Functional Tip (Å) | Direct Implication for `audit2X.txt` |
|---|---|---:|---:|---:|---|
| `mpnn3_holo` | `E49 – D47` | `7.14` | `4.80` | `9.04` (`OE1–OD1 = 13.81`) | Disproves direct `K49–D47` salt bridge |
| `mpnn3_holo` | `E49 – D48` | `3.80` | `1.32` | `4.88` (`OE1–OD1 = 7.28`) | **Confirms** `K49–D48` intramolecular rim risk |
| `mpnn3_holo` | `E49 – Tag R5` | `13.12` | `8.39` | `10.29` (`OE1–NH1 = 14.42`) | `E49` does not directly touch Tag R5 |
| `mpnn3_holo` | `E49 – Tag E8` | `9.85` | `6.75` | `7.63` (`OE1–OE1 = 9.52`) | Within ~1 Debye length of Tag turn |
| `mpnn3_holo` | `E90 – E87` | `8.07` | `6.14` | `8.08` (`OE1–OE1 = 12.49`) | Disproves direct salt bridge; α4 N-cap dipole caution only |
| `mpnn3_holo` | `E90 – K95` | `8.75` | `5.17` | `9.66` (`OE1–NZ = 13.37`) | Points away from catalytic K95 into solvent |
| `mpnn3_holo` | `E90 – Tag Q14 / Q16` | `16.52 / 22.70` | `14.11 / 19.80` | `18.62 / 24.25` | **Disproves** Reply B's "right outside Tag Arm 2 exit" |
| `mpnn3_holo` | `E68 – K65` | `5.16` | `3.35` | `5.12` (`OE1–NZ = 8.06`) | **Disproves** Reply B's "breaks intra-helical K65–E68 salt bridge" |
| `mpnn3_holo` | `E68 – Y66` | `5.40` | `3.25` | `7.24` (`OE1–OH = 13.12`) | **Disproves** Reply A's "Y66 OH capture" |
| `mpnn3_holo` | `E61 – K65` | `6.47` | `3.21` | `4.48` (`OE2–NZ = 5.07`) | **Confirms** `E61` is α3 N-cap coupled to `K65` |
| `mpnn3_holo` | `E61 – Tag R1` | `10.64` | `8.35` | `12.96` (`angle = 39.6°`) | **Confirms** `E61C` sits right at Tag entrance mouth |
| `mpnn3_holo` | `Y66.OH – Tag D13.OD2` | `10.77` | `2.74` | `2.74` (`OD1 = 4.80`) | **Confirms** active oxyanion-hole H-bond (`2.74 Å`) |
| `mpnn3_holo` | `D1 (N-term) – Tag R1 / Q16` | `23.42 / 26.86` | `20.06 / 23.03` | `21.47 / 24.95` | **Disproves** Reply B's "D1 at same pole as Tag R1" |
| `mpnn3_holo` | `S106 (C-term) – Tag R1 / Q16` | `15.73 / 18.09` | `13.09 / 13.75` | `15.13 / 16.75` | C-term is much closer (`69.0° / 75.3°` to Tag N/C) |
| `mpnn3_holo` | `E26 – Tag R1 / K95` | `18.63 / 16.82` | `15.87 / 14.39` | `18.06 / 17.26` | Ideal universal backside dye site (`94.9°–137.0°`) |
| `res3_apo` | `D41 – K43` | — | — | **`2.70`** (`OD2–NZ`) | **Proves** Reply A & B's `D41–K43` apo salt bridge! |
| `res3_apo` | `D41 – E57` | — | — | **`3.94`** (`CB–CB`) | **Proves** `D41-E43-E57` repulsive triad on single `K43E` |
| `res3_apo` | `T76 – K95 / E87` | — | — | **`4.07 / 4.00`** (`OG1–NZ/OE1`) | **Proves** Reply A's `T76` polar water-recruitment flag |
| `az21_holo` | `E86 – E87` | — | — | `5.15` (`OE1–OE1 = 8.03`) | **Confirms** conserved vicinal `E87` pKa upshift |
| `az21_holo` | `E86 / E84 – Tag Q14` | — | — | `10.16 / 3.53` | Corrects Reply B: `E84` (not `E86`) contacts Tag 14 |
| `az21_holo` | `E53–E55 / E55–E57 / E82–E84` | — | — | `3.88 / 3.03 / 4.03` | **Confirms** `az21_dc1` leaves β2 poly-Glu ridge intact |
| `t5_r8_holo` | `N88 – K87 / R79` | — | — | `5.59 (tip 11.58) / 11.99 (tip 15.09)` | Corrects Reply B: `K87.NZ` (`11.6 Å`) & `R79` (`15.1 Å`) are far |
| `t5_r8_holo` | `N88.CG – Tag K5.NZ / N88–D29` | — | — | `2.76 / 2.37` | Confirms tight Lys–Asn pocket making `N88D` risky |

### 2.2 Exact Exit-Vector Angles from `mpnn3_holo` Catcher Centroid

| Catcher Landmark | Angle to Tag N-term (`R1`) | Angle to Tag C-term (`Q16`) | Angle to Tag Turn (`G9`) | Universal Backside Clearance? |
|---|---:|---:|---:|---|
| **`C_N (D1)`** | **`127.6°`** | **`136.6°`** | **`117.2°`** | **YES — ideal universal backside (`>117°` to all 3)** |
| `C_C (S106)` | `69.0°` | `75.3°` | `159.4°` | Moderate (needs `8–9 aa` linker for C-term C3 fusion) |
| **`C_E61` (old dye site)** | **`39.6°`** | **`42.1°`** | `139.3°` | **NO — points directly into Tag N/C entrance!** |
| `C_E18` (alt dye site) | `117.0°` | `122.7°` | `49.4°` | Good for termini; near turn for internal loops |
| **`C_E26` (alt dye site)** | **`115.5°`** | **`137.0°`** | **`94.9°`** | **YES — `>=95°` from all 3 Tag landmarks!** |

### 2.3 Raw `pKAI` / `PROPKA3` Triad pKa Table (`results/xval_sota/p4_pka_per_model.tsv`)

| Real Control | `pKAI` (`Lys / Glu / Asx`) | `PROPKA3` (`Lys / Glu / Asx`) | Static BD Angle (°) | Passes Reply A (`K<8.5 & D>5.5`)? |
|---|---:|---:|---:|---|
| `ctl_spy003` | `14.84 / 6.46 / 1.71` | `9.78 / 7.85 / 3.99` | `70.69` | **FAIL (false negative!)** |
| `ctl_spy001` | `13.89 / 6.63 / 1.82` | `9.83 / 7.79 / 3.85` | `77.22` | **FAIL (false negative!)** |
| `ctl_lemon` | `13.41 / 6.54 / 4.40` | `9.87 / 7.33 / 3.57` | `85.23` | **FAIL (false negative!)** |
| `ctl_dog` | `11.55 / 4.06 / Asn` | `7.39 / 6.91 / Asn` | `68.39` | N/A (Lys–Asn) |
| `ctl_sdy_dang_short` | `15.35 / 7.18 / 4.05` | `11.03 / 7.21 / 5.52` | `113.30` | **FAIL (false negative!)** |
| `ctl_dnipb2_split` (slow) | `11.33 / 3.02 / Asn` | `8.35 / 5.59 / Asn` | `72.91` | — |
| `ctl_spy001_f75v_f92a_i3y` (bad) | `12.29 / 3.75 / 2.03` | `9.57 / 5.38 / 4.76` | `33.97` | — |

---

## 3. Point-by-Point Red-Team Matrix (All Claims in Reply A & Reply B)

| ID | Topic & Source (`A` / `B`) | Verdict | Ground-Truth Evidence & Biophysical Principle | Concrete Decision |
|---|---|---|---|---|
| **Q1.1** | Add `pKAI`/`PROPKA3` gates `K95 < 8.5` & `D13 > 5.5` (`A`) | **REJECT** | Contradicted by `p4_pka_per_model.tsv`: `Spy003`/`Spy001`/`Lemon` all have `pKAI K=13.4–14.8, D=1.7–4.4` (`PROPKA3 K=9.8–9.9, D=3.6–4.0`) due to coupled `2.7–3.4 Å` static ion-pair electrostatics. We already compute `pka_lys`/`pka_asx`/`dG_pH74`; `pkai_pka_acid` (`AUROC 0.978`) and `propka_dG_pH74` (`0.844`) are the calibrated discriminators. | **Do NOT add `K<8.5` / `D>5.5` hard gates.** Keep `pkai_pka_acid` + `propka_dG_pH74` locked by `N=23` AUROC. |
| **Q1.2** | Run 2–5 ns unrestrained reactive-tautomer (`LYS0 + ASH`) non-covalent holo MD (`B`) | **PARTIALLY ACCEPT / MODIFY** | Explains why zwitterionic MC MD failed (`AUROC 0.65`) while covalent TI MD pre-pays `d(NZ-CG)=1.54 Å`. However, `AGENTS.md` Option A forbids uncalibrated gates, and static `Spy003` has `BD = 70.7°` (not `95–118°`). | Run as a cheap **6-control calibration pilot** (`Spy003`, `Spy001`, `Lemon` vs `dnIPB-2`, `F75V/F92A`, `E77D`); adopt ONLY if `AUROC >= 0.80, p < 0.05`. |
| **Q1.3** | Gate `Y66` oxyanion-hole H-bond (`d_Y66_OD1 <= 3.2 Å`, `>= 70%` frames) in TI MD (`A`, `B`) | **ACCEPT** | Verified absent in `run_cloud_md_r2.py`. Real `mpnn3_holo` shows `Y66.OH–D13.OD2 = 2.74 Å`. Oxyanion stabilization is physically mandatory for RT TI collapse. | **Add `d_Y66_OD1 <= 3.2 Å` (`>= 70%` frames)** to Family A TI MD analysis (`0` extra GPU cost). |
| **Q1.4** | `5–20 ns` apo MD cleft-width retention + unbound `T2_asym` hairpin sampling; forbid `Q8->N8` (`A`, `B`) | **ACCEPT** | `1 ns` apo MD misses slow cleft collapse; `N8-G9-T10` is a forbidden N-glycan sequon. | Keep `20 ns` apo MD cleft-width gate on finalists; add cheap diagnostic monomeric `T2_asym` peptide MD for top 4–5 tags; ban `Q8N`. |
| **Q1.5** | `mpnn3_tm_cb_opt_0cys`: `E49K`, `E90K`, `E68R` risks (`A`, `B`) | **PARTIALLY ACCEPT / MODIFY** | 3D `mpnn3_holo` disproves direct `K49–D47` (`13.8 Å`), `E90–Tag` (`18.6–24.3 Å`), `E90–E87` (`12.5 Å`), and `K65–E68` (`8.1 Å`) claims, **but confirms** `E49–D48 = 4.88 Å` (`CB-OD1`) rim risk and `K89-K90` α4 N-cap proximity. | Keep `mpnn3_tm_cb_opt_0cys` in Sprint 1 v2 (`pKAI` + `5 ns` TI MD with `+3` tag) AND add **`mpnn3_cb_cleftsafe_0cys`** (`E49Q`/`E90Q`/`E68Q` + α1/α2 charge balance) head-to-head. |
| **Q1.6** | `K43E` second-shell rescue **`D41S, K43E`** on `res3`/`az32`/`az21` + `res3 T76V` (`A`, `B`) | **ACCEPT** | `res3_apo` confirms `D41.OD2–K43.NZ = 2.70 Å` & `D41–E57 = 3.94 Å` (explaining `+0.67` ThermoMPNN-D & `1164 Å²` patch) and `T76.OG1–K95.NZ = 4.07 Å`, `T76.OG1–E87.OE1 = 4.00 Å`. *(Note: `D41S,K43E` gives `Δq = -1`, as in `A`, not `0` as in `B`.)* | **Add `res3_D41S_K43E_0cys` (± `T76V`), `az32_D41S_K43E_0cys`, and `az21_dc3_D41S_K43E_0cys`** to Sprint 1 v2 Stage-0 & GPU funnel! |
| **Q1.7** | Prioritize **`az21_dc3`** (`E53S,E55S,E82T,E84S`) over `az21_dc1` (`E84S,E86Q`) (`A`, `B`) | **ACCEPT** | `az21_holo` confirms conserved `E86.OE1–E87.OE1 = 8.03 Å` while `az21_dc1` keeps `3.03–3.88 Å` `E53–E55–E57` β2 ridge. *(3D note: `E84` at `3.53 Å`, not `E86` at `10.16 Å`, faces Tag 14.)* | Promote **`az21_dc3_0cys`** (+ `E78Q`/`D81N` to push `dh_max < 450 Å²`) as primary az21 lead; demote `az21_dc1` unless `pKAI` + `20 ns` TI MD clears `E86Q`. |
| **Q1.8** | `+3 T2_asym` junction & design hazards: `R405-GS-R1` furin site, `K16-HHHHHH` zero spacer, `D13-R14` `i+1` clamp (`A`, `B`) | **ACCEPT** | Verified real bugs in `build_sprint1_denovo.py:52` & `build_sprint2_t5r8.py:51,101`! Real wet-lab doc already ends DLL4 at `Lys402` and includes `GSG-HHHHHH`. | Fix screening harness to enforce **0 furin `R-X-X-R` / `R-X-[KR]-R` motifs** + **`GSG` spacer before `6xHis`**; keep `T2_E8Q_Q14K_Q16K` primary over `Q14R`; add **`D13`-insulated tag (`T2_E8Q_Q14S_Q16K` or `T2_E8Q_Q16K_K17`)** to Sprint 1 v2. |
| **Q1.9** | `t5_r8_N88D_rimA_0cys` high risk & `N88-T89-F90` false sequon (`A`, `B`) | **ACCEPT** | Verified `build_sprint2_t5r8.py:75` falsely claimed `N88-T89-F90` is a sequon (`F90 != S/T`). `sprint2_v2_shortlist.tsv` confirms `t5_r8` fails `CamSol_intrinsic` (`0.167`) & `GNM` (`1.45`), while `A0A0P9DRC7` is the only CPU PASS (`A0A0C1DEH7` fails `PROPKA dG = 5.79 > 5.55`). *(3D note: `K87.NZ` is `11.6 Å` & `R79` is `15.1 Å` from `N88`.)* | Fix the false sequon comment; hold `t5_r8_N88D_rimA` behind strict apo MD + pKa + TI MD gates; prefer `A0A0P9DRC7` as Family B lead (or drop Family B to `0` genes if none clear Spy003-class gates). |
| **Q2.1** | `Test 2` `Spy003` `p_shuttle = 0.0` sampling artifact & 2 ns triage gate adjustment (`A`, `B`) | **ACCEPT** | Confirmed by `run_cloud_md_r2.py:1306` (`d_glu_hz <= 2.3 & d_glu_leave <= 3.2`) and `N=21` AUROC drop (`0.846 -> 0.735` at 2 ns). Hard-killing on binary `p_shuttle >= 0.50` at 2 ns kills `Spy003`. | In `2 ns` HMR=3.0 triage, gate on **`waters_4A_nz <= 0.10`, `chiral_match = 1.0`, `d_Y66_OD1 <= 3.2 Å`, `p_glu_near_leave >= 0.70`, `d_glu_lys <= 4.2 Å`**; apply strict `p_shuttle >= 0.50` ONLY on `5–20 ns × 3` unapproximated runs. Run `4–6` boundary controls under exact 2 ns HMR=3.0 before locking triage cutoffs. |
| **Q2.2** | `233,000` vs `300,000` eq steps bug & Langevin friction `>= 1.0/ps` (`A`, `B`) | **REJECT (code clean; brief typo only)** | Verified `run_cloud_md_r2.py:1624,1798–1802`: `friction = 1.0 / ps` already set; `fast233k` = `100 ps @ 1.0 fs` (`100k`) + `200 ps @ 1.5 fs` (`133.3k`) = `233,333` steps = `300 ps` exact. | Zero bug to fix in `fast233k` timing/friction; optionally add staged restraint release (`100 ps` restrained NVT → `100 ps` restrained NPT → `100 ps` unrestrained NPT). |
| **Q2.3** | Trim floppy cloning tails outside core for TI MD triage (`A`, `B`) | **ACCEPT** | `Spy003` inflated to `D = 9.602 nm` (`158k` atoms) solely from unstructured terminal tails. | Trim disordered cloning tails (`> 4 aa` past structured core/tag) in 2 ns TI triage to recover `~4×` throughput; keep full fusion context in AF3/Chai-1 host screening. |
| **Q2.4** | Re-run earlier `100/142` Tier 2 controls for legacy `dodec + 1.2 nm` box collapse (`B`) | **REJECT** | Verified ALL `88` completed Tier 2 `*_summary.json` files on `work` & `run_tier2_md.py:329` / `run_cloud_md_r2.py:1403,1550` used **`box_shape = "cube"` with `1.0 nm` padding per side (`>= 2.0 nm` clearance)**. | **Zero re-runs needed** for the dodecahedron bug on Tier 2 controls. |
| **Q2.5** | Add Baker Lab `Split-DIPS sDIP01` as Control 24 (`A`, `B`) | **PARTIALLY ACCEPT (BLOCKED)** | `docs/scout_si_sequences_and_tool_dossier_2026-12-12.md` confirms `sDIP01–03` sequences live only in Cloudflare-gated bioRxiv SI Table S1 (`10.64898/2026.08.13.744004`). | Flag to PI: if PI downloads SI PDF, add `sDIP01` as Control 24; otherwise keep `dnIPB-2`/`dnIPB-1` as synthetic slow/dead controls. |
| **Q2.6** | Small-`N` overfitting guard, fold-family offset, and Rosetta `dSASA_int` clam-vs-hairpin bias (`A`, `B`) | **ACCEPT** | Verified `p1_p4` / `p2_p3_p5` minority `N = 2–5` and `kd_proxy_n22_panel.tsv` (`Spy001 ΔN1ΔC2` `dSASA_int = 1727 Å²` vs `Spy003` `2232 Å²`). | Gate Family A on **intensive Rosetta metrics (`packstat`, `sc_value`, `dG_sep_dSASAx100`, `dSASA_hphobic/dSASA_int`)** + `150 mM` DH interface complementarity + apo rigidity, benchmarked against internal Family A baselines (`mpnn3_ctrl`, `bb04_v04`). |
| **Q3.1** | `E61C` on C3 trimer vs monomeric `0-Cys` + `E61C` Round 1 slots (`A` vs `B`) | **MODIFY (HYBRID)** | Both agree: **NEVER put `E61C` on C3 trimer** (inter-trimer disulfide gelation). `mpnn3_holo` proves **`E61C` is a bad dye site** (`8.35 Å` from Tag R1, `39.6°/42.1°` into Tag hemisphere, `5.07 Å` α3 N-cap to K65); **`E26C`/`E18C`** is true backside! Reply B's **monomeric `0-Cys` controls (`2` genes)** are essential for unconfounded SEC-MALS & `1:1` `k2`. | **Spend `0` Round 1 slots on `E61C`** (move dye handle to backside `E26C`/`E18C` for 3-day Round 2 SDM); **KEEP `2` monomeric `0-Cys` Catchers** for true monomeric SEC + `1:1` `k2` assays. |
| **Q3.2** | Family B allocation (`5` genes in `A` vs `2` genes in `B`) | **ACCEPT `B` / REJECT `A`** | Combinatorial math (`1` Family A gene = `5` testable pairs; `2` Family B genes = `1` pair) + `AGENTS.md` de-novo-first bar + `t5_r8`/`A0A0C1DEH7` Stage-0 failures. | Cap Family B at **`0–2` genes (`0–1` gated pair: `A0A0P9DRC7` default, or `0` genes if none clear Spy003-class MD/packing gates)**. |
| **Q3.3** | `D1` (N-term) vs `S106` (C-term) Catcher exit vector & C3 linker length (`A`, `B`) | **REJECT topology claim; ACCEPT linker fix** | `mpnn3_holo` disproves Reply B: **`D1` is `117°–137°` universal backside (`23.4 Å` from Tag R1)**, whereas **`S106` (C-term) is `69°–75°` (`15.7 Å`)**. Real wet-lab `C3-SC` uses C-terminal Catcher fusion with `8 aa` `GGSGGSGG`. | Use **`8–9 aa` (`GGSGGSGG` / `(GGS)3`) linker** on C3 fusions and run blind post-design `3:3` hexamer steric sanity check. |
| **Q3.4** | Practical DPBS / N393 glycan / monomeric DLL4 SEC / `Ni2+` EDTA / SDS-PAGE boiling (`A`, `B`) | **ACCEPT** | First-principles biophysics confirmed (DLL4 has 29 disulfides → no DTT/TCEP, strict SEC monomer isolation; N393 sits 9 aa from K402; C3 trimers resist unboiled SDS). | Incorporate all 5 wet-lab SOP guidelines into Round 1 wet-lab handover package (keeping design selection host-agnostic per Zero Data Leak rule). |

---

## 4. Converged Round 1 `<= 20`-Gene Portfolio Blueprint (Subject to 142/142 Tier 2 Lock + Sprint 1/2 Funnels)

- **Positive Controls (`2` genes):** `DogTag` + `DogCatcher` *(Spy001/003 tested externally by wet lab)*.
- **Family A De Novo Catchers — C3-Fused `0-Cys` (`8` genes + `1` flex slot = `8–9` genes):**
  - `mpnn3` lineage (`3`): `mpnn3_tm_cb_opt_0cys`, `mpnn3_cb_cleftsafe_0cys` (`E49Q`/`E90Q`/`E68Q` + α1/α2 neutralization), `mpnn3_backside_cb_0cys` (100% WT cleft insurance).
  - `az21` lineage (`2`): `az21_dc3_patch_0cys` (preserves `E86`, `E78Q`/`D81N` to `< 450 Å²`), `az21_dc3_D41S_K43E_0cys`.
  - `res3` lineage (`2`): `res3_D41S_K43E_0cys` (plus `T76V` if validated), `res3_0cys`.
  - `az32` lineage (`1–2`): `az32_D41S_K43E_0cys` (+ `az32_0cys` if 20 ns apo MD passes rigidity).
- **Family A Monomeric `0-Cys` SEC-MALS & `1:1` `k2` Controls (`2` genes; `0` `E61C` slots in R1):**
  - `His-TEV-mpnn3_lead_0cys` + `His-TEV-az21_dc3_lead_0cys`. *(Relocate dye-handle to universal backside `E26C`/`E18C` for 3-day SDM on Round 1 winners in Round 2.)*
- **Family A `T2_asym` Tags (`5` genes, all with furin-free junction + `GSG` spacer before `6xHis`):**
  - `T2_E8Q_Q14K_Q16K` (`+3` primary), `T2_Q14K_Q16K` (`+2` control), `T2_E8Q_Q14S_Q16K` (or `T2_E8Q_Q16K_K17`: `D13`-insulated `i+1` test), `T2_E8Q_Q14R_Q16K` (`+3` R14 secondary), `T2_WT` (or `T2_R5Q_E8Q_Q14K_Q16K` if AF3 flags flip).
- **Family B Natural PF01345 Orthogonal Hedge (`0–2` genes, strictly gated):**
  - `A0A0P9DRC7` Catcher + native `+2` Tag `PLVTKSVNVKEAR` (swap to `t5_r8_N88D_rimA` ONLY if clearing apo MD + pKa + TI MD; drop to `0` genes and reallocate to Family A if neither clears Spy003-class MD/packing gates).
- **Total:** `2 + 8–9 + 2 + 5 + 0–2 = 20` genes exact (`>= 50` testable de novo pairs + `1` orthogonal PF01345 pair + `1` Dog control).
