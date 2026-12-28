# Step 1 Hostile-Forensic Audit: Catalytic Motif Geometry, RFD4 Backbone Generation, Backbone Filtering & Natural Split Extraction (`2026-12-17`)

- **Auditor / Step Team-Leader:** `step1-motif-gen` (`gemini-4-neon-high`)
- **Overall Verdict:** **`CRITICAL` (`NEEDS_FIX` BEFORE harvesting Wave-9 `1,024` backbones)**
  - **Motif Construction (`MOTIF_LINEAR_CIF` & `MOTIF_HP16_CIF`) & RFD4 Theozyme Conditioning:** **`PASS`** (with 1 minor P2 annotation cleanup on `hp16 A/9`). Wave-9 RFD4 diffusion (`run_track3b_wave9_rfd4.py`) does **NOT** need to be halted or regenerated.
  - **Wave-9 Backbone Filtering (`build_wave9_af3_manifest.py`):** **`CRITICAL`** — 3 P0 blocking bugs (`mkdssp` 100% silent crash collapsing fold-class diversity, missing `score_exit_cone` & `mean_rasa` gates leaking `17.6%` / `28.6%` dead backbones, and index-shifted `approx_tm_score` collapsing `1.000 -> 0.5045` on a 1-aa shift) + 3 P1 high-impact gaps.
  - **Natural Splits (`A0A9X2H4H0_402`, `E6MHV8_500`) & `bb08` (`106-aa` hairpin):** **`NEEDS_FIX` / `FLAG`** — Cut-scars and loop split junctions are clean, **but `3/3` natural split leads fail `score_exit_cone` (`82.1°–88.6° < 90.0°`)** because `mine_isopeptide_exhaustive.py` omits exit-cone gating, and `bb08` exposes `~1.75×` more cleft hydrophobic SASA than `Spy003`.

- **Reproducible Real-Artifact Verification Suite:** [`tests/stepwise_audit_2026-12-17/test_step01_motif_and_backbone_gen.py`](file://<CONTROL_ROOT>/peptide_tag/tests/stepwise_audit_2026-12-17/test_step01_motif_and_backbone_gen.py)
  - **Command run on `work` (read-only, 0 GPU):** `<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python -u /tmp/test_step01_motif_and_backbone_gen.py`
  - **Result:** **`ALL 8/8 STEP-1 REAL-ARTIFACT VERIFICATION TESTS PASSED` (`24 s`, `exit 0`)**.
  - **RFD4 Shipped Validator (`check_annotated_cif.py`):** Run on `w9a_polyala14_L108_260x`, `w9a_polyala14_L96_uncond`, `w9b_hp16_L108_uncond`, and `dry_260x_L102` theozyme CIFs -> **`0 error(s), 3 expected informational warning(s), 0 note(s)`** on all 4.

---

## 1. Catalytic Motifs & RFD4 Theozyme Inputs (`run_track3b_wave9_rfd4.py`)

### 1.1 `MOTIF_LINEAR_CIF` (`spy003_triad_polyala14.cif`) & `MOTIF_HP16_CIF` (`bb08_triad_polyala16.cif`) — **`[TEST-CONFIRMED PASS]`** (`test_01`)
- **Source & Triad Geometry (`run_track3b_wave9_rfd4.py:100–171, 394–405`):**
  - Both motifs share identical catalytic triad coordinates grafted from `SRC_LINEAR_CIF` (`af3_holo_spy003_model.cif`, `K34 / D10 / E80`):
    - **`d(K.NZ–D.CG) = 2.595 Å`**, **`d(E.OE1–D.OD1) = 2.477 Å`**, **`d(E.OE2–D.OD2) = 2.518 Å`**, **`d(E.OE1–K.NZ) = 3.591 Å`** (`d(E.OE2–K.NZ) = 4.182 Å` — cleanly avoids the `< 3.2 Å` Lys–Glu salt-bridge trap).
    - **Bürgi–Dunitz nucleophilic attack geometry:** out-of-plane elevation **`OOP = 73.0°`** (near-perpendicular $\pi^*$ attack onto the planar Asp carboxylate, improper `0.04°`), `∠NZ–CG–OD1/OD2/CB = 73.1° / 97.6° / 99.6°`, `∠CE–NZ–CG = 116.0°`.
    - **L-chirality & valence geometry:** `0` chirality or `CA–CB` anomalies across all residues (`ASP` `CA–CB = 1.531/1.539 Å`, `CB–CG = 1.515/1.514 Å`, `CA–CB–CG = 112.54°/113.79°`).
- **Why the `OD1/OD2`-Swap Graft on `MOTIF_HP16_CIF` Was Necessary & Clean (`run_track3b_wave9_rfd4.py:125–147`):**
  - Native `SRC_HP16_CIF` (`res3_D41S_K43E_0cys_holo.cif`, `K95/D13/E87`) has a **non-catalytic raw AF3 triad**: `d(E–K) = 2.807 Å` (salt-bridge trap), `d(K–CG) = 3.399 Å`, **`OOP = 15.2°`** (in-plane).
  - Superposing `(CB, CG, OD2, OD1)` onto `(CB, CG, OD1, OD2)` rotates the Spy003 triad `181.3°` around `CB–CG` (`chi1 = 62.26°` vs native `62.56°`, `chi2 = +142.11°` vs native `-39.23°`) without distorting any bond or angle (`0.000 Å` Tag CA RMSD).
  - **Cleft-face placement verified:** Height above `hp16` β-hairpin plane (`+` = toward `bb08` Catcher COM `+6.18 Å`, `Asp13 CA→CB = +1.50 Å`): grafted `K.NZ = +5.68 Å`, `K.CG = +7.05 Å`, `E.CD = +4.73 Å`, `E.CG = +5.39 Å` (matching native `+4.83 / +4.08 Å` cleft face). Minimum heavy-atom distance from grafted `K/E` tips to all non-`Asp13` `hp16` atoms is **`5.24 Å`** (`K.NZ–A12.C`; `0` steric clashes).
- **`B9 GLY` & β-Strand Register (`MOTIF_HP16_CIF` vs `MOTIF_LINEAR_CIF`):**
  - `MOTIF_HP16_CIF`: `A9 GLY` sits at **`phi = +65.3°, psi = +15.5°, omega = 178.8°`** (`A8` at `-53.3°, +102.3°`) — a textbook **Type II β-turn (`i+2` in $\alpha_L$)** requiring fixed `GLY` (locked in `C_SEQ` at `run_track3b_wave9_rfd4.py:294–295` and MPNN at `build_wave9_af3_manifest.py:341`). Preserves all **`8` intra-tag antiparallel hairpin BB HBs** (`A1–A16`, `A3–A14`, `A5–A12`, `A7–A10`) and compact hairpin stem **`CA1..CA16 = 5.39 Å`**.
  - `MOTIF_LINEAR_CIF`: `CA1..CA14 = 37.52 Å` (`0` intra-tag HBs), extended β-strand `A3..A11`, with `A2` (ex-`SpyTag003` `P4`) at `phi = -54.7°, psi = +121.8°` (valid PPII/β for Ala) and `A12` (ex-`R14`) at `psi = -36.1°` (C-terminal kink after β-strand end).

### 1.2 Annotated Theozyme CIFs, `L_c` Sizing & `C_CATH` Conditioning — **`[TEST-CONFIRMED PASS / 1 MINOR P2 QUIRK]`** (`test_02`)
- **Suspected `L_c = lc + 2` overflow `[TEST-REFUTED]`:** Across all `8` Wave-7 and `8` Wave-8 shards (`L96–L106`), RFD4 absorbs unindexed `B/1 LYS` and `B/2 GLU` into the expandable segment `lc`; actual generated Catcher length is **exactly `L_c == lc`** (`[14, 96]` through `[14, 106]`). Wave-9 (`94–108 aa`) sits strictly inside PI Option 1's `92–108 aa` workhorse window.
- **`_struct_conn` check `[TEST-CONFIRMED PASS]`:** The single `covale` record flagged as informational by `check_annotated_cif.py` is AtomWorks' standard expandable-segment linkage `B/0 (108-108 UNK) -> B/1 (LYS N)` (`0` spurious triad bonds).
- **Historical Wave-7/8 `C_CATH` note `[TEST-CONFIRMED]`:** `run_track3b_wave7_rfd4.py:254` and `run_track3b_wave8_rfd4.py:254` never called `set_cath_condition` (all `_260x/_310x/_340x` shards were unconditional). Wave-9 (`run_track3b_wave9_rfd4.py:310–311, 431–441`) actively sets `condition_cath-label_1_residue = 2.60.x.x` / `3.10.x.x` / `3.40.x.x` behind a `>= 2/8` dry-test fallback (`0` duplicate keys).
- **Minor P2 quirk (`run_track3b_wave9_rfd4.py:314`) `[TEST-CONFIRMED]`:** On `w9b_hp16_*_theozyme.cif`, `des_mask` includes fixed `A/9 GLY`, setting `condition_sequence-probability-CYS = 0.0` instead of `nan` (harmless per `check_annotated_cif.py` `0 errors`, but inconsistent with `A/13 ASP`, `B/1 LYS`, `B/2 GLU`).

---

## 2. Wave-9 Backbone Filtering Forensics (`build_wave9_af3_manifest.py` on `512` Real Wave-8 CIFs)

Evaluating all `512` real Wave-8 RFD4 CIFs through `evaluate_wave9_backbone` (`build_wave9_af3_manifest.py:124–292`) yields `91` passing backbones (`0/91` chain breaks `CA–CA > 4.2 Å`), exposing **3 P0 CRITICAL** and **3 P1 HIGH** defects:

| # | Severity | File : Line | Defect | Empirical Proof (`test_step01`) |
|---|---|---|---|---|
| **B1** | **P0 CRITICAL** | `build_wave9_af3_manifest.py:265–273, 552–557` | **`mkdssp` absent on `work` -> 100% silent misclassification as `"alpha_beta"`**, destroying `surv_by_ss` fold-class round-robin | `[TEST-CONFIRMED]` (`test_03`): `shutil.which("mkdssp") is None` across `9/9` conda envs; `Bio.PDB.DSSP` raises `FileNotFoundError: 'dssp'` swallowed by `except Exception: pass` -> **`91/91 (100%)` labeled `alpha_beta`** vs true `classify_ss_from_chain`: `alpha_beta=43, all_alpha=42, all_beta=6`. |
| **B2** | **P0 CRITICAL** | `build_wave9_af3_manifest.py:124–292` (cf. `build_wave7_af3_manifest.py:289–302`) | **Omitted `score_exit_cone` AND omitted pre-MPNN `mean_rasa <= 0.25` burial filter** | `[TEST-CONFIRMED]` (`test_04`): **`16/91 (17.6%)` FAIL `exit_cone_pass`** (backside exit angle down to **`45.58°`** — front-side cargo clash!) and **`26/91 (28.6%)` have `mean_rasa > 0.25`** (`72/91 = 79.1%` `> 0.10`), burning SolubleMPNN/Rosetta/AF3 budget on dead backbones. |
| **B3** | **P0 CRITICAL** | `build_wave7_af3_manifest.py:142–158`, used at `build_wave9_af3_manifest.py:46, 508, 513` | **`approx_tm_score` aligns `ca1[:n]` vs `ca2[:n]` by raw residue index with ZERO structural alignment** + omits `Spy003`/`DogCatcher` from `REF_HOLO_DIRS` | `[TEST-CONFIRMED]` (`test_06`): On real `w8_L104_48_s5`, a **1-aa N-terminal shift** of the identical fold drops `approx_tm_score` from **`1.0000 -> 0.5045`** (falsely passes `< 0.55` novelty! `shift=2 -> 0.3088`, `shift=5 -> 0.1800`) vs `sliding_TM = 0.9904 / 0.9808 / 0.9519`. With Wave-9A turning `C_CATH` ON across `L94–L108`, shifted duplicate folds will flood both clustering (`< 0.65`) and novelty (`< 0.55`). |
| **B4** | **P1 HIGH** | `build_wave9_af3_manifest.py:207–235` | **Zero Tag β-zipping check, zero terminal-flap packing check, and zero `hp16` hairpin geometry / `B9 GLY` / Tag-RMSD guard** | `[TEST-CONFIRMED]` (`test_05`): **`12/91 (13.2%)` have `0` inter-chain Tag–Catcher BB HBs** and **`35/91 (38.5%)` have `<= 4` BB HBs** (vs `Spy003=10, bb08=12, w7_L98=16, w8_L104=16`). Also `28/91` have `< 7` Catcher non-local BB HBs (`|i-j| >= 5`), **100% (`28/28`) of which are `all_alpha` (`0/49` non-alpha)** — proving `all_alpha` requires a hydrophobic/CA core-packing flap guard, not a blind β-sheet HB cutoff. For `hp16`, `:230` skips span/hairpin/B9 checks entirely, and `:130` relies on fragile `"hp16" in cif_p.as_posix().lower()`. |
| **B5** | **P1 HIGH** | `build_wave9_af3_manifest.py:422, 459, 541` | **Pre-AF3 PROPKA3 ranking uses unpatched `propka_v21_pass` (no coupled-dyad `max(pka_acid, pka_asx)`)** | `[TEST-CONFIRMED]` (`test_07`): Single-structure `PROPKA3` label-swaps `Glu/Asp` on coupled `Lys–Asp` triads (Spec v3.0 §2.5); Wave-9 ranking still checks `propka_v21_pass` (`pka_acid` alone), demoting valid coupled-dyad hits. |
| **B6** | **P1 HIGH** | `build_wave9_af3_manifest.py:552–557` | **No `tag_mode` (`linear14` vs `hp16`) quota in `max_af3_catchers=24` selection** | `[TEST-CONFIRMED]` (`test_07`): `surv_by_ss` stratifies only by `ss_class`, giving Wave-9B (`256` `hp16` backbones) zero guaranteed AF3 slots. *(Note: Wave-9B also hits Step 2's P0 `_parse_mpnn_seqs` `tseq[7] != 'D'` deadlock, audited by `step2-seq-p0`.)* |

---

## 3. Natural Split Boundaries (`A0A9X2H4H0_402`, `E6MHV8_500`) & `bb08` (`106-aa` Hairpin) — **`[TEST-CONFIRMED]`** (`test_08`)

| Construct | Split / Bounds | Cut-Scar (`n_hyd`, `ΔHyd_SASA`) | Split Junction & β-Zipping | `tag_rem ΔHyd` (`n_b2e`) | `score_exit_cone` (AF3 holo) | Audit Finding |
|---|---|---|---|---|---|---|
| **`Spy003`** (ctrl) | `116 / 16` | N/A | `10` BB HBs | `266.7 Å²` (`2`) | **`PASS`** (`136.7°`, `hits=0/0`, `clr=11.7/13.6 Å`) | Baseline floor |
| **`A0A9X2H4H0_402`** (`PF19407`, `Lys–Asp+Glu`) | `C_tag` `402..509` (`cat 402..495`, `tag 496..509`) | **PASS** (`1`, `80.92 Å²`; `34` ext contacts) | Clean flex loop `494–496` (`pLDDT 58.9–60.6`); `19` native / `15` AF3 BB HBs; `0 cis-Pro` | `354.96` AFDB / `344.7 Å²` AF3 (`2`) | **`FAIL` (`88.64° < 90°`; `N=80.5°, C=88.6°`; `Tsteer2 = 82.07°`)** | **2 FLAGS:** (1) Fails `score_exit_cone` (`< 90°` lateral exit; Tag ends clear `9.4/8.6 Å`), (2) Fails miner's AFDB burial gate (`mean_triad_rasa = 0.0672 > 0.05`, `RASA_GT_0.05` — verify TI-MD water exclusion). |
| **`E6MHV8_500`** (`PF05738`, `Lys–Asn+Glu`) | `C_tag` `500..604` (`cat 500..590`, `tag 591..604`) | **PASS** (`1`, `158.98 Å²`; `62` ext contacts) | Clean flex loop `590–592` (`pLDDT 57.2–58.3`); `21` native / `18` AF3 BB HBs; `0 cis-Pro` | `242.73` AFDB / `329.4 Å²` AF3 (`1`) | **`FAIL` (`88.10° < 90°`; `N=88.1°, C=53.2°`)** | **2 FLAGS:** (1) Fails `score_exit_cone` (`< 90°` lateral exit; Tag ends clear `9.6/12.7 Å`), (2) Catalog TSV bug (`exhaustive_full_summary.tsv` writes `acid_type=ASN` mirroring `asx_type`, while `glu_type=GLU`). |
| **`bb08_res3_af3`** (`res3_D41S_K43E_0cys`) | De novo `106 / 16` (`hp16`) | `0` (`n_b2e=0`) | `12` BB HBs (`hp16` `d_nc=5.43 Å`) | **`466.2 Å²`** (`0`) | **`PASS`** (`155.71°`, `hp=True`, `hits=0/0`, `clr=5.9/5.6 Å`) | Best-in-class backside exit; `1.75×` larger apo hydrophobic cleft than `Spy003` (requires apo MD/solubility verification). |
| **`bb08_az21_af3`** (`az21_dc3_E78Q_0cys`) | De novo `106 / 16` (`hp16`) | `0` (`n_b2e=0`) | `12` BB HBs (`hp16` `d_nc=5.37 Å`) | **`476.9 Å²`** (`0`) | **`PASS`** (`154.14°`, `hp=True`, `hits=0/0`, **`clrN=4.34 Å`**) | Same `1.79×` apo cleft exposure + tight Tag N-term clearance **`4.34 Å < 4.5 Å`** (passes via C-term `5.1 Å`/stem; watch N-term cargo fusion). |
| **`w7_L98_1_s4`** / **`w8_L104_48_s5`** | De novo `98/14` & `104/14` | N/A | `16` / `16` BB HBs | `661.9` / `520.5 Å²` (`3`/`3`) | **`PASS`** (`94.9°` / `126.1°`, `clr=8.5–9.6 Å`) | Confirms high de novo cleft `ΔHyd` (`520–662 Å²`) requires Stage-2/3 apo MD + solubility gating. |

---

## 4. Concrete, Prioritized Fix Plan (For Master Fix Plan & v2 External Deep Research Audit)

### P0 — Blocking Fixes (MUST land BEFORE running `build_wave9_af3_manifest.py` on Wave-9 `1,024` backbones)
1. **Replace dead `mkdssp` call with `classify_ss_from_chain` (`build_wave9_af3_manifest.py:265–273`):**
   - Import and call `classify_ss_from_chain(cat_ch)` from `build_wave7_af3_manifest.py` (zero external binary dependency). Remove the silent `except Exception: pass` block.
   - **Pass criterion:** On Wave-8 `91` passing CIFs, `ss_class` recovers all 3 classes (`all_beta=6, all_alpha=42, alpha_beta=43`, `0` silent exceptions).
2. **Restore `score_exit_cone` + pre-MPNN `mean_rasa <= 0.25` (and `max_rasa <= 0.40`) in `evaluate_wave9_backbone` (`build_wave9_af3_manifest.py:256–290`):**
   - Gate `score_exit_cone(out_pdb, "A", "B")["exit_cone_pass"] == True` and `mean_rasa <= 0.25` immediately after writing `out_pdb`, matching `build_wave7_af3_manifest.py:289–302`.
   - **Pass criterion:** `0/N` Wave-9 survivors have `exit_cone_pass == False` or `mean_rasa > 0.25` (eliminating `17.6%` exit-cone and `28.6%` exposed-triad waste before MPNN/Rosetta).
3. **Replace broken prefix-index `approx_tm_score` with sequence-independent structural alignment (`build_wave7_af3_manifest.py:142–158`, `build_wave9_af3_manifest.py:487–515`):**
   - Install/invoke `TMalign` or `USalign` (or implement fast multi-offset fragment-seeded iterative DP TM-score in Python/Numba as fallback) for BOTH intra-wave clustering (`< 0.65`) and novelty (`< 0.55`). Add `SRC_LINEAR_CIF` (`Spy003`) and `ctl_dog` (`DogCatcher`) to `ref_cas` for FTO structural novelty checking.
   - **Pass criterion:** Synthetic `shift = 1, 2, 5, 8 aa` on `w8_L104_48_s5` yields `TM >= 0.90` (strictly rejected by `< 0.55`), and `0` shifted duplicates leak into Wave-9 clusters.

### P1 — High-Priority Biophysical & Funnel Upgrades (Land BEFORE Wave-9 harvest & Round 1 lock)
4. **Add Tag β-zipping, terminal-flap packing, and `hp16`-specific backbone guards (`build_wave9_af3_manifest.py:130–235`):**
   - Infer `is_hp16` from structural `len(tag_ch) == 16` (asserting agreement with filename, not path substring alone).
   - Add **Tag BB-RMSD `<= 1.0 Å`** vs motif and **inter-chain Tag–Catcher BB HBs `>= 4`** (for `linear14` & `hp16`, cutting the `38.5%` non-zipping/weakly-zipping backbones while keeping `Spy003=10, bb08=12, w7_L98=16, w8_L104=16`).
   - Add fold-aware **terminal-flap packing guard** (`w7_L98` `1–20` flap lesson): require first `15` and last `15` Catcher residues to each form `>= 8` non-local `CA–CA <= 8.0 Å` (`|i-j| >= 10`) contacts with the domain core (works cleanly for both `all_alpha` and `all_beta`/`alpha_beta`, without falsely killing `all_alpha` helix bundles).
   - For `hp16`: explicitly require `tag_ch[8].name == "GLY"`, `tag_d_nc <= 8.0 Å`, and `>= 4` intra-tag antiparallel hairpin BB HBs (`O..N <= 3.5 Å`, `|i-j| >= 3`).
   - **Pass criterion:** `100%` of retained `linear14`/`hp16` backbones pass Tag zipping, flap packing, and (for `hp16`) hairpin integrity; `0` false rejections on `Spy003`/`bb08`/`w8_L104`.
5. **Upgrade Wave-9 pre-AF3 PROPKA3 ranking to coupled-dyad `pka_dyad_high` & add `linear14`/`hp16` round-robin quota (`build_wave9_af3_manifest.py:457–468, 537–558`):**
   - Rank by coupled-dyad pass (`max(pka_acid, pka_asx) >= 6.5` and `min(pka_acid, pka_asx) <= 5.5` and `cycA <= 3.8`) per Spec v3.0 §2.5.
   - Reserve explicit slots in `max_af3_catchers=24` across `(tag_mode, ss_class)` (e.g., up to `6–8` `hp16` + `16–18` `linear14` balanced across `all_beta`/`all_alpha`/`alpha_beta`).
   - **Pass criterion:** Coupled-dyad `w8_L104_48_s5_Y66F`-like `Lys–Asp` hits rank tier-1 regardless of PROPKA3 `Glu/Asp` label swap; `hp16` survivors receive guaranteed AF3 slots.
6. **Add `score_exit_cone` to natural split mining (`mine_isopeptide_exhaustive.py`) & run `sfGFP`/`MBP` N/C-cargo steric check on `A0A9X2H4H0_402` and `E6MHV8_500`:**
   - Because `A0A9X2H4H0_402` (`88.6°`), `Tsteer2` (`82.1°`), and `E6MHV8_500` (`88.1°`) sit just below the `90.0°` backside threshold (lateral exit, though Tag ends are clear `8.6–12.7 Å`), explicitly verify **actual Catcher-fused cargo (`sfGFP`/`MBP`) clash clearance** in Step 6 (`C4`/AF3 host-fusion) before locking Round 1 order slots, and fix the `acid_type` TSV export column bug for `PF05738` `Lys–Asn` hits.

### P2 — Nice-to-Have Cleanup
7. **Exclude fixed `A/9 GLY` from `des_mask` (`run_track3b_wave9_rfd4.py:314`):** Change `des_mask` on `hp16` to exclude `res_id == 9` so `condition_sequence-probability-CYS = nan` matches all other sequence-pinned residues.
8. **Verify `bb08_az21` N-term Tag fusion clearance (`4.34 Å`):** Because `az21_dc3_E78Q` sits just below the `4.5 Å` N-term probe threshold (`clrN = 4.34 Å`, `clrC = 5.1 Å`), prefer **C-term Tag** reporter for `bb08` in Round 1 wet-lab testing (or confirm zero steric clash in full `sfGFP-N/C` fusion models in Step 6).
