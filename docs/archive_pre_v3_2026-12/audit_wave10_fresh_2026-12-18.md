# Wave-10 Fresh-Memory Adversarial Audit & Write-Through Checkpoint (`2026-12-18T05:30Z UTC`)

**Audit Scope:** `Wave-10` (`C_RAS=BURIED` + `Arm B` Triad-Cst `FastRelax`, `debe48a` / `e462fde`) end-to-end scientific and engineering audit.  
**Auditors:** Fresh-memory `Neon-High` (`w10-audit-sci`, board `#1276`) & `Carbon-High` (`w10-audit-eng`, board `#1286`).  
**Companion Artifacts:** [`docs/HANDOFF.md`](file://<CONTROL_ROOT>/peptide_tag/docs/HANDOFF.md) · [`runs/resume_state.json`](file://<CONTROL_ROOT>/peptide_tag/runs/resume_state.json) · [`scripts/r1_final_sprints/run_cloud_colab_overflow.py`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/run_cloud_colab_overflow.py)

---

## 1. Verified Wave-10 Funnel Counts

| Stage / Stream | Input -> Screened -> AF3 -> v2.1 Verdict | Current Status (`2026-12-18T05:30Z UTC`) |
| --- | --- | --- |
| **Track 10A RFD4** | `496` CIFs -> `230` buried (`C_RAS=BURIED`) | Split across Streams 1–3 below |
| **Stream-1** | `32` -> `4` AF3 -> `0/4` v2.1 PASS | Diagnosed (`#1276` smoking guns a–d) |
| **Stream-2** | `64` -> `10` AF3 -> `0/10` v2.1 PASS | Diagnosed (`#1276` smoking guns a–d) |
| **Stream-3** | `134` -> `11` -> `6/11` flap/charge-screened -> `24` AF3 JSONs | **LIVE** on `cloud2:0` (`PID 228683`) |

---

## 2. Scientific Smoking Guns (`w10-audit-sci`, Neon-High, `#1276`)

1. **(a) C-terminal flap self-zippering (`wHB = 3–6`):**
   - Dropping the `n_term/c_term_contacts >= 8` requirement allowed C-terminal flaps to self-zipper onto the Catcher (`wHB = 3–6`), occluding or distorting the binding cleft.
2. **(b) Ionized `ref2015` `fa_sol` roof flip, ionized `tleap` `3D-RISM` false negatives, and `dnIPB2` drytest triad mismatch:**
   - Ionized `ref2015` `fa_sol` flipped the `A:ILE55` roof lid by `+1.2 Å` during relaxation.
   - Ionized `tleap` in `_run_3drism` produced a false-negative flood score on `2/2` replicates of `Y66F_tox5_cN13Q_tS9A`, despite `0.0000` waters in explicit-solvent MD (`2/2` TI + Stage-2 sweep).
   - The `dnIPB2` drytest used the wrong triad (`21A, 12B, 87A`) instead of the true catalytic triad (`53A, 20B, 89A`).
3. **(c) Super-acidic `qC = -15` charge bias:**
   - Unbounded acidic surface drift (`qC = -15`) drove high scramble off-target binding (`scr_v2 = 0.55–0.80`) and promoted non-productive `K–E` salt-bridge locks.
4. **(d) `hp16` N-strand `B1..B8` dangling + `omit_map` charge kill + top gem:**
   - `23/32` `hp16` backbones exhibited N-strand `B1..B8` dangling.
   - `omit_map` charge-handling bug killed valid `hp16` candidates.
   - Identified standouts **`w10a_hp16_L100_arm1_ras_25_v2_{2,3}`** as top `hp16` gems under active `scientist-28` verification.

---

## 3. Engineering & Ops Findings (`w10-audit-eng`, Carbon-High, `#1286`) and Executed Fixes (`#1289 / #1294 / #1297`)

All immediate runtime/dispatcher issues uncovered in `#1286` have **already been patched and executed** (`#1289`, `#1294`, `#1297`):

1. **`claim_run_tag` `_rep1` / `_310K` sync mismatch FIXED:**
   - [`run_cloud_colab_overflow.py:350-372`](file://<CONTROL_ROOT>/peptide_tag/scripts/r1_final_sprints/run_cloud_colab_overflow.py#L350-L372) (`_sync_cloud_to_work`) patched to accept `{rtag}/{rtag}_summary.json`, `{rtag}_rep{rep}/{rtag}_rep{rep}_summary.json`, or `{rtag}_{tk}K/{rtag}_{tk}K_summary.json` (previously checked only `{rtag}/{rtag}_summary.json`).
   - Applied a 2-symlink zero-restart fix to all `4/4` live Finalist Lock jobs so running trajectories land cleanly without aborting, saving `~22 GPU-hrs`.
2. **Duplicate process killed on `cloud2:0`:**
   - Killed duplicate `PID 188254`, freeing `cloud2:0` (now running `Stream-3` AF3 `24` JSONs under `PID 228683`).
3. **Zombie MD job pruned:**
   - Pruned zombie `rs8_noF56_apo_350K` (after `A0A9X2_rs8_noF56` failed `310K` apo patch `1015 Å²` and was cut).
4. **RFD4 RAM orphans reaped:**
   - Reaped `18` orphaned RFD4 worker processes holding host RAM.

---

## 4. Pending Code Fixes (Queued Behind `@scientist-28` Neutral-Triad `3D-RISM` 5-Control Check)

Once `@scientist-28` completes the Neutral-Triad `3D-RISM` 5-control benchmark and `w10a_hp16_L100_arm1_ras_25_v2_{2,3}` verification, queue `coder-gpu-28` + Gate-1/Gate-2 audit for:
1. **Neutral-Triad `3D-RISM` & Neutral / 1st-Shell Relax:** Use neutral `GLH/ASH/LYN` protonation in `_run_3drism` plus `sd=0.50` 1st-shell / neutral-triad relaxation (preventing `A:ILE55` `+1.2 Å` flip and ionized `tleap` false-negative flooding).
2. **`apo1x` `DH150mM` Relax Compliance:** Enforce mandatory pre-filter FastRelaxed coordinates before `DH150mM` evaluation (per PI Pre-Filter Fast-Relax Law `2026-12-18`).
3. **Flap Contact Gate Restoration:** Restore `n_term/c_term_contacts >= 8` to eliminate C-terminal flap self-zippering (`wHB = 3–6`).
4. **Catcher Net-Charge Window:** Enforce `-8 <= qC <= -2` to prevent `qC = -15` super-acidic traps, `scr_v2 = 0.55–0.80` off-target stickiness, and `K–E` salt-bridge locks.
5. **`hp16` Contact & Charge Bias Fixes:** Fix `hp16` N-strand `B1..B8` contact constraint (`23/32` dangling) and `omit_map` charge handling, plus correct `dnIPB2` drytest triad (`53A, 20B, 89A`).
