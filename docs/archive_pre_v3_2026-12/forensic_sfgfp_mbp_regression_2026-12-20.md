# Forensic Investigation: Why Dropped `sfGFP/MBP` Multi-Host AF3 Re-Entered the Workflow Twice on `2026-12-20`

**Investigator:** `forensic-flow-hxhigh` (`gemini-4-hydrogen-xhigh`, fresh-memory read-only audit)  
**Date:** `2026-12-20` (`08:07Z -> 08:15Z`)  
**Incident:** Re-introduction and GPU execution of `sfGFP_N/C + MBP_N/C` multi-host AlphaFold 3 runs twice on `2026-12-20` (`cloud_af3_burst_w10p_mh_2026-12-20` and `multihost_msa_v2_2026-12-20`) despite explicit PI rejection on `2026-12-19` (`#69`, `#70`, `#73`, `#74`).

---

## Executive Summary

The `sfGFP/MBP` regression was **not** caused by a rogue worker script or model hallucination. It was caused by a **4-link governance & state-persistence breakdown**:

1. **Missing Same-Turn Write-Through (`2026-12-19 03:57Z–04:04Z`):** When the PI overrode `sfGFP/MBP` (`#69`, `#70`) and deferred `Fc + DLL4-C3` (`#73`, `#74`), Main acknowledged the overrides in chat and posted ephemeral board directives (`#2181`, `#2183`, `#2184`), **but never updated `AGENTS.md`, `docs/HANDOFF.md`, or `runs/resume_state.json`** — even though 2 minutes later (`03:59Z`, `#72`) Main spawned a Writer (`19ed85d`) to update `AGENTS.md` for `hydrogen -> helium`.
2. **Lossy Compaction Summary (`2026-12-20 04:26:25Z`):** `/compact` (`CHECKPOINT` line `13929`) preserved the raw PI lines (`#69–#74`) in `# User Requests`, but `<summary>` blurred the `sfGFP/MBP` ban into *"skip sfGFP/MBP on final pre-flight check when we eventually do it"* (Section 1), dropped it entirely from Section 7 (`Commitments & Constraints`), and repeatedly celebrated `4/4 sfGFP/MBP` as a lock credential in Section 2 (`Progress`).
3. **Self-Reinforcing Rulebook Regression (`e5084e3`, `2026-12-20 05:28:42Z`):** When applying the PI's 4-point Anti-Loop Law (`U#309–U#310`), Main read stale `AGENTS.md` / compaction Section 2 and **explicitly re-hardcoded `+ 4/4 host docking`** into Point 1 of `AGENTS.md`, leaving stale `sfGFP`/`MBP` mandates intact on lines 48 and 51.
4. **Tunnel-Vision Execution & Narrow Auditor Scoping (`06:36Z–08:06Z`):** Once `e5084e3` locked `4/4 host docking` in `AGENTS.md`, Main (`eef85586`) actively ordered `sfGFP/MBP` staging (`#2236`, `#2241`), two `Neon-High` Gate-1 auditors (`audit-w10p-w10q-mh`, `audit-mh-msa-v2`) checked only sequence/FTO/A3M mechanics against narrowly scoped briefs (and missed the `0`-MSA host collapse in Run #1), and after Run #1 collapsed (`#2252`), Main debugged the MSA bug (`#2253`) into Run #2 instead of questioning whether `sfGFP/MBP` should run at all.

**Total Measured Cost:** **`~52.5–52.8` RTX 4090 GPU-minutes** wasted across `11` completed + `2` cancelled multi-host AF3 runs on `cloud:0,1` (`254 MB` wasted transfer), plus **`105` LLM turns** (`10.64M` raw tokens, including **`29` `Neon-High` Main/Auditor turns**).

---

## 1. Verbatim Transcript & Timeline Trace (`transcript_full.jsonl` & Board)

### A. Original PI Directives (`2026-12-19`, Session `eef85586`)
*Note: In `transcript_full.jsonl`, these correspond to global `USER_INPUT` `#294–#299`, which the `2026-12-20T04:26:25Z` `/compact` checkpoint indexed as `#69–#74`.*

| Compact # | Transcript Line / Step | UTC Timestamp | Verbatim PI Input | Main Response & Action (`gemini-4-neon-high`) | Governance Persist? |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **#69** (`U#294`) | L13510 / step 13446 | `2026-12-19T03:56:00Z` | `"Why sGFP MBP? just FC and C3..."` | (`L13514`, `03:56:02Z`) Cited `AGENTS.md` anti-overfitting gate (`sfGFP`/`MBP`) & `DLL4-C3` firewall; asked: *"If you'd like us to skip sfGFP/MBP on any future candidates and test dimeric Fc only (plus blind DLL4-C3 at final lock), just say the word and I'll switch it right away!"* | **NO** |
| **#70** (`U#295`) | L13515 / step 13451 | `2026-12-19T03:57:00Z` | `"no for this final check skip it. Final check is just to put our existing design to avoid uncessary wet-lab faliure, we did not design against it so not overfitting"` | (`L13519–13522`, `03:57:03Z–03:57:17Z`) Posted board `#2181` to `@coder-gpu-40` (*"skip sfGFP/MBP — test ONLY dimeric IgG1 Fc [H+K] ... + verbatim untouched drop-in DLL4-C3"*); replied *"Got it — skipping sfGFP/MBP for the final check!"* | **NO** (`AGENTS.md`, `HANDOFF.md`, `resume_state.json` untouched) |
| **#71** (`U#296`) | L13523 / step 13459 | `2026-12-19T03:57:47Z` | `"do we have 20 slots occupied?"` | (`L13527`, `03:57:50Z`) Reported `11` core (`15` w/ conditional backups) and proposed Option 1/2/3. | N/A |
| **#72** (`U#297`) | L13528 / step 13464 | `2026-12-19T03:59:08Z` | `"go with 1. BTW helium model is up, globally replace hydrogen with helium"` | (`L13532`, `03:59:11Z`) Immediately spawned `Global Helium Migration Writer` (`2c006611`) -> updated `~/.gemini/` + `AGENTS.md` (`19ed85d`, `04:01:34Z`) & ran `gemini-sync`. | **YES** (for `helium` only; ignored `#69/#70`!) |
| **#73** (`U#298`) | L13548 / step 13484 | `2026-12-19T04:03:20Z` | `"leave the fc+c3 at the end, prioritize in filling the 20 list first. Keep the gpu busy over the weekend on this first, the final validation is even optional. So don't bother now."` | (`L13552–13554`, `04:03:23Z`) Posted `#2183` (*"DROP/DEFER Fc + DLL4-C3 completely until the end — 100% priority is FILLING ALL 20 SLOTS FIRST"*); confirmed to PI. | **NO** (`AGENTS.md` untouched) |
| **#74** (`U#299`) | L13555 / step 13491 | `2026-12-19T04:04:16Z` | `"even if 20 fill up is done don't do the fc c3, keep filling beyond 20."` | (`L13559–13561`, `04:04:20Z`) Posted `#2184` (*"NEVER run Fc + C3 automatically — keep filling beyond 20 all weekend"*); confirmed to PI. | **NO** (`AGENTS.md` untouched) |

*Note:* At `2026-12-19T05:16:02Z` (`692b308`), `docs/HANDOFF.md` added `"Fc + DLL4-C3 preflight: Deferred per PI directive (04:03Z)"`, but **omitted** the `#69/#70` directive to skip `sfGFP/MBP`. During the Claude Sonnet interim (`2026-12-19 07:56Z -> 11:15Z`), Sonnet logged no multi-host runs (`docs/SONNET_INTERIM_LOG_2026-12-19.md`).

### B. How `/compact` (`2026-12-20T04:26:25Z`, `CHECKPOINT` L13929) Summarized vs. Blurred/Dropped
- **Preserved raw user quotes (`# User Requests` #69–#74):** The raw lines `#69`–`#74` were intact at the top of the checkpoint.
- **Blurred in `<summary>` Section 1 (`Task Overview`, item 2):**
  > `"DEFER Fc + DLL4-C3 Completely Until the Very End (04:03Z & 04:04Z): Do NOT run Fc + DLL4-C3 automatically even past 20 slots; skip sfGFP/MBP on final pre-flight check when we eventually do it (11 JSONs parked at runs/preflight_fc_c3_af3_manifest.json)."`
  Framing it as *"skip sfGFP/MBP on final pre-flight check"* implied `sfGFP/MBP` was only dropped from the parked `Fc+C3` final pre-flight JSONs (`preflight_fc_c3_af3_manifest.json`), NOT from Stage-2 / Order-Lock screening!
- **Contradicted in `<summary>` Section 2 (`Progress`):** Repeatedly listed `4/4 sfGFP/MBP (>=2/3 seeds, 0 hijack)` as an active qualification proof for `L104_216_M23L_T5V_tL14Q`, `sib_3`, `Y66F_tox5_cN13Q`, `L108_211_w10d_6`, and `E6MHV8_500`.
- **Omitted from Section 6 (`Next Steps`) & Section 7 (`Commitments & Constraints`):** Section 7 stated ONLY `"Defer Fc + DLL4-C3 until PI asks (keep filling beyond 20 slots first!)"` — zero mention of skipping `sfGFP/MBP`.

### C. Step-by-Step `2026-12-20` Re-Entry Timeline (`04:42Z -> 08:07Z`)

1. **`04:42Z -> 05:06Z` (`2c0dfebe`, `0c6785e3`, `a1692b6`):** `Overnight-3 Evidence Dossier Packer` and `audit-overnight3` produced `docs/evidence_dossier_overnight3_2026-12-20.md` (Section 7: `Host Portability (sfGFP_N/C, MBP_N/C, ...)`) and `docs/finalist_failure_mode_audit_overnight3_2026-12-20.md`, reinforcing `4/4 sfGFP/MBP` docking as an expected finalist credential. Commit `a1692b6` updated `docs/HANDOFF.md` (`Fc + DLL4-C3 deferred to end`), still omitting `sfGFP/MBP` exclusion.
2. **`05:23:18Z -> 05:28:42Z` (`L14114`, `U#310`, `e5084e3`):** Answering PI `U#309` (*"why is our ordering list getting less and less?"*), Main (`L14114`) proposed a 4-point workflow lock whose Point 1 read: *"...until 100% of its automated gates (Stage-1A + 2 ns TI + 10 ns untethered + 310K/350K/pH 5.5 apo + **4/4 host docking** + FTO) stamp TRUE in code."* After PI replied `"approve and apply..."` (`05:27:49Z`), Main spawned `Writer` (`86072362`), committing **`e5084e3`** (`05:28:42Z`) which **hardcoded `+ 4/4 host docking`** directly into `AGENTS.md` Line 31!
3. **`06:36:31Z -> 06:38:35Z` (`#2235 -> #2237`, `L14271`):** After `L108_11_w10d_2` passed `4/4` Stage-2 MDs (`#2235`), Main (`#2236`) instructed `coder-gpu-42`: *"prepare (stage only, do NOT interrupt MDs yet) its **4-JSON `sfGFP_N/C + MBP_N/C` multi-host AF3 manifest**!"* At `#2237`, `coder-gpu-42` staged `work:<DATA_ROOT>/peptide_tag/runs/l108_11_w10d_2_multihost_2026-12-20/l108_11_w10d_2_multihost_af3_manifest.json` (`0`-MSA / `templates=[]` on both Catcher and `sfGFP`/`MBP`!).
4. **`06:56:03Z -> 06:57:28Z` (`#2241 -> #2242`, `L14286`):** Main explicitly instructed `coder-gpu-42` (`#2241`) to *"Stage `Y66F_tox5_cN13Q_wsib_18` 4-JSON multi-host AF3 manifest (`sfGFP_N/C`, `MBP_N/C`, `GGGGS` linker preserved, **`0`-MSA**, `templates=[]`, `seeds=[101,202,303]`)"*. `coder-gpu-42` staged it (`#2242`).
5. **`06:57:39Z -> 07:02:40Z` (`#2243 -> #2244`, `L14293`):** Main spawned **`audit-w10p-w10q-mh`** (`gemini-4-neon-high`, `378e9252`) to Gate-1 audit 4 items (`Wave-10Q`, `Wave-10P` 104 JSONs, `L108_11_w10d_2` 4-host, `wsib_18` 4-host). At `#2244`, `audit-w10p-w10q-mh` returned **`ACCEPTED`** across all 4 items, confirming `"0-MSA, templates=[]"` on both multi-host manifests.
6. **`07:02:50Z -> 07:05:03Z` (`#2245 -> #2248`, `L14301`, `L14309`):** Main ordered (`#2245`) placing the `8` multi-host JSONs FIRST ahead of `96` `Wave-10P` JSONs (`cloud_af3_burst_w10p_mh_2026-12-20`) — and preemptively ordered staging `wsib_23` 4-JSON multi-host once its TI+apo passed. At `#2247` (`07:04:36Z`), Main fired `run_af3_gpu0.sh` & `run_af3_gpu1.sh`. **Regression #1 executed `07:05:03Z -> 07:21:31Z`** (`8/8` `0`-MSA `mh_preds` completed).
7. **`07:27:55Z` (`L14339`):** Main explicitly told the PI in chat that `wsib_18` and `L108_11_w10d_2` *"4-host AF3 (`sfGFP/MBP`) is finishing scoring right now"* (PI was focused on greedy `ns/day` throughput and did not intervene yet).
8. **`07:30:11Z -> 07:31:20Z` (`#2252 -> #2255`, `L14343–14351`):** `coder-gpu-43` (`#2252`) reported `host_core_rmsd = 15.8–24.3 Å` and `tag_ipSAE = 0.00–0.14` (`0/3` formal dock). Main (`#2253`) diagnosed the `0`-MSA host collapse and ordered rebuilding MSA-fixed `sfGFP/MBP` JSONs for **`L108_11_w10d_2`** and **`Y66F_tox5_cN13Q_wsib_23`** (`#2255` to `coder-gpu-44`, skipping `wsib_18` after it failed `b1_holo_neut_10ns`).
9. **`07:32:59Z -> 07:37:01Z` (`#2256 -> #2260`, `L14359–14375`):** `coder-gpu-44` built `multihost_msa_v2_2026-12-20` (`8` JSONs copying `sfGFP`/`MBP` A3M MSAs from `flagship_siblings_multihost_2026-12-18`). Main spawned **`audit-mh-msa-v2`** (`gemini-4-neon-high`, `609f95fd`, `#2257`), which **`ACCEPTED`** at `#2258` (`07:35:59Z`). Main chained `multihost_msa_v2` behind `Wave-10P` (`#2259`).
10. **`07:55:38Z / 07:58:23Z -> 08:06:57Z` (`#2262 -> #2266`):** **Regression #2 launched** on `cloud:1` (`07:55:38Z`) and `cloud:0` (`07:58:23Z`). At `#2263` (`07:59:52Z`), Main instructed `coder-gpu-44` to score all `8` MSA-fixed `sfGFP/MBP` AF3s. At **`08:06:22Z`** (`L14397`), PI intervened: *"again why does the MBP sfGFP comes back? we agreed this is a waste of time"*. Main killed `multihost_msa_v2` (`#2265 -> #2266`, `08:06:47Z–08:06:57Z`, stopping at `gpu0=1/4`, `gpu1=2/4`) and removed the 3 lines from `AGENTS.md` (`92ed7a2`, `08:06:59Z`).

---

## 2. Git & Governance File Trace (`AGENTS.md`, `docs/HANDOFF.md`, and Global Sweep)

### A. Commit-by-Commit Audit (`2026-12-18 -> 2026-12-20`)

| Commit | Timestamp (UTC) | File | What Changed vs. What Stayed Stale |
| :--- | :--- | :--- | :--- |
| `e462fde` | `2026-12-18 03:12:13Z` | `AGENTS.md` | Pre-incident baseline: Lines 48 & 51 required `sfGFP, MBP` in `Kd` and `Anti-overfitting guard`. |
| `19ed85d` | `2026-12-19 04:01:34Z` | `AGENTS.md` | Migrated `hydrogen -> helium` (`#72`) just 4 min after `#69/#70`; **left stale `sfGFP`/`MBP` lines untouched**. |
| `692b308` | `2026-12-19 05:16:02Z` | `docs/HANDOFF.md` | Added `Fc + DLL4-C3 preflight: Deferred (04:03Z)`; **omitted `#69/#70` `sfGFP/MBP` skip**. |
| `a1692b6` | `2026-12-20 05:06:20Z` | `docs/HANDOFF.md` | Post-Sonnet handoff kept `Fc + DLL4-C3 deferred to end`; **still omitted `sfGFP/MBP` skip**. |
| **`e5084e3`** | **`2026-12-20 05:28:42Z`** | **`AGENTS.md`** | **ROOT CAUSE COMMIT:** Added 4-point `Anti-Loop Law` whose Point 1 **explicitly re-hardcoded `+ 4/4 host docking`** as a mandatory `ORDER-LOCKED` gate, right above the stale `sfGFP/MBP` lines! |
| `7edcc59` / `a86b6df` | `2026-12-20 05:53Z–05:57Z` | `AGENTS.md` | Updated Carbon-vs-Neon routing & biosafety wording; carried `+ 4/4 host docking` & `sfGFP/MBP` forward untouched. |
| `92ed7a2` | `2026-12-20 08:06:59Z` | `AGENTS.md` | Removed `+ 4/4 host docking` and both `sfGFP/MBP` mandates (`NO sfGFP/MBP host AF3 — PI permanently dropped sfGFP/MBP`). |

### B. Remaining Stale `sfGFP`/`MBP`/`4/4 Host` References Found Across Repo & Global Configs
A recursive scan of `~/.gemini/GEMINI.md`, `~/.gemini/config/`, `~/.gemini/agents/*`, `~/.gemini/skills/*.md`, `.agents/*`, `AGENTS.md`, `docs/HANDOFF.md`, `runs/resume_state.json`, and `scripts/` found:

- **CLEAN (`0` stale `sfGFP/MBP` mandates):**
  - `~/.gemini/GEMINI.md`, `~/.gemini/config/*`, `~/.gemini/agents/*/AGENT.md|memory.md|settings.json`, `~/.gemini/skills/*.md`, `.agents/memory/*`, `.agents/scripts/*`.
  - All active Wave-10 / Stage-1A / MD pipeline scripts: `run_stage1a_v21_batch.py`, `score_v21_pipeline.py`, `run_wave10d_reharvest.py`, `run_weekend_siblings.py` (on `work`), `run_cloud_md_r2.py`, `run_cloud_colab_overflow.py`, `colab_option1_pool.py`.
- **STALE ACTIVE GOVERNANCE / STATE ARTIFACTS (Trigger Risk!):**
  1. **`<CONTROL_ROOT>/peptide_tag/runs/resume_state.json` (L110, L112):** Still contains `"mega113_af3_2026-12-18 ... flagship_siblings_multihost 12/12"` and `"Stage DRAFT Stage-2 MDs (runs/colab_md_queue/draft/) for clean 4/4 Multi-Host winners."`, and lacks any `2026-12-19/20` PI overrides (`NO sfGFP/MBP`, `defer Fc+C3`).
  2. **`<CONTROL_ROOT>/peptide_tag/docs/HANDOFF.md`:** Still frozen at `2026-12-20T05:06Z` (`a1692b6`); mentions only `Fc + DLL4-C3 deferred to end` and does NOT state `PI Override: DROP sfGFP/MBP permanently`.
- **STALE LEGACY SCRIPTS / DATA DIRS (Copy-Paste / Resumption Risk):**
  - `scripts/r1_final_sprints/{build_sprint1_denovo.py, build_sprint2_t5r8.py, run_sprint1_stage0_cpu.py, score_sprint1_stage1.py, run_sprint1_gpu_pipeline.sh, run_sprint2_gpu_pipeline.sh, run_boltz2_c4.py}` (Dec 16–17) & `scripts/option1/{build_opt1a_v3_inputs.py, build_opt1b_track5_inputs.py, score_opt1b_track5.py, build_pi_human_audit_html.py, build_pi_human_audit_bundle.py}` (Dec 14–15). *(Note: `scripts/controls_v2/` and `scripts/xval_optionA/build_xval_tier1_inputs.py` are historical cross-validation control benchmarks, not active candidate gates.)*
  - `work:<DATA_ROOT>/peptide_tag/runs/{l108_11_w10d_2_multihost_2026-12-20, wsib18_multihost_2026-12-20, cloud_af3_burst_w10p_mh_2026-12-20, multihost_msa_v2_2026-12-20}` (plus `cloud:` copies) — leftover 2026-12-20 multi-host run dirs.
  - `docs/evidence_dossier_overnight3_2026-12-20.md` & `docs/finalist_failure_mode_audit_overnight3_2026-12-20.md` — historical audits referencing `sfGFP/MBP` Section 7.

---

## 3. Why Neither Main NOR Either `Neon-High` Auditor Caught It (Layer-by-Layer Blind Spots)

| Layer | Agent(s) | Exact Blind Spot |
| :--- | :--- | :--- |
| **1. Main Orchestrator** | `eef85586` (`gemini-4-neon-high`) | **(a)** Treated `#69/#70/#73/#74` as board messages instead of triggering same-turn `AGENTS.md` + `HANDOFF.md` updates; **(b)** Post-compact relied on `<summary>` Sec. 1/2/7 + stale `AGENTS.md` instead of re-verifying `# User Requests` (`#69–#74`); **(c)** Re-hardcoded `+ 4/4 host docking` in `e5084e3`; **(d)** In `#2253`, suffered debugging tunnel vision (fixing the `0`-MSA bug in Run #1 by launching Run #2 rather than questioning the task itself). |
| **2. Governance Writers** | `86072362` (`e5084e3`), `bf413df7` (`a1692b6`) | Fresh-memory `Writer` subagents start with zero conversation history. `86072362` read `AGENTS.md` (seeing `sfGFP`/`MBP` on L48/51) and blindly inserted Main's exact prompt (`"+ 4/4 host docking"`). `bf413df7` updated `HANDOFF.md` strictly from Main's brief & `overnight3` docs, omitting `#69/#70`. |
| **3. Neon-High Auditor #1** | `audit-w10p-w10q-mh` (`378e9252`) | **(a) Brief-Scoping Trap:** Brief (`#2243`) asked strictly for sequence/FTO/`0-MSA`/`GGGGS` verification, NOT PI scope compliance; **(b) Poisoned Ground Truth:** `AGENTS.md` (auto-injected into system prompt) *mandated* `4/4 host docking` and `sfGFP/MBP`; **(c) Technical Miss:** Verified `0-MSA` (`unpairedMsa=""`, `templates=[]`) as `ACCEPTED` without catching that natural `257-aa sfGFP` and `389-aa MBP` collapse without MSAs (directly causing Run #1's failure and Run #2!). |
| **4. Neon-High Auditor #2** | `audit-mh-msa-v2` (`609f95fd`) | Fresh-memory, narrowly scoped (`#2257`) to A3M alignment line integrity and `sha256sum` parity on `multihost_msa_v2`. Seeing `sfGFP/MBP` mandated in `AGENTS.md`, it had zero signal that the entire multi-host check had been cancelled by the PI 27.5 hours earlier. |
| **5. State Files** | `HANDOFF.md`, `resume_state.json` | Neither file carried a `PI Overrides` / `Active Bans` section, so no post-compact check or auditor ever saw `DROP sfGFP/MBP` on disk. |

---

## 4. Quantified Cost of the Regression

### A. GPU Compute Wasted (`cloud:0` & `cloud:1`, RTX 4090s)
Verified directly from `cloud` AF3 logs (`af3_gpu{0,1}.log`, `.done_mh_gpu{0,1}`, `logs/gpu{0,1}.log`) and `coder-gpu-44` kill timing:

| Incident Wave | GPU & Jobs | Exact Wall-Clock Window (UTC) | Measured GPU-Minutes Wasted | Outcome |
| :--- | :--- | :--- | :---: | :--- |
| **Run #1 (`cloud_af3_burst_w10p_mh_2026-12-20`)** | `cloud:0`: `4` `L108_11_w10d_2` (`0`-MSA) | `07:05:03Z -> 07:21:31Z` | **`16.47 min`** (`16m 28s`) | Unusable collapsed hosts (`host_core_rmsd 15.8–24.3 Å`) |
| **Run #1 (`cloud_af3_burst_w10p_mh_2026-12-20`)** | `cloud:1`: `4` `Y66F_wsib_18` (`0`-MSA) | `07:05:03Z -> 07:21:29Z` | **`16.43 min`** (`16m 26s`) | Unusable collapsed hosts (`tag_ipSAE 0.00–0.14`) |
| **Run #2 (`multihost_msa_v2_2026-12-20`)** | `cloud:0`: `MBP_C` (`1/4` done) + `MBP_N` (`s303` killed) | `07:58:23Z -> 08:06:47Z..57Z` | **`~8.40–8.57 min`** | Killed mid-run (`1` done + `1` aborted) |
| **Run #2 (`multihost_msa_v2_2026-12-20`)** | `cloud:1`: `MBP_C, MBP_N` (`2/4` done) + `sfGFP_C` (`s303` killed) | `07:55:38Z -> 08:06:47Z..57Z` | **`~11.15–11.32 min`** | Killed mid-run (`2` done + `1` aborted) |
| **TOTAL GPU WASTE** | **`11` completed + `2` killed multi-host AF3s** | — | **`~52.5–52.8 GPU-min`** (**`~0.88 GPU-hr`**) | Plus `MEM_FRACTION=0.65` blocked new `pt-cloud-gpu01-slots2` MD claims during both windows + `254 MB` wasted transfer |

### B. LLM Turns & Token Cost (Transcript-Verified)
*Separate accounting for 100% pure `sfGFP/MBP` conversations vs. `sfGFP/MBP`-touching turns inside mixed `Main` / `coder` / batched-audit conversations:*

| Agent / Conversation ID | Model | `sfGFP/MBP` Turns / Total Turns | Uncached Input (`sfGFP/MBP`) | Cache Read (`sfGFP/MBP`) | Output (`sfGFP/MBP`) | Raw Total (`sfGFP/MBP` Turns) |
| :--- | :--- | :---: | ---: | ---: | ---: | ---: |
| `audit-mh-msa-v2` (`609f95fd`) *(100% pure)* | `gemini-4-neon-high` | `8 / 8` | `56,731` | `258,344` | `18,450` | **`333,525`** |
| `Writer-92ed7a2-removal` (`84052a25`) *(100% pure)* | `gemini-helium-low` | `5 / 5` | `42,838` | `129,258` | `1,605` | **`173,701`** |
| `audit-w10p-w10q-mh` (`378e9252`) *(mixed 4-item)* | `gemini-4-neon-high` | `7 / 10` | `46,028` | `339,968` | `39,617` | **`425,613`** *(conv total `587,030`)* |
| `coder-gpu-42` (`caedc98b`) *(mixed)* | `gemini-helium-medium` | `19 / 49` | `186,397` | `1,537,265` | `24,907` | **`1,748,569`** *(conv total `4,324,813`)* |
| `coder-gpu-43` (`8e553ba7`) *(mixed)* | `gemini-helium-medium` | `31 / 42` | `137,430` | `2,661,302` | `49,484` | **`2,848,216`** *(conv total `3,689,063`)* |
| `coder-gpu-44` (`b5079108`) *(mixed)* | `gemini-helium-medium` | `21 / 45` | `219,254` | `1,281,036` | `24,845` | **`1,525,135`** *(conv total `3,763,518`)* |
| `Main` (`eef85586`, `06:36Z -> 08:07Z`) *(mixed)* | `gemini-4-neon-high` | `14` direct steps | `34,348` | `3,477,834` | `25,545` | **`3,537,727`** |
| **TOTAL `sfGFP/MBP`-INVOLVED WORK** | **Mixed (`29` Pro + `76` Helium turns)** | **`105` turns** | **`723,026`** | **`9,685,007`** | **`184,453`** | **`10,592,486` (`10.59M` tokens)** |

*(Note: `10,592,486` = exact sum of all 7 rows above; `13` turns / `507,226` tokens were 100% pure `sfGFP/MBP` conversations, and `92` turns / `10.09M` tokens were `sfGFP/MBP`-touching turns inside mixed `Main`/`coder`/batched-auditor sessions.)*

---

## 5. Step-by-Step Structural Prevention Plan (Zero-Regression Guardrails)

1. **Same-Turn PI-Override Write-Through Law (Mandatory `AGENTS.md` + Ledger Sync):**
   - Whenever the PI drops, alters, or defers any pipeline gate/assay (`DROP sfGFP/MBP`, `defer Fc+DLL4-C3`, etc.), Main MUST in the **exact same turn** spawn a `Writer` (`Gemini Helium (Low/Medium)`) to:
     1. Update `AGENTS.md` AND grep for every remaining mention of the deprecated step in `AGENTS.md`, `docs/HANDOFF.md`, and `runs/resume_state.json`.
     2. Append an entry to a canonical machine-readable **`runs/pi_directives_ledger.json`** (`{"active_bans": ["sfGFP/MBP multi-host AF3"], "deferred_to_end": ["Fc + DLL4-C3"]}`).
   - Main may NOT report `"Got it / Locked"` to the PI until that `Writer` returns a `git commit` hash and `0`-stale-match grep proof.
2. **Post-Compact & Hook-Injected Directive Check (`post_compact_guard.py`):**
   - Update `.agents/scripts/post_compact_guard.py` to read `runs/pi_directives_ledger.json` and inject a concise 2-line **`ACTIVE PI BANS & DEFERRALS`** banner on `/compact` restore (`SessionStart` / first post-compact turn), requiring Main to verify `<summary>` Section 7 against `runs/pi_directives_ledger.json` before spawning any run.
3. **Mandatory Auditor `Check 0: PI Scope & Active Bans` (Plus `0-MSA` Natural-Protein Guard):**
   - Add a permanent rule in `.agents/memory/auditor.md` (and `~/.gemini/agents/auditor/AGENT.md`): **Every Gate-1 auditor MUST check `runs/pi_directives_ledger.json` + `AGENTS.md` FIRST** (`Check 0`), and immediately return **`REJECTED (PI SCOPE VIOLATION)`** if a staged manifest includes any banned/deferred host or job type — regardless of how narrowly the caller's brief was scoped!
   - Also add an automated Gate-1 AF3 invariant: **Any natural protein chain `> 40 aa` (`sfGFP`, `MBP`, `IgG1 Fc`, `DLL4-C3`) with `unpairedMsa == ""` is an automatic `REJECTED`**.
4. **Immediate Hygiene Cleanup of Stale State & Legacy Traps:**
   - Update `<CONTROL_ROOT>/peptide_tag/runs/resume_state.json` (remove stale `flagship_siblings_multihost` / `4/4 Multi-Host` next-actions) and `<CONTROL_ROOT>/peptide_tag/docs/HANDOFF.md` (add explicit `PI Override: NO sfGFP/MBP` lock).
   - Quarantine or guard legacy multi-host scripts (`scripts/r1_final_sprints/build_sprint{1,2}_*.py`, `run_sprint{1,2}_gpu_pipeline.sh`, `run_boltz2_c4.py`) and archive/remove the `2026-12-20` multi-host run dirs on `work` & `cloud` (`l108_11_w10d_2_multihost_2026-12-20`, `wsib18_multihost_2026-12-20`, `multihost_msa_v2_2026-12-20`) so no `coder` copies them by habit.
5. **Incidental Hook Bug Observed During This Audit (`session_cap.py`):**
   - `.agents/scripts/session_cap.py:48` (`HIGH_TIER_RE`) omits `xhigh` / `hydrogen-xhigh`, treating `gemini-4-hydrogen-xhigh` (`forensic-flow-hxhigh`) as a `120k` routine worker instead of `220k`, and `PreToolUse` failed to block over-cap tool calls while `PreInvocation` injected `[ROTATE NOW]` every turn. Include this fix in the upcoming global workflow sweep.
