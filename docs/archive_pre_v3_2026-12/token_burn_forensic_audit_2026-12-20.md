# Forensic Token-Burn & Quota Efficiency Audit (`2026-12-20`)

- **Audit Window:** `2026-12-20T04:26Z → 05:30Z` (~64 min; also scanned `>= 02:00Z` across all `297` transcripts in `~/.gemini/antigravity-cli/brain/`)
- **Headline Finding:** **Zero external/other-project leak (`LR` = `0` tokens, `it-5` = `0` tokens, no runaway daemon).** `100%` of the ~9%/hr Gemini quota drain came from **14 conversations inside `peptide_tag`**, burning **`52.78M` raw tokens** (`3.71M` uncached input + `48.57M` cache read + `500.8k` output) across **`341` model turns** in 64 minutes.

---

## 1. Aggregate Burn by Model (`>= 2026-12-20T04:26Z`)

| Model ID | Active Convs | Turns | Uncached In | Cache Read | Output | Peak Ctx | Raw Share | Quota-Wt Share* |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `gemini-4-carbon-high` (5 swarm auditors) | 5 | 116 | 1,047,704 | 13,118,934 | **239,471** | 244k | 27.3% | **53.4%** |
| `gemini-4-neon-high` (Main + this audit) | 2 | 58 | 399,433 | 5,729,715 | 56,661 | 160k | 11.8% | **18.5%** |
| `gemini-4-hydrogen-tiered-high` (6 `Model="flash"` subagents) | 6 | 111 | 738,049 | 15,370,155 | 139,860 | **369k** | **30.8%** | **16.4%** |
| `gemini-helium-medium` (`coder-gpu-40`) | 1 | 56 | **1,520,352** | 14,352,628 | 64,847 | **343k** | 30.2% | **11.8%** |
| **TOTAL (All 14 active, 100% `peptide_tag`)** | **14** | **341** | **3,705,538** | **48,571,432** | **500,839** | **369k** | **100.0%** | **100.0%** |

*\*Effective token weight = `1.0× uncached_in + 0.10× cache_read + 6.0× output`; illustrative tier multiplier = `4×` Pro (`neon`/`carbon-high`), `1.5×` `hydrogen-tiered-high`, `1×` `helium-medium`.*

---

## 2. Ranked Root-Cause Table

| Rank | Root Cause & Offending IDs | Raw % | Eff-Tok % | Quota-Wt % | Exact Mechanism Verified from Disk |
|---:|---|---:|---:|---:|---|
| **1** | **5× `gemini-4-carbon-high` Swarm Auditors** (`4589e7cf` `@audit-sonnet-interim`, `0c6785e3` `@audit-overnight3`, `6213bbad` `@audit-gate1-w10p`, `b6b5fdeb` `@audit-b1-gate`, `c8c7003b` `@audit-wsib-w10o`) | 27.3% | **32.8%** | **53.4%** | Spawning **5 separate `carbon-high` auditors in 1 hour** (`116` turns, `47.8%` of ALL output tokens!). They did **NOT** load 2,200 board messages (`board = 1–7× / 2–24 KB`), **but** read giant raw files/outputs directly (`30–45 KB` chunks; `b6b5fdeb` read `run_cloud_md_r2.py` **6 times**, hitting `244k` ctx; 4 of 5 hit `177k–244k` ctx). |
| **2** | **Main (`eef85586`, `neon-high`) Mechanical Context Bloat (`40k → 160k`) + Cache Miss** | 11.6% | 10.8% | **17.6%** | Added `308.6 KB` (`+120k` tok) in 55 turns: **(a)** `HARD-RESTORE GUARD` injected **`54×` (`77.2 KB`, `25.0%` of growth)** — fired **TWICE per invocation** (`13862/13863`, `13881/13882`) and NEVER cleared (`restore_pending:true, swarm_ok:false, gpu_ok:false`); **(b)** `read_board` (`17×`, `54.9 KB`, `17.8%`); **(c)** `swarm(action='status')` (`2×`, `43.3 KB` / `32,854 B` full output containing **`377` `"killed"` entries**, `14.0%`); **(d)** 1 full cache-TTL miss at `05:28:47` (`154k` uncached `neon-high` input). DB `eef85586.db` is **`216 MB`** (`agy -c` PID `327925` using `2.05 GB` RAM / `52.1%`). |
| **3** | **Stale 30-Hour `coder-gpu-40` (`4b5a8412`, `helium-medium`) Repeating 5× Cache Misses** | **30.2%** | 28.9% | **11.8%** | Alive since `2026-12-18T23:47Z` carrying **`215k → 343k` context** (`56` turns). Each `>5 min` idle gap expired prompt cache, triggering **5 full cold re-reads** (`215k`, `246k`, `275k`, `291k`, `321k` = **`1.35M` uncached penalty**, `41%` of ALL uncached tokens on `<CONTROL_HOST>`!). `it-5` (`df4ff48d`) had **`0` turns** (clean). |
| **4** | **Runaway `Writer` Subagent `2c0dfebe` + `Model="flash"` Mapping to `gemini-4-hydrogen-tiered-high`** | 25.3% (+5.5% other 5) | 19.2% (+7.7%) | **11.7%** (+4.7%) | **Critical discovery:** `invoke_subagent(..., Model="flash")` silently routes to **`gemini-4-hydrogen-tiered-high`** (`HIGH` effort legacy `hydrogen`, NOT `helium`!). `2c0dfebe` (`Writer`) executed **45 SSH commands + 21 file reads** (`61` turns, trial-and-error Python extraction on `work`), ballooning to **`369k` context** and burning **`13.36M` tokens alone (`25.3%` of all tokens!)**. |
| **5** | **Global Rule / Prompt Baseline Tax (`24k–26k` Turn-1 Cold Start)** | *(embedded)* | *(embedded)* | *(embedded)* | Every fresh worker/subagent starts Turn 1 at **`24k–26k` tokens** (`GEMINI.md` `33.1 KB` + `AGENTS.md` `23.1 KB` + schemas), costing `~300k` uncached tokens across 12 spawns before Turn 1 work starts. |

---

## 3. Exact Root Cause of `HARD-RESTORE GUARD` Double-Firing (`54×` in 1 hr)

Verified directly in `~/.cache/agy-compact-guard/eef85586-e5a2-41d4-a351-e4907b62f362.json` and `.agents/scripts/post_compact_guard.py`:
1. **Permanent Deadlock (`gpu_ok: false`):** `classify_tool_call()` only clears `gpu_ok` when **Main itself** executes `run_command` containing `nvidia-smi`, `ops.py status`, or `watch_fleet_events.py --once`. Because Main obeys the Thin Orchestrator rule and delegates GPU checks to a subagent (`f093f471`), **`gpu_ok` can NEVER turn `true`**.
2. **Stale Re-Trigger Wiped `swarm_ok`:** Main called `swarm(action='status')` at step `13874` (`04:28:08Z`), but `detect_and_apply_compact()` fired again at step `13880` (`compact_step_offset: 13880`), resetting `swarm_ok: false, gpu_ok: false, restore_pending: true`.
3. **Every Wake-Up Injects `2×`:** Every `swarm_wait` wake-up or user turn starts a new invocation (`invocationNum == 0`), and `PreInvocation` fires twice (`0–1s` apart, e.g. steps `13862`+`13863`, `13881`+`13882`) — likely triggered by the `<HOME>/protein-design/peptide_tag -> <CONTROL_ROOT>/peptide_tag` symlink workspace path vs resolved path — injecting `2 × 683 B` on all 27 wake-ups (`54×` total = `77.2 KB`).

---

## 4. Process & Infrastructure Check (`<CONTROL_HOST>`)

- **No runaway spawner or duplicate `watch_fleet_events.py`:** Exactly `1×` `watch_fleet_events.py` (PID `1599896`), `1×` `colab_watch.py` (PID `1957479`), `1×` `watch_lr_hybrid_passive.py` (PID `2524715`).
- **Minor stale process hygiene:** `agy -c` (PID `327925`, `eef85586`) is at `2.05 GB` RSS (`52.1%` RAM) with a `216 MB` SQLite DB and `377` killed swarm workers; `2×` older `r1_final_sprint` Python procs (`1340329`, `1824228`) are low CPU (`0.0%`).

---

## 5. Surgical Fixes (5–10× Token & Quota Reduction Immediately)

### Immediate (Next 5 Minutes — Cuts Burn ~70–80%)
1. **Rotate `coder-gpu-40` NOW (`343k` ctx → `25k`):** Kill `coder-gpu-40` after its current task and spawn `coder-gpu-41` (`gemini-helium-medium`). Add a **hard rotation rule: kill & rotate any persistent swarm worker at `>= 120k` context or `>= 12h` age** so idle cache-misses never pay `200k–340k` uncached tokens.
2. **Clear & Patch `post_compact_guard.py` immediately:**
   - Instant relief: overwrite `~/.cache/agy-compact-guard/eef85586-e5a2-41d4-a351-e4907b62f362.json` with `{"peak_used": 160000, "compact_step_offset": 13880, "restore_pending": false, "swarm_ok": true, "gpu_ok": true}`.
   - Code fix in `.agents/scripts/post_compact_guard.py`: (a) allow `invoke_subagent` / `post_message` / `swarm:add` (delegated GPU check) to clear `gpu_ok`; (b) add a `last_injected_step` / `last_injected_ts` cooldown (`>= 30s` & max `1×` per compact epoch) so `PreInvocation` can NEVER double-fire or spam `54×`; (c) do NOT re-arm `restore_pending` if `step_idx - compact_step_offset < 20`.
3. **Stop Calling `swarm(action='status')` in `eef85586` + Plan Clean Fresh Main Session:**
   - Every `swarm(action='status')` dumps **`32.9 KB` (`377` killed workers)**. Use `read_board(status=True)` or track active workers in `runs/resume_state.json`, and start a **fresh `agy` Main session** (after committing `HANDOFF.md`) to retire the `216 MB` DB + `377` zombie roster entries + `2.05 GB` RAM footprint.

### Workflow & Routing Fixes (Next 30 Minutes — Cuts Pro Quota 5×)
4. **Consolidate `carbon-high` Audits (Max 1–2/hr, Pre-Digested Inputs ONLY):**
   - Never spawn `5` separate `carbon-high` auditors in one hour or let them read raw `30–45 KB` scripts/dossiers directly (`180k–244k` ctx).
   - **2-Stage Audit Pattern:** First run a **1-shot `gemini-helium-low` / `medium` extractor** to produce a `<= 4 KB` structured summary JSON/table, THEN pass ONLY that `<= 4 KB` digest to **1 batched `carbon-high` auditor** covering multiple checks in a single `<= 8`-turn, `<= 60k`-ctx session (cuts `carbon-high` burn by **~6–8×**!).
5. **Fix `Model="flash"` Routing & Ban Heavy Data Extraction in `Writer`:**
   - Because `invoke_subagent(..., Model="flash")` silently executes **`gemini-4-hydrogen-tiered-high`** (`HIGH` effort!), route routine/mechanical ops & extraction through a short-lived **`swarm(action='add', model='gemini-helium-low' or 'gemini-helium-medium')`** worker (and kill immediately after), OR check `agy` CLI/config for a `helium-low`/`medium` subagent profile.
   - Never send a `Writer` (`2c0dfebe`) on a 45-command interactive SSH debugging expedition (`369k` ctx / `13.4M` tokens) — have `coder` (`helium-medium`) run a single deterministic extraction script on `work` and hand the `<= 5 KB` TSV/JSON to `Writer` (`<= 8` turns).
6. **Trim Global/Project Always-Loaded Prompts (`56 KB → <= 25 KB`):**
   - `GEMINI.md` (`33.1 KB`) + `AGENTS.md` (`23.1 KB`) = `14k` tokens injected into **every single turn of every single agent**. Moving verbose historical directives/details out of `GEMINI.md`/`AGENTS.md` into on-demand `references/` files saves `~6–8k` tokens × `341` turns/hr (`~2.5M` tokens/hr).
