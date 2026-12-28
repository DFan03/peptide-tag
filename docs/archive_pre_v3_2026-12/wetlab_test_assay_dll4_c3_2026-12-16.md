# Held-Out Wet-Lab Test Assay Reference: `DLL4-ST` + `C3-SC` (`2026-12-16`)

> [!CAUTION]
> **STRICT HELD-OUT WET-LAB ASSAY REFERENCE — ZERO DATA LEAK RULE:**
> **NEVER optimize, tune, or select Catcher/Tag sequences specifically for DLL4 or C3.**
> Use this document strictly for **blind post-design visualization and sanity checks** (and to keep multi-host anti-overfitting verification independent of any single test pair).

> [!IMPORTANT]
> **PI Confirmation (`2026-12-16`) — Verbatim Sequences & Blind Pre-Flight Only:**
> Trust the provided `DLL4-C3.docx` sequences **verbatim** (`204 aa` C3, double `6×His`, `GGSGGSGG`, `GS`, `GSGHHHHHH`, etc.). Keep **everything** outside the SpyTag/SpyCatcher segment **100% untouched** (swap ONLY SpyTag/SpyCatcher with our Tag/Catcher), and treat `DLL4-C3` / trimer strictly as a **final blind pre-flight check only** (zero optimization or linker tuning).

**Source:** `<HOME>/Downloads/DLL4-C3.docx` (extracted `2026-12-16T01:10Z`; linked background verification: [`target_dll4_c3_verification_2026-12-15.md`](file://<HOME>/protein-design/peptide_tag/docs/target_dll4_c3_verification_2026-12-15.md)).

---

## 1. Wet-Lab Experimental Workflow (PI Note `2026-12-16`)

1. Express and purify **monomeric secreted `DLL4-ST`** (`400 aa` mature after cleavage of the `26 aa` N-terminal signal peptide) and **homotrimeric `C3-SC`** (`3 × 346 = 1,038 aa` in solution) separately.
2. Mix the purified components in plain physiological buffer to conjugate spontaneously and covalently.
3. **Idealistic target complex:** A **3:3 hexameric assembly** (`1× C3-SC homotrimer` catching `3× DLL4-ST monomers`, **`2,238 aa` total** = `1,038 + 3 × 400 aa`).

---

## 2. Parsed Construct Breakdowns (Spaces Stripped)

### A. `DLL4-ST` (`426 aa` full precursor / `400 aa` mature secreted)
`SP (26 aa)` + `DLL4 Ser27–Lys402 (376 aa)` + `Linker-5 (2 aa)` + `Tag-ST / SpyTag001 (13 aa)` + `Linker-202 (3 aa)` + `Tag-6xHis (6 aa)`

| Segment | Length (aa) | Sequence (spaces stripped) | Notes |
|---|---:|---|---|
| Signal Peptide (`1–26`) | 26 | `MAAASRSASGWALLLLVALWQQRAAG` | Cleaved during secretion; absent from purified mature protein |
| Mature Human DLL4 (`Ser27–Lys402`) | 376 | `SGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGRNPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVICSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGRLCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCELELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKK` | Contains native `N108`, `N183`, `N205`, `N393` (`N-X-S/T`) |
| `Linker-5` | 2 | `GS` | Junction before tag |
| `Tag-ST` (SpyTag001) | 13 | `AHIVMVDAYKPTK` | Baseline SpyTag001 (not 003) |
| `Linker-202` | 3 | `GSG` | Sub-terminal spacer after tag |
| `Tag-6xHis` | 6 | `HHHHHH` | C-terminal purification tag (`9 aa` total `GSGHHHHHH` downstream of Tag) |
| **Mature Secreted `DLL4-ST` Total** | **400** | `SGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGRNPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVICSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGRLCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCELELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKKGSAHIVMVDAYKPTKGSGHHHHHH` | Monomer in solution |
| **Full Precursor `DLL4-ST` Total** | **426** | `MAAASRSASGWALLLLVALWQQRAAGSGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGRNPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVICSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGRLCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCELELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKKGSAHIVMVDAYKPTKGSGHHHHHH` | Includes 26 aa signal peptide |

### B. `C3-SC` (`346 aa` monomer / `3 × 346 = 1,038 aa` homotrimer)
`N-Tag-6xHis (7 aa)` + `S (1 aa)` + `Tag-SC / SpyCatcher001 (116 aa)` + `Linker-251 (8 aa)` + `C3 (204 aa)` + `GSLE (4 aa)` + `C-Tag-6xHis (6 aa)`

| Segment | Length (aa) | Sequence (spaces stripped) | Notes |
|---|---:|---|---|
| N-term `Tag-6xHis` | 7 | `MHHHHHH` | N-terminal His6 with start Met |
| Junction `S` | 1 | `S` | Between N-His6 and SpyCatcher001 |
| `Tag-SC` (SpyCatcher001) | 116 | `GAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI` | Baseline SpyCatcher001 (not 003) |
| `Linker-251` | 8 | `GGSGGSGG` | Flexible linker between Catcher and C3 |
| `C3` (pasted sequence) | 204 | `KMEELFKKHKIVAVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQCRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFPNVKFVPTGGVNLDNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTE` | Sheet header says `(Lys1-Glu208)`, actual pasted AA count = `204 aa` |
| `Linke-5 + Linker-75` (`GSLE`) | 4 | `GSLE` | `GS` + `LE` cloning junction |
| C-term `Tag-6xHis` | 6 | `HHHHHH` | Second `6xHis` tag at C-terminus |
| **Monomer `C3-SC` Total** | **346** | `MHHHHHHSGAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHIGGSGGSGGKMEELFKKHKIVAVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQCRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFPNVKFVPTGGVNLDNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTEGSLEHHHHHH` | Homotrimer in solution (`3 × 346 = 1,038 aa`) |

---

## 3. Sequence-Sheet Notes (PI Confirmed Verbatim `2026-12-16`)

*All items below are confirmed by the PI (`2026-12-16`) to be trusted **verbatim** as provided — do NOT modify, trim, or optimize any flanking, linker, or His-tag sequence; swap ONLY SpyTag001 / SpyCatcher001 with our Tag / Catcher during the final blind pre-flight check.*

1. **`C3` length discrepancy (`208 aa` vs `204 aa`):** The construct annotation states `(Lys1-Glu208)` (`208 aa`), whereas the pasted `C3` sequence (`KMEELF...IRGCTE`, spaces stripped) is **`204 aa`** (`C3` monomer total `346 aa`). Confirm whether `204 aa` is the exact cloned sequence.
2. **Dual `6xHis` tags on `C3-SC`:** `C3-SC` carries `6xHis` on **both** the N-terminus (`MHHHHHH`, immediately N-terminal to `S`-SpyCatcher001) and the C-terminus (`GSLEHHHHHH`). Confirm whether both tags are intentional for purification/expression or if the N-terminal `MHHHHHHS` immediately adjacent to the Catcher is retained.
3. **Sub-terminal `DLL4-ST` tag & signal peptide:** `DLL4-ST` has a sub-terminal tag (`...NCEKK-GS-[Tag]-GSG-HHHHHH`) followed by `9 aa` (`GSGHHHHHH`), and includes the `26 aa` N-terminal signal peptide (`MAAASRSASGWALLLLVALWQQRAAG`, residues `1–26`) that is cleaved prior to purification (`400 aa` mature vs `426 aa` precursor).
4. **Baseline system version:** The current docx construct uses **SpyTag001 / SpyCatcher001** (`AHIVMVDAYKPTK` / `GAMVDT...GDAHI`), not `003`.

---

## 4. Complete Verbatim Extracted Text (`<HOME>/Downloads/DLL4-C3.docx`)

```text
DLL4 Sequence：SGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGRNPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVICSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGRLCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCELELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKK
DLL4-ST:
(Ser27-Lys402)+Linker-5+Tag-ST+Linker-202+Tag-6xHis (
Full Sequence：MAAASRSASGWALLLLVALWQQRAAGSGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGRNPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVICSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGRLCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCELELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGSNCEKK GS AHIVMVDAYKPTK GSG HHHHHH
C3 Sequence：
KMEELFKKHKIV AVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQCRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFPNVKFVPTGGVNL DNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTE
C3-SC:
Tag-6xHis+Tag-SC+Linker-251+(Lys1-Glu208)+Linke-5+Linker-75+Tag-6xHis
Full Sequence：
MHHHHHHSGAMVDTLSGLSSEQGQSGDMTIEEDSATHIKFSKRDEDGKELAGATMELRDSSGKTISTWISDGQVKDFYLYPGKYTFVETAAPDGYEVATAITFTVNEQGQVTVNGKATKGDAHI GGSGGSGG KMEELFKKHKIV AVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQCRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFPNVKFVPTGGVNL DNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTE GSLE HHHHHH
```
