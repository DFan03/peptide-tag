# Target Verification: Human DLL4 (`UniProt Q9NR61`) + `C3-GS-Catcher` (`Mout et al., Cell 2025`)

**Verified:** `2026-12-15T09:46Z`  
**Scope:** Structural topology, Notch1 interface geometry, mammalian expression constraints, and published `SpyTag/SpyCatcher` precedents for soluble human DLL4 (`DLL4-ECD`) conjugated to `C3` trimer oligomer (`C3-GS-Catcher`).

---

## 1. Human DLL4 Topology (`UniProt Q9NR61`, 685 aa)

- **Signal peptide:** `1–26` (cleaved; mature N-terminus begins at **`Ser27`**)
- **Extracellular domain (`ECD`, `27–529`):**
  - `MNNL / C2` domain: `27–172`
  - `DSL` domain: `173–217`
  - `EGF1–8` repeats: `218–518`
  - Juxtamembrane stalk: `519–529`
- **Transmembrane (`TM`):** `530–550`
- **Intracellular domain (`ICD`, `551–685`):** Ends in Class I PDZ-binding motif **`-ATEV`** (`682–685`)

---

## 2. Notch1 Interface & Placement Constraints (`4XL1`, `4XLW`, Human `5MVX`)

- **Notch1 Binding Head:** Antiparallel engagement via **Site 1** (`MNNL/C2` – Notch1 `EGF12`) + **Site 2** (`DSL` – Notch1 `EGF11`).
- **Why N-Term Tagging Is Forbidden:** Mature N-terminus **`Ser27`** sits **`4.86–5.17 Å`** from Notch1 `EGF12` (`Asp452` / `Ile471`) and **`4.14 Å`** from glycosylated **`Asn108`** — **do NOT place Tag+Catcher directly at the mature N-terminus**.
- **Soluble DLL4-ECD C-Terminus (`27–402/405` or `27–524/529`):**
  - Expressed in mammalian **HEK293 / Expi293F** (`29` ECD disulfides; `4` N-glycan sites at **`N108`**, **`N183`**, **`N205`**, **`N393`**).
  - C-terminus **`402/405`** sits **`~134 Å`** distal from the Notch1-binding head, providing unobstructed spatial separation.

---

## 3. Published `SpyTag / SpyCatcher` Precedents (4 PMC Fulltexts)

1. **Ben-Sasson et al., *Nature* 2021:** `DLL4(1-405)-GS-SpyTag-6xHis`.
2. **Watson et al., *Cell* 2023:** `DLL4-SpyTag`.
3. **Mout et al., *Cell* 2025** (`PMID 40752493`, `PMC12327808`, Addgene `#259523`): Expi293F-secreted `DLL4(1-402/405)-SpyTag-6xHis` ligated `1:1` in `1x DPBS` to *E. coli*-expressed **`C3-GS-SpyCatcher`** homotrimer oligomer.
4. **2026 *Int J Oral Sci*** (`PMID 41765949`): `C3-DLL4` soluble agonist.

---

## 4. Actionable Design Constraints

1. **Zero `N-X-S/T` (`X != P`) sequons** in all Tags and across **`DLL4-GS-Tag-6xHis`** junctions (required for clean mammalian HEK293/Expi293F secretion).
2. **Clean `DLL4(EGF5)-GS-Tag-6xHis` docking:** Must tolerate both upstream `EGF5` and downstream `6xHis` tail with **zero** anionic-strip / `6xHis` stickiness.
3. **`0 Cys` Catcher default for genetic `C3-GS-Catcher` fusion:** Avoids inter-trimer disulfide cross-linking on the `C3` homotrimer (keep `E61C` validated separately as an optional fluorophore-conjugation handle).
4. **Catcher N-term exit clearance:** Verify `C3-GS-Catcher` N-terminal exit clearance in 3D against `DLL4` `EGF5` + `6xHis`.

> **PI Morning Confirmation Note:** Confirm with the PI tomorrow morning that wet-lab `C3` refers to Mout et al.'s `C3` trimer oligomer (`PMC12327808`) rather than Complement C3.
