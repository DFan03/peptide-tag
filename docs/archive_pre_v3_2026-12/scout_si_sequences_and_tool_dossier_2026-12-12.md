# Scout Dossier: Missing Control Sequences, De Novo Tool Code (`BoltzGen`, `RFD4-Proteina`, `Isopeptor`), and 2025–2026 Out-of-the-Box Check

**Date:** `2026-12-12`  
**Author:** `Scout` (Research/Repo Audit)  
**Scope:** Strictly verified primary-source sequences (zero sequence guessing), code-level inspection of installed tools on `work` and public GitHub (`BoltzGen`, `RFD4-Proteina`, `FranceCosta/isopeptor`), and a 2025–2026 out-of-the-box literature check.

---

## Executive Summary (`STATUS: SUGGESTION`)

1. **Missing Control Sequences (`controls_v2_pending_si.tsv` & Top-18 HIGH list):**
   - **Found on RCSB PDB (`5` Baker/Milles DIPS crystal structures, not previously all cataloged):** In addition to `9N2X` (`LM1841`, `143 aa`), RCSB holds **`9N2Y` (`LM1843`)**, **`9N2Z` (`LM2363`)**, **`9N30` (`LM2379`)**, and **`9NMZ` (`LM4150`)** — all intramolecular *de novo* Lys–Asn isopeptide proteins from Milles & Baker (`10.64898/2026.08.13.744004`) with verified `1.37–1.45 Å` `Lys(NZ)–Asn(CG)` bonds and catalytic `Glu` in their crystal coordinates. However, **all 5 PDBs are intramolecular Lys–Asn DIPS**, whereas `sDIP01` (C-term Asp tag), `sDIP02`, `sDIP03`, and `sDIP_agg` reside solely in the unreleased SI Table S1 / Zenodo deposit.
   - **Verified existing manifest entries:** `LemonCatcher`/`LemonTag` (`10.64898/2026.08.26.747387`) mutations and sequences match `controls_v2_manifest.tsv` (`GVPTIVMVDAYKPYK` / `VPTIVMVDAYKPYK`, `R32V/T56A/S59T/V94I/N95T`, `C49`). `8BDW` (`L. plantarum` CnaB2, `96 aa`) and `9MXW` (`dnIPB-1`, `111 aa`), `9MXX` (`dnIPB-2`, `155 aa`) FASTAs are verified verbatim from RCSB.
   - **Still gated (require PI institutional/browser download):** `dnIPB-3` (`118 aa`) & `dnIPB-3_-8aa` (`110 aa`) reside in `NIHMS2075386-supplement-Supporting_Information.pdf` (`PMC12065602`, `503`/Cloudflare gated); `sDIP01–03` / `sDIP_agg` (`10.64898/2026.08.13.744004`); `CLUSTER` (`10.64898/2026.04.10.717487` / `10.1101/2026.04.08.684123`, SNAP + intein-splicing leaving ~5 kDa tag); `SilkCatcher`/`SilkTag` split boundaries (`10.1002/anie.202216371` paywalled SI); `DIVERSE` (`10.1016/j.chembiol.2015.10.016`, small-molecule chloroacetyl tag display, paywalled).
   - **Dual-loop DogTag (`10.1101/2026.11.28.694850`):** Uses canonical `DogTag` (`DIPATYEFTDGKHYITNEPIPPK`, `23 aa`) inserted into human Major Vault Protein (`PDB 9QW9` / `NP_005106.2`) at R3 loop (`D131–K136`, replacing `KDGD`) and R7 loop (`D345–K348`, replacing `EE`).

2. **De Novo Tool Verdict (`RFD4-Proteina` vs `BoltzGen` vs `Isopeptor`):**
   - **`RFD4-Proteina` (`v0.0.3`, commit `bc004fe`, HF `nvidia/RFD4-Proteina` rev `a06e2509c7033b010fc43614e9fd840303588502`) is the primary catalytic-triad + β–PPII U-latch scaffold generator:** Supports internal-coordinate rigid motifs (`C_INTCRD` via `C_CRDGRP`), unindexed motifs (`C_IDX: false` + `group:`), explicit H-bond role (`C_HB`), burial (`C_RAS: BURIED` for catalytic triad), secondary structure (`C_SEC: SHEET/LOOP`), CATH fold conditioning (`C_CATH`), soft Cys exclusion (`C_SEQ_PROB_CYS: 0.0`), and beam search with OF3/interaction rewards.
   - **`BoltzGen` (`v0.3.2`)**: Supports `secondary_structure`, `binding_types`, `structure_groups` (`visibility`), `residue_constraints` (`allowed`/`disallowed` per residue), `design_insertions`, `fuse`, `cyclic`, and **covalent `constraints: - bond:`** (`atom1`/`atom2`), plus `peptide-anything` / `--inverse_fold_avoid C` (disulfide-free). **Limitation:** Has **no** non-covalent distance-range restraint, H-bond role, or RASA burial conditioning in its YAML `constraints:` schema (only `total_len` and covalent `bond`).
   - **`FranceCosta/isopeptor` (MIT, 140 templates):** Uses `pyjess` + `biotite` rASA + 2-feature logistic regression (`rmsd`, `mean_rASA`, `prob > 0.5`), plus optional `--eval_geometry` (`|bond_length_zscore| < 4` around `1.328 ± 0.082 Å`, 95th-percentile KDE dihedral cutoffs for `CnaA-like` / `CnaB-like`).

---

## 1. Control Sequence & SI Hunt (100% Primary-Source Provenance)

### 1.1 Newly Retrieved RCSB PDB Sequences (Verbatim FASTA & Measured Crystal Triads)

| ID / Label | Source & Citation | Verbatim Sequence (RCSB FASTA) | Length | Verified Crystal Triad (`Chain A` PDB coords) |
| :--- | :--- | :--- | :---: | :--- |
| **`9N2X` (`LM1841`, `DIP001` intact)** | RCSB `9N2X` (`https://www.rcsb.org/fasta/entry/9N2X`); Milles & Baker `10.64898/2026.08.13.744004` | `KKITVNKTWAETLTFKSYSVSKFRNGKEVPLKPEDYSVSATANTDVTSFTVTAVLEDNETFVFKATFEKDGKTYELTITVTKTPDGVTVIERVSGYAPEFTSATLDGQPYTVTQTTWSSNGYNYASITLPAAENITVTIKNNK` | `143 aa` | `LYS7(NZ)–ASN141(CG) = 1.38 Å`; cat `GLU91` (`4.53–4.69 Å`) *(already proxy in `controls_v2_manifest.tsv`)* |
| **`9N2Y` (`LM1843`)** | RCSB `9N2Y` (`https://www.rcsb.org/fasta/entry/9N2Y`); Milles & Baker 2026 | `GQITIEKSFDGKFVGSKTITLQDRDFASYLEVTVDGKPVRVYFLFINNGNTLTLVETATASGYEANSMTDKTTGKKSEKIPEEKKQEIIDKYKEIAKEQGLPELDPETEHWTENLYSLTIDLDKNHTIKIDNKK` | `134 aa` | `LYS7(NZ)–ASN132(CG) = 1.37 Å`; cat `GLU56` (`4.44–4.59 Å`) |
| **`9N2Z` (`LM2363`)** | RCSB `9N2Z` (`https://www.rcsb.org/fasta/entry/9N2Z`); Milles & Baker 2026 | `SGTLTIEKSVDGEEKASITVDLAENVDKEFSVDVTVDGKKHTVKFVLRYENGKYYLIETATAEGYELASATLTDNATGETRELTITEYTENGKKYYKVELNPDPDKDYTLNLDNKKGG` | `118 aa` (`115` modeled) | `LYS8(NZ)–ASN114(CG) = 1.40 Å`; cat `GLU58` (`4.85–5.03 Å`) |
| **`9N30` (`LM2379`)** | RCSB `9N30` (`https://www.rcsb.org/fasta/entry/9N30`); Milles & Baker 2026 | `STKITVEKVLKVGDKTYTKTETFELKKGESKTFKFTFTVDGKTYTFTVEIKPTPDGFEVKEKPSQDKNFKLTSVSYTNNTTGEKETLELKYDEKENYNYATVKLKYNEDYTVTFKNEKGG` | `122 aa` (`117` modeled) | `LYS7(NZ)–ASN115(CG) = 1.42 Å`; cat `GLU60` (`3.85–3.94 Å`) |
| **`9NMZ` (`LM4150`)** | RCSB `9NMZ` (`https://www.rcsb.org/fasta/entry/9NMZ`); Milles & Baker `10.64898/2026.08.13.744004` | `SGKTINVTVNKTFYDGDTEIYTKTFNDTFTFSSYGETKSTTFTDSFTDPTTKETINYTITVSSTLLPGSLVVTVTETVSGNYKVDSITATYDGTNLTINITNKKTDDPNPDTKTETFTFPTSLPAGSG` | `128 aa` (`121` modeled) | `LYS9(NZ)–ASN100(CG) = 1.45 Å`; cat `GLU74` (`4.25–4.73 Å`) |
| **`8BDW` (`L. plantarum` CnaB2)** | RCSB `8BDW` (`https://www.rcsb.org/fasta/entry/8BDW`); Fan/Aranko `10.1002/anie.202216371` | `STGDVTLTKTDATTKAALAGAVYELQDATGKVLKMGLTTDTTGQLTVSGLTAGNYQFVETKAPSGYQLNAAPLSFTIKPNQTAVVTVAATDEPVTEPG` | `96 aa` | Template for `SilkCatcher`/`SilkTag` (`lp_2578` CnaB1); `Isopeptor` lists `8bdw_A_9_59_91` (`CnaB-like`) |
| **`9MXW` (`dnIPB-1` intact)** | RCSB `9MXW` (`https://www.rcsb.org/fasta/entry/9MXW`); Tezcan `10.1021/jacs.5c03319` | `SAGGTGEPKVYAPVTTGADGKLSLSVGGYKKTFTKVDAATKAPLAGAVFQVVEKDGDITLYELSSPAGYVPVTNKPIYNISTGEAFDSAAASVVKEDGQYYITNTAALAAA` | `111 aa` | Matches `controls_v2_manifest.tsv` (`1-88`/`89-111`) |
| **`9MXX` (`dnIPB-2` intact)** | RCSB `9MXX` (`https://www.rcsb.org/fasta/entry/9MXX`); Tezcan `10.1021/jacs.5c03319` | `SAGMSPVEAAKAEAIAAGKGKLLREEWSEEKTTGEDGLLEIDLETGKKATFQKVDAETGKPLAGAVFRLYRFLFEENGEFVAERYVLVEVRSPEGYEPVVNTPIARITVTKDPETGKVTYEVEAVKNGASASLDEQPPSLDKTRKIYNKKAVKLP` | `155 aa` | Matches `controls_v2_manifest.tsv` (`1-128`/`129-155`) |

> **Important Provenance Note on `9N2X–9NMZ`:** All 5 Milles & Baker crystal structures are **intramolecular Lys–Asn DIPS**. In contrast, `sDIP01` is specified in the paper as *"C-terminal beta sheet with ASP on tag"*, and `sDIP02`/`sDIP03` as *"N-terminal beta sheet with LYS on tag"*. Do **not** label `9N2Y–9NMZ` as `sDIP01–03`; use them only as additional **intact de novo IPB positive controls** (and candidate N-strand split proxies alongside `9N2X`).

### 1.2 Verification & Gap Status of Remaining High-Priority Targets

| Target | Verification Status & Primary Source Details |
| :--- | :--- |
| **`sDIP01`, `sDIP02`, `sDIP03`, `sDIP_agg`** | **MISSING (unreleased SI).** Local extracted JSON `10.64898_2026.08.13.744004.json` and NCBI `PMC13640782` XML (`8.7 KB` stub) confirm SI Table S1 is absent; GitHub `bwicky/SAPP_DMX` (cited in paper Methods) contains only cloning/entry vectors (`BW1001–BW1010`), no sDIP sequences; Zenodo search returned no Baker/Milles sDIP deposit. |
| **`dnIPB-3` (`118 aa`) & `dnIPB-3_-8aa` (`110 aa`)** | **GATED IN PMC/ACS SI PDF.** NCBI `PMC12065602` XML (`108 KB`) confirms `dnIPB-3` has an overextended 28-residue Linker 4 (forming α-helix `85–94` between β-strands 7 & 9) and shortening Linker 4 by 8 aa rescues folding & IPB; exact sequences live in `NIHMS2075386-supplement-Supporting_Information.pdf` (EuropePMC `503`, ACS Cloudflare/paywall, not on Figshare public API). |
| **`LemonCatcher` / `LemonTag`** | **CONFIRMED** via `10.64898_2026.08.26.747387.json`: `LemonTag` core `VPTIVMVDAYKPYK` (`14 aa`, synthesized as `GVPTIVMVDAYKPYK` `15 aa`, `SpyTag002 R121P`, reactive `D117`; dead control `LemonTag(PA)` = `M115P + D117A`); `LemonCatcher` = `SpyCatcher003` + `R32V/T56A/S59T/V94I/N95T` + unique `Cys49` (`C49`/`S49C`). Matches `controls_v2_manifest.tsv` verbatim. |
| **`CLUSTER` (`5 kDa` tag)** | **GATED ON BIORXIV** (`10.1101/2026.04.08.684123` / `10.64898/2026.04.10.717487`, Pabst & Broichhagen 2026). Mechanism verified via search: *Chemical Label-Unfold-Splice Technology Enables Recombination* (SNAP-tag + intein splicing leaving a `~5 kDa` labeled tag). No RCSB PDB or public GitHub sequences found. |
| **`Dual-loop DogTag`** | **SITE DETAILS VERIFIED; PDF GATED** (`10.1101/2026.11.28.694850`, Yilmaz & Gursel Nov 2026). Uses standard `DogTag` (`DIPATYEFTDGKHYITNEPIPPK`, `23 aa`) inserted into human Major Vault Protein (`PDB 9QW9` / `NP_005106.2`) at **R3 loop** (`D131–K136`, replacing `KDGD`) and **R7 loop** (`D345–K348`, replacing `EE`), creating up to 156 sites/vault. |
| **`SilkCatcher`/`SilkTag`** | **PAYWALLED SI** (`10.1002/anie.202216371`). Uses *L. plantarum* `lp_2578` CnaB1 (`F9UR90`, `~99 aa` Catcher, pH ~5 optimal) modeled against crystal `8BDW` (CnaB2, `96 aa`). Avoid as lead scaffold due to 2024–2025 VLP patent citations (`WO2024/231728`, `WO2025/242766`). |
| **`DIVERSE` (Kawakami 2015)** | **OUT-OF-SCOPE MECHANISM + PAYWALLED** (`10.1016/j.chembiol.2015.10.016`). Evolves short peptide tags reacting with *small-molecule electrophilic probes* (chloroacetyl warheads), not a protein Catcher. |
| **`RFdiffusion3` (`RosettaCommons/foundry`)** | **PERMANENTLY BANNED** in this project (`~/.gemini/agents/scout/AGENT.md`). |

---

## 2. Code-Level Tool Dossiers (`BoltzGen`, `RFD4-Proteina`, `Isopeptor`)

### 2.1 `BoltzGen` (`v0.3.2` on `work`)
- **Installed Location & Weights (`work`):** Python `3.12` env `miniforge3/boltzgen`, package `<DATA_ROOT>/miniforge3/envs/boltzgen/lib/python3.12/site-packages/boltzgen/`, weights `<DATA_ROOT>/pd/weights/boltzgen/` (`models--boltzgen--boltzgen-1`, `datasets--boltzgen--inference-data`).
- **CLI Entry & Protocols (`boltzgen/cli/boltzgen.py`):**
  - Commands: `boltzgen run <spec.yaml> --output <dir> --protocol <protocol> --num_designs N --budget K` (`configure` / `execute` / `check` also available).
  - Steps (`step_names`): `design`, `inverse_folding`, `design_folding`, `folding`, `affinity`, `analysis`, `filtering`.
  - Protocols: `protein-anything`, `peptide-anything` (sets `--inverse_fold_avoid C` / `filter_cysteine=true`, `alpha=0.01`, `refolding_rmsd_threshold=2`, disables `largest_hydrophobic` & `design_folding`), `protein-small_molecule`, `nanobody-anything`, `antibody-anything`, `protein-redesign`.
  - Key CLI flags: `--reuse`, `--diffusion_batch_size`, `--design_checkpoints`, `--step_scale`, `--noise_scale`, `--skip_inverse_folding`, `--inverse_fold_num_sequences`, `--inverse_fold_avoid` (e.g. `'C'`), `--only_inverse_fold`, `--filter_biased true/false`, `--additional_filters` (`'feature>thresh'`), `--metrics_override`, `--size_buckets`.
- **YAML Schema (`boltzgen/data/parse/schema.py`):**
  - `entities:` supports `protein`, `dna`, `rna`, `ligand` (`ccd`/`smiles`), and `file` (`path`, `include`, `binding_types`, `structure_groups`, `design`, `not_design`, `secondary_structure`, `design_insertions`, `fuse`).
  - Inline protein design supports variable spans (`10..20`), `cyclic: true`, `symmetric_group`, `binding_types` (`u`/`b`/`n` or `binding:`/`not_binding:`), `secondary_structure` (`u`/`l`/`h`/`s` or `loop:`/`helix:`/`sheet:`), and **`residue_constraints:`** (`position: 1..5`, `allowed: "K"` or `disallowed: "C"`, intersection semantics).
  - **`constraints:` block ONLY supports two constraint types:**
    1. `total_len: {min: M, max: N}`
    2. `bond: {atom1: [chain, res_idx_1based, atom_name], atom2: [chain, res_idx_1based, atom_name]}` — adds an explicit **covalent `COVALENT` bond** to `Structure.bonds` (and handles `leaving_atoms` on files).
  - **Disulfide handling (`design.yaml`, `data_from_yaml.py`):** `disulfide_prob: 1.0`, `disulfide_on: true` by default in `design.yaml`; to enforce disulfide-free designs, use `--protocol peptide-anything` / `--inverse_fold_avoid C` and/or `residue_constraints: disallowed: C`.
- **Catalytic Triad + β–PPII U-Latch Assessment for `BoltzGen`:**
  - **Can do:** Hold fixed motif geometries via `file:` + `structure_groups:` (`visibility: 1, 2`), enforce β-sheet/loop secondary structure (`secondary_structure:`), lock catalytic triad residue identities (`residue_constraints: allowed: K / D / E`), and even enforce a **covalent product-state bond** (`constraints: - bond: [A, k, NZ], [B, d, CG]`) if `K` and `D/N` are fixed in the sequence.
  - **Cannot do in YAML:** Arbitrary non-covalent distance-range restraints (e.g., `d(Lys NZ – Asp CG) = 3.0–3.8 Å` pre-reactive Michaelis geometry), explicit H-bond donor/acceptor roles, or RASA burial conditioning.

### 2.2 `RFD4-Proteina` (`v0.0.3` on `work`)
- **Installed Location & Version (`work`):** Repo `<DATA_ROOT>/pd/tools/rfd4_proteina/`, git commit `bc004fe` (`chore: release 0.0.3...`), env `miniforge3/rfd4` (`tmol=0.2.0`, `torch=2.14.1+cu126`).
- **Checkpoints (`configs/inference.yaml` & HF cache `<DATA_ROOT>/hf_cache/hub/models--nvidia--RFD4-Proteina`):**
  - HF bundle `nvidia/RFD4-Proteina` pinned at revision `a06e2509c7033b010fc43614e9fd840303588502` (`rfd4-proteina-flow-release-2026-10-19.ckpt` + `rfd4-proteina-ae-release-2026-10-19.ckpt`).
- **CLI & Presets (`rfd4-generate`, `configs/inference.yaml`, `docs/reference/cli-options.md`):**
  - Motif/binder presets: `configs/design_tasks/presets/ppi_motif_scaffold.yaml`, `ppi_motif_scaffold_with_tip_atom.yaml`; search presets: `sm_binder_hbond_search.yaml`, `ppi_novelty_of3_search.yaml`.
  - Key overrides: `inputs=<spec.yaml>`, `num_replicates=N`, `batch_size=N`, `recycle_strategy=medium/midpeak` (or `high/front_loaded`), `generation.args.nsteps=60`, `metrics_tags='[ame_refolding,motif_scaffold_refolding]'` or `'~metrics'`, `save_chain_of_interest=true`, `search.n_branch` / `beam_width` / `checkpoints`.
- **YAML Spec & Conditioning (`docs/reference/yaml-json.md`, `docs/reference/annotations.md`):**
  - `contig:` subsets input by mmCIF `label_seq_id` and inserts expandable segments (`E1:2-20`, `/0` chainbreak).
  - **Key conditions for catalytic triad + β–PPII U-latch scaffolding:**
    - `C_CRD` / `C_INTCRD` + `C_CRDGRP`: Pin catalytic triad side-chain atoms (`Lys NZ/CE/CD`, `Asp/Asn CG/OD1/ND2`, `Glu CD/OE1/OE2`) and/or `β–PPII` U-latch backbone (`N,CA,C,O`). *Critical coupling:* fixing ANY side-chain atom forces `C_SEQ` on that residue; backbone-only (`N,CA,C,O`) allows sequence redesign. Using `C_CRDGRP` (`1, 2, ...`) lets Tag motif and Catcher triad motifs float independently as rigid internal-coordinate groups (`C_INTCRD`)!
    - `C_IDX: false` + `group:` for unindexed motif placement across a scaffold.
    - `C_HB` (`DONOR`, `ACCEPTOR`, `BOTH`): Requests interchain H-bond network roles (e.g., catalytic Glu/Asp proton-shuttle or β-strand H-bonding).
    - `C_RAS` (`BURIED`, `INTERMEDIATE`, `EXPOSED`): Explicitly requests `BURIED` (`rASA < 0.02`) around the catalytic triad!
    - `C_SEC` (`HELIX`, `SHEET`, `LOOP`): Explicitly enforces `SHEET` on the β-sandwich core / Tag β-strand and `LOOP` on turns/PPII.
    - `C_CATH`: CATH fold class/architecture/topology conditioning (e.g. `"2.60.40"`).
    - `C_SEQ_PROB_CYS: 0.0`: Soft exclusion of Cys on designed Catcher/Tag segments (must verify output adherence).
    - `C_HOT`, `C_PISTACK`, `C_PICATION`: Interface hotspot and aromatic/cation-π stabilization.
  - **Pre-launch validation:** `python scripts/write_condition_spec_cifs.py my_designs.yaml --out-dir ./cifs` materializes and runs all AtomWorks consistency checks before spending GPU time.

### 2.3 `FranceCosta/isopeptor` (`main` on GitHub, MIT License)
- **Pipeline (`src/isopeptor/isopeptide.py`, `jess_wrapper.py`, `asa.py`, `logistic_regression.py`):**
  1. **Template search (`pyjess`):** Queries `140` curated high-resolution intramolecular isopeptide bond 3-residue templates (`src/isopeptor/resources/data/template_structures/*.pdb`, e.g., `2ww8_A_742_803_854.pdb` with `Lys CG/CD/CE`, `Glu CB/CG/CD`, `Asn CA/CB/CG`; `2x5p_A_31_77_117.pdb` with `Lys CG/CD/CE`, `Glu CB/CG/CD`, `Asp CA/CB/CG`). Default CLI `--distance 3` sets `rmsd_threshold = distance_cutoff = max_dynamic_distance = 3.0 Å`. Redundant hits on the same `(protein_name, r1_bond, r_cat, r2_bond)` keep lowest RMSD.
  2. **Solvent accessibility (`asa.py`):** Computes per-atom Shrake-Rupley SASA (`biotite.structure.sasa`, `point_number=500`), sums over each of the 3 triad residues, divides by `MAX_ASA["rost_sander"]` (`LYS: 205`, `ASP: 163`, `GLU: 194`, `ASN: 157`), and averages across the 3 residues (`mean r_asa`, range `0–1`).
  3. **Classifier (`logistic_regression.py`):** 2-feature scikit-learn `LogisticRegression` on `[rmsd, r_asa]`; positive isopeptide bond assigned at `probability > 0.5`.
  4. **Geometric evaluation (`--eval_geometry`, `bond_length.py`, `dihedrals.py`, `constants.py`):**
     - **Bond length (`Lys NZ` or `Asn ND2` to `Asp/Asn CG` or `Glu CD`):** Reference **`MEAN_BOND_LENGTH = 1.328 Å`**, **`STD_DEV_BOND_LENGTH = 0.082 Å`**. Allowed if **`|z_score| < 4`** (i.e., `1.000–1.656 Å`).
     - **Pseudo-dihedral KDE likelihoods (95th percentile cutoffs in `DIHEDRAL_ANGLES_TRHESHOLDS`):**
       - `pseudo_omega`: dihedral(`C2, C1, N, Lys_CE`), `pseudo_psi`: dihedral(`C3, C2, C1, N`), `pseudo_phi`: dihedral(`C1, N, Lys_CE, Lys_CD`), where for Asn/Asp `(C1,C2,C3)=(CG,CB,CA)` and for Glu `(CD,CG,CB)`.
       - **`CnaA-like` cutoffs:** `phi_psi > -10.503`, `omega_psi > -10.498`, `omega_phi > -10.503`.
       - **`CnaB-like` cutoffs:** `phi_psi > -10.663`, `omega_psi > -10.757`, `omega_phi > -10.849`.
- **Unpatented PFAM Families Check (InterPro API + `Isopeptor_development` `20241209_isopeptideBonds.csv`):**
  - InterPro verified descriptions: `PF16570` (*GramPos_pilinD3*, Gram-positive pilin backbone D3 CnaB-like), `PF17210` (*SdrD_B*, SdrD B-like Greek-key β-sandwich with 3 Ca²⁺ sites), `PF24346` (*CLIPPER_2*, Cross-Linked IsoPeptide Protein in the Extracellular Region 2), `PF05738` (*Cna_B*, Cna protein B-type domain), `PF19407` (*DUF5979*, tandem repeats with TED domains + conserved Lys/Glu/Asn), `PF01345` (*CLIPPER*, formerly DUF11).
  - Checking `20241209_isopeptideBonds.csv` (`213` PDB crystal structures in Isopeptor's curated training/benchmark table) shows **0 rows tagged with those PFAM IDs directly** (the table indexes by `PDB code` and `UniProt Id`, not PFAM ID; `PF19407`/`PF24346`/`PF01345` hits come mainly from AlphaFoldDB / proteome-wide scans in the Isopeptor paper rather than the 213-row PDB table).

---

## 3. Out-of-the-Box Check (2025–2026 Covalent Protein–Peptide Pairs)

Web search across 2025–2026 literature found **zero new `<60 aa` spontaneous covalent protein-catcher/peptide-tag pairs** operating via native amino-acid autocatalysis (beyond `split-DIPS` and `dnIPB-1/2/3`, which we already track). All other 2025–2026 covalent peptide/protein papers rely on **non-natural electrophilic warheads or synthetic probes**:
1. **2-Ethynylbenzaldehyde (2-EBA) proximity-induced isoquinolinium capture (*ACS Chem. Biol.* 2026, Univ. of Washington):** Generalizes 2-EBA on *de novo* peptides (e.g., MCL1 binder) to covalently capture native Lys residues; requires chemical synthesis / unnatural 2-EBA installation (not genetically encoded Catcher).
2. **SuFEx / DBA-VS mRNA-display covalent macrocyclic peptides (2025, *Acta Pharm. Sin. B* & Stanford):** Proximity-triggered covalent binders using synthetic SuFEx warheads or 1,3-dibromoacetone-vinyl sulfone crosslinkers against Nectin-4 / TEV protease; again requires synthetic electrophiles.
3. **CLUSTER (`10.64898/2026.04.10.717487`, Apr 2026):** Chimeric SNAP-tag + intein-splicing system leaving a `~5 kDa` labeled peptide tag, but requires a synthetic BG-fluorophore SNAP substrate + intein excision rather than a direct Tag+Catcher pair.

**Takeaway:** Within fully genetically encoded, spontaneous, cofactor-free protein-tag labeling (`<= 20 aa` tag + compact Catcher), **de novo autocatalytic isopeptide (or Thr–Gln ester) design via `RFD4-Proteina` (`C_INTCRD`/`C_CRDGRP`/`C_RAS`/`C_SEC`/`C_HB`) + `SolubleMPNN` + `Isopeptor` geometry filtering** remains genuinely open and uncrowded.
