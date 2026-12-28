# Compute Environment Inventory (`work` & `cloud`) — `2026-12-11`

Read-only inventory for the weekend **Control Calibration Suite** (`peptide_tag`).

## 1. Hardware, Storage & Workspace Status
| Host | GPUs (Observed) | `/data` Mount & Free Space | `<DATA_ROOT>/peptide_tag/` | Notes |
|---|---|---|---|---|
| **`work`** (`user`) | GPU 0: `NVIDIA A100-SXM4-80GB` (`71,137 MiB` free / `81,920 MiB`, `0%` util) | `/dev/md124` (`17T` total, **`14T` free**) | Not created yet (`mkdir -p` needed before launch) | CUDA driver `12.80`; `/usr/local/cuda-12.1` |
| **`cloud`** (`sa7uyi6w.vm`, via `ssh work "ssh cloud"`) | GPU 0–3: `4× RTX 4090` (`24,564 MiB` each); **`0` & `1` idle** (`0%` util, `~24,077 MiB` free); **`2` & `3` busy** (`70%` / `91%` colleague jobs — do not touch) | `/dev/vdb1` (`1.3T` total, **`904G` free**) | Not created yet (`mkdir -p` needed before launch) | **Separate local `/data` disk** (does NOT NFS-mount `work:<DATA_ROOT>/`; stage files via `scp`/`rsync`) |

---

## 2. Installed Tools, Conda Environments & Weights

| Tool / Package | `work` Path & Env | `cloud` Path & Env | Status |
|---|---|---|---|
| **AlphaFold3 (`AF3`)** | Code: `/opt/soft/alphafold3/run_alphafold.py` (`anaconda3/af3`, `jax=0.4.34`)<br>Weights: `/opt/soft/alphafold3/models/af3.bin` (`1.1G`)<br>DBs: `/opt/soft/alphafold3/public_databases` (**`394G`**: `uniref90`, `uniprot_all`, `mgy_clusters`, `bfd`, `mmcif_files`, `pdb_seqres`, RNA DBs) | Code: `/data/tools/alphafold3/run_alphafold.py` (`miniforge3/af3`, `jax=0.4.34`)<br>Weights: `/data/weights/af3/af3.bin` (`1.1G`)<br>**DBs:** **None** on `cloud` | **Ready (split workflow):** run MSA/data pipeline on `work`, copy JSONs to `cloud:0/1` for `--norun_data_pipeline` GPU inference (or run full AF3 on `work` A100) |
| **Boltz-2 / BoltzGen** | `miniforge3/boltz2` (`boltz=2.2.1`, `torch=2.7.1+cu126`), code `<DATA_ROOT>/pd/tools/boltz2`, weights `<DATA_ROOT>/pd/weights/boltz2/` (`6.2G`: `boltz2_conf.ckpt`, `boltz2_aff.ckpt`, `ccd.pkl`, `mols`)<br>`miniforge3/boltzgen`, weights `<DATA_ROOT>/pd/weights/boltzgen/` | **Not installed** | **`work` ONLY** |
| **RFD4-Proteina** (allowed) | `miniforge3/rfd4` (`tmol=0.2.0`, `torch=2.14.1+cu126`), code `<DATA_ROOT>/pd/tools/rfd4_proteina`, HF cache `<DATA_ROOT>/hf_cache/hub/models--nvidia--RFD4-Proteina` | `miniforge3/rfd4` (`tmol=0.2.0`, `torch=2.14.1+cu126`), code `/data/tools/rfd4_proteina`, HF cache `/data/cache/hf/hub/models--nvidia--RFD4-Proteina` | **Ready on both** (`rfd3` also exists on `work` but is **permanently banned**) |
| **RFdiffusion / 2 / AA** | **Not installed** | **Not installed** | Missing on both |
| **ProteinMPNN / LigandMPNN / SolubleMPNN** | `miniforge3/mpnn` (`torch=2.7.1+cu126`, `Bio=1.88`)<br>Code: `<DATA_ROOT>/pd/tools/ProteinMPNN`, `<DATA_ROOT>/pd/tools/LigandMPNN`<br>Weights: `<DATA_ROOT>/pd/weights/mpnn/ligandmpnn_model_params/` (`118M`, includes `proteinmpnn_v_48_*`, `solublempnn_v_48_*`, `ligandmpnn_*`) | `miniforge3/mpnn` (`torch=2.7.1+cu126`, `Bio=1.88`)<br>Code: `/data/tools/ProteinMPNN`, `/data/tools/LigandMPNN`<br>Weights: `/data/weights/mpnn/ligandmpnn_model_params/` (`118M`, includes `solublempnn_*`, `proteinmpnn_*`, `ligandmpnn_*`) | **Ready on both** |
| **OpenMM & `pdbfixer`** | `miniforge3/mtgase_md` (`openmm=8.6.1`, `CUDA` ok, `freesasa`, `Bio=1.88`), `mtgase_prep` (`openmm=8.6.1` + `pdbfixer` + `freesasa`), `mtgase_cuda` (`openmm=8.4`); Amber (`amber14/19`) & CHARMM (`charmm36_2024`) XMLs present | `miniforge3/mtgase_md` (`openmm=8.6.1`, `pdbfixer`, `freesasa`, `Bio=1.88`), `miniforge3/openmm` (`openmm=8.6.1`, `CUDA` platform ok, `pdbfixer`, `Bio=1.88`, `amber14/19` & `charmm36_2024` XMLs) | **Ready on both** |
| **GROMACS** | `/opt/soft/gromacs/2024.2/bin/gmx` (`2024.2`, GPU CUDA `sm_80` / `nvcc 12.1`) | Only under `/data/qianxi/software/gromacs` (other user's dir) | **Ready on `work`** (use OpenMM on `cloud`) |
| **ESM / Chai-1 / ddG / AF2** | `anaconda3/esm2` (`esm=2.0.0`), `anaconda3/esm3` (`esm=3.2.1`, weights `/opt/data/models/esm3-sm-open-v1`), `chai1`, `stabddg`, `thermompnn`, `af2`, `afhall`, `complexa` | `chai1` (weights `/data/weights/chai1`, includes `esm2_t36_3B`), `afhall`, `af2` weights (`/data/weights/af2`) | Ready as listed |
| **BioPython / FreeSASA / tmol** | `Bio` in almost all envs (`1.81–1.88`); `freesasa` in `mtgase_md`/`mtgase_prep`/`mtgase_cuda`; `tmol=0.2.0` in `rfd4` | `Bio` in `mpnn`/`mtgase_md`/`openmm`/`chai1`/`afhall`; `freesasa` in `mtgase_md`; `tmol=0.2.0` in `rfd4` | **Ready on both** |
| **PyMOL** | `work`: `<DATA_ROOT>/miniforge3/envs/pymol/bin/pymol`; **`<WORKSTATION>`:** `<HOME>/.local/bin/pymol` (verified `pymol -cq` OK) | Not installed (`pymol_remote` shim in `rfd4` only) | **Ready on `work` & `<WORKSTATION>`** |
| **Missing Tools** | **Not installed:** `PROPKA`, `pdb2pqr`, `PyRosetta` (only C++ Rosetta `2021.16` CLI in `/opt/soft/rosetta`), `CamSol`, `NetSolP`, `RFdiffusion1/2/AA` | **Not installed:** `PROPKA`, `pdb2pqr`, `PyRosetta`, `CamSol`, `NetSolP`, `Boltz-2`, `BoltzGen`, `RFdiffusion1/2/AA` | Install into a dedicated env if pKa/solubility scoring needs `propka`/`pdb2pqr` |

## 3. Recommended Weekend Control Calibration Routing
1. **AF3 MSA + Boltz-2 + ESM3 + GROMACS:** Run on **`work`** (`A100-80GB`, `14T` free, full `394G` AF3 DBs, Boltz-2, ESM3).
2. **AF3 GPU Inference (`--norun_data_pipeline`) + OpenMM + Ligand/SolubleMPNN + RFD4:** Stage MSA JSONs from `work` -> `cloud` and run on idle **`cloud:0` & `cloud:1`** (`RTX 4090`, keep `cloud:2` & `cloud:3` untouched).
3. **Directory Setup Needed Before Launch:** `mkdir -p <DATA_ROOT>/peptide_tag` on `work` and `cloud` (neither exists yet; `work` and `cloud` do not share `/data`).
