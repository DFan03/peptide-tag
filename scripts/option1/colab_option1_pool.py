#!/usr/bin/env python3
"""Persistent Keep-Warm Colab GPU Pool Manager for `peptide_tag` Option 1 MD & 2D REUS PMF.

Strictly enforces the lab GPU Waterfall Policy:
  - Allowed tiers: `G4 -> A100 -> L4` (Colab L4 overflow enabled; NEVER `H100` or `T4`).
  - `auto_stop_on_idle = False` (`PI Time > CUs`: live VMs stay warm indefinitely).
  - Isolated session prefix `pt-md-` (never collides with `factorC-binder` `w15-slot*`).
  - One-time `/content/openmm_cuda_env` warmup from `gdrive:af3_colab_cache`
    (`openmm_cuda_env_sm120.tar.zst` on `G4`, `openmm_cuda_env.tar.zst` on `A100`)
    plus `pymbar` verification and `/content/.warm_pt_md_ready` stamp.
  - Supports `smoke`, `option1c` (`run_apo_bidir_md.py`), and `option1d`
    (`run_corridor_2d_reus_pmf.py` + `analyze_2d_pmf_mbar.py`) jobs, syncing results
    back to `<HOME>/protein-design/peptide_tag/results/`.
"""
from __future__ import annotations

import argparse
import base64
import json
import logging
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import tarfile
import time
import uuid
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Mapping, Sequence

PT_REPO_ROOT = Path(__file__).resolve().parents[2]
FC_SCRIPTS_DIR = PT_REPO_ROOT.parent / "factorC-binder" / "glyco_binders" / "scripts"
FC_HALL_DIR = PT_REPO_ROOT.parent / "factorC-binder" / "scripts" / "hallucination"
for _p in (str(FC_SCRIPTS_DIR), str(FC_HALL_DIR)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import colab_pool_manager as cpm  # noqa: E402
import run_wave11_optionC_colab as optc  # noqa: E402

LOGGER = logging.getLogger("colab_option1_pool")

ALLOWED_TIERS: tuple[str, ...] = ("G4", "A100", "L4")
BANNED_TIERS: frozenset[str] = frozenset({"H100", "T4"})

DEFAULT_QUEUE_DIR = PT_REPO_ROOT / "runs" / "colab_md_queue"
DEFAULT_RESULTS_1C_DIR = PT_REPO_ROOT / "results" / "option1_apo"
DEFAULT_RESULTS_1D_DIR = PT_REPO_ROOT / "results" / "option1_pmf"
DEFAULT_RESULTS_T2_DIR = PT_REPO_ROOT / "results" / "xval_2026-12-15" / "colab_tier2_runs"
DEFAULT_INPUTS_DIR = PT_REPO_ROOT / "runs" / "option1_apo_inputs"
DEFAULT_SLOT_PREFIX = "pt-md-"
DEFAULT_MAX_VMS = 2
DEFAULT_GDRIVE_REMOTE = "gdrive:af3_colab_cache"
DEFAULT_OPENMM_ENV_DIR = "/content/openmm_cuda_env"
DEFAULT_WARM_MARKER = "/content/.warm_pt_md_ready"
DEFAULT_REMOTE_JOBS_DIR = "/content/pt_jobs"
DEFAULT_REMOTE_WARM_DIR = "/content/pt_warm_md"
DEFAULT_RCLONE_CONF_LOCAL = Path.home() / ".config" / "rclone" / "rclone.conf"
DEFAULT_RCLONE_BIN_LOCAL = Path(shutil.which("rclone") or (Path.home() / ".local" / "bin" / "rclone"))
REMOTE_GD_TOKEN_PATH = "/tmp/.gd_cache_token.json"
DEFAULT_COLAB_BIN = Path(shutil.which("colab") or (Path.home() / ".local" / "bin" / "colab"))
DEFAULT_COLAB_CONFIG = DEFAULT_QUEUE_DIR / "colab_sessions.json"

OPT1_SCRIPTS_DIR = Path(__file__).resolve().parent


def utc_now_str(ts: float | None = None) -> str:
    dt = datetime.now(timezone.utc) if ts is None else datetime.fromtimestamp(ts, timezone.utc)
    return dt.strftime("%Y-%m-%dT%H:%M:%SZ")


def validate_tier_waterfall(tiers: Sequence[str] | str | None) -> list[str]:
    """Validate and normalize Colab GPU waterfall strictly to `G4 -> A100 -> L4` (NEVER H100/T4)."""
    if tiers is None:
        return list(ALLOWED_TIERS)
    raw = tiers.split(",") if isinstance(tiers, str) else list(tiers)
    out: list[str] = []
    for tok in raw:
        t = cpm.normalize_gpu_tier(str(tok))
        if not t:
            continue
        if t in BANNED_TIERS or t not in ALLOWED_TIERS:
            raise ValueError(
                f"GPU tier {t!r} violates policy (`G4 -> A100 -> L4` ONLY; H100/T4 are forbidden)."
            )
        if t not in out:
            out.append(t)
    if not out:
        return list(ALLOWED_TIERS)
    return out


def init_queue_dirs(queue_dir: Path) -> dict[str, Path]:
    dirs = {
        "root": queue_dir,
        "pending": queue_dir / "pending",
        "running": queue_dir / "running",
        "done": queue_dir / "done",
        "failed": queue_dir / "failed",
        "logs": queue_dir / "logs",
        "stage": queue_dir / "stage",
    }
    for p in dirs.values():
        p.mkdir(parents=True, exist_ok=True)
    return dirs


def _atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}.{uuid.uuid4().hex[:6]}")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


@dataclass
class SlotState:
    slot_name: str
    session_name: str | None = None
    state: str = "EMPTY"  # EMPTY | WARMING | IDLE | RUNNING
    gpu_tier: str | None = None
    vram_gb: float = 0.0
    gpu_name: str | None = None
    created_utc: str | None = None
    warm_pt_md: bool = False
    tools_uploaded: bool = False
    warm_remote_dir: str | None = None
    warm_log_offset: int = 0
    current_job_id: str | None = None
    current_job_type: str | None = None
    current_job_remote_dir: str | None = None
    current_job_log_offset: int = 0
    current_job_started_ts: float | None = None
    idle_since_ts: float | None = None
    alloc_failures: int = 0
    next_alloc_retry_ts: float = 0.0
    consec_health_errors: int = 0
    dead_pid_polls: int = 0
    warm_failures: int = 0
    next_warm_retry_ts: float = 0.0
    window_popped: bool = False
    warm_meta: dict[str, Any] = field(default_factory=dict)

    @property
    def effective_session_name(self) -> str:
        return self.session_name or self.slot_name


def build_smoke_job_spec(
    *,
    job_id: str = "pt_opt1_smoke",
    output_dir: Path | None = None,
    priority: str = "high",
) -> dict[str, Any]:
    return {
        "job_id": job_id,
        "job_type": "smoke",
        "priority": priority,
        "priority_score": 300 if priority == "high" else 200,
        "output_dir": str(output_dir or (DEFAULT_RESULTS_1C_DIR / "smoke")),
        "gpu_waterfall": list(ALLOWED_TIERS),
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": utc_now_str(),
        "history": [],
    }


def build_option1c_job_spec(
    *,
    job_id: str,
    run_tag: str,
    sys_key: str,
    input_struct: Path,
    holo_cif: Path,
    temp_k: float,
    duration_ns: float,
    output_dir: Path | None = None,
    dt_fs: float = 2.0,
    save_ps: float = 50.0,
    priority: str = "normal",
) -> dict[str, Any]:
    if not input_struct.exists():
        raise FileNotFoundError(f"Missing Option 1C input_struct: {input_struct}")
    if not holo_cif.exists():
        raise FileNotFoundError(f"Missing Option 1C holo_cif: {holo_cif}")
    return {
        "job_id": job_id,
        "job_type": "option1c",
        "priority": priority,
        "priority_score": 300 if priority == "high" else 200,
        "output_dir": str(output_dir or DEFAULT_RESULTS_1C_DIR),
        "gpu_waterfall": list(ALLOWED_TIERS),
        "run_tag": run_tag,
        "sys_key": sys_key,
        "input_struct": str(input_struct),
        "holo_cif": str(holo_cif),
        "temp_k": float(temp_k),
        "duration_ns": float(duration_ns),
        "dt_fs": float(dt_fs),
        "save_ps": float(save_ps),
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": utc_now_str(),
        "history": [],
    }


def build_option1d_job_spec(
    *,
    job_id: str,
    sys_key: str,
    open_struct: Path,
    holo_cif: Path,
    closed_struct: Path | None = None,
    output_dir: Path | None = None,
    ns_per_win: float = 10.0,
    smd_ns: float = 5.0,
    workers_per_gpu: int = 4,
    priority: str = "normal",
) -> dict[str, Any]:
    if not open_struct.exists():
        raise FileNotFoundError(f"Missing Option 1D open_struct: {open_struct}")
    if not holo_cif.exists():
        raise FileNotFoundError(f"Missing Option 1D holo_cif: {holo_cif}")
    if closed_struct is not None and not closed_struct.exists():
        raise FileNotFoundError(f"Missing Option 1D closed_struct: {closed_struct}")
    return {
        "job_id": job_id,
        "job_type": "option1d",
        "priority": priority,
        "priority_score": 300 if priority == "high" else 200,
        "output_dir": str(output_dir or (DEFAULT_RESULTS_1D_DIR / sys_key)),
        "gpu_waterfall": list(ALLOWED_TIERS),
        "sys_key": sys_key,
        "open_struct": str(open_struct),
        "holo_cif": str(holo_cif),
        "closed_struct": str(closed_struct) if closed_struct else None,
        "ns_per_win": float(ns_per_win),
        "smd_ns": float(smd_ns),
        "workers_per_gpu": int(workers_per_gpu),
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": utc_now_str(),
        "history": [],
    }


def build_tier2_md_job_spec(
    *,
    job_id: str,
    control_id: str,
    kind: str,
    replicate: int,
    input_cif: Path,
    temp_k: float = 300.0,
    duration_ns: float = 5.0,
    dt_fs: float | None = None,
    eq_dt_fs: float | None = None,
    box_shape: str | None = None,
    output_dir: Path | None = None,
    priority: str = "high",
) -> dict[str, Any]:
    if not input_cif.exists():
        raise FileNotFoundError(f"Missing Tier 2 input_cif: {input_cif}")
    spec: dict[str, Any] = {
        "job_id": job_id,
        "job_type": "tier2_md",
        "priority": priority,
        "priority_score": 350 if priority == "high" else 200,
        "output_dir": str(output_dir or DEFAULT_RESULTS_T2_DIR),
        "gpu_waterfall": list(ALLOWED_TIERS),
        "control_id": control_id,
        "kind": kind,
        "replicate": int(replicate),
        "input_cif": str(input_cif),
        "temp_k": float(temp_k),
        "duration_ns": float(duration_ns),
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": utc_now_str(),
        "history": [],
    }
    if dt_fs is not None:
        spec["dt_fs"] = float(dt_fs)
    if eq_dt_fs is not None:
        spec["eq_dt_fs"] = float(eq_dt_fs)
    if box_shape is not None:
        spec["box_shape"] = str(box_shape)
    return spec


def build_stage2_3_md_job_spec(
    *,
    job_id: str,
    sys_name: str,
    input_cif: Path,
    spec_override: Mapping[str, Any],
    replicate: int = 1,
    temp_k: float = 300.0,
    duration_ns: float = 2.0,
    dt_fs: float = 1.0,
    eq_dt_fs: float = 1.0,
    hmr_amu: float | None = None,
    box_shape: str = "dodecahedron",
    eq_preset: str = "standard",
    direct_step: bool = True,
    ho_sigma_nm: float = 0.1400,
    output_dir: Path | None = None,
    work_sync_dir: str | None = None,
    work_sync_host: str = "work",
    claim_ssh_host: str | None = None,
    claim_dir: str | None = None,
    claim_run_tag: str | None = None,
    priority: str = "high",
) -> dict[str, Any]:
    """Build a Stage-2 / Stage-3 MD job spec using patched `run_cloud_md_r2.run_system`."""
    if not input_cif.exists():
        raise FileNotFoundError(f"Missing Stage-2/3 input_cif: {input_cif}")
    spec: dict[str, Any] = {
        "job_id": job_id,
        "job_type": "stage2_3_md",
        "priority": priority,
        "priority_score": 400 if priority == "high" else 200,
        "output_dir": str(output_dir or (DEFAULT_QUEUE_DIR / "stage" / f"{job_id}_out")),
        "gpu_waterfall": list(ALLOWED_TIERS),
        "sys_name": str(sys_name),
        "input_cif": str(input_cif),
        "spec_override": dict(spec_override),
        "replicate": int(replicate),
        "temp_k": float(temp_k),
        "duration_ns": float(duration_ns),
        "dt_fs": float(dt_fs),
        "eq_dt_fs": float(eq_dt_fs),
        "hmr_amu": hmr_amu,
        "box_shape": str(box_shape),
        "eq_preset": str(eq_preset),
        "direct_step": bool(direct_step),
        "ho_sigma_nm": float(ho_sigma_nm),
        "attempts": 0,
        "max_retries": 3,
        "infra_attempts": 0,
        "max_infra_attempts": 10,
        "status": "pending",
        "created_utc": utc_now_str(),
        "history": [],
    }
    if work_sync_dir:
        spec["work_sync_dir"] = str(work_sync_dir)
        spec["work_sync_host"] = str(work_sync_host)
    if claim_ssh_host and claim_dir and claim_run_tag:
        spec["claim_ssh_host"] = str(claim_ssh_host)
        spec["claim_dir"] = str(claim_dir)
        spec["claim_run_tag"] = str(claim_run_tag)
    return spec


def enqueue_job(queue_dir: Path, spec: Mapping[str, Any], *, overwrite: bool = False) -> Path:
    dirs = init_queue_dirs(queue_dir)
    jid = str(spec["job_id"])
    pend = dirs["pending"] / f"{jid}.json"
    run = dirs["running"] / f"{jid}.json"
    if not overwrite and (pend.exists() or run.exists()):
        raise FileExistsError(f"Job {jid!r} already exists in pending/ or running/")
    _atomic_write_json(pend, spec)
    return pend


def build_remote_pt_warmup_body(*, gdrive_cache_remote: str | None) -> str:
    """Build detached shell script warming `/content/openmm_cuda_env` via Google Drive REST API (zero rclone) + OpenMM CUDA smoke."""
    folder_name = str(gdrive_cache_remote or DEFAULT_GDRIVE_REMOTE).split(":", 1)[-1].strip("/") or "af3_colab_cache"
    py_code = f"""
import json, os, pathlib, shutil, subprocess, sys, time
from datetime import datetime, timezone
import requests

env_dir = pathlib.Path({DEFAULT_OPENMM_ENV_DIR!r})
env_py = env_dir / 'bin' / 'python'
marker = pathlib.Path({DEFAULT_WARM_MARKER!r})
tok_path = pathlib.Path({REMOTE_GD_TOKEN_PATH!r})

if not env_py.exists():
    if not shutil.which('zstd'):
        subprocess.run(['bash', '-lc', 'rm -f /etc/apt/sources.list.d/*r2u* && sed -i "/r2u[.]stat[.]illinois[.]edu/d" /etc/apt/sources.list /etc/apt/sources.list.d/*.list 2>/dev/null; apt-get update -qq && apt-get install -y -qq zstd >/dev/null 2>&1'], check=False)

    cc_out = subprocess.check_output(['nvidia-smi', '--query-gpu=compute_cap', '--format=csv,noheader'], text=True).strip().splitlines()[0].strip()
    archive_name = 'openmm_cuda_env_sm120.tar.zst' if cc_out.startswith('12.') else 'openmm_cuda_env.tar.zst'

    tok_data = json.loads(tok_path.read_text(encoding='utf-8'))
    headers = {{'Authorization': 'Bearer ' + str(tok_data['access_token'])}}

    fld_resp = requests.get(
        'https://www.googleapis.com/drive/v3/files',
        headers=headers,
        params={{'q': "name='{folder_name}' and mimeType='application/vnd.google-apps.folder' and trashed=false", 'fields': 'files(id,name)'}},
        timeout=30,
    )
    fld_resp.raise_for_status()
    fld_id = fld_resp.json()['files'][0]['id']

    f_resp = requests.get(
        'https://www.googleapis.com/drive/v3/files',
        headers=headers,
        params={{'q': f"'{{fld_id}}' in parents and name='{{archive_name}}' and trashed=false", 'fields': 'files(id,name,size)'}},
        timeout=30,
    )
    f_resp.raise_for_status()
    finfo = f_resp.json()['files'][0]
    print(f"[pt-warm] Streaming {{archive_name}} ({{finfo.get('size')}} B) via Drive REST API...", flush=True)

    dl = requests.get(f"https://www.googleapis.com/drive/v3/files/{{finfo['id']}}?alt=media", headers=headers, stream=True, timeout=120)
    dl.raise_for_status()
    tar_proc = subprocess.Popen(['tar', '--zstd', '-xf', '-', '-C', '/'], stdin=subprocess.PIPE)
    for chunk in dl.iter_content(chunk_size=4 * 1024 * 1024):
        if chunk:
            tar_proc.stdin.write(chunk)
    tar_proc.stdin.close()
    rc_tar = tar_proc.wait()
    tok_path.unlink(missing_ok=True)
    if rc_tar != 0 or not env_py.exists():
        raise RuntimeError(f'tar --zstd extract failed rc={{rc_tar}}')
    print('[pt-warm] Extracted', env_dir, flush=True)
else:
    tok_path.unlink(missing_ok=True)

# Ensure pymbar and freesasa are available in openmm_cuda_env
chk_mbar = subprocess.run([str(env_py), '-c', 'import pymbar; print(pymbar.__version__)'], text=True, capture_output=True)
if chk_mbar.returncode != 0:
    print('[pt-warm] Installing pymbar into openmm_cuda_env...', flush=True)
    subprocess.check_call([str(env_py), '-m', 'pip', 'install', '--quiet', 'pymbar'])
    chk_mbar = subprocess.run([str(env_py), '-c', 'import pymbar; print(pymbar.__version__)'], text=True, capture_output=True)
pymbar_ver = chk_mbar.stdout.strip()
chk_fs = subprocess.run([str(env_py), '-c', 'import freesasa; print(freesasa.__version__)'], text=True, capture_output=True)
if chk_fs.returncode != 0:
    print('[pt-warm] Installing freesasa into openmm_cuda_env...', flush=True)
    subprocess.check_call([str(env_py), '-m', 'pip', 'install', '--quiet', 'freesasa'])

# Verify OpenMM CUDA + ff19SB + OPC + CustomCVForce + pymbar
verify_code = '''
import io, json, time
import numpy as np
import openmm
import openmm.app as app
import openmm.unit as unit
from pdbfixer import PDBFixer
import pymbar

plat = openmm.Platform.getPlatformByName("CUDA")
ff = app.ForceField("amber19/protein.ff19SB.xml", "amber19/opc.xml")

# Tiny 2-residue ALA-ALA smoke box; PDBFixer adds terminal OXT, then addHydrogens -> addExtraParticles -> addSolvent
pdb_txt = chr(10).join([
    "ATOM      1  N   ALA A   1       0.000   0.000   0.000  1.00  0.00           N",
    "ATOM      2  CA  ALA A   1       1.458   0.000   0.000  1.00  0.00           C",
    "ATOM      3  C   ALA A   1       2.009   1.420   0.000  1.00  0.00           C",
    "ATOM      4  O   ALA A   1       1.251   2.390   0.000  1.00  0.00           O",
    "ATOM      5  CB  ALA A   1       1.986  -0.760  -1.220  1.00  0.00           C",
    "ATOM      6  N   ALA A   2       3.320   1.530   0.000  1.00  0.00           N",
    "ATOM      7  CA  ALA A   2       3.960   2.840   0.000  1.00  0.00           C",
    "ATOM      8  C   ALA A   2       5.470   2.750   0.000  1.00  0.00           C",
    "ATOM      9  O   ALA A   2       6.060   1.670   0.000  1.00  0.00           O",
    "ATOM     10  CB  ALA A   2       3.500   3.630   1.220  1.00  0.00           C",
    "END",
    "",
])
fixer = PDBFixer(pdbfile=io.StringIO(pdb_txt))
fixer.findMissingResidues()
fixer.missingResidues = {{}}
fixer.findMissingAtoms()
fixer.addMissingAtoms()
mod = app.Modeller(fixer.topology, fixer.positions)
mod.addHydrogens(ff, pH=7.4)
mod.addExtraParticles(ff)
mod.addSolvent(
    ff,
    model="tip4pew",
    padding=0.9 * unit.nanometer,
    ionicStrength=0.15 * unit.molar,
    positiveIon="Na+",
    negativeIon="Cl-",
)
sys_omm = ff.createSystem(mod.topology, nonbondedMethod=app.PME, nonbondedCutoff=0.9 * unit.nanometer, constraints=app.HBonds)
cv = openmm.CustomCVForce("0.5 * 100.0 * (d - 0.15)^2")
bf = openmm.CustomBondForce("r")
bf.addBond(0, 1)
cv.addCollectiveVariable("d", bf)
sys_omm.addForce(cv)
integ = openmm.LangevinMiddleIntegrator(310*unit.kelvin, 1.0/unit.picosecond, 2.0*unit.femtosecond)
sim = app.Simulation(mod.topology, sys_omm, integ, plat, {{"Precision": "mixed"}})
sim.context.setPositions(mod.positions)
sim.minimizeEnergy(maxIterations=50)
t0 = time.time()
sim.step(500)
dt_s = time.time() - t0
mbar = pymbar.MBAR(np.zeros((2, 20)), np.array([10, 10]))
print("PT_WARM_SMOKE_OK", json.dumps({{
    "openmm_version": openmm.__version__,
    "pymbar_version": pymbar.__version__,
    "n_atoms_smoke": mod.topology.getNumAtoms(),
    "smoke_500_steps_s": round(dt_s, 3),
    "mbar_f_k": [round(float(x), 4) for x in mbar.f_k],
}}))
'''
out = subprocess.check_output([str(env_py), '-c', verify_code], text=True)
print(out, flush=True)
smoke_line = [ln for ln in out.splitlines() if ln.startswith('PT_WARM_SMOKE_OK ')][-1]
smoke_meta = json.loads(smoke_line.split(' ', 1)[1])
gpu_name = subprocess.check_output(['nvidia-smi', '--query-gpu=name', '--format=csv,noheader'], text=True).strip().splitlines()[0]
meta = {{
    'warmed_utc': datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),
    'gpu_name': gpu_name,
    'env_py': str(env_py),
    **smoke_meta,
}}
tmp_m = marker.with_name('.warm_pt_md_ready.tmp')
tmp_m.write_text(json.dumps(meta, indent=2) + '\\n', encoding='utf-8')
os.replace(tmp_m, marker)
print('WARM_PT_MD_READY_OK', json.dumps(meta), flush=True)
""".strip()
    b64 = base64.b64encode(py_code.encode("utf-8")).decode("ascii")
    return "python3 -u -c \"import base64; exec(base64.b64decode(" + repr(b64) + ").decode('utf-8'))\""


def prepare_job_bundle(job: Mapping[str, Any], stage_dir: Path) -> Path:
    jid = str(job["job_id"])
    jtype = str(job["job_type"])
    jstage = stage_dir / jid
    jstage.mkdir(parents=True, exist_ok=True)
    bundle = jstage / f"{jid}_bundle.tar.gz"
    with tarfile.open(bundle, "w:gz") as tf:
        if jtype == "smoke":
            cfg_p = jstage / "job.json"
            cfg_p.write_text(json.dumps(dict(job), indent=2) + "\n", encoding="utf-8")
            tf.add(cfg_p, arcname="job.json")
        elif jtype == "option1c":
            for nm in ("cv_common.py", "run_apo_bidir_md.py"):
                tf.add(OPT1_SCRIPTS_DIR / nm, arcname=nm)
            in_s = Path(job["input_struct"])
            holo = Path(job["holo_cif"])
            tf.add(in_s, arcname=f"inputs/{in_s.name}")
            tf.add(holo, arcname=f"inputs/{holo.name}")
        elif jtype == "option1d":
            for nm in ("cv_common.py", "run_corridor_2d_reus_pmf.py", "analyze_2d_pmf_mbar.py"):
                tf.add(OPT1_SCRIPTS_DIR / nm, arcname=nm)
            op_s = Path(job["open_struct"])
            holo = Path(job["holo_cif"])
            tf.add(op_s, arcname=f"inputs/{op_s.name}")
            tf.add(holo, arcname=f"inputs/{holo.name}")
            if job.get("closed_struct"):
                cl_s = Path(job["closed_struct"])
                tf.add(cl_s, arcname=f"inputs/{cl_s.name}")
        elif jtype == "tier2_md":
            r2_dir = PT_REPO_ROOT / "scripts" / "r2_calibration"
            xval_dir = PT_REPO_ROOT / "scripts" / "xval_optionA"
            c3_dir = PT_REPO_ROOT / "scripts" / "controls_v3"
            for nm in ("run_cloud_md_r2.py", "build_ti_openmm.py", "ti_asn_params.json", "ti_asp_params.json", "ti_dft_esp_params.json"):
                if (r2_dir / nm).exists():
                    tf.add(r2_dir / nm, arcname=nm)
            tf.add(PT_REPO_ROOT / "scripts" / "v3_gates.py", arcname="scripts/v3_gates.py")
            for _gy in ("gates_v3_1_1_locked.yaml", "gates_v3_1_locked.yaml", "gates_v3_0_locked.yaml"):
                if (PT_REPO_ROOT / "config" / _gy).is_file():
                    tf.add(PT_REPO_ROOT / "config" / _gy, arcname=f"config/{_gy}")
            tf.add(xval_dir / "run_tier2_md.py", arcname="run_tier2_md.py")
            tf.add(c3_dir / "controls_v3_unified.json", arcname="controls_v3_unified.json")
            in_cif = Path(job["input_cif"])
            tf.add(in_cif, arcname=f"inputs/{in_cif.name}")
        elif jtype == "stage2_3_md":
            r2_dir = PT_REPO_ROOT / "scripts" / "r2_calibration"
            r1_dir = PT_REPO_ROOT / "scripts" / "r1_final_sprints"
            for nm in ("run_cloud_md_r2.py", "build_ti_openmm.py", "ti_asn_params.json", "ti_asp_params.json", "ti_dft_esp_params.json"):
                if (r2_dir / nm).exists():
                    tf.add(r2_dir / nm, arcname=nm)
            tf.add(PT_REPO_ROOT / "scripts" / "v3_gates.py", arcname="scripts/v3_gates.py")
            for _gy in ("gates_v3_1_1_locked.yaml", "gates_v3_1_locked.yaml", "gates_v3_0_locked.yaml"):
                if (PT_REPO_ROOT / "config" / _gy).is_file():
                    tf.add(PT_REPO_ROOT / "config" / _gy, arcname=f"config/{_gy}")
            tf.add(r1_dir / "run_colab_stage_md.py", arcname="run_colab_stage_md.py")
            cfg_p = jstage / "stage_job.json"
            cfg_p.write_text(json.dumps(dict(job), indent=2) + "\n", encoding="utf-8")
            tf.add(cfg_p, arcname="stage_job.json")
            in_cif = Path(job["input_cif"])
            tf.add(in_cif, arcname=f"inputs/{in_cif.name}")
        else:
            raise ValueError(f"Unsupported job_type: {jtype}")
    return bundle


def build_remote_job_body(job: Mapping[str, Any]) -> str:
    jid = str(job["job_id"])
    jtype = str(job["job_type"])
    jroot = f"{DEFAULT_REMOTE_JOBS_DIR}/{jid}"
    wdir = f"{jroot}/work"
    odir = f"{jroot}/out"
    bundle_remote = f"{jroot}/job_bundle.tar.gz"
    res_remote = f"{jroot}/results.tar.gz"
    manifest_remote = f"{jroot}/results_manifest.json"
    env_py = f"{DEFAULT_OPENMM_ENV_DIR}/bin/python"
    pkg_cmd = cpm._build_remote_results_packager_cmd(
        job_id=jid,
        res_remote=res_remote,
        manifest_remote=manifest_remote,
        chunk_bytes=cpm.DEFAULT_DOWNLOAD_CHUNK_BYTES,
    )
    clean_stale = f"rm -rf {wdir} {odir} {res_remote} {manifest_remote} {res_remote}.part_*"

    if jtype == "smoke":
        worker_cmd = (
            f"{env_py} -c \"import json, pathlib; "
            f"m = json.loads(pathlib.Path({DEFAULT_WARM_MARKER!r}).read_text()); "
            f"m['smoke_job_id'] = {jid!r}; "
            f"pathlib.Path({odir!r}, 'smoke_summary.json').write_text(json.dumps(m, indent=2) + '\\n'); "
            f"print('SMOKE_JOB_OK', json.dumps(m))\""
        )
    elif jtype == "option1c":
        in_name = Path(job["input_struct"]).name
        holo_name = Path(job["holo_cif"]).name
        worker_cmd = (
            f"{env_py} -u {wdir}/run_apo_bidir_md.py "
            f"--run-tag {shlex.quote(str(job['run_tag']))} "
            f"--sys-key {shlex.quote(str(job['sys_key']))} "
            f"--input-struct {wdir}/inputs/{shlex.quote(in_name)} "
            f"--holo-cif {wdir}/inputs/{shlex.quote(holo_name)} "
            f"--outdir {odir} "
            f"--temp-k {float(job['temp_k'])} "
            f"--duration-ns {float(job['duration_ns'])} "
            f"--dt-fs {float(job.get('dt_fs', 2.0))} "
            f"--save-ps {float(job.get('save_ps', 50.0))} "
            f"--platform CUDA --gpu-index 0"
        )
    elif jtype == "option1d":
        op_name = Path(job["open_struct"]).name
        holo_name = Path(job["holo_cif"]).name
        closed_flag = (
            f"--closed-struct {wdir}/inputs/{shlex.quote(Path(job['closed_struct']).name)}"
            if job.get("closed_struct")
            else ""
        )
        worker_cmd = (
            f"{env_py} -u {wdir}/run_corridor_2d_reus_pmf.py "
            f"--sys-key {shlex.quote(str(job['sys_key']))} "
            f"--workdir {odir} "
            f"{closed_flag} "
            f"--open-struct {wdir}/inputs/{shlex.quote(op_name)} "
            f"--holo-cif {wdir}/inputs/{shlex.quote(holo_name)} "
            f"--k-d 800.0 --k-n 3.0 --temp-k 310.0 --dt-fs 4.0 "
            f"--smd-ns {float(job.get('smd_ns', 5.0))} "
            f"--ns-per-win {float(job.get('ns_per_win', 10.0))} "
            f"--swap-ps 2.0 --sample-ps 1.0 "
            f"--platform CUDA --gpus 0 --workers-per-gpu {int(job.get('workers_per_gpu', 4))}\n"
            f"{env_py} -u {wdir}/analyze_2d_pmf_mbar.py --workdir {odir} --equil-ns 2.0 --n-boot 200"
        )
    elif jtype == "tier2_md":
        cif_name = Path(job["input_cif"]).name
        dt_flag = f" --dt-fs {float(job['dt_fs'])}" if job.get("dt_fs") is not None else ""
        eq_dt_flag = f" --eq-dt-fs {float(job['eq_dt_fs'])}" if job.get("eq_dt_fs") is not None else ""
        box_flag = f" --box-shape {shlex.quote(str(job['box_shape']))}" if job.get("box_shape") else ""
        worker_cmd = (
            f"PYTHONPATH={wdir}/scripts:${{PYTHONPATH:-}} {env_py} -u {wdir}/run_tier2_md.py "
            f"--controls-json {wdir}/controls_v3_unified.json "
            f"--params-dir {wdir} "
            f"--control-id {shlex.quote(str(job['control_id']))} "
            f"--kind {shlex.quote(str(job['kind']))} "
            f"--replicate {int(job['replicate'])} "
            f"--temp-k {float(job.get('temp_k', 300.0))} "
            f"--duration-ns {float(job.get('duration_ns', 5.0))}{dt_flag}{eq_dt_flag}{box_flag} "
            f"--input-cif {wdir}/inputs/{shlex.quote(cif_name)} "
            f"--outdir {odir} "
            f"--pdb-cache {wdir}/pdb_cache "
            f"--platform CUDA --gpu-index 0"
        )
    elif jtype == "stage2_3_md":
        worker_cmd = (
            f"PYTHONPATH={wdir}/scripts:${{PYTHONPATH:-}} {env_py} -u {wdir}/run_colab_stage_md.py "
            f"--job-json {wdir}/stage_job.json "
            f"--inputs-dir {wdir}/inputs "
            f"--params-dir {wdir} "
            f"--pdb-cache {wdir}/pdb_cache "
            f"--outdir {odir} "
            f"--gpu-index 0"
        )
    else:
        raise ValueError(f"Unsupported job_type: {jtype}")

    return (
        f"{clean_stale} && mkdir -p {wdir} {odir} && tar -xzf {bundle_remote} -C {wdir}\n"
        f"{worker_cmd}\n"
        f"GZIP=-1 tar --exclude='*.chk' -czf {res_remote} -C {odir} .\n"
        f"{pkg_cmd}"
    )


class Option1ColabPool:
    """Keep-warm Colab pool (`G4 -> A100` ONLY, `auto_stop_on_idle=False`) for `peptide_tag` Option 1."""

    def __init__(
        self,
        *,
        queue_dir: Path = DEFAULT_QUEUE_DIR,
        slot_prefix: str = DEFAULT_SLOT_PREFIX,
        max_vms: int = DEFAULT_MAX_VMS,
        tiers: Sequence[str] | str | None = None,
        proactive_alloc: bool = True,
        poll_interval_s: float = 20.0,
        gdrive_remote: str = DEFAULT_GDRIVE_REMOTE,
        colab_bin: Path = DEFAULT_COLAB_BIN,
        colab_config: Path | None = None,
        rclone_bin: Path = DEFAULT_RCLONE_BIN_LOCAL,
        rclone_conf: Path = DEFAULT_RCLONE_CONF_LOCAL,
        runner: Callable[..., Any] | None = None,
        popen_fn: Callable[..., Any] | None = None,
        sleep_fn: Callable[[float], None] | None = None,
        clock_fn: Callable[[], float] | None = None,
        async_alloc: bool = False,
        reconcile_t2: bool = False,
        pop_windows: bool = False,
    ) -> None:
        self.queue_dir = Path(queue_dir)
        self.dirs = init_queue_dirs(self.queue_dir)
        self.status_json = self.queue_dir / "pool_status.json"
        self.state_json = self.queue_dir / "pool_state.json"
        self.slot_prefix = str(slot_prefix)
        if not self.slot_prefix.startswith("pt-"):
            raise ValueError(f"slot_prefix {self.slot_prefix!r} must start with 'pt-' to isolate from other projects.")
        self.max_vms = max(1, int(max_vms))
        self.tiers = validate_tier_waterfall(tiers)
        self.proactive_alloc = bool(proactive_alloc)
        self.auto_stop_on_idle = False  # HARD RULE: PI Time > CUs
        self.poll_interval_s = max(5.0, float(poll_interval_s))
        self.gdrive_remote = str(gdrive_remote)
        self.colab_bin = Path(colab_bin)
        self.colab_config = Path(colab_config) if colab_config is not None else (self.queue_dir / "colab_sessions.json")
        self.rclone_bin = Path(rclone_bin)
        self.rclone_conf = Path(rclone_conf)
        self.runner = runner if runner is not None else subprocess.run
        self.popen_fn = popen_fn if popen_fn is not None else (subprocess.Popen if runner is None else None)
        self.sleep_fn = sleep_fn if sleep_fn is not None else time.sleep
        self.clock_fn = clock_fn if clock_fn is not None else time.time
        self._keepalive_procs: dict[str, tuple[Any, float]] = {}

        self.slots: dict[str, SlotState] = {
            f"{self.slot_prefix}{i}": SlotState(slot_name=f"{self.slot_prefix}{i}")
            for i in range(1, self.max_vms + 1)
        }
        self.at_account_cap = False
        self.account_cap_reprobe_at = 0.0
        self.last_alloc_error: str | None = None
        self.last_usage: dict[str, Any] = {}
        self.async_alloc = bool(async_alloc)
        self.reconcile_t2 = bool(reconcile_t2)
        self.pop_windows = bool(pop_windows)
        self._last_reconcile_ts = 0.0
        self._alloc_executor = ThreadPoolExecutor(max_workers=self.max_vms, thread_name_prefix="pt_alloc") if self.async_alloc else None
        self._alloc_futures: dict[str, Future[dict[str, Any]]] = {}
        self._in_flight_g4_slot: str | None = None
        self.owned_sessions: set[str] = set()
        self._load_state()

    def _load_state(self) -> None:
        if not self.state_json.exists():
            return
        try:
            raw = json.loads(self.state_json.read_text(encoding="utf-8"))
        except Exception:
            return
        self.owned_sessions = {str(x) for x in (raw.get("owned_sessions") or []) if str(x)}
        for sname, sdata in (raw.get("slots") or {}).items():
            if sname in self.slots and isinstance(sdata, dict):
                st = self.slots[sname]
                for k in (
                    "session_name", "state", "gpu_tier", "vram_gb", "gpu_name",
                    "created_utc", "warm_pt_md", "tools_uploaded",
                    "warm_remote_dir", "warm_log_offset", "current_job_id",
                    "current_job_type", "current_job_remote_dir",
                    "current_job_log_offset", "current_job_started_ts",
                    "idle_since_ts", "window_popped", "warm_meta",
                ):
                    if k in sdata:
                        setattr(st, k, sdata[k])
                if st.session_name and st.state != "EMPTY":
                    self.owned_sessions.add(str(st.session_name))

    def _save_state(self) -> None:
        payload = {
            "updated_utc": utc_now_str(self.clock_fn()),
            "owned_sessions": sorted(self.owned_sessions),
            "slots": {k: asdict(v) for k, v in self.slots.items()},
        }
        _atomic_write_json(self.state_json, payload)

    def _run_cmd(self, cmd: Sequence[str], *, timeout_s: float = 60.0, env: Mapping[str, str] | None = None) -> Any:
        return self.runner(
            list(cmd),
            text=True,
            capture_output=True,
            timeout=timeout_s,
            env=dict(env) if env is not None else None,
        )

    def _exec_py(self, session_name: str, py_code: str, *, timeout_s: float = 45.0) -> Any:
        cmd = optc.build_colab_exec_cmd(self.colab_bin, self.colab_config, session_name, timeout_s=timeout_s)
        return optc.run_colab_cmd_with_retry(
            cmd,
            input_text=py_code,
            max_retries=2,
            timeout_s=timeout_s + 15.0,
            runner=self.runner,
            sleep_fn=self.sleep_fn,
        )

    def _query_sessions(self) -> dict[str, dict[str, Any]] | None:
        try:
            proc = self._run_cmd(cpm.build_colab_sessions_cmd(self.colab_bin, self.colab_config), timeout_s=45.0)
        except Exception as exc:
            LOGGER.warning("Transient colab sessions error: %s", exc)
            return None
        if getattr(proc, "returncode", 1) != 0:
            return None
        return cpm.parse_colab_sessions_output(getattr(proc, "stdout", "") or "")

    def _query_usage(self) -> dict[str, Any]:
        prev_cnt = self.last_usage.get("active_assignments")
        try:
            proc = self._run_cmd(cpm.build_colab_usage_cmd(self.colab_bin, self.colab_config), timeout_s=30.0)
            if getattr(proc, "returncode", 1) == 0:
                new_usage = cpm.parse_colab_usage_output(getattr(proc, "stdout", "") or "")
                new_cnt = new_usage.get("active_assignments")
                if (
                    isinstance(prev_cnt, int) and not isinstance(prev_cnt, bool)
                    and isinstance(new_cnt, int) and not isinstance(new_cnt, bool)
                    and new_cnt < prev_cnt
                ):
                    if self.at_account_cap or self.account_cap_reprobe_at > 0.0:
                        LOGGER.info(
                            "Active assignments dropped (%d -> %d); clearing account_cap backoff",
                            prev_cnt, new_cnt,
                        )
                    self.at_account_cap = False
                    self.account_cap_reprobe_at = 0.0
                    for slot in self.slots.values():
                        if slot.state == "EMPTY":
                            slot.next_alloc_retry_ts = 0.0
                self.last_usage = new_usage
                return self.last_usage
        except Exception as exc:
            LOGGER.warning("Transient colab usage error: %s", exc)
        return self.last_usage

    def _probe_remote(self, slot: SlotState) -> dict[str, Any] | None:
        py = (
            "import json, pathlib, subprocess\n"
            "hw, vram_gb = 'UNKNOWN', 0.0\n"
            "try:\n"
            "    out = subprocess.check_output(['nvidia-smi', '--query-gpu=name,memory.total', '--format=csv,noheader,nounits'], text=True, timeout=10)\n"
            "    p = [x.strip() for x in out.strip().splitlines()[0].split(',')]\n"
            "    hw = p[0]; vram_gb = round(float(p[1]) / 1024.0, 2)\n"
            "except Exception: pass\n"
            f"m = pathlib.Path({DEFAULT_WARM_MARKER!r})\n"
            f"w = int(m.exists() and pathlib.Path({DEFAULT_OPENMM_ENV_DIR!r}, 'bin', 'python').exists())\n"
            "meta = json.loads(m.read_text()) if w else {}\n"
            "print('__PT_PROBE__=' + json.dumps({'gpu_name': hw, 'vram_gb': vram_gb, 'warm_pt_md': bool(w), 'warm_meta': meta}))\n"
        )
        try:
            proc = self._exec_py(slot.effective_session_name, py, timeout_s=30.0)
        except Exception:
            return None
        for ln in (getattr(proc, "stdout", "") or "").splitlines():
            if ln.startswith("__PT_PROBE__="):
                try:
                    return json.loads(ln.split("=", 1)[1])
                except Exception:
                    return None
        return None

    def _ensure_tools_and_rclone(self, slot: SlotState) -> None:
        sess = slot.effective_session_name
        chunks_py: list[str] = ["import base64, io, os, pathlib, tarfile"]
        if not slot.tools_uploaded:
            tools_tar = cpm.build_pool_tools_bundle(self.dirs["stage"])
            tar_b64 = base64.b64encode(tools_tar.read_bytes()).decode("ascii")
            chunks_py.extend([
                f"d = pathlib.Path({cpm.REMOTE_POOL_TOOLS_DIR!r})",
                "d.mkdir(parents=True, exist_ok=True)",
                f"raw = base64.b64decode({tar_b64!r})",
                "with tarfile.open(fileobj=io.BytesIO(raw), mode='r:gz') as tf:",
                "    tf.extractall(d)",
                "print('PT_TOOLS_READY')",
            ])
        if self.rclone_conf.exists():
            import configparser
            remote_sec = self.gdrive_remote.split(":", 1)[0] or "gdrive"
            if self.rclone_bin.exists():
                try:
                    self._run_cmd(
                        [str(self.rclone_bin), "about", f"{remote_sec}:", "--config", str(self.rclone_conf)],
                        timeout_s=20.0,
                    )
                except Exception:
                    pass
            access_tok = ""
            try:
                cp = configparser.ConfigParser()
                cp.read(self.rclone_conf, encoding="utf-8")
                if remote_sec in cp and "token" in cp[remote_sec]:
                    access_tok = str(json.loads(cp[remote_sec]["token"]).get("access_token") or "")
            except Exception:
                access_tok = ""
            tok_b64 = base64.b64encode(json.dumps({"access_token": access_tok}).encode("utf-8")).decode("ascii")
            chunks_py.extend([
                f"tp = pathlib.Path({REMOTE_GD_TOKEN_PATH!r})",
                f"tp.write_bytes(base64.b64decode({tok_b64!r}))",
                "os.chmod(tp, 0o600)",
                "print('PT_GD_TOKEN_READY')",
            ])
        if len(chunks_py) > 1:
            self._exec_py(sess, "\n".join(chunks_py) + "\n", timeout_s=45.0)
            slot.tools_uploaded = True

    def _poll_detached(self, slot: SlotState, remote_dir: str, offset: int, log_path: Path) -> tuple[str, int | None, int]:
        sess = slot.effective_session_name
        py = (
            "import json, os, pathlib\n"
            f"w = pathlib.Path({remote_dir!r})\n"
            f"off = {int(offset)}\n"
            "rc_p = w / '.exit_code'\n"
            "pid_p = w / 'worker.pid'\n"
            "log_p = w / 'worker.log'\n"
            "rc = int(rc_p.read_text().strip()) if rc_p.exists() and rc_p.read_text().strip() else None\n"
            "pid = int(pid_p.read_text().strip()) if pid_p.exists() and pid_p.read_text().strip() else None\n"
            "alive = False\n"
            "if pid is not None:\n"
            "    try:\n"
            "        os.kill(pid, 0); alive = True\n"
            "    except OSError: alive = False\n"
            "chunk = ''\n"
            "new_off = off\n"
            "if log_p.exists():\n"
            "    sz = log_p.stat().st_size\n"
            "    if sz > off:\n"
            "        with log_p.open('rb') as fh:\n"
            "            fh.seek(off)\n"
            "            chunk = fh.read(65536).decode('utf-8', errors='replace')\n"
            "            new_off = off + len(chunk.encode('utf-8', errors='replace'))\n"
            "print('__POLL__=' + json.dumps({'rc': rc, 'alive': alive, 'new_off': new_off, 'chunk': chunk}))\n"
        )
        try:
            proc = self._exec_py(sess, py, timeout_s=30.0)
        except Exception:
            slot.consec_health_errors += 1
            return "transient_err", None, offset
        slot.consec_health_errors = 0
        out = getattr(proc, "stdout", "") or ""
        info = None
        for ln in out.splitlines():
            if ln.startswith("__POLL__="):
                try:
                    info = json.loads(ln.split("=", 1)[1])
                except Exception:
                    info = None
        if info is None:
            return "transient_err", None, offset
        chunk = info.get("chunk") or ""
        if chunk:
            log_path.parent.mkdir(parents=True, exist_ok=True)
            with log_path.open("a", encoding="utf-8") as fh:
                fh.write(chunk)
        new_off = int(info.get("new_off", offset))
        if info.get("rc") is not None:
            return "done", int(info["rc"]), new_off
        if not info.get("alive"):
            slot.dead_pid_polls += 1
            if slot.dead_pid_polls >= 2:
                return "dead_pid", None, new_off
            return "running", None, new_off
        slot.dead_pid_polls = 0
        return "running", None, new_off

    def _start_warmup(self, slot: SlotState, now_ts: float) -> None:
        probe = self._probe_remote(slot)
        if probe:
            slot.gpu_name = probe.get("gpu_name") or slot.gpu_name
            slot.vram_gb = float(probe.get("vram_gb") or slot.vram_gb)
            if probe.get("warm_pt_md"):
                slot.warm_pt_md = True
                slot.warm_meta = probe.get("warm_meta") or {}
                slot.state = "IDLE"
                slot.idle_since_ts = slot.idle_since_ts or now_ts
                return

        self._ensure_tools_and_rclone(slot)
        body = build_remote_pt_warmup_body(gdrive_cache_remote=self.gdrive_remote)
        launch_py = optc.build_detached_launch_py(DEFAULT_REMOTE_WARM_DIR, body)
        self._exec_py(slot.effective_session_name, launch_py, timeout_s=30.0)
        slot.state = "WARMING"
        slot.warm_remote_dir = DEFAULT_REMOTE_WARM_DIR
        slot.warm_log_offset = 0
        slot.dead_pid_polls = 0
        slot.idle_since_ts = None
        LOGGER.info("Started OpenMM+pymbar warmup on %s (session=%s, gpu=%s)", slot.slot_name, slot.effective_session_name, slot.gpu_tier)

    def _try_start_warmup(self, slot: SlotState, now_ts: float) -> bool:
        try:
            self._start_warmup(slot, now_ts)
            return True
        except Exception as exc:
            slot.warm_failures += 1
            backoff = min(120.0, 10.0 * (2 ** min(slot.warm_failures - 1, 3)))
            slot.next_warm_retry_ts = now_ts + backoff
            slot.state = "IDLE"
            slot.warm_pt_md = False
            slot.warm_remote_dir = None
            slot.idle_since_ts = slot.idle_since_ts or now_ts
            LOGGER.warning("Warmup start failed on %s (retry in %.0fs): %s", slot.slot_name, backoff, exc)
            return False

    def _requeue_slot_job(self, slot: SlotState, reason: str, now_ts: float) -> None:
        if slot.current_job_id:
            run_p = self.dirs["running"] / f"{slot.current_job_id}.json"
            if run_p.exists():
                job = json.loads(run_p.read_text(encoding="utf-8"))
                self._claim_remote(job, "release")
                job["infra_attempts"] = int(job.get("infra_attempts", 0)) + 1
                job["status"] = "pending"
                job.setdefault("history", []).append({"event": "requeued", "reason": reason, "utc": utc_now_str(now_ts)})
                pend_p = self.dirs["pending"] / f"{slot.current_job_id}.json"
                _atomic_write_json(pend_p, job)
                run_p.unlink(missing_ok=True)
        slot.current_job_id = None
        slot.current_job_type = None
        slot.current_job_remote_dir = None
        slot.current_job_log_offset = 0
        slot.current_job_started_ts = None

    def _stop_keepalive(self, slot_name: str) -> None:
        item = self._keepalive_procs.pop(slot_name, None)
        if item is None:
            return
        proc, _ = item
        try:
            if proc.poll() is None:
                proc.terminate()
                try:
                    proc.wait(timeout=3.0)
                except Exception:
                    proc.kill()
        except Exception:
            pass

    def _ensure_keepalive(self, slot: SlotState, now_ts: float) -> None:
        if self.popen_fn is None or slot.state == "EMPTY":
            return
        sess = slot.effective_session_name
        existing = self._keepalive_procs.get(slot.slot_name)
        if existing is not None:
            proc, started_ts = existing
            if proc.poll() is None and (now_ts - started_ts) < 2700.0:
                return
            self._stop_keepalive(slot.slot_name)

        if not self.colab_config.exists():
            return
        try:
            raw = json.loads(self.colab_config.read_text(encoding="utf-8"))
        except Exception:
            return
        if isinstance(raw, dict) and isinstance(raw.get("sessions"), dict):
            sess_map = raw["sessions"]
            if sess not in sess_map:
                return
            entry = dict(sess_map[sess])
            entry["kernel_id"] = None
            entry["session_id"] = None
            ka_payload: dict[str, Any] = {**raw, "sessions": {sess: entry}}
        elif isinstance(raw, dict) and sess in raw and isinstance(raw[sess], dict):
            entry = dict(raw[sess])
            entry["kernel_id"] = None
            entry["session_id"] = None
            ka_payload = {sess: entry}
        else:
            return

        ka_cfg = self.queue_dir / f"keepalive_{slot.slot_name}.json"
        _atomic_write_json(ka_cfg, ka_payload)
        try:
            os.chmod(ka_cfg, 0o600)
        except Exception:
            pass
        ka_script = self.dirs["stage"] / "keepalive_loop.py"
        if not ka_script.exists():
            ka_script.write_text(
                'import time\nwhile True:\n    print("KA", int(time.time()), flush=True)\n    time.sleep(20)\n',
                encoding="utf-8",
            )
        cmd = [
            str(self.colab_bin), "--auth=oauth2", "--config", str(ka_cfg),
            "exec", "-s", sess, "--timeout", "0", "-f", str(ka_script),
        ]
        try:
            proc = self.popen_fn(
                cmd,
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                start_new_session=True,
            )
            self._keepalive_procs[slot.slot_name] = (proc, now_ts)
            LOGGER.info("Started 2nd-kernel WebSocket keepalive on %s (pid=%s)", slot.slot_name, getattr(proc, "pid", None))
        except Exception as exc:
            LOGGER.warning("Keepalive launch failed on %s: %s", slot.slot_name, exc)

    def _maybe_pop_window(self, slot: SlotState) -> None:
        if not self.pop_windows or self.popen_fn is None or slot.state == "EMPTY" or slot.window_popped:
            return
        slot.window_popped = True
        sname = slot.effective_session_name
        tier = slot.gpu_tier or "L4"
        mon_py = (
            "import json, pathlib, time\n"
            "from datetime import datetime, timezone\n"
            f"st_p = pathlib.Path({str(self.status_json)!r})\n"
            f"logs_d = pathlib.Path({str(self.dirs['logs'])!r})\n"
            f"slot_n = {slot.slot_name!r}\n"
            "def tick():\n"
            "    print('\\033[2J\\033[H' + datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))\n"
            "    d = json.loads(st_p.read_text()) if st_p.exists() else {}\n"
            "    s = next((x for x in d.get('active_slots', []) if x.get('slot_name') == slot_n), {})\n"
            "    print(json.dumps(s, indent=2))\n"
            "    jid = s.get('current_job_id')\n"
            "    lp = logs_d / (f'{jid}.log' if jid else f'{slot_n}_warm.log')\n"
            "    print('---LOG:', lp.name)\n"
            "    if lp.exists():\n"
            "        print('\\n'.join(lp.read_text(errors='replace').splitlines()[-15:]))\n"
            "while True:\n"
            "    try:\n"
            "        tick()\n"
            "    except Exception as e:\n"
            "        print('ERR:', e)\n"
            "    time.sleep(5)\n"
        )
        b64 = base64.b64encode(mon_py.encode("utf-8")).decode("ascii")
        remote_cmd = f"python3 -u -c \"import base64; exec(base64.b64decode('{b64}'))\""
        title = f"Colab GPU: {sname} ({tier})"
        df_cmd = (
            f"pgrep -f {shlex.quote(f'Colab GPU: {sname} ')} >/dev/null 2>&1 || "
            f"env DBUS_SESSION_BUS_ADDRESS=unix:path=/run/user/1000/bus WAYLAND_DISPLAY=wayland-0 DISPLAY=:0 "
            f"/usr/bin/gnome-terminal --title={shlex.quote(title)} -- ssh -t <CONTROL_HOST> {shlex.quote(remote_cmd)}"
        )
        try:
            self.popen_fn(
                ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=5", "<WORKSTATION>", df_cmd],
                stdout=subprocess.DEVNULL,
                stderr=subprocess.DEVNULL,
                start_new_session=True,
            )
            LOGGER.info("Popped <WORKSTATION> monitor window for %s (%s)", sname, tier)
        except Exception as exc:
            LOGGER.warning("Non-fatal <WORKSTATION> window pop failed for %s: %s", sname, exc)

    def _handle_dead_slot(self, slot: SlotState, reason: str, now_ts: float) -> None:
        LOGGER.warning("Slot %s lost (%s); resetting", slot.slot_name, reason)
        self._stop_keepalive(slot.slot_name)
        self._requeue_slot_job(slot, reason, now_ts)
        self.at_account_cap = False
        self.account_cap_reprobe_at = 0.0
        slot.session_name = None
        slot.state = "EMPTY"
        slot.gpu_tier = None
        slot.vram_gb = 0.0
        slot.gpu_name = None
        slot.warm_pt_md = False
        slot.tools_uploaded = False
        slot.warm_remote_dir = None
        slot.warm_log_offset = 0
        slot.idle_since_ts = None
        slot.dead_pid_polls = 0
        slot.warm_failures = 0
        slot.next_warm_retry_ts = 0.0
        slot.window_popped = False

    def _pending_jobs(self) -> list[dict[str, Any]]:
        jobs: list[dict[str, Any]] = []
        for p in sorted(self.dirs["pending"].glob("*.json")):
            try:
                j = json.loads(p.read_text(encoding="utf-8"))
                jobs.append(j)
            except Exception:
                continue
        jobs.sort(key=lambda j: (-int(j.get("priority_score", 200)), str(j.get("created_utc", "")), str(j.get("job_id", ""))))
        return jobs

    def _remote_ssh_cmd(self, host: str, remote_cmd: str) -> list[str]:
        if str(host) == "cloud":
            inner = f"ssh -o BatchMode=yes -o ConnectTimeout=10 cloud {shlex.quote(remote_cmd)}"
            return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", "work", inner]
        return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", str(host), remote_cmd]

    def _claim_remote(self, job: Mapping[str, Any], action: str) -> str:
        host = job.get("claim_ssh_host")
        cdir = job.get("claim_dir")
        rtag = job.get("claim_run_tag")
        if not host or not cdir or not rtag:
            return "acquired"
        claim_p = f"{cdir}/.claim_{rtag}"
        done_p = f"{cdir}/{rtag}/.done_{rtag}"
        sum_p = f"{cdir}/{rtag}/{rtag}_summary.json"
        if action == "acquire":
            rcmd = (
                f"mkdir -p {shlex.quote(str(cdir))} && "
                f"(if [ -e {shlex.quote(done_p)} ] && [ -e {shlex.quote(sum_p)} ]; then exit 10; fi; "
                f"mkdir {shlex.quote(claim_p)} 2>/dev/null || exit 10)"
            )
            proc = self._run_cmd(self._remote_ssh_cmd(str(host), rcmd), timeout_s=20.0)
            rc = getattr(proc, "returncode", 1)
            if rc == 0:
                return "acquired"
            if rc == 10:
                return "already_done_or_claimed"
            return "ssh_error"
        if action == "release":
            rcmd = f"rmdir {shlex.quote(claim_p)} 2>/dev/null || true"
            self._run_cmd(self._remote_ssh_cmd(str(host), rcmd), timeout_s=20.0)
            return "released"
        if action == "finish":
            rdir = f"{cdir}/{rtag}"
            if str(host) == "cloud" and str(job.get("work_sync_host") or "") == "work":
                rcmd = (
                    f"mkdir -p {shlex.quote(rdir)} && touch {shlex.quote(done_p)} && "
                    f"([ -s {shlex.quote(sum_p)} ] || printf '{{\"synced_to_work\":true}}\\n' > {shlex.quote(sum_p)}) && "
                    f"(rmdir {shlex.quote(claim_p)} 2>/dev/null || true)"
                )
            else:
                rcmd = f"mkdir -p {shlex.quote(rdir)} && touch {shlex.quote(done_p)} && (rmdir {shlex.quote(claim_p)} 2>/dev/null || true)"
            self._run_cmd(self._remote_ssh_cmd(str(host), rcmd), timeout_s=20.0)
            return "finished"
        return "acquired"

    def _dispatch_next_job(self, slot: SlotState, job: Mapping[str, Any], now_ts: float) -> bool:
        jid = str(job["job_id"])
        pend_p = self.dirs["pending"] / f"{jid}.json"
        run_p = self.dirs["running"] / f"{jid}.json"
        if not pend_p.exists():
            return False
        claim_res = self._claim_remote(job, "acquire")
        if claim_res == "already_done_or_claimed":
            LOGGER.info("Skipping job=%s: already claimed or done on %s", jid, job.get("claim_ssh_host"))
            done_job = dict(job)
            done_job["status"] = "skipped_claimed_or_done"
            _atomic_write_json(self.dirs["done"] / f"{jid}.json", done_job)
            pend_p.unlink(missing_ok=True)
            return False
        if claim_res != "acquired":
            LOGGER.warning("Transient SSH claim error for job=%s on %s; keeping in pending/", jid, job.get("claim_ssh_host"))
            return False
        try:
            os.replace(pend_p, run_p)
        except FileNotFoundError:
            LOGGER.info("Skipping job=%s: claimed by peer worker before rename", jid)
            self._claim_remote(job, "release")
            return False
        claimed = json.loads(run_p.read_text(encoding="utf-8"))
        claimed["attempts"] = int(claimed.get("attempts", 0)) + 1
        claimed["status"] = "running"
        claimed["assigned_slot"] = slot.slot_name
        claimed["assigned_gpu"] = slot.gpu_tier
        claimed["started_utc"] = utc_now_str(now_ts)
        _atomic_write_json(run_p, claimed)

        sess = slot.effective_session_name
        try:
            bundle = prepare_job_bundle(claimed, self.dirs["stage"])
            jroot = f"{DEFAULT_REMOTE_JOBS_DIR}/{jid}"
            cpm.upload_file_chunked_safe(
                self.colab_bin,
                self.colab_config,
                sess,
                bundle,
                f"{jroot}/job_bundle.tar.gz",
                chunk_bytes=cpm.DEFAULT_CHUNK_BYTES,
                scratch_dir=self.dirs["stage"],
                runner=self.runner,
                sleep_fn=self.sleep_fn,
            )
            body = build_remote_job_body(claimed)
            launch_py = optc.build_detached_launch_py(jroot, body)
            self._exec_py(sess, launch_py, timeout_s=30.0)
        except Exception as exc:
            LOGGER.error("Dispatch failed for %s on %s: %s", jid, slot.slot_name, exc)
            self._claim_remote(claimed, "release")
            claimed["status"] = "pending"
            _atomic_write_json(pend_p, claimed)
            run_p.unlink(missing_ok=True)
            return False

        slot.state = "RUNNING"
        slot.current_job_id = jid
        slot.current_job_type = str(claimed["job_type"])
        slot.current_job_remote_dir = f"{DEFAULT_REMOTE_JOBS_DIR}/{jid}"
        slot.current_job_log_offset = 0
        slot.current_job_started_ts = now_ts
        slot.idle_since_ts = None
        slot.dead_pid_polls = 0
        LOGGER.info("Dispatched job=%s type=%s -> slot=%s (gpu=%s)", jid, claimed["job_type"], slot.slot_name, slot.gpu_tier)
        return True

    def _finalize_job(self, slot: SlotState, exit_code: int, now_ts: float) -> None:
        jid = slot.current_job_id
        assert jid and slot.current_job_remote_dir
        run_p = self.dirs["running"] / f"{jid}.json"
        job = json.loads(run_p.read_text(encoding="utf-8"))
        out_dir = Path(job["output_dir"])
        out_dir.mkdir(parents=True, exist_ok=True)
        sess = slot.effective_session_name

        if exit_code == 0:
            res_tar = out_dir / f"{jid}_results.tar.gz"
            cpm.download_file_chunked_safe(
                self.colab_bin,
                self.colab_config,
                sess,
                slot.current_job_remote_dir,
                res_tar,
                runner=self.runner,
                sleep_fn=self.sleep_fn,
            )
            if res_tar.exists() and res_tar.stat().st_size > 0:
                with tarfile.open(res_tar, "r:gz") as tf:
                    tf.extractall(out_dir)
            work_sync_dir = job.get("work_sync_dir")
            sync_ok = True
            if work_sync_dir:
                sync_host = str(job.get("work_sync_host") or "work")
                mk_proc = self._run_cmd(
                    self._remote_ssh_cmd(sync_host, f"mkdir -p {shlex.quote(str(work_sync_dir))}"),
                    timeout_s=20.0,
                )
                if getattr(mk_proc, "returncode", 1) != 0:
                    sync_ok = False
                else:
                    rs_proc = self._run_cmd(
                        [
                            "rsync", "-az", "--remove-source-files",
                            "-e", "ssh -o BatchMode=yes -o ConnectTimeout=10",
                            f"{out_dir}/", f"{sync_host}:{work_sync_dir}/",
                        ],
                        timeout_s=120.0,
                    )
                    if getattr(rs_proc, "returncode", 1) != 0:
                        sync_ok = False
            if not sync_ok:
                LOGGER.error("Job %s rsync to %s failed; preserving res_tar and releasing claim", jid, work_sync_dir)
                self._claim_remote(job, "release")
                job["status"] = "failed"
                job["completed_utc"] = utc_now_str(now_ts)
                job["exit_code"] = -2
                _atomic_write_json(self.dirs["failed"] / f"{jid}.json", job)
                run_p.unlink(missing_ok=True)
            else:
                if work_sync_dir:
                    res_tar.unlink(missing_ok=True)
                    shutil.rmtree(out_dir, ignore_errors=True)
                    shutil.rmtree(self.dirs["stage"] / jid, ignore_errors=True)
                self._claim_remote(job, "finish")
                try:
                    self._exec_py(sess, f"import shutil; shutil.rmtree({slot.current_job_remote_dir!r}, ignore_errors=True)", timeout_s=20.0)
                except Exception:
                    pass
                job["status"] = "done"
                job["completed_utc"] = utc_now_str(now_ts)
                job["exit_code"] = 0
                _atomic_write_json(self.dirs["done"] / f"{jid}.json", job)
                run_p.unlink(missing_ok=True)
                LOGGER.info("Job %s DONE on %s -> %s", jid, slot.slot_name, work_sync_dir or out_dir)
        else:
            self._claim_remote(job, "release")
            job["status"] = "failed"
            job["completed_utc"] = utc_now_str(now_ts)
            job["exit_code"] = exit_code
            _atomic_write_json(self.dirs["failed"] / f"{jid}.json", job)
            run_p.unlink(missing_ok=True)
            LOGGER.error("Job %s FAILED (rc=%d) on %s", jid, exit_code, slot.slot_name)

        slot.current_job_id = None
        slot.current_job_type = None
        slot.current_job_remote_dir = None
        slot.current_job_log_offset = 0
        slot.current_job_started_ts = None
        slot.state = "IDLE"
        slot.idle_since_ts = now_ts

    def _build_alloc_attempts(self, include_g4: bool) -> list[tuple[str, bool]]:
        attempts: list[tuple[str, bool]] = []
        for tier in self.tiers:
            if tier in BANNED_TIERS or tier not in ALLOWED_TIERS:
                continue
            if tier == "G4":
                if include_g4:
                    attempts.append((tier, False))
            elif tier == "A100":
                attempts.append((tier, True))
                attempts.append((tier, False))
            else:
                attempts.append((tier, False))
        return attempts

    def _alloc_subprocess_only(self, slot_name: str, attempts: Sequence[tuple[str, bool]]) -> dict[str, Any]:
        """Pure subprocess worker: NEVER mutates SlotState or calls _start_warmup."""
        fast_env = {**os.environ, "COLAB_CLI_ASSIGN_RETRIES": "2", "COLAB_CLI_RETRY_BACKOFF": "2"}
        err_kinds: list[tuple[str, str]] = []
        for tier, high_mem in attempts:
            cmd = optc.build_colab_provision_cmd(self.colab_bin, self.colab_config, slot_name, tier, high_mem=high_mem)
            try:
                proc = self._run_cmd(cmd, timeout_s=75.0, env=fast_env)
            except Exception as exc:
                err_kinds.append((tier, cpm.classify_colab_new_error(str(exc))))
                continue
            if getattr(proc, "returncode", 1) == 0:
                return {"ok": True, "tier": tier, "high_mem": high_mem, "err_kinds": err_kinds}
            err_txt = (getattr(proc, "stderr", "") or "") + "\n" + (getattr(proc, "stdout", "") or "")
            kind = cpm.classify_colab_new_error(err_txt)
            err_kinds.append((tier, kind))
            LOGGER.info("Alloc attempt %s --gpu %s (hm=%s) -> %s", slot_name, tier, high_mem, kind)
        return {"ok": False, "tier": None, "high_mem": False, "err_kinds": err_kinds}

    def _apply_alloc_result(self, slot: SlotState, res: Mapping[str, Any], now_ts: float) -> bool:
        """Apply pure alloc result and start warmup strictly on the main thread."""
        if res.get("ok"):
            tier = str(res["tier"])
            high_mem = bool(res.get("high_mem"))
            slot.session_name = slot.slot_name
            self.owned_sessions.add(slot.session_name)
            slot.gpu_tier = tier
            slot.vram_gb = cpm.GPU_VRAM_GB_BY_TIER.get(tier, 0.0)
            slot.created_utc = utc_now_str(now_ts)
            slot.state = "IDLE"
            slot.idle_since_ts = now_ts
            slot.alloc_failures = 0
            slot.next_alloc_retry_ts = 0.0
            self.at_account_cap = False
            self.last_alloc_error = None
            LOGGER.info("Allocated %s on GPU tier %s (high_mem=%s, %.1f GB)", slot.slot_name, tier, high_mem, slot.vram_gb)
            self._try_start_warmup(slot, now_ts)
            self._ensure_keepalive(slot, now_ts)
            self._maybe_pop_window(slot)
            return True

        err_kinds = list(res.get("err_kinds") or [])
        if err_kinds and all(k == "account_cap" for _, k in err_kinds):
            self.at_account_cap = True
            self.account_cap_reprobe_at = now_ts + 60.0
            self.last_alloc_error = "account_cap"
            slot.next_alloc_retry_ts = self.account_cap_reprobe_at
        else:
            self.at_account_cap = False
            self.account_cap_reprobe_at = 0.0
            slot.alloc_failures += 1
            backoff = min(90.0, 15.0 * (1.5 ** min(slot.alloc_failures - 1, 4)))
            slot.next_alloc_retry_ts = now_ts + backoff
            self.last_alloc_error = err_kinds[-1][1] if err_kinds else "unknown"
        return False

    def _try_allocate_slot(self, slot: SlotState, now_ts: float) -> bool:
        if now_ts < slot.next_alloc_retry_ts:
            return False
        active_g4 = sum(1 for s in self.slots.values() if s.state != "EMPTY" and s.gpu_tier == "G4")
        include_g4 = active_g4 == 0 and self._in_flight_g4_slot is None
        attempts = self._build_alloc_attempts(include_g4=include_g4)
        res = self._alloc_subprocess_only(slot.slot_name, attempts)
        return self._apply_alloc_result(slot, res, now_ts)

    def _is_owned_session(self, sname: str) -> bool:
        if not str(sname).startswith("pt-") or not str(sname).startswith(self.slot_prefix):
            return False
        if sname in self.owned_sessions:
            return True
        if self.colab_config.exists():
            try:
                cfg = json.loads(self.colab_config.read_text(encoding="utf-8"))
                sess_map = cfg.get("sessions") if isinstance(cfg, dict) and isinstance(cfg.get("sessions"), dict) else cfg
                if isinstance(sess_map, dict) and sname in sess_map:
                    self.owned_sessions.add(sname)
                    return True
            except Exception:
                pass
        return False

    def _adopt_live_session(self, slot: SlotState, sname: str, info: Mapping[str, Any], ts: float) -> None:
        if not self._is_owned_session(sname):
            return
        tier = cpm.normalize_gpu_tier(str(info.get("gpu_tier") or ""))
        if tier in BANNED_TIERS or tier not in ALLOWED_TIERS:
            return
        slot.session_name = sname
        slot.gpu_tier = tier
        slot.vram_gb = cpm.GPU_VRAM_GB_BY_TIER.get(tier, 0.0)
        slot.created_utc = slot.created_utc or utc_now_str(ts)
        slot.alloc_failures = 0
        slot.next_alloc_retry_ts = 0.0
        slot.consec_health_errors = 0
        slot.dead_pid_polls = 0
        slot.warm_failures = 0
        slot.next_warm_retry_ts = 0.0
        slot.window_popped = False
        slot.state = "IDLE"
        slot.idle_since_ts = ts
        LOGGER.info("Adopted live Colab session %s -> slot=%s (gpu=%s)", sname, slot.slot_name, tier)
        self._try_start_warmup(slot, ts)
        self._ensure_keepalive(slot, ts)
        self._maybe_pop_window(slot)

    def step_once(self, now_ts: float | None = None) -> dict[str, Any]:
        ts = self.clock_fn() if now_ts is None else float(now_ts)
        live = self._query_sessions()
        if live is not None:
            for slot in self.slots.values():
                if slot.state != "EMPTY" and slot.effective_session_name not in live:
                    self._handle_dead_slot(slot, "session_missing", ts)
            for sname, info in live.items():
                if not self._is_owned_session(sname):
                    continue
                if sname in self.slots:
                    s = self.slots[sname]
                    if sname in self._alloc_futures:
                        continue
                    if s.state == "EMPTY":
                        self._adopt_live_session(s, sname, info, ts)
                    else:
                        s.session_name = s.session_name or sname
                        if not s.gpu_tier:
                            tier = cpm.normalize_gpu_tier(str(info.get("gpu_tier") or ""))
                            if tier in ALLOWED_TIERS:
                                s.gpu_tier = tier
                                s.vram_gb = cpm.GPU_VRAM_GB_BY_TIER.get(tier, 0.0)
            bound_sessions = {s.effective_session_name for s in self.slots.values() if s.state != "EMPTY"} | set(self._alloc_futures.keys())
            for sname, info in live.items():
                if self._is_owned_session(sname) and sname not in bound_sessions:
                    empty_slot = next((s for s in self.slots.values() if s.state == "EMPTY" and s.slot_name not in self._alloc_futures), None)
                    if empty_slot is None:
                        break
                    self._adopt_live_session(empty_slot, sname, info, ts)
                    bound_sessions.add(sname)

        # Poll warming & running slots
        for slot in self.slots.values():
            if slot.state == "WARMING" and slot.warm_remote_dir:
                log_p = self.dirs["logs"] / f"{slot.slot_name}_warm.log"
                st, rc, off = self._poll_detached(slot, slot.warm_remote_dir, slot.warm_log_offset, log_p)
                slot.warm_log_offset = off
                if st == "done" and rc == 0:
                    probe = self._probe_remote(slot) or {}
                    slot.warm_pt_md = True
                    slot.warm_failures = 0
                    slot.next_warm_retry_ts = 0.0
                    slot.gpu_name = probe.get("gpu_name") or slot.gpu_name
                    slot.vram_gb = float(probe.get("vram_gb") or slot.vram_gb)
                    slot.warm_meta = probe.get("warm_meta") or {}
                    slot.state = "IDLE"
                    slot.idle_since_ts = ts
                    LOGGER.info("Warmup COMPLETE on %s (%s): %s", slot.slot_name, slot.gpu_tier, slot.warm_meta)
                elif st in ("dead_pid",) or (st == "done" and rc != 0):
                    if live is not None and slot.effective_session_name not in live:
                        self._handle_dead_slot(slot, f"warmup_failed_{st}_{rc}", ts)
                    else:
                        # Keep live VM adopted! Never orphan on warmup failure or stale pre-restart .exit_code.
                        slot.warm_failures += 1
                        backoff = 0.0 if slot.warm_failures <= 1 else min(120.0, 15.0 * (2 ** min(slot.warm_failures - 2, 3)))
                        LOGGER.warning(
                            "Warmup failed on live %s (%s rc=%s, attempt=%d); keeping VM and retrying in %.0fs",
                            slot.slot_name, st, rc, slot.warm_failures, backoff,
                        )
                        slot.state = "IDLE"
                        slot.warm_pt_md = False
                        slot.warm_remote_dir = None
                        slot.warm_log_offset = 0
                        slot.dead_pid_polls = 0
                        slot.idle_since_ts = ts
                        slot.next_warm_retry_ts = ts + backoff
            elif slot.state == "RUNNING" and slot.current_job_id and slot.current_job_remote_dir:
                log_p = self.dirs["logs"] / f"{slot.current_job_id}.log"
                st, rc, off = self._poll_detached(slot, slot.current_job_remote_dir, slot.current_job_log_offset, log_p)
                slot.current_job_log_offset = off
                if st == "done":
                    self._finalize_job(slot, int(rc or 0), ts)
                elif st == "dead_pid":
                    if live is not None and slot.effective_session_name not in live:
                        self._handle_dead_slot(slot, "worker_dead_pid", ts)
                    else:
                        LOGGER.warning("Worker dead_pid on live %s; requeuing job and keeping VM warm", slot.slot_name)
                        self._requeue_slot_job(slot, "worker_dead_pid", ts)
                        slot.state = "IDLE"
                        slot.idle_since_ts = ts
                        slot.dead_pid_polls = 0

        # Collect any completed async allocation futures on main thread (anchor cooldown to reap-time clock)
        for sname in list(self._alloc_futures):
            fut = self._alloc_futures[sname]
            if fut.done():
                self._alloc_futures.pop(sname, None)
                if self._in_flight_g4_slot == sname:
                    self._in_flight_g4_slot = None
                try:
                    res = fut.result()
                    if sname in self.slots:
                        reap_ts = self.clock_fn() if now_ts is None else float(now_ts)
                        self._apply_alloc_result(self.slots[sname], res, reap_ts)
                except Exception as exc:
                    LOGGER.warning("Async alloc future error for %s: %s", sname, exc)

        # Pre-dispatch Tier 2 reconciliation ONLY when at least one warm IDLE slot is ready to claim a t2_* job
        has_warm_idle = any(s.state == "IDLE" and s.warm_pt_md for s in self.slots.values())
        if self.reconcile_t2 and has_warm_idle and (ts - self._last_reconcile_ts) >= 5.0 and list(self.dirs["pending"].glob("t2_*.json")):
            self._last_reconcile_ts = ts
            try:
                xval_dir = str(PT_REPO_ROOT / "scripts" / "xval_optionA")
                if xval_dir not in sys.path:
                    sys.path.insert(0, xval_dir)
                from reconcile_tier2_colab_cloud import reconcile_tier2_colab_cloud
                reconcile_tier2_colab_cloud(queue_dir=self.queue_dir, sync_to_cloud=True, dry_run=False)
            except Exception as exc:
                LOGGER.warning("Tier 2 pre-dispatch reconcile failed (non-fatal): %s", exc)

        # Dispatch pending jobs to warm IDLE slots (and send kernel keepalive to remaining IDLE slots)
        pending = self._pending_jobs()
        for slot in self.slots.values():
            if slot.state == "IDLE" and not slot.warm_pt_md and ts >= slot.next_warm_retry_ts:
                self._try_start_warmup(slot, ts)
            if slot.state == "IDLE" and slot.warm_pt_md and pending:
                job = pending.pop(0)
                self._dispatch_next_job(slot, job, ts)
            elif slot.state == "IDLE" and slot.effective_session_name:
                try:
                    self._exec_py(slot.effective_session_name, "print(1)", timeout_s=10.0)
                except Exception:
                    pass

        # Maintain 2nd-kernel WebSocket keepalive on all live slots & clear stale account_cap when 0 owned live
        for slot in self.slots.values():
            if slot.state != "EMPTY":
                self._ensure_keepalive(slot, ts)
                self._maybe_pop_window(slot)
        if all(s.state == "EMPTY" for s in self.slots.values()):
            self.at_account_cap = False
            self.account_cap_reprobe_at = 0.0

        # Query usage BEFORE allocation so foreign_active reserve guard uses fresh active_assignments
        usage = self._query_usage()

        # Allocate empty slots if pending or proactive_alloc (respecting G4 -> L4 up to HTTP 412 account cap)
        live_names = set(live.keys()) if live is not None else set()
        alloc_ts = self.clock_fn() if now_ts is None else float(now_ts)
        if (pending or self.proactive_alloc) and not (self.at_account_cap and alloc_ts < self.account_cap_reprobe_at):
            for slot in self.slots.values():
                if self.async_alloc and len(self._alloc_futures) >= 1:
                    break
                if slot.state == "EMPTY" and slot.slot_name not in live_names:
                    if self.async_alloc and self._alloc_executor is not None:
                        if slot.slot_name not in self._alloc_futures and alloc_ts >= slot.next_alloc_retry_ts:
                            active_g4 = sum(1 for s in self.slots.values() if s.state != "EMPTY" and s.gpu_tier == "G4")
                            include_g4 = active_g4 == 0 and self._in_flight_g4_slot is None
                            attempts = self._build_alloc_attempts(include_g4=include_g4)
                            if attempts:
                                if any(t == "G4" for t, _ in attempts):
                                    self._in_flight_g4_slot = slot.slot_name
                                self._alloc_futures[slot.slot_name] = self._alloc_executor.submit(
                                    self._alloc_subprocess_only, slot.slot_name, attempts
                                )
                    else:
                        self._try_allocate_slot(slot, alloc_ts)
                        if self.at_account_cap:
                            break

        self._save_state()
        snap = self.build_status_snapshot(ts, usage=usage)
        _atomic_write_json(self.status_json, snap)
        return snap

    def build_status_snapshot(self, now_ts: float | None = None, *, usage: Mapping[str, Any] | None = None) -> dict[str, Any]:
        ts = self.clock_fn() if now_ts is None else float(now_ts)
        active = [asdict(s) for s in self.slots.values() if s.state != "EMPTY"]
        return {
            "updated_utc": utc_now_str(ts),
            "daemon_pid": os.getpid(),
            "queue_dir": str(self.queue_dir),
            "tiers": list(self.tiers),
            "auto_stop_on_idle": False,
            "proactive_alloc": self.proactive_alloc,
            "max_vms": self.max_vms,
            "at_account_cap": self.at_account_cap,
            "last_alloc_error": self.last_alloc_error,
            "queue_counts": {
                "pending": len(list(self.dirs["pending"].glob("*.json"))),
                "running": len(list(self.dirs["running"].glob("*.json"))),
                "done": len(list(self.dirs["done"].glob("*.json"))),
                "failed": len(list(self.dirs["failed"].glob("*.json"))),
            },
            "colab_usage": dict(usage or self.last_usage),
            "active_slots": active,
        }

    def stop_all(self) -> list[str]:
        stopped: list[str] = []
        live = self._query_sessions() or {}
        for sname, info in list(live.items()):
            if not self._is_owned_session(sname):
                continue
            tier = cpm.normalize_gpu_tier(str((info or {}).get("gpu_tier") or ""))
            if tier and (tier in BANNED_TIERS or tier not in ALLOWED_TIERS):
                LOGGER.warning("Skipping stop for %s on non-allowed tier %r", sname, tier)
                continue
            try:
                self._exec_py(
                    sname,
                    f"import pathlib, shutil; pathlib.Path({REMOTE_GD_TOKEN_PATH!r}).unlink(missing_ok=True); shutil.rmtree({DEFAULT_REMOTE_JOBS_DIR!r}, ignore_errors=True)",
                    timeout_s=20.0,
                )
            except Exception:
                pass
            self._run_cmd([str(self.colab_bin), "--auth=oauth2", "--config", str(self.colab_config), "stop", "-s", sname], timeout_s=30.0)
            stopped.append(sname)
        for s in self.slots.values():
            self._stop_keepalive(s.slot_name)
            if s.state != "EMPTY":
                self._handle_dead_slot(s, "manual_stop", self.clock_fn())
        self._save_state()
        return stopped

    def run_forever(self, *, max_ticks: int | None = None) -> dict[str, Any]:
        stop_req = False

        def _sig(_signum: int, _frame: Any) -> None:
            nonlocal stop_req
            stop_req = True

        signal.signal(signal.SIGTERM, _sig)
        signal.signal(signal.SIGINT, _sig)
        tick = 0
        last_snap: dict[str, Any] = {}
        while not stop_req:
            last_snap = self.step_once()
            tick += 1
            if max_ticks is not None and tick >= max_ticks:
                break
            self.sleep_fn(self.poll_interval_s)
        return last_snap


def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(description="peptide_tag Option 1 Colab GPU Pool (`G4 -> A100` ONLY)")
    sub = ap.add_subparsers(dest="cmd", required=True)

    dp = sub.add_parser("daemon", help="Run persistent keep-warm Colab pool loop.")
    dp.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    dp.add_argument("--colab-config", type=Path, default=DEFAULT_COLAB_CONFIG)
    dp.add_argument("--max-vms", type=int, default=DEFAULT_MAX_VMS)
    dp.add_argument("--tiers", type=str, default="G4,A100")
    dp.add_argument("--poll-interval", type=float, default=10.0)
    dp.add_argument("--no-proactive-alloc", dest="proactive_alloc", action="store_false", default=True)
    dp.add_argument("--sync-alloc", dest="async_alloc", action="store_false", default=True)
    dp.add_argument("--pop-windows", action="store_true", default=False)
    dp.add_argument("--once", action="store_true")
    dp.add_argument("--max-ticks", type=int, default=None)

    sp = sub.add_parser("enqueue-smoke", help="Enqueue OpenMM+pymbar warmup & smoke job.")
    sp.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    sp.add_argument("--job-id", type=str, default="pt_opt1_smoke")
    sp.add_argument("--overwrite", action="store_true")

    c_p = sub.add_parser("enqueue-1c", help="Enqueue an Option 1C bidirectional apo MD job.")
    c_p.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    c_p.add_argument("--job-id", type=str, required=True)
    c_p.add_argument("--run-tag", type=str, required=True)
    c_p.add_argument("--sys-key", type=str, required=True)
    c_p.add_argument("--input-struct", type=Path, required=True)
    c_p.add_argument("--holo-cif", type=Path, required=True)
    c_p.add_argument("--temp-k", type=float, default=310.0)
    c_p.add_argument("--duration-ns", type=float, default=50.0)
    c_p.add_argument("--priority", type=str, default="normal")
    c_p.add_argument("--overwrite", action="store_true")

    d_p = sub.add_parser("enqueue-1d", help="Enqueue an Option 1D 2D REUS PMF job.")
    d_p.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    d_p.add_argument("--job-id", type=str, required=True)
    d_p.add_argument("--sys-key", type=str, required=True)
    d_p.add_argument("--open-struct", type=Path, required=True)
    d_p.add_argument("--holo-cif", type=Path, required=True)
    d_p.add_argument("--closed-struct", type=Path, default=None)
    d_p.add_argument("--ns-per-win", type=float, default=10.0)
    d_p.add_argument("--workers-per-gpu", type=int, default=4)
    d_p.add_argument("--priority", type=str, default="normal")
    d_p.add_argument("--overwrite", action="store_true")

    stp = sub.add_parser("status", help="Show live queue and Colab pool status.")
    stp.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)

    stop_p = sub.add_parser("stop", help="Wipe secrets and stop all pt-md-* Colab VMs.")
    stop_p.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    stop_p.add_argument("--colab-config", type=Path, default=DEFAULT_COLAB_CONFIG)
    return ap


def main(argv: Sequence[str] | None = None) -> int:
    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] [%(levelname)s] %(message)s", datefmt="%Y-%m-%dT%H:%M:%SZ")
    logging.Formatter.converter = time.gmtime
    args = build_arg_parser().parse_args(list(argv) if argv is not None else None)

    if args.cmd == "enqueue-smoke":
        spec = build_smoke_job_spec(job_id=args.job_id)
        p = enqueue_job(args.queue_dir, spec, overwrite=args.overwrite)
        print(json.dumps({"enqueued": str(p), "job": spec}, indent=2))
        return 0
    if args.cmd == "enqueue-1c":
        spec = build_option1c_job_spec(
            job_id=args.job_id,
            run_tag=args.run_tag,
            sys_key=args.sys_key,
            input_struct=args.input_struct,
            holo_cif=args.holo_cif,
            temp_k=args.temp_k,
            duration_ns=args.duration_ns,
            priority=args.priority,
        )
        p = enqueue_job(args.queue_dir, spec, overwrite=args.overwrite)
        print(json.dumps({"enqueued": str(p), "job": spec}, indent=2))
        return 0
    if args.cmd == "enqueue-1d":
        spec = build_option1d_job_spec(
            job_id=args.job_id,
            sys_key=args.sys_key,
            open_struct=args.open_struct,
            holo_cif=args.holo_cif,
            closed_struct=args.closed_struct,
            ns_per_win=args.ns_per_win,
            workers_per_gpu=args.workers_per_gpu,
            priority=args.priority,
        )
        p = enqueue_job(args.queue_dir, spec, overwrite=args.overwrite)
        print(json.dumps({"enqueued": str(p), "job": spec}, indent=2))
        return 0
    if args.cmd == "status":
        status_p = args.queue_dir / "pool_status.json"
        if status_p.exists():
            print(status_p.read_text(encoding="utf-8"))
        else:
            print(json.dumps({"status": "not_started", "queue_dir": str(args.queue_dir)}, indent=2))
        return 0
    if args.cmd == "stop":
        pool = Option1ColabPool(queue_dir=args.queue_dir, colab_config=args.colab_config)
        stopped = pool.stop_all()
        print(json.dumps({"stopped": stopped}, indent=2))
        return 0

    pool = Option1ColabPool(
        queue_dir=args.queue_dir,
        colab_config=args.colab_config,
        max_vms=args.max_vms,
        tiers=args.tiers,
        proactive_alloc=args.proactive_alloc,
        poll_interval_s=args.poll_interval,
        async_alloc=bool(args.async_alloc and not args.once),
        reconcile_t2=True,
        pop_windows=bool(args.pop_windows),
    )
    if args.once:
        snap = pool.step_once()
        print(json.dumps(snap, indent=2))
        return 0
    pool.run_forever(max_ticks=args.max_ticks)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
