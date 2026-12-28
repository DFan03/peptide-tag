#!/usr/bin/env python3
"""Drain pending Colab MD queue jobs onto cloud GPUs 0 and 1 with atomic .claim_ dedupe."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import json
import logging
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess
import sys
import threading
import time
from typing import Any, Callable, Mapping, Sequence

FORBIDDEN_GPUS: frozenset[int] = frozenset()
ALLOWED_CLOUD_GPUS = frozenset({0, 1, 2, 3})
ALLOWED_CLOUD2_GPUS = frozenset(range(8))
ALLOWED_GPUS_BY_HOST: dict[str, frozenset[int]] = {
    "cloud": ALLOWED_CLOUD_GPUS,
    "cloud2": ALLOWED_CLOUD2_GPUS,
}
DEFAULT_QUEUE_DIR = Path("<CONTROL_ROOT>/peptide_tag/runs/colab_md_queue")
DEFAULT_CLOUD_STAGE_ROOT = "<DATA_ROOT>/peptide_tag/runs/colab_overflow"
DEFAULT_CLOUD_PYTHON = "/data/miniforge3/envs/mtgase_md/bin/python"
DEFAULT_CLOUD_STRIP_PYTHON = "/data/miniforge3/envs/openmm/bin/python"
DEFAULT_LOCAL_RUNNER = Path(__file__).resolve().parent / "run_colab_stage_md.py"
DEFAULT_LOCAL_STRIPPER = Path(__file__).resolve().parent / "strip_protein_dcd.py"
DEFAULT_CLOUD_STRIPPER = "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints/strip_protein_dcd.py"
DEFAULT_CLOUD_PARAMS_DIR = "<DATA_ROOT>/peptide_tag/scripts/r2_calibration"
DEFAULT_CLOUD_PDB_CACHE = "<DATA_ROOT>/peptide_tag/reference/structures"
DEFAULT_CLOUD_PYTHONPATH = (
    "<DATA_ROOT>/peptide_tag/scripts:"
    "<DATA_ROOT>/peptide_tag/scripts/r2_calibration:"
    "<DATA_ROOT>/peptide_tag/scripts/xval_optionA:"
    "<DATA_ROOT>/peptide_tag/scripts/r1_final_sprints"
)

LOGGER = logging.getLogger("cloud_colab_overflow")


def utc_now_str(ts: float | None = None) -> str:
    dt = datetime.now(timezone.utc) if ts is None else datetime.fromtimestamp(ts, tz=timezone.utc)
    return dt.strftime("%Y-%m-%dT%H:%M:%SZ")


def validate_cloud_gpus(gpus: Sequence[int], *, ssh_host: str = "cloud") -> list[int]:
    host = str(ssh_host)
    if host not in ALLOWED_GPUS_BY_HOST:
        raise ValueError(f"Unsupported ssh_host {host!r}: expected one of {sorted(ALLOWED_GPUS_BY_HOST)}.")
    allowed = ALLOWED_GPUS_BY_HOST[host]
    if not gpus:
        raise ValueError(f"At least one GPU index in {sorted(allowed)} must be provided.")
    out: list[int] = []
    seen: set[int] = set()
    for g in gpus:
        gi = int(g)
        if gi not in allowed:
            if host == "cloud":
                raise ValueError(f"Refusing GPU {gi}: cloud overflow is strictly restricted to GPUs 0, 1, 2, and 3.")
            raise ValueError(f"Refusing GPU {gi}: {host} overflow is restricted to GPUs {sorted(allowed)}.")
        if gi not in seen:
            seen.add(gi)
            out.append(gi)
    return out


def atomic_write_json(path: Path, payload: Mapping[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.{os.getpid()}.{threading.get_ident()}.tmp")
    tmp.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def remote_ssh_cmd(host: str, remote_cmd: str) -> list[str]:
    if str(host) == "cloud":
        inner = f"ssh -o BatchMode=yes -o ConnectTimeout=15 cloud {shlex.quote(remote_cmd)}"
        return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", "work", inner]
    return ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=15", str(host), remote_cmd]


def default_runner(
    cmd: Sequence[str],
    *,
    input_bytes: bytes | None = None,
    timeout_s: float = 120.0,
) -> subprocess.CompletedProcess[bytes]:
    try:
        return subprocess.run(
            list(cmd),
            input=input_bytes,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            timeout=timeout_s,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        out = exc.stdout if isinstance(exc.stdout, bytes) else (exc.stdout or "").encode("utf-8", errors="replace")
        err = exc.stderr if isinstance(exc.stderr, bytes) else (exc.stderr or "").encode("utf-8", errors="replace")
        msg = f"\n[default_runner] TimeoutExpired after {timeout_s}s\n".encode("utf-8")
        return subprocess.CompletedProcess(list(cmd), 124, out, err + msg)
    except OSError as exc:
        msg = f"[default_runner] OSError: {exc}\n".encode("utf-8", errors="replace")
        return subprocess.CompletedProcess(list(cmd), 124, b"", msg)


class CloudColabOverflowDispatcher:
    """Thread-safe overflow dispatcher from <CONTROL_HOST> colab_md_queue to cloud GPUs 0/1."""

    def __init__(
        self,
        *,
        queue_dir: Path = DEFAULT_QUEUE_DIR,
        gpus: Sequence[int] = (1,),
        ssh_host: str = "cloud",
        job_types: Sequence[str] = ("stage2_3_md",),
        prefixes: Sequence[str] = (),
        cloud_stage_root: str = DEFAULT_CLOUD_STAGE_ROOT,
        cloud_python: str = DEFAULT_CLOUD_PYTHON,
        cloud_strip_python: str = DEFAULT_CLOUD_STRIP_PYTHON,
        local_runner_script: Path = DEFAULT_LOCAL_RUNNER,
        local_stripper_script: Path = DEFAULT_LOCAL_STRIPPER,
        cloud_stripper_script: str = DEFAULT_CLOUD_STRIPPER,
        cloud_params_dir: str = DEFAULT_CLOUD_PARAMS_DIR,
        cloud_pdb_cache: str = DEFAULT_CLOUD_PDB_CACHE,
        cloud_pythonpath: str = DEFAULT_CLOUD_PYTHONPATH,
        slots_per_gpu: int = 1,
        greedy: bool = False,
        min_free_mem_mib: int = 8000,
        runner: Callable[..., Any] = default_runner,
        clock_fn: Callable[[], float] = time.time,
        sleep_fn: Callable[[float], None] = time.sleep,
    ) -> None:
        self.queue_dir = Path(queue_dir)
        self.ssh_host = str(ssh_host)
        self.gpus = validate_cloud_gpus(gpus, ssh_host=self.ssh_host)
        if int(slots_per_gpu) < 1:
            raise ValueError(f"slots_per_gpu must be >= 1, got {slots_per_gpu!r}.")
        self.slots_per_gpu = int(slots_per_gpu)
        self.greedy = bool(greedy)
        self.min_free_mem_mib = int(min_free_mem_mib)
        self.job_types = tuple(str(x) for x in job_types)
        self.prefixes = tuple(str(x) for x in prefixes if str(x))
        self.cloud_stage_root = str(cloud_stage_root).rstrip("/")
        self.cloud_python = str(cloud_python)
        self.cloud_strip_python = str(cloud_strip_python)
        self.local_runner_script = Path(local_runner_script)
        self.local_stripper_script = Path(local_stripper_script)
        self.cloud_stripper_script = str(cloud_stripper_script)
        self.cloud_params_dir = str(cloud_params_dir)
        self.cloud_pdb_cache = str(cloud_pdb_cache)
        self.cloud_pythonpath = str(cloud_pythonpath)
        self.runner = runner
        self.clock_fn = clock_fn
        self.sleep_fn = sleep_fn
        self._claim_lock = threading.Lock()
        self._gpu_locks: dict[int, threading.Lock] = {g: threading.Lock() for g in self.gpus}
        self._active_jobs: dict[tuple[int, int], dict[str, Any]] = {}
        self.dirs = {
            "pending": self.queue_dir / "pending",
            "running": self.queue_dir / "running",
            "done": self.queue_dir / "done",
            "failed": self.queue_dir / "failed",
            "logs": self.queue_dir / "logs",
            "claims": self.queue_dir / "claims",
        }
        for d in self.dirs.values():
            d.mkdir(parents=True, exist_ok=True)

    def _pending_jobs(self) -> list[dict[str, Any]]:
        jobs: list[dict[str, Any]] = []
        for p in sorted(self.dirs["pending"].glob("*.json")):
            try:
                j = json.loads(p.read_text(encoding="utf-8"))
            except Exception:
                continue
            if str(j.get("job_type", "")) not in self.job_types:
                continue
            jid = str(j.get("job_id", p.stem))
            if self.prefixes and not any(jid.startswith(px) for px in self.prefixes):
                continue
            jobs.append(j)
        jobs.sort(key=lambda j: (-int(j.get("priority_score", 200)), str(j.get("created_utc", "")), str(j.get("job_id", ""))))
        return jobs

    def _claim_remote(self, job: Mapping[str, Any], action: str) -> str:
        host = job.get("claim_ssh_host")
        cdir = job.get("claim_dir")
        rtag = job.get("claim_run_tag")
        jid = str(job["job_id"])
        if not host or not cdir or not rtag:
            local_claim = self.dirs["claims"] / f".claim_{jid}"
            if action == "acquire":
                try:
                    fd = os.open(str(local_claim), os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
                    os.close(fd)
                    return "acquired"
                except FileExistsError:
                    return "already_claimed"
            if action in ("release", "finish"):
                local_claim.unlink(missing_ok=True)
                return "released" if action == "release" else "finished"
            return "acquired"

        claim_p = f"{cdir}/.claim_{rtag}"
        done_p = f"{cdir}/{rtag}/.done_{rtag}"
        sum_p = f"{cdir}/{rtag}/{rtag}_summary.json"
        if action == "acquire":
            rcmd = (
                f"mkdir -p {shlex.quote(str(cdir))} && "
                f"(if [ -e {shlex.quote(done_p)} ] && [ -e {shlex.quote(sum_p)} ]; then exit 10; fi; "
                f"mkdir {shlex.quote(claim_p)} 2>/dev/null || exit 11)"
            )
            proc = self.runner(remote_ssh_cmd(str(host), rcmd), timeout_s=25.0)
            rc = int(getattr(proc, "returncode", 1))
            if rc == 0:
                return "acquired"
            if rc == 10:
                return "already_done"
            if rc == 11:
                return "already_claimed"
            return "ssh_error"
        if action == "release":
            rcmd = f"rmdir {shlex.quote(claim_p)} 2>/dev/null || true"
            self.runner(remote_ssh_cmd(str(host), rcmd), timeout_s=25.0)
            return "released"
        if action == "finish":
            rdir = f"{cdir}/{rtag}"
            rcmd = (
                f"mkdir -p {shlex.quote(rdir)} && touch {shlex.quote(done_p)} && "
                f"(rmdir {shlex.quote(claim_p)} 2>/dev/null || true)"
            )
            self.runner(remote_ssh_cmd(str(host), rcmd), timeout_s=25.0)
            return "finished"
        return "acquired"

    def _claim_next_job(self, gpu_id: int) -> dict[str, Any] | None:
        with self._claim_lock:
            now_ts = self.clock_fn()
            for job in self._pending_jobs():
                jid = str(job["job_id"])
                pend_p = self.dirs["pending"] / f"{jid}.json"
                run_p = self.dirs["running"] / f"{jid}.json"
                if not pend_p.exists() or run_p.exists():
                    continue
                try:
                    os.replace(pend_p, run_p)
                except FileNotFoundError:
                    continue
                claim_res = self._claim_remote(job, "acquire")
                if claim_res == "already_done":
                    LOGGER.info("[gpu%d] Skipping %s: already done on remote", gpu_id, jid)
                    done_job = dict(job)
                    done_job["status"] = "skipped_claimed_or_done"
                    atomic_write_json(self.dirs["done"] / f"{jid}.json", done_job)
                    run_p.unlink(missing_ok=True)
                    continue
                if claim_res != "acquired":
                    LOGGER.warning("[gpu%d] %s (%s); restoring pending", gpu_id, jid, claim_res)
                    if not pend_p.exists() and not (self.dirs["done"] / f"{jid}.json").exists():
                        os.replace(run_p, pend_p)
                    else:
                        run_p.unlink(missing_ok=True)
                    continue
                claimed = json.loads(run_p.read_text(encoding="utf-8"))
                claimed["attempts"] = int(claimed.get("attempts", 0)) + 1
                claimed["status"] = "running"
                claimed["assigned_slot"] = f"{self.ssh_host}_gpu{gpu_id}"
                claimed["assigned_gpu"] = f"RTX4090:{gpu_id}"
                claimed["started_utc"] = utc_now_str(now_ts)
                atomic_write_json(run_p, claimed)
                return claimed
        return None

    def _is_cloud_gpu_idle(
        self,
        gpu_id: int,
        *,
        max_mem_mib: int = 1000,
        local_active_jids: Sequence[str] = (),
    ) -> bool:
        runs_dir = self.cloud_stage_root.rsplit("/", 1)[0]
        af3_gpu_flag = f"{runs_dir}/.af3_active_gpu{int(gpu_id)}"
        af3_check = (
            f"if [ -e {shlex.quote(af3_gpu_flag)} ]; then "
            f"echo 'AF3_ACTIVE'; exit 0; fi && "
        )
        if not self.greedy and self.slots_per_gpu <= 1:
            cmd = (
                f"{af3_check}"
                f"nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits -i {int(gpu_id)} && "
                f"echo '---APPS---' && "
                f"nvidia-smi --query-compute-apps=pid --format=csv,noheader -i {int(gpu_id)}"
            )
            proc = self.runner(remote_ssh_cmd(self.ssh_host, cmd), timeout_s=25.0)
            if int(getattr(proc, "returncode", 1)) != 0:
                return False
            out = getattr(proc, "stdout", b"") or b""
            if isinstance(out, bytes):
                out = out.decode("utf-8", errors="replace")
            if out.strip().startswith("AF3_ACTIVE"):
                LOGGER.info("[gpu%d] Yielding cleanly: AF3 marker active on %s", gpu_id, self.ssh_host)
                return False
            if "---APPS---" not in out:
                return False
            mem_part, apps_part = out.split("---APPS---", 1)
            try:
                mem_mib = int(mem_part.strip().splitlines()[0].strip())
            except Exception:
                return False
            active_apps = [ln.strip() for ln in apps_part.splitlines() if ln.strip()]
            return mem_mib < max_mem_mib and len(active_apps) == 0

        # Greedy or multi-slot mode: fail-closed check of AF3 markers, run_alphafold.py,
        # free VRAM, external owned procs (<USER>; root on cloud2 burst node), and local tracked slots.
        # 5-GPU greedy policy: FORBIDDEN_GPUS=frozenset(), ALLOWED_CLOUD_GPUS={0,1,2,3}.
        cmd = (
            f"{af3_check}"
            f"nvidia-smi --query-gpu=memory.free --format=csv,noheader,nounits -i {int(gpu_id)} && "
            f"echo '---APPS---' && "
            f"pids=$(nvidia-smi --query-compute-apps=pid --format=csv,noheader -i {int(gpu_id)} | tr -d ' ' | grep -E '^[0-9]+$' || true); "
            f"for p in $pids; do "
            f"line=$(ps -o user=,args= -p \"$p\" 2>/dev/null | head -n 1 || true); "
            f"u=$(printf '%s' \"$line\" | awk '{{print $1}}'); "
            f"a=$(printf '%s' \"$line\" | cut -d' ' -f2-); "
            f"echo \"$p:${{u:-UNKNOWN}}|$a\"; "
            f"done"
        )
        proc = self.runner(remote_ssh_cmd(self.ssh_host, cmd), timeout_s=25.0)
        if int(getattr(proc, "returncode", 1)) != 0:
            return False
        out = getattr(proc, "stdout", b"") or b""
        if isinstance(out, bytes):
            out = out.decode("utf-8", errors="replace")
        if out.strip().startswith("AF3_ACTIVE"):
            LOGGER.info("[gpu%d] Yielding cleanly: AF3 marker active on %s", gpu_id, self.ssh_host)
            return False
        if "---APPS---" not in out:
            return False
        mem_part, apps_part = out.split("---APPS---", 1)
        try:
            free_mem_mib = int(mem_part.strip().splitlines()[0].strip())
        except Exception:
            return False
        tracked = tuple(str(x) for x in local_active_jids if str(x))
        external_dongli_procs = 0
        foreign_procs = 0
        for ln in apps_part.splitlines():
            s = ln.strip()
            if not s or ":" not in s:
                continue
            _, rest = s.split(":", 1)
            if "|" in rest:
                owner, args_str = rest.split("|", 1)
            else:
                owner, args_str = rest, ""
            owner = owner.strip() or "UNKNOWN"
            if "run_alphafold" in args_str:
                LOGGER.info("[gpu%d] Yielding cleanly: run_alphafold active on %s gpu%d", gpu_id, self.ssh_host, gpu_id)
                return False
            is_ours = (
                owner == "<USER>"
                or (self.ssh_host == "cloud2" and owner == "root")
                or (self.cloud_stage_root in args_str)
                or ("run_colab_stage_md.py" in args_str)
            )
            if is_ours:
                if any(jid in args_str for jid in tracked):
                    continue
                external_dongli_procs += 1
            else:
                foreign_procs += 1
        if not self.greedy and foreign_procs > 0:
            return False
        total_dongli_on_gpu = external_dongli_procs + len(tracked)
        return free_mem_mib >= self.min_free_mem_mib and total_dongli_on_gpu < self.slots_per_gpu

    def _kill_remote_job(self, jid: str) -> None:
        inputs_dir = f"{self.cloud_stage_root}/{jid}/inputs"
        self.runner(
            remote_ssh_cmd(self.ssh_host, f"pkill -f {shlex.quote(inputs_dir + '/job.json')} 2>/dev/null || true"),
            timeout_s=20.0,
        )

    def _stage_and_run_on_cloud(self, job: Mapping[str, Any], gpu_id: int) -> int:
        jid = str(job["job_id"])
        job_dir = f"{self.cloud_stage_root}/{jid}"
        inputs_dir = f"{job_dir}/inputs"
        out_dir = f"{job_dir}/out"
        input_cif = Path(str(job["input_cif"]))
        if not input_cif.exists():
            raise FileNotFoundError(f"Missing input_cif for {jid}: {input_cif}")
        if not self.local_runner_script.exists():
            raise FileNotFoundError(f"Missing local_runner_script: {self.local_runner_script}")

        import io
        import tarfile

        buf = io.BytesIO()
        with tarfile.open(fileobj=buf, mode="w:gz") as tf:
            tf.add(str(input_cif), arcname=input_cif.name)
            tf.add(str(self.local_runner_script), arcname="run_colab_stage_md.py")
            if self.local_stripper_script.is_file():
                tf.add(str(self.local_stripper_script), arcname="strip_protein_dcd.py")
            jbytes = (json.dumps(dict(job), indent=2) + "\n").encode("utf-8")
            ti = tarfile.TarInfo(name="job.json")
            ti.size = len(jbytes)
            tf.addfile(ti, io.BytesIO(jbytes))
        tar_bytes = buf.getvalue()

        stage_cmd = remote_ssh_cmd(
            self.ssh_host,
            f"rm -rf {shlex.quote(job_dir)} && mkdir -p {shlex.quote(inputs_dir)} {shlex.quote(out_dir)} && tar -xzf - -C {shlex.quote(inputs_dir)}",
        )
        st_proc = self.runner(stage_cmd, input_bytes=tar_bytes, timeout_s=120.0)
        if int(getattr(st_proc, "returncode", 1)) != 0:
            LOGGER.error("[gpu%d] Stage failed for %s: %s", gpu_id, jid, getattr(st_proc, "stderr", b""))
            return int(getattr(st_proc, "returncode", 1))

        run_cmd_str = (
            f"env CUDA_VISIBLE_DEVICES={int(gpu_id)} PYTHONPATH={shlex.quote(self.cloud_pythonpath)} "
            f"{shlex.quote(self.cloud_python)} -u {shlex.quote(inputs_dir + '/run_colab_stage_md.py')} "
            f"--job-json {shlex.quote(inputs_dir + '/job.json')} "
            f"--inputs-dir {shlex.quote(inputs_dir)} "
            f"--params-dir {shlex.quote(self.cloud_params_dir)} "
            f"--pdb-cache {shlex.quote(self.cloud_pdb_cache)} "
            f"--outdir {shlex.quote(out_dir)} "
            f"--gpu-index 0"
        )
        proc = self.runner(remote_ssh_cmd(self.ssh_host, run_cmd_str), timeout_s=14400.0)
        rc = int(getattr(proc, "returncode", 1))
        log_p = self.dirs["logs"] / f"{jid}_{self.ssh_host}_gpu{gpu_id}.log"
        stdout_b = getattr(proc, "stdout", b"") or b""
        stderr_b = getattr(proc, "stderr", b"") or b""
        if isinstance(stdout_b, str):
            stdout_b = stdout_b.encode("utf-8", errors="replace")
        if isinstance(stderr_b, str):
            stderr_b = stderr_b.encode("utf-8", errors="replace")
        log_p.write_bytes(stdout_b + b"\n---STDERR---\n" + stderr_b)
        return rc

    @staticmethod
    def _build_summary_candidates(job: Mapping[str, Any]) -> list[str]:
        jid = str(job["job_id"])
        work_sync_dir = str(job.get("work_sync_dir") or "").rstrip("/")
        rtag = str(job.get("claim_run_tag") or jid)
        rep = int(job.get("replicate", 1) or 1)
        tk = int(round(float(job.get("temp_k", 310.0) or 310.0)))
        # Bug 6B fix: also strip trailing _rep\d+ so b1_apo rep1 ({sys_name}_{tk}K) matches claim_run_tag
        raw_variants = [rtag, re.sub(r"_s\d+$", "", rtag), re.sub(r"_rep\d+$", "", rtag)]
        tag_variants: list[str] = []
        for tv in raw_variants:
            for cand_tv in (tv, re.sub(r"^colab_s\d+_", "", tv), re.sub(r"_rep\d+$", "", re.sub(r"^colab_s\d+_", "", tv))):
                if cand_tv and cand_tv not in tag_variants:
                    tag_variants.append(cand_tv)
        cand_sums: list[str] = []
        for tv in tag_variants:
            for csum in (
                f"{work_sync_dir}/{tv}/{tv}_summary.json",
                f"{work_sync_dir}/{tv}_rep{rep}/{tv}_rep{rep}_summary.json",
                f"{work_sync_dir}/{tv}_{tk}K/{tv}_{tk}K_summary.json",
            ):
                if csum not in cand_sums:
                    cand_sums.append(csum)
        return cand_sums

    def _strip_cloud_protein_dcd(self, job: Mapping[str, Any], gpu_id: int) -> bool:
        """Best-effort, fail-closed post-MD protein-only trajectory stripping on cloud before rsync.

        Decoupled from GPU MD exit code: logs explicit WARN [PROTEIN_DCD_STRIP_FAIL] on error
        without flipping MD rc == 0 or leaving corrupt partial *_protein.dcd files.
        """
        jid = str(job["job_id"])
        job_dir = f"{self.cloud_stage_root}/{jid}"
        staged_stripper = f"{job_dir}/inputs/strip_protein_dcd.py"
        out_dir = f"{job_dir}/out"
        md_mode = str(job.get("md_mode") or (job.get("spec_override") or {}).get("mode") or "")
        strip_cmd = (
            f"stripper={shlex.quote(staged_stripper)}; "
            f"[ -f \"$stripper\" ] || stripper={shlex.quote(self.cloud_stripper_script)}; "
            f"{shlex.quote(self.cloud_strip_python)} -u \"$stripper\" "
            f"--scan-out-dir {shlex.quote(out_dir)} "
            f"--md-mode {shlex.quote(md_mode)}"
        )
        try:
            proc = self.runner(remote_ssh_cmd(self.ssh_host, strip_cmd), timeout_s=300.0)
            rc = int(getattr(proc, "returncode", 1))
            stdout_b = getattr(proc, "stdout", b"") or b""
            stderr_b = getattr(proc, "stderr", b"") or b""
            if isinstance(stdout_b, bytes):
                stdout_s = stdout_b.decode("utf-8", errors="replace")
            else:
                stdout_s = str(stdout_b)
            if isinstance(stderr_b, bytes):
                stderr_s = stderr_b.decode("utf-8", errors="replace")
            else:
                stderr_s = str(stderr_b)
            if rc != 0:
                LOGGER.warning(
                    "WARN [PROTEIN_DCD_STRIP_FAIL] [gpu%d] %s rc=%d stderr=%s stdout=%s",
                    gpu_id,
                    jid,
                    rc,
                    stderr_s.strip()[:1000],
                    stdout_s.strip()[:500],
                )
                return False
            LOGGER.info("[gpu%d] Protein-only DCD stripped for %s: %s", gpu_id, jid, stdout_s.strip().splitlines()[0] if stdout_s.strip() else "OK")
            return True
        except Exception as exc:
            LOGGER.warning(
                "WARN [PROTEIN_DCD_STRIP_FAIL] [gpu%d] %s raised %s: %s",
                gpu_id,
                jid,
                type(exc).__name__,
                exc,
            )
            return False

    def _sync_cloud_to_work(self, job: Mapping[str, Any], gpu_id: int) -> bool:
        jid = str(job["job_id"])
        work_sync_dir = job.get("work_sync_dir")
        if not work_sync_dir:
            return True
        sync_host = str(job.get("work_sync_host") or "work")
        out_dir = f"{self.cloud_stage_root}/{jid}/out"
        cand_sums = self._build_summary_candidates(job)
        sum_check = " || ".join(f"test -s {shlex.quote(p)}" for p in cand_sums)
        md_mode = str(job.get("md_mode") or (job.get("spec_override") or {}).get("mode") or "")
        # First-match-wins rsync filter order: include *_protein.dcd BEFORE excluding *.dcd.
        base_sync = (
            f"mkdir -p {shlex.quote(str(work_sync_dir))} && "
            f"rsync -az --partial --include='*_protein.dcd' --exclude='*.dcd' --exclude='*.chk' {shlex.quote(self.ssh_host)}:{shlex.quote(out_dir)}/ {shlex.quote(str(work_sync_dir))}/ && "
            f"( {sum_check} )"
        )
        if md_mode == "b1_apo":
            # Bug 6B fix: pull *.dcd on b1_apo unless synced summary already has freesasa_status == "OK"
            cands_py = repr(cand_sums)
            fs_ok_check = (
                "python3 -c "
                + shlex.quote(
                    "import json, os, sys; "
                    f"cands = {cands_py}; "
                    "ok = any(os.path.isfile(p) and json.load(open(p)).get('freesasa_status') == 'OK' for p in cands); "
                    "sys.exit(0 if ok else 1)"
                )
            )
            dcd_sync = (
                f"rsync -az --partial --include='*/' --include='*.dcd' --exclude='*' "
                f"{shlex.quote(self.ssh_host)}:{shlex.quote(out_dir)}/ {shlex.quote(str(work_sync_dir))}/"
            )
            sync_cmd = f"{base_sync} && ( {fs_ok_check} || {dcd_sync} )"
        else:
            sync_cmd = base_sync
        max_attempts = 3
        for attempt in range(max_attempts):
            try:
                proc = self.runner(remote_ssh_cmd(sync_host, sync_cmd), timeout_s=3600.0)
                ok = int(getattr(proc, "returncode", 1)) == 0
            except (subprocess.TimeoutExpired, OSError) as exc:
                LOGGER.warning("[gpu%d] Sync attempt %d/%d raised %s for %s", gpu_id, attempt + 1, max_attempts, type(exc).__name__, jid)
                ok = False
            if ok:
                return True
            if attempt + 1 < max_attempts:
                backoff_s = 10.0 * (attempt + 1)
                LOGGER.warning("[gpu%d] Sync attempt %d/%d failed for %s; retrying in %.0fs", gpu_id, attempt + 1, max_attempts, jid, backoff_s)
                self.sleep_fn(backoff_s)
        LOGGER.error("[gpu%d] Sync or summary check failed after %d attempts for %s -> %s", gpu_id, max_attempts, jid, work_sync_dir)
        return False

    def _unstrand_job(self, gpu_id: int, job: Mapping[str, Any]) -> None:
        jid = str(job["job_id"])
        run_p = self.dirs["running"] / f"{jid}.json"
        pend_p = self.dirs["pending"] / f"{jid}.json"
        try:
            self._kill_remote_job(jid)
        finally:
            self._claim_remote(job, "release")
            restored = dict(job)
            restored["status"] = "pending"
            restored["attempts"] = max(0, int(job.get("attempts", 1)) - 1)
            atomic_write_json(pend_p, restored)
            run_p.unlink(missing_ok=True)

    def run_one_job(self, gpu_id: int, slot_idx: int = 0) -> str:
        gpu_id = validate_cloud_gpus([gpu_id], ssh_host=self.ssh_host)[0]
        slot_key = (gpu_id, int(slot_idx))
        gpu_lock = self._gpu_locks.setdefault(gpu_id, threading.Lock())
        with gpu_lock:
            with self._claim_lock:
                local_active_jids = tuple(
                    str(j["job_id"])
                    for (g, _s), j in self._active_jobs.items()
                    if g == gpu_id
                )
            if not self._is_cloud_gpu_idle(gpu_id, local_active_jids=local_active_jids):
                LOGGER.info("[gpu%d:s%d] Cloud GPU busy; waiting before claiming", gpu_id, slot_idx)
                return "busy"
            job = self._claim_next_job(gpu_id)
            if job is None:
                return "empty"
            jid = str(job["job_id"])
            with self._claim_lock:
                self._active_jobs[slot_key] = job
        run_p = self.dirs["running"] / f"{jid}.json"
        pend_p = self.dirs["pending"] / f"{jid}.json"

        try:
            try:
                rc = self._stage_and_run_on_cloud(job, gpu_id)
            except (KeyboardInterrupt, SystemExit) as exc:
                LOGGER.error("[gpu%d] Signal/interrupt on %s (%s); unstranding job", gpu_id, jid, type(exc).__name__)
                self._unstrand_job(gpu_id, job)
                raise
            except Exception as exc:
                LOGGER.exception("[gpu%d] Exception running %s: %s", gpu_id, jid, exc)
                self._kill_remote_job(jid)
                rc = 1

            now_ts = self.clock_fn()
            if rc == 0:
                self._strip_cloud_protein_dcd(job, gpu_id)
                if self._sync_cloud_to_work(job, gpu_id):
                    self._claim_remote(job, "finish")
                    done_job = dict(job)
                    done_job["status"] = "done"
                    done_job["completed_utc"] = utc_now_str(now_ts)
                    done_job["exit_code"] = 0
                    atomic_write_json(self.dirs["done"] / f"{jid}.json", done_job)
                    run_p.unlink(missing_ok=True)
                    LOGGER.info("[gpu%d] DONE %s (ho_sigma_nm=%s)", gpu_id, jid, job.get("ho_sigma_nm", 0.14))
                    return "done"
                # Simulation succeeded (rc == 0) but sync/summary check failed after retries:
                # quarantine instead of requeuing so we never re-run the GPU simulation 3x.
                self._claim_remote(job, "release")
                failed_job = dict(job)
                failed_job["status"] = "failed"
                failed_job["sync_verify_failed"] = True
                failed_job["completed_utc"] = utc_now_str(now_ts)
                failed_job["exit_code"] = 0
                atomic_write_json(self.dirs["failed"] / f"{jid}.json", failed_job)
                run_p.unlink(missing_ok=True)
                LOGGER.error("[gpu%d] SYNC_VERIFY_FAILED %s (rc=0; quarantined, NOT re-running GPU MD)", gpu_id, jid)
                return "failed"

            self._claim_remote(job, "release")
            attempts = int(job.get("attempts", 1))
            max_retries = int(job.get("max_retries", 3))
            if attempts < max_retries:
                requeued = dict(job)
                requeued["status"] = "pending"
                requeued["last_error_utc"] = utc_now_str(now_ts)
                requeued["last_exit_code"] = rc
                (self.dirs["done"] / f"{jid}.json").unlink(missing_ok=True)
                atomic_write_json(pend_p, requeued)
                run_p.unlink(missing_ok=True)
                LOGGER.warning("[gpu%d] Requeued %s (rc=%d, attempt=%d/%d)", gpu_id, jid, rc, attempts, max_retries)
                return "requeued"

            failed_job = dict(job)
            failed_job["status"] = "failed"
            failed_job["completed_utc"] = utc_now_str(now_ts)
            failed_job["exit_code"] = rc
            atomic_write_json(self.dirs["failed"] / f"{jid}.json", failed_job)
            run_p.unlink(missing_ok=True)
            LOGGER.error("[gpu%d] FAILED %s (rc=%d)", gpu_id, jid, rc)
            return "failed"
        finally:
            with self._claim_lock:
                self._active_jobs.pop(slot_key, None)

    def worker_loop(self, gpu_id: int, *, slot_idx: int = 0, once: bool = False, max_jobs: int | None = None, poll_interval: float = 15.0) -> int:
        completed = 0
        while True:
            try:
                res = self.run_one_job(gpu_id, slot_idx=slot_idx)
            except Exception as exc:
                LOGGER.exception("[gpu%d:s%d] Unhandled exception in worker_loop (%s); continuing", gpu_id, slot_idx, exc)
                res = "error"
            if res not in ("empty", "busy", "error"):
                completed += 1
                if max_jobs is not None and completed >= max_jobs:
                    return completed
                if once:
                    return completed
                continue
            if once:
                return completed
            self.sleep_fn(poll_interval)

    def run(self, *, once: bool = False, max_jobs_per_gpu: int | None = None, poll_interval: float = 15.0) -> dict[int, int]:
        slots = [(g, s) for g in self.gpus for s in range(self.slots_per_gpu)]
        if len(slots) == 1:
            g, s = slots[0]
            return {g: self.worker_loop(g, slot_idx=s, once=once, max_jobs=max_jobs_per_gpu, poll_interval=poll_interval)}
        results: dict[int, int] = {g: 0 for g in self.gpus}
        pool = ThreadPoolExecutor(max_workers=len(slots))
        try:
            futs = {
                (g, s): pool.submit(self.worker_loop, g, slot_idx=s, once=once, max_jobs=max_jobs_per_gpu, poll_interval=poll_interval)
                for (g, s) in slots
            }
            for (g, _s), fut in futs.items():
                results[g] += fut.result()
        except (KeyboardInterrupt, SystemExit):
            with self._claim_lock:
                active = list(self._active_jobs.items())
            for (g, _s), j in active:
                self._unstrand_job(g, j)
            pool.shutdown(wait=False, cancel_futures=True)
            raise
        else:
            pool.shutdown(wait=True)
        return results


def _install_sigterm_handler() -> None:
    def _on_term(signum: int, frame: Any) -> None:
        raise SystemExit(128 + signum)
    signal.signal(signal.SIGTERM, _on_term)


def resolve_remote_paths(
    remote_root: str | None = None,
    remote_python: str | None = None,
    remote_strip_python: str | None = None,
) -> dict[str, str]:
    root = str(remote_root).rstrip("/") if remote_root else "/data"
    def _rebase(val: str) -> str:
        return val.replace("/data/", f"{root}/") if remote_root else val
    return {
        "cloud_stage_root": _rebase(DEFAULT_CLOUD_STAGE_ROOT),
        "cloud_python": str(remote_python) if remote_python else _rebase(DEFAULT_CLOUD_PYTHON),
        "cloud_strip_python": str(remote_strip_python) if remote_strip_python else _rebase(DEFAULT_CLOUD_STRIP_PYTHON),
        "cloud_stripper_script": _rebase(DEFAULT_CLOUD_STRIPPER),
        "cloud_params_dir": _rebase(DEFAULT_CLOUD_PARAMS_DIR),
        "cloud_pdb_cache": _rebase(DEFAULT_CLOUD_PDB_CACHE),
        "cloud_pythonpath": _rebase(DEFAULT_CLOUD_PYTHONPATH),
    }


def main() -> int:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
    _install_sigterm_handler()
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--queue-dir", type=Path, default=DEFAULT_QUEUE_DIR)
    ap.add_argument("--gpus", type=int, nargs="+", default=[1], help="Allowed GPUs (cloud: {0,1,2,3}; cloud2: {0..7}).")
    ap.add_argument("--ssh-host", default="cloud", choices=("cloud", "cloud2"), help="Target cloud SSH host (default: cloud).")
    ap.add_argument("--remote-root", default=None, help="Optional remote data mount root replacing /data (e.g. /mnt/data).")
    ap.add_argument("--remote-python", default=None, help="Optional remote Python executable path.")
    ap.add_argument("--prefixes", nargs="*", default=[], help="Optional job_id prefixes to filter.")
    ap.add_argument("--once", action="store_true", help="Run at most one job per GPU and exit.")
    ap.add_argument("--max-jobs-per-gpu", type=int, default=None)
    ap.add_argument("--poll-interval", type=float, default=15.0)
    ap.add_argument("--slots-per-gpu", type=int, default=1, help="Concurrent MD jobs allowed per GPU (default: 1).")
    ap.add_argument("--greedy", action="store_true", help="Allow claiming when free VRAM >= --min-free-mem-mib and <USER> procs < --slots-per-gpu (ignores foreign procs).")
    ap.add_argument("--min-free-mem-mib", type=int, default=8000, help="Min free VRAM MiB required in --greedy or multi-slot mode (default: 8000).")
    args = ap.parse_args()

    rpaths = resolve_remote_paths(remote_root=args.remote_root, remote_python=args.remote_python)
    disp = CloudColabOverflowDispatcher(
        queue_dir=args.queue_dir,
        gpus=args.gpus,
        ssh_host=args.ssh_host,
        prefixes=args.prefixes,
        slots_per_gpu=args.slots_per_gpu,
        greedy=args.greedy,
        min_free_mem_mib=args.min_free_mem_mib,
        **rpaths,
    )
    res = disp.run(once=args.once, max_jobs_per_gpu=args.max_jobs_per_gpu, poll_interval=args.poll_interval)
    LOGGER.info("Overflow run summary: %s", res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
