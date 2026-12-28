#!/usr/bin/env python3
"""Automatic, idempotent, AA-deduplicated DLL4-ST + C3-SC (+GS Option-2) queue & runner.

Watches `order_ready_candidates_v311.json` for definitive ORDER-LOCKED finalists,
deduplicates by canonical `(catcher_aa, raw_tag_aa)` (never filtering on `exit_cone`
per PI directive), computes Spy-matched N/C tag spacers (`>= 1` N-free, `>= 3` C-free
beyond persistent polar H-bonds; total tag `<= 20 aa`, `0-Cys`), stages AF3 1x5 input
JSONs with spliced cached MSAs & templates, executes AF3 + Phase-1/Opt-2 parity
analysis + reload-verified PyMOL `.pse` rendering on `work:0` A100, symlinks into
`deliverables/pymol/fin/<matching_dir>/`, and emits/rings `<WORKSTATION>` notifications.

CLI modes:
  --sync-only      Scan order_ready, dedup, stage pending AF3 JSONs & metadata.
  --run-pending    Run pending AF3 1x5 jobs on --gpu-device, score, render .pse, symlink, notify.
  --sync-and-run   Run --sync-only followed by --run-pending (used by run_a100_prod_loop.py).
  --status         Print queue status (tested, pending, running, done, failed).
  --notify-pending Ring <WORKSTATION> alarm for any done/*/notify_pending.json (run on <CONTROL_HOST>).
"""

from __future__ import annotations

import argparse
import fcntl
import json
import math
import os
import re
import shlex
import signal
import struct
import subprocess
import sys
import tempfile
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

# ---------------------------------------------------------------------------
# PI-confirmed verbatim Option-2 (+GS) construct building blocks
# (Verified 100% character-for-character against opt2_gs_rescues/inputs/*.json)
# ---------------------------------------------------------------------------
STANDARD_20_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")

C3_N_PREFIX_OPT2 = "MHHHHHHSGS"  # 10 aa (+GS after MHHHHHHS)
C3_LINKER = "GGSGGSGG"           # 8 aa
C3_CORE = (                      # 204 aa
    "KMEELFKKHKIVAVLRANSVEEAIEKAVAVFAGGVHLIEITFTVPDADTVIKALSVLKEKGAIIGAGTVTSVEQ"
    "CRKAVESGAEFIVSPHLDEEISQFCKEKGVFYMPGVMTPTELVKAMKLGHDILKLFPGEVVGPQFVKAMKGPFP"
    "NVKFVPTGGVNLDNVCEWFKAGVLAVGVGDALVKGDPDEVREKAKKFVEKIRGCTE"
)
C3_C_SUFFIX = "GSLEHHHHHH"       # 10 aa

DLL4_MATURE_CORE = (             # 376 aa
    "SGVFQLQLQEFINERGVLASGRPCEPGCRTFFRVCLKHFQAVVSPGPCTFGTVSTPVLGTNSFAVRDDSSGGGR"
    "NPLQLPFNFTWPGTFSLIIEAWHAPGDDLRPEALPPDALISKIAIQGSLAVGQNWLLDEQTSTLTRLRYSYRVI"
    "CSDNYYGDNCSRLCKKRNDHFGHYVCQPDGNLSCLPGWTGEYCQQPICLSGCHEQNGYCSKPAECLCRPGWQGR"
    "LCNECIPHNGCRHGTCSTPWQCTCDEGWGGLFCDQDLNYCTHHSPCKNGATCSNSGQRSYTCTCRPGYTGVDCE"
    "LELSECDSNPCRNGGSCKDQEDGYHCLCPPGYYGLHCEHSTLSCADSPCFNGGSCRERNQGANYACECPPNFTGS"
    "NCEKK"
)
DLL4_LINKER = "GS"               # 2 aa
DLL4_C_SUFFIX = "GSGHHHHHH"      # 9 aa

# Cached Spy001 DLL4-C3 MSA anchor slice coordinates
C3_CACHED_LEN = 346
C3_CACHED_CORE_START = 132
C3_CACHED_CORE_END = 336
DLL4_CACHED_LEN = 400
DLL4_CACHED_CORE_START = 0
DLL4_CACHED_CORE_END = 376

# Tag spacer rules (Spy-matched free flanking residues beyond persistent polar H-bonds)
TAG_MIN_N_FREE = 1
TAG_MIN_C_FREE = 3
TAG_MAX_LEN = 20
POLAR_ELEMENTS = frozenset({"N", "O"})

# Control constructs excluded from finalist AA-dedup registry
CONTROL_NAMES = frozenset({"ctl_spy001", "ctl_spy003"})

# Default paths on `work`
DEFAULT_ORDER_JSON = Path("<DATA_ROOT>/peptide_tag/runs/finalists_v311/order_ready_candidates_v311.json")
DEFAULT_MANIFEST_JSON = Path("<DATA_ROOT>/peptide_tag/runs/finalists_v311/stage2_orchestrator_manifest.json")
DEFAULT_PHASE1_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/dll4_c3_spacer_polish_2026-12-22")
DEFAULT_OPT2_ROOT = DEFAULT_PHASE1_ROOT / "opt2_gs_rescues"
DEFAULT_CACHED_DATA_JSON = Path(
    "<DATA_ROOT>/peptide_tag/dll4_c3_blind_viz/msa_out/dll4_c3_spy001_3x3/dll4_c3_spy001_3x3_data.json"
)
DEFAULT_QUEUE_ROOT = Path("<DATA_ROOT>/peptide_tag/runs/dll4_c3_auto_queue")
DEFAULT_PYMOL_OUT_DIR = Path(
    "<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/"
    "dll4_c3_finalists_spacer_polish_2026-12-22/auto"
)
DEFAULT_FIN_DIR = Path("<DATA_ROOT>/protein-design/peptide_tag/deliverables/pymol/fin")

# Runtime envs / binaries on `work`
PY_PREP = Path("<DATA_ROOT>/miniforge3/envs/mtgase_prep/bin/python")
PY_PYMOL = Path("<DATA_ROOT>/miniforge3/envs/pymol/bin/python")
AF3_PY = Path("/opt/soft/anaconda3/envs/af3/bin/python")
AF3_SCRIPT = Path("/opt/soft/alphafold3/run_alphafold.py")
AF3_MODEL_DIR = Path("/opt/soft/alphafold3/models")
AF3_JAX_CACHE = Path("<DATA_ROOT>/peptide_tag/af3_jax_cache")

# VRAM & process-group safety
MIN_FREE_VRAM_MIB = 32768
VRAM_POLL_SEC = 30.0
VRAM_WAIT_TIMEOUT_SEC = 1800.0
AF3_TIMEOUT_SEC = 1800.0
PYMOL_TIMEOUT_SEC = 300.0

# <WORKSTATION> alarm (identical to verified PipeWire double-chime command)
ALARM_HOST = "<WORKSTATION>"
ALARM_SOUND_CMD = (
    'export XDG_RUNTIME_DIR="/run/user/$(id -u)" && '
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga && "
    "sleep 0.25 && "
    "pw-play /usr/share/sounds/freedesktop/stereo/complete.oga"
)

THREE_TO_ONE = {
    "ALA": "A", "CYS": "C", "ASP": "D", "GLU": "E", "PHE": "F",
    "GLY": "G", "HIS": "H", "ILE": "I", "LYS": "K", "LEU": "L",
    "MET": "M", "ASN": "N", "PRO": "P", "GLN": "Q", "ARG": "R",
    "SER": "S", "THR": "T", "VAL": "V", "TRP": "W", "TYR": "Y",
}

_ACTIVE_CHILD: subprocess.Popen[Any] | None = None
_STOP_REQUESTED = False


def _utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _log(msg: str) -> None:
    print(f"[{_utc_now()}] [dll4_c3_auto_queue] {msg}", flush=True)


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".{path.name}.tmp.{os.getpid()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _atomic_write_json(path: Path, obj: Any, *, indent: int | None = 2) -> None:
    _atomic_write_text(path, json.dumps(obj, indent=indent) + ("\n" if indent is not None else ""))


def _terminate_pg(proc: subprocess.Popen[Any], grace_s: float = 15.0) -> None:
    if proc.poll() is not None:
        return
    try:
        pgid = os.getpgid(proc.pid)
    except ProcessLookupError:
        return
    try:
        os.killpg(pgid, signal.SIGTERM)
    except ProcessLookupError:
        return
    try:
        proc.wait(timeout=grace_s)
    except subprocess.TimeoutExpired:
        try:
            os.killpg(pgid, signal.SIGKILL)
        except ProcessLookupError:
            return
        proc.wait(timeout=grace_s)


def _handle_signal(signum: int, _frame: Any) -> None:
    global _STOP_REQUESTED
    _STOP_REQUESTED = True
    _log(f"SIGNAL {signum} received — stopping active child process group.")
    if _ACTIVE_CHILD is not None:
        _terminate_pg(_ACTIVE_CHILD)
    raise SystemExit(128 + signum)


def _run_subprocess_pg(
    cmd: list[str],
    *,
    env: dict[str, str] | None = None,
    timeout_s: float | None = None,
    capture: bool = False,
) -> tuple[int, str, str]:
    global _ACTIVE_CHILD
    kwargs: dict[str, Any] = {"env": env, "start_new_session": True}
    if capture:
        kwargs["stdout"] = subprocess.PIPE
        kwargs["stderr"] = subprocess.PIPE
        kwargs["text"] = True
    proc = subprocess.Popen(cmd, **kwargs)
    _ACTIVE_CHILD = proc
    try:
        if capture:
            out, err = proc.communicate(timeout=timeout_s)
            return int(proc.returncode), out or "", err or ""
        rc = proc.wait(timeout=timeout_s)
        return int(rc), "", ""
    except subprocess.TimeoutExpired:
        _terminate_pg(proc)
        if capture:
            out, err = proc.communicate()
            return -9, out or "", f"TIMEOUT after {timeout_s}s\n{err or ''}"
        return -9, "", f"TIMEOUT after {timeout_s}s"
    except BaseException:
        _terminate_pg(proc)
        raise
    finally:
        _ACTIVE_CHILD = None


# ---------------------------------------------------------------------------
# A3M & Template splicing (exact parity with Phase-1 prepare_inputs.py)
# ---------------------------------------------------------------------------
def count_a3m_query_cols(seq: str) -> int:
    return sum(1 for ch in seq if ch == "-" or ch.isupper())


def slice_a3m_line(seq: str, start: int, end: int) -> str:
    out: list[str] = []
    qcol = 0
    for ch in seq:
        if ch == "-" or ch.isupper():
            if start <= qcol < end:
                out.append(ch)
            qcol += 1
            if qcol >= end:
                break
        elif ch.islower():
            if start < qcol < end:
                out.append(ch)
        else:
            raise ValueError(f"Unexpected char in A3M line: {ch!r}")
    res = "".join(out)
    got = count_a3m_query_cols(res)
    if got != (end - start):
        raise ValueError(f"A3M slice width mismatch: got {got}, expected {end - start}")
    return res


def splice_a3m(raw_a3m: str, query_seq: str, keep_start: int, keep_end: int, new_start: int) -> str:
    total_len = len(query_seq)
    left_pad = "-" * new_start
    right_len = total_len - new_start - (keep_end - keep_start)
    if right_len < 0:
        raise ValueError(f"Invalid A3M padding: right_len={right_len}")
    right_pad = "-" * right_len
    lines = raw_a3m.splitlines()
    if len(lines) < 2 or len(lines) % 2 != 0:
        raise ValueError(f"Invalid A3M line count: {len(lines)}")
    out_lines = [">query", query_seq]
    for i in range(2, len(lines), 2):
        hdr = lines[i]
        aln = lines[i + 1]
        if not hdr.startswith(">"):
            raise ValueError(f"Expected A3M header at line {i}, got {hdr[:40]!r}")
        sliced = slice_a3m_line(aln, keep_start, keep_end)
        if set(sliced) == {"-"}:
            continue
        out_lines.append(hdr)
        out_lines.append(left_pad + sliced + right_pad)
    return "\n".join(out_lines) + "\n"


def remap_templates(
    templates: list[dict[str, Any]],
    keep_start: int,
    keep_end: int,
    new_start: int,
) -> list[dict[str, Any]]:
    remapped: list[dict[str, Any]] = []
    for tpl in templates:
        q_new: list[int] = []
        t_new: list[int] = []
        for qi, ti in zip(tpl["queryIndices"], tpl["templateIndices"]):
            if keep_start <= qi < keep_end:
                q_new.append(new_start + (qi - keep_start))
                t_new.append(ti)
        if len(q_new) >= 30:
            remapped.append({
                "mmcif": tpl["mmcif"],
                "queryIndices": q_new,
                "templateIndices": t_new,
            })
    return remapped


def verify_a3m_widths(a3m: str, expected_len: int, label: str) -> int:
    lines = a3m.splitlines()
    if len(lines) < 2 or len(lines) % 2 != 0:
        raise ValueError(f"{label}: invalid A3M line count {len(lines)}")
    for i in range(0, len(lines), 2):
        if not lines[i].startswith(">"):
            raise ValueError(f"{label}: bad header line {i}")
        w = count_a3m_query_cols(lines[i + 1])
        if w != expected_len:
            raise AssertionError(f"{label}: row {i // 2} width {w} != {expected_len}")
    return len(lines) // 2


# ---------------------------------------------------------------------------
# Spy-matched tag spacer computation (MD hb50 -> AF3 polar HB fallback)
# ---------------------------------------------------------------------------
def _make_gs_spacer(n: int) -> str:
    if n <= 0:
        return ""
    if n == 1:
        return "G"
    if n == 2:
        return "GS"
    if n == 3:
        return "GGS"
    # General fallback for n >= 4: repeating GGS/GS prefix, strictly 0-Cys
    chunks: list[str] = []
    rem = n
    while rem >= 3:
        chunks.append("GGS")
        rem -= 3
    if rem == 2:
        chunks.append("GS")
    elif rem == 1:
        chunks.append("G")
    return "".join(chunks)


def compute_spy_matched_spacers(
    raw_tag_aa: str,
    hb_residues_1b: list[int],
    *,
    min_n_free: int = TAG_MIN_N_FREE,
    min_c_free: int = TAG_MIN_C_FREE,
    max_total_len: int = TAG_MAX_LEN,
) -> tuple[str, str, dict[str, Any]]:
    """Compute minimal GS spacers keeping >= min_n_free N-free and >= min_c_free C-free
    residues beyond persistent polar H-bonds, capped at total tag length <= max_total_len.
    """
    tag_len = len(raw_tag_aa)
    if tag_len == 0:
        raise ValueError("raw_tag_aa is empty")
    if "C" in raw_tag_aa:
        raise ValueError(f"0-Cys violation in raw_tag_aa: {raw_tag_aa}")
    valid_hb = sorted({int(r) for r in hb_residues_1b if 1 <= int(r) <= tag_len})
    if not valid_hb:
        raise ValueError(f"No valid polar H-bond residues found in range [1..{tag_len}]: {hb_residues_1b}")

    lo, hi = valid_hb[0], valid_hb[-1]
    n_free = lo - 1
    c_free = tag_len - hi
    pad_n = max(0, min_n_free - n_free)
    pad_c = max(0, min_c_free - c_free)

    # Cap total padded tag length <= max_total_len (trim C first only if over cap, then N)
    overflow = (tag_len + pad_n + pad_c) - max_total_len
    trimmed = False
    if overflow > 0:
        trimmed = True
        cut_c = min(pad_c, overflow)
        pad_c -= cut_c
        overflow -= cut_c
        if overflow > 0:
            cut_n = min(pad_n, overflow)
            pad_n -= cut_n
            overflow -= cut_n
    if overflow > 0:
        raise ValueError(f"raw_tag_aa len={tag_len} exceeds max_total_len={max_total_len}")

    sp_n = _make_gs_spacer(pad_n)
    sp_c = _make_gs_spacer(pad_c)
    padded = sp_n + raw_tag_aa + sp_c
    assert len(padded) <= max_total_len, f"padded tag len {len(padded)} > {max_total_len}"
    assert "C" not in padded, f"Cys introduced in padded tag: {padded}"
    assert len(sp_n) == pad_n and len(sp_c) == pad_c
    info = {
        "hb_residues_1b": valid_hb,
        "hb_bounds_1b": [lo, hi],
        "n_free_native": n_free,
        "c_free_native": c_free,
        "pad_n": pad_n,
        "pad_c": pad_c,
        "n_free_final": n_free + pad_n,
        "c_free_final": c_free + pad_c,
        "trimmed_for_cap": trimmed,
        "padded_tag": padded,
        "padded_tag_len": len(padded),
    }
    return sp_n, sp_c, info


def read_dcd_frames(path: Path) -> tuple[Any, int, int]:
    """Pure-Python + NumPy CHARMM/OpenMM DCD reader returning (frames[T,N,3], natoms, nset)."""
    import numpy as np

    with open(path, "rb") as fh:
        def _rec() -> bytes | None:
            b = fh.read(4)
            if not b:
                return None
            n = struct.unpack("<i", b)[0]
            data = fh.read(n)
            tail = fh.read(4)
            if len(tail) < 4:
                raise ValueError(f"Truncated DCD record tail in {path}")
            n2 = struct.unpack("<i", tail)[0]
            if n != n2:
                raise ValueError(f"DCD record size mismatch in {path}: {n} != {n2}")
            return data

        hdr = _rec()
        if hdr is None or hdr[:4] != b"CORD":
            raise ValueError(f"Invalid DCD magic in {path}")
        nset = struct.unpack("<i", hdr[4:8])[0]
        has_unit_cell = struct.unpack("<i", hdr[44:48])[0] != 0
        _title = _rec()
        nat_rec = _rec()
        if nat_rec is None:
            raise ValueError(f"Missing DCD atom count in {path}")
        natoms = struct.unpack("<i", nat_rec)[0]
        frames = []
        while True:
            if has_unit_cell:
                uc = _rec()
                if uc is None:
                    break
            xb = _rec()
            if xb is None:
                break
            yb = _rec()
            zb = _rec()
            if yb is None or zb is None:
                raise ValueError(f"Incomplete coordinate frame in {path}")
            x = np.frombuffer(xb, dtype="<f4")
            y = np.frombuffer(yb, dtype="<f4")
            z = np.frombuffer(zb, dtype="<f4")
            if not (len(x) == len(y) == len(z) == natoms):
                raise ValueError(f"DCD atom count mismatch in {path}")
            frames.append(np.stack([x, y, z], axis=1))
        if not frames:
            raise ValueError(f"No frames parsed from DCD {path}")
        return np.asarray(frames, dtype=np.float32), int(natoms), int(nset)


def compute_md_tag_hb50(
    top_pdb: Path,
    dcd_path: Path,
    *,
    cutoff_A: float = 3.5,
    min_frac: float = 0.50,
    last_fraction: float = 0.50,
) -> tuple[list[int], dict[int, float]]:
    """Compute persistent polar N/O contacts (<= cutoff_A in >= min_frac of tail frames)."""
    import numpy as np
    from Bio.PDB import PDBParser

    frames, natoms, _nset = read_dcd_frames(dcd_path)
    parser = PDBParser(QUIET=True)
    struct_obj = parser.get_structure("top", str(top_pdb))
    atoms = list(struct_obj.get_atoms())
    if len(atoms) != natoms:
        raise ValueError(f"PDB/DCD atom mismatch: {len(atoms)} != {natoms} ({top_pdb} vs {dcd_path})")

    cat_idx: list[int] = []
    tag_by_res: dict[int, list[int]] = {}
    for i, atom in enumerate(atoms):
        el = (atom.element or "").strip().upper()
        if el not in POLAR_ELEMENTS:
            continue
        res = atom.get_parent()
        ch_id = res.get_parent().id
        if ch_id == "A":
            cat_idx.append(i)
        elif ch_id == "B":
            tag_by_res.setdefault(int(res.id[1]), []).append(i)

    if not cat_idx or not tag_by_res:
        raise ValueError(f"Missing chain A/B polar atoms in {top_pdb}")

    start_idx = max(0, int(len(frames) * (1.0 - last_fraction)))
    tail = frames[start_idx:]
    cut2 = cutoff_A * cutoff_A
    fracs: dict[int, float] = {}
    hb50: list[int] = []
    for rnum in sorted(tag_by_res):
        ti = tag_by_res[rnum]
        hits = 0
        for fr in tail:
            diff = fr[ti, None, :] - fr[None, cat_idx, :]
            if float(np.min(np.sum(diff * diff, axis=-1))) <= cut2:
                hits += 1
        frac = hits / len(tail)
        fracs[rnum] = round(frac, 4)
        if frac >= min_frac:
            hb50.append(rnum)
    return hb50, fracs


def compute_af3_tag_hbonds(cif_path: Path, *, cutoff_A: float = 3.5) -> list[int]:
    """Fallback polar N/O contact detector directly from an AF3 holo CIF."""
    import numpy as np
    from Bio.PDB import MMCIFParser

    parser = MMCIFParser(QUIET=True)
    struct_obj = parser.get_structure("holo", str(cif_path))
    model = next(struct_obj.get_models())
    cat_coords = [
        a.coord
        for r in model["A"]
        if r.id[0] == " "
        for a in r.get_atoms()
        if (a.element or "").strip().upper() in POLAR_ELEMENTS
    ]
    if not cat_coords:
        raise ValueError(f"No chain A polar atoms in {cif_path}")
    cat_xyz = np.asarray(cat_coords, dtype=np.float32)
    cut2 = cutoff_A * cutoff_A
    hb_res: list[int] = []
    for r in model["B"]:
        if r.id[0] != " ":
            continue
        t_coords = [
            a.coord
            for a in r.get_atoms()
            if (a.element or "").strip().upper() in POLAR_ELEMENTS
        ]
        if not t_coords:
            continue
        t_xyz = np.asarray(t_coords, dtype=np.float32)
        diff = t_xyz[:, None, :] - cat_xyz[None, :, :]
        if float(np.min(np.sum(diff * diff, axis=-1))) <= cut2:
            hb_res.append(int(r.id[1]))
    return hb_res


def extract_seqs_from_cif(cif_path: Path) -> tuple[str, str]:
    """Extract (chain_A_seq, chain_B_seq) from a 2-chain AF3 holo CIF."""
    from Bio.PDB import MMCIFParser

    parser = MMCIFParser(QUIET=True)
    struct_obj = parser.get_structure("holo", str(cif_path))
    model = next(struct_obj.get_models())
    seqs = []
    for ch_id in ("A", "B"):
        ch = model[ch_id]
        aa = []
        for r in ch:
            if r.id[0] != " ":
                continue
            code = THREE_TO_ONE.get(r.resname.upper())
            if code is None:
                raise ValueError(f"Non-standard residue {r.resname} in {cif_path} chain {ch_id}")
            aa.append(code)
        seqs.append("".join(aa))
    return seqs[0], seqs[1]


# ---------------------------------------------------------------------------
# Option-2 (+GS) construct builder & strict validators
# ---------------------------------------------------------------------------
def build_opt2_construct(
    catcher_aa: str,
    raw_tag_aa: str,
    spacer_n: str,
    spacer_c: str,
    k_cat_1b: int,
    e_cat_1b: int,
    d_cat_1b: int,
) -> dict[str, Any]:
    """Build PI-confirmed Option-2 (+GS) C3-SC and DLL4-ST sequences + 1-based ranges."""
    padded_tag = spacer_n + raw_tag_aa + spacer_c
    c3_seq = C3_N_PREFIX_OPT2 + catcher_aa + C3_LINKER + C3_CORE + C3_C_SUFFIX
    dll4_seq = DLL4_MATURE_CORE + DLL4_LINKER + padded_tag + DLL4_C_SUFFIX

    # Strict invariants
    assert len(C3_N_PREFIX_OPT2) == 10 and C3_N_PREFIX_OPT2 == "MHHHHHHSGS"
    assert len(C3_CORE) == 204
    assert len(DLL4_MATURE_CORE) == 376
    assert not re.search(r"\s", c3_seq) and not re.search(r"\s", dll4_seq)
    assert not (set(c3_seq) - STANDARD_20_AA), f"Non-std AA in C3-SC: {set(c3_seq) - STANDARD_20_AA}"
    assert not (set(dll4_seq) - STANDARD_20_AA), f"Non-std AA in DLL4-ST: {set(dll4_seq) - STANDARD_20_AA}"
    assert "C" not in catcher_aa, "0-Cys violation in catcher_aa"
    assert "C" not in padded_tag, "0-Cys violation in padded_tag"
    assert "C" not in C3_N_PREFIX_OPT2, "0-Cys violation in C3_N_PREFIX_OPT2"
    assert c3_seq.count("C") == C3_CORE.count("C"), "Unexpected Cys in C3-SC"
    assert dll4_seq.count("C") == DLL4_MATURE_CORE.count("C"), "Unexpected Cys in DLL4-ST"
    assert len(padded_tag) <= TAG_MAX_LEN, f"padded_tag len {len(padded_tag)} > {TAG_MAX_LEN}"
    assert c3_seq[8:10] == "GS", "Missing +GS N-spacer at A:9-10"

    c_start_1 = len(C3_N_PREFIX_OPT2) + 1  # 11
    c_end_1 = len(C3_N_PREFIX_OPT2) + len(catcher_aa)
    c3_core_start_0 = len(C3_N_PREFIX_OPT2) + len(catcher_aa) + len(C3_LINKER)
    c3_core_start_1 = c3_core_start_0 + 1
    c3_core_end_1 = c3_core_start_0 + len(C3_CORE)
    c3_c_his_start_1 = c3_core_end_1 + 1
    c3_c_his_end_1 = len(c3_seq)

    tag_total_start_1 = len(DLL4_MATURE_CORE) + len(DLL4_LINKER) + 1  # 379
    tag_core_start_1 = tag_total_start_1 + len(spacer_n)
    tag_core_end_1 = tag_core_start_1 + len(raw_tag_aa) - 1
    tag_total_end_1 = tag_total_start_1 + len(padded_tag) - 1
    dll4_c_his_start_1 = tag_total_end_1 + 1
    dll4_c_his_end_1 = len(dll4_seq)

    k_full_1 = len(C3_N_PREFIX_OPT2) + int(k_cat_1b)
    e_full_1 = len(C3_N_PREFIX_OPT2) + int(e_cat_1b)
    d_full_1 = tag_core_start_1 - 1 + int(d_cat_1b)

    assert c3_seq[k_full_1 - 1] == "K", f"K mismatch at A:{k_full_1} (got {c3_seq[k_full_1 - 1]})"
    assert c3_seq[e_full_1 - 1] == "E", f"E mismatch at A:{e_full_1} (got {c3_seq[e_full_1 - 1]})"
    assert dll4_seq[d_full_1 - 1] == "D", f"D mismatch at B:{d_full_1} (got {dll4_seq[d_full_1 - 1]})"

    a_n_his6 = list(range(2, 8))
    a_c_his6 = list(range(len(c3_seq) - 5, len(c3_seq) + 1))
    b_c_his6 = list(range(len(dll4_seq) - 5, len(dll4_seq) + 1))
    assert "".join(c3_seq[i - 1] for i in a_n_his6) == "HHHHHH"
    assert "".join(c3_seq[i - 1] for i in a_c_his6) == "HHHHHH"
    assert "".join(dll4_seq[i - 1] for i in b_c_his6) == "HHHHHH"

    spacer_n_range = [tag_total_start_1, tag_total_start_1 + len(spacer_n) - 1] if spacer_n else None
    spacer_c_range = [tag_core_end_1 + 1, tag_total_end_1] if spacer_c else None

    return {
        "c3_seq": c3_seq,
        "dll4_seq": dll4_seq,
        "c3_len": len(c3_seq),
        "dll4_len": len(dll4_seq),
        "total_len": len(c3_seq) + len(dll4_seq),
        "catcher_len": len(catcher_aa),
        "raw_tag": raw_tag_aa,
        "spacer_n": spacer_n,
        "spacer_c": spacer_c,
        "padded_tag": padded_tag,
        "padded_tag_len": len(padded_tag),
        "c3_cys_count": c3_seq.count("C"),
        "dll4_cys_count": dll4_seq.count("C"),
        "catcher_tag_cys_count": catcher_aa.count("C") + padded_tag.count("C"),
        "c3_core_start_0": c3_core_start_0,
        "ranges_1b": {
            "A_N_prefix": [1, 10],
            "A_N_his6": a_n_his6,
            "A_N_added_GS": [9, 10],
            "A_catcher": [c_start_1, c_end_1],
            "A_linker": [c_end_1 + 1, c_end_1 + 8],
            "A_C3_core": [c3_core_start_1, c3_core_end_1],
            "A_C_suffix": [c3_c_his_start_1, c3_c_his_end_1],
            "A_C_his6": a_c_his6,
            "B_DLL4_core": [1, 376],
            "B_linker": [377, 378],
            "B_tag_total": [tag_total_start_1, tag_total_end_1],
            "B_tag_core": [tag_core_start_1, tag_core_end_1],
            "B_spacer_n": spacer_n_range,
            "B_spacer_c": spacer_c_range,
            "B_C_suffix": [dll4_c_his_start_1, dll4_c_his_end_1],
            "B_C_his6": b_c_his6,
        },
        "triad_full_1b": {"K_A": k_full_1, "E_A": e_full_1, "D_B": d_full_1},
    }


def _extract_catcher_from_cmeta(cmeta: dict[str, Any]) -> str:
    r = cmeta["ranges_1b"]["A_catcher"]
    return str(cmeta["c3_seq"][r[0] - 1 : r[1]])


def _extract_triad_local_from_cmeta(cmeta: dict[str, Any]) -> tuple[int, int, int]:
    rng = cmeta["ranges_1b"]
    tri = cmeta["triad_full_1b"]
    k_loc = int(tri["K_A"]) - int(rng["A_catcher"][0]) + 1
    e_loc = int(tri["E_A"]) - int(rng["A_catcher"][0]) + 1
    d_loc = int(tri["D_B"]) - int(rng["B_tag_core"][0]) + 1
    return k_loc, e_loc, d_loc


def _summarize_existing_verdict(arec: dict[str, Any]) -> str:
    docked = sum(1 for s in arec.get("samples", []) if float(s.get("d_nz_cg_A", 999.0)) <= 4.5)
    b = arec.get("best_sample", {})
    ipsae = b.get("ipsae_catcher_tag", float("nan"))
    cl = b.get("clashes_lt2p2_total", -1)
    v = arec.get("verdict", "UNKNOWN")
    return f"docked={docked}/5 ipSAE={ipsae:.3f} cl={cl} ({v})"


def _short_id(cid: str) -> str:
    s = re.sub(r"^out_L\d+_gpu\d+_b\d+_inference_samples_w\d+_backfill_", "", cid)
    s = s.replace("_generated_prep_", "_")
    s = re.sub(r"^B\d+__w12a_armB_spy003_csec_helix_", "", s)
    s = re.sub(r"^L\d+_\d+_M23L_", "", s)
    return s


def load_tested_aa_registry(
    phase1_root: Path,
    opt2_root: Path,
    done_dir: Path,
) -> tuple[dict[tuple[str, str], dict[str, Any]], dict[str, dict[str, Any]], dict[str, dict[str, Any]]]:
    """Return `(aa_registry, p1_meta_by_name, opt2_meta_by_name)` excluding Spy controls."""
    aa_reg: dict[tuple[str, str], dict[str, Any]] = {}
    p1_meta_by_name: dict[str, dict[str, Any]] = {}
    opt2_meta_by_name: dict[str, dict[str, Any]] = {}

    p1_meta_p = phase1_root / "construct_meta.json"
    p1_an_p = phase1_root / "analysis.json"
    if p1_meta_p.is_file():
        p1_meta = json.loads(p1_meta_p.read_text(encoding="utf-8")).get("constructs", {})
        p1_an = (
            json.loads(p1_an_p.read_text(encoding="utf-8")).get("constructs", {})
            if p1_an_p.is_file()
            else {}
        )
        for name, cmeta in p1_meta.items():
            if name in CONTROL_NAMES:
                continue
            cat_aa = _extract_catcher_from_cmeta(cmeta)
            tag_aa = str(cmeta["raw_tag"])
            p1_meta_by_name[name] = cmeta
            arec = p1_an.get(name)
            aa_reg[(cat_aa, tag_aa)] = {
                "source": "phase1",
                "tested_name": name,
                "verdict": _summarize_existing_verdict(arec) if arec else "metadata_only",
                "phase1_verdict": _summarize_existing_verdict(arec) if arec else None,
                "opt2_verdict": None,
            }

    opt2_meta_p = opt2_root / "construct_meta.json"
    opt2_an_p = opt2_root / "analysis.json"
    if opt2_meta_p.is_file():
        opt2_meta = json.loads(opt2_meta_p.read_text(encoding="utf-8")).get("constructs", {})
        opt2_an = (
            json.loads(opt2_an_p.read_text(encoding="utf-8")).get("constructs", {})
            if opt2_an_p.is_file()
            else {}
        )
        for name, cmeta in opt2_meta.items():
            cat_aa = _extract_catcher_from_cmeta(cmeta)
            tag_aa = str(cmeta["raw_tag"])
            opt2_meta_by_name[name] = cmeta
            arec = opt2_an.get(name)
            vstr = _summarize_existing_verdict(arec) if arec else "metadata_only"
            prev = aa_reg.get((cat_aa, tag_aa))
            aa_reg[(cat_aa, tag_aa)] = {
                "source": "opt2_gs_rescues",
                "tested_name": name,
                "verdict": vstr,
                "phase1_verdict": prev["phase1_verdict"] if prev else None,
                "opt2_verdict": vstr,
            }

    if done_dir.is_dir():
        for d in sorted(done_dir.iterdir()):
            if not d.is_dir():
                continue
            meta_p = d / "meta.json"
            an_p = d / "analysis.json"
            if not meta_p.is_file() or not an_p.is_file():
                continue
            meta = json.loads(meta_p.read_text(encoding="utf-8"))
            arec = json.loads(an_p.read_text(encoding="utf-8"))
            key = (str(meta["catcher_aa"]), str(meta["raw_tag"]))
            vstr = _summarize_existing_verdict(arec)
            aa_reg[key] = {
                "source": "auto_queue_done",
                "tested_name": str(meta["catcher_id"]),
                "verdict": vstr,
                "phase1_verdict": aa_reg.get(key, {}).get("phase1_verdict"),
                "opt2_verdict": vstr,
            }

    return aa_reg, p1_meta_by_name, opt2_meta_by_name


def _find_fin_matching_dir(fin_dir: Path, cid: str) -> Path | None:
    if not fin_dir.is_dir():
        return None
    for entry in sorted(fin_dir.iterdir()):
        if not entry.is_dir() and not entry.is_symlink():
            continue
        target_name = os.path.basename(os.path.realpath(str(entry)))
        if target_name == cid or entry.name == cid:
            return entry
    return None


def _parse_triad_idx(val: Any) -> int:
    if isinstance(val, (list, tuple)) and len(val) >= 2:
        return int(val[1])
    return int(val)


def resolve_candidate(
    order_cand: dict[str, Any],
    manifest_by_cid: dict[str, dict[str, Any]],
    p1_meta_by_name: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Resolve `(catcher_aa, raw_tag_aa, triad, holo_cif)` cleanly without filtering on exit_cone."""
    cid = str(order_cand["catcher_id"])
    short = str(order_cand.get("name") or _short_id(cid))
    mc = manifest_by_cid.get(cid, {})
    p1m = p1_meta_by_name.get(short) or p1_meta_by_name.get(_short_id(cid))

    catcher_aa = str(mc.get("cseq") or "").strip()
    raw_tag_aa = str(mc.get("tseq") or "").strip()
    holo_cif = mc.get("work_input_cif")

    if (not catcher_aa or not raw_tag_aa) and p1m is not None:
        catcher_aa = catcher_aa or _extract_catcher_from_cmeta(p1m)
        raw_tag_aa = raw_tag_aa or str(p1m["raw_tag"])

    if (not catcher_aa or not raw_tag_aa) and holo_cif and Path(holo_cif).is_file():
        cif_a, cif_b = extract_seqs_from_cif(Path(holo_cif))
        catcher_aa = catcher_aa or cif_a
        raw_tag_aa = raw_tag_aa or cif_b

    if not catcher_aa or not raw_tag_aa:
        raise ValueError(f"Unable to resolve sequences for {cid} (short={short}, holo_cif={holo_cif})")

    if mc.get("lys") and mc.get("glu") and mc.get("asx"):
        k_loc = _parse_triad_idx(mc["lys"])
        e_loc = _parse_triad_idx(mc["glu"])
        d_loc = _parse_triad_idx(mc["asx"])
    elif order_cand.get("triad"):
        tr = order_cand["triad"]
        k_loc = _parse_triad_idx(tr["lys"])
        e_loc = _parse_triad_idx(tr["glu"])
        d_loc = _parse_triad_idx(tr["asx"])
    elif p1m is not None:
        k_loc, e_loc, d_loc = _extract_triad_local_from_cmeta(p1m)
    else:
        raise ValueError(f"Unable to resolve catalytic triad for {cid}")

    return {
        "catcher_id": cid,
        "short_name": short,
        "catcher_aa": catcher_aa,
        "raw_tag": raw_tag_aa,
        "k_cat_1b": k_loc,
        "e_cat_1b": e_loc,
        "d_cat_1b": d_loc,
        "holo_cif": str(holo_cif) if holo_cif else None,
        "chemistry": order_cand.get("chemistry"),
        "stage2_logit": (order_cand.get("stage2_score") or {}).get("logit"),
    }


def _load_cached_msa_bundle(cached_json_path: Path) -> tuple[str, list[dict[str, Any]], str, list[dict[str, Any]]]:
    cached = json.loads(cached_json_path.read_text(encoding="utf-8"))
    c3_cached = cached["sequences"][0]["protein"]
    dll4_cached = cached["sequences"][1]["protein"]
    assert len(c3_cached["sequence"]) == C3_CACHED_LEN
    assert len(dll4_cached["sequence"]) == DLL4_CACHED_LEN
    assert c3_cached["sequence"][C3_CACHED_CORE_START:C3_CACHED_CORE_END] == C3_CORE
    assert dll4_cached["sequence"][DLL4_CACHED_CORE_START:DLL4_CACHED_CORE_END] == DLL4_MATURE_CORE
    return (
        c3_cached["unpairedMsa"],
        c3_cached["templates"],
        dll4_cached["unpairedMsa"],
        dll4_cached["templates"],
    )


def build_af3_input_payload(
    job_name: str,
    built: dict[str, Any],
    msa_bundle: tuple[str, list[dict[str, Any]], str, list[dict[str, Any]]],
    *,
    seed: int = 101,
) -> tuple[dict[str, Any], dict[str, int]]:
    c3_raw_unp, c3_raw_tpls, dll4_raw_unp, dll4_raw_tpls = msa_bundle
    c3_seq = built["c3_seq"]
    dll4_seq = built["dll4_seq"]
    c3_core_start_0 = built["c3_core_start_0"]

    c3_unp = splice_a3m(c3_raw_unp, c3_seq, C3_CACHED_CORE_START, C3_CACHED_CORE_END, c3_core_start_0)
    c3_tpls = remap_templates(c3_raw_tpls, C3_CACHED_CORE_START, C3_CACHED_CORE_END, c3_core_start_0)
    dll4_unp = splice_a3m(dll4_raw_unp, dll4_seq, DLL4_CACHED_CORE_START, DLL4_CACHED_CORE_END, 0)
    dll4_tpls = remap_templates(dll4_raw_tpls, DLL4_CACHED_CORE_START, DLL4_CACHED_CORE_END, 0)

    n_c3_msa = verify_a3m_widths(c3_unp, len(c3_seq), f"{job_name}:C3_unp")
    n_dll4_msa = verify_a3m_widths(dll4_unp, len(dll4_seq), f"{job_name}:DLL4_unp")
    for ti, tpl in enumerate(c3_tpls):
        if not all(c3_core_start_0 <= q < c3_core_start_0 + len(C3_CORE) for q in tpl["queryIndices"]):
            raise AssertionError(f"{job_name}: C3 tpl[{ti}] leaked outside C3_CORE")
    for ti, tpl in enumerate(dll4_tpls):
        if not all(0 <= q < len(DLL4_MATURE_CORE) for q in tpl["queryIndices"]):
            raise AssertionError(f"{job_name}: DLL4 tpl[{ti}] leaked outside DLL4_CORE")

    payload = {
        "name": job_name,
        "modelSeeds": [int(seed)],
        "sequences": [
            {
                "protein": {
                    "id": ["A"],
                    "sequence": c3_seq,
                    "modifications": [],
                    "unpairedMsa": c3_unp,
                    "pairedMsa": "",
                    "templates": c3_tpls,
                }
            },
            {
                "protein": {
                    "id": ["B"],
                    "sequence": dll4_seq,
                    "modifications": [],
                    "unpairedMsa": dll4_unp,
                    "pairedMsa": "",
                    "templates": dll4_tpls,
                }
            },
        ],
        "bondedAtomPairs": [],
        "userCCD": None,
        "dialect": "alphafold3",
        "version": 2,
    }
    stats = {
        "n_c3_msa": n_c3_msa,
        "n_dll4_msa": n_dll4_msa,
        "n_c3_tpls": len(c3_tpls),
        "n_dll4_tpls": len(dll4_tpls),
    }
    return payload, stats


def make_job_name(cid: str) -> str:
    slug = re.sub(r"[^a-z0-9_]+", "_", _short_id(cid).lower()).strip("_")
    return f"dll4c3_{slug}_ngs"


def _resolve_tag_hbonds_for_candidate(
    resolved: dict[str, Any],
    fin_dir: Path,
) -> tuple[list[int], str, dict[int, float] | None]:
    cid = resolved["catcher_id"]
    fin_match = _find_fin_matching_dir(fin_dir, cid)
    if fin_match is not None:
        top_pdb = fin_match / "md_trajs" / "b1_rep1_top.pdb"
        dcd_path = fin_match / "md_trajs" / "b1_rep1.dcd"
        if top_pdb.is_file() and dcd_path.is_file():
            try:
                hb50, fracs = compute_md_tag_hb50(top_pdb, dcd_path)
                if hb50:
                    return hb50, f"md_b1_rep1_hb50:{dcd_path}", fracs
            except Exception as exc:
                _log(f"WARN MD hb50 parse failed for {cid} ({exc}); falling back to AF3 CIF.")
    holo_cif = resolved.get("holo_cif")
    if holo_cif and Path(holo_cif).is_file():
        hb = compute_af3_tag_hbonds(Path(holo_cif))
        return hb, f"af3_holo_cif:{holo_cif}", None
    raise FileNotFoundError(f"Neither MD b1_rep1.dcd nor AF3 holo_cif available to compute tag H-bonds for {cid}")


# ---------------------------------------------------------------------------
# Sync Mode
# ---------------------------------------------------------------------------
def _read_disabled_sentinel(queue_root: Path) -> dict[str, Any] | None:
    """Return a disabled-status payload if `<queue_root>/DISABLED` exists, else None."""
    sentinel = queue_root / "DISABLED"
    if not sentinel.is_file():
        return None
    try:
        reason = sentinel.read_text(encoding="utf-8").strip()
    except OSError as exc:
        reason = f"DISABLED sentinel present (unreadable: {exc})"
    if not reason:
        reason = f"DISABLED sentinel present at {sentinel}"
    return {
        "status": "disabled_by_pi_policy",
        "reason": reason,
        "n_enqueued": 0,
        "n_ran": 0,
    }


def sync_queue(
    *,
    order_json: Path = DEFAULT_ORDER_JSON,
    manifest_json: Path = DEFAULT_MANIFEST_JSON,
    phase1_root: Path = DEFAULT_PHASE1_ROOT,
    opt2_root: Path = DEFAULT_OPT2_ROOT,
    cached_data_json: Path = DEFAULT_CACHED_DATA_JSON,
    queue_root: Path = DEFAULT_QUEUE_ROOT,
    fin_dir: Path = DEFAULT_FIN_DIR,
    write_af3_json: bool = True,
) -> dict[str, Any]:
    """Scan order_ready_candidates_v311.json, AA-deduplicate, and enqueue untested finalists."""
    disabled = _read_disabled_sentinel(queue_root)
    if disabled is not None:
        return {**disabled, "enqueued_cids": [], "dispositions": []}
    pending_dir = queue_root / "pending"
    running_dir = queue_root / "running"
    done_dir = queue_root / "done"
    for d in (pending_dir, running_dir, done_dir):
        d.mkdir(parents=True, exist_ok=True)

    order_doc = json.loads(order_json.read_text(encoding="utf-8"))
    candidates = [
        c for c in order_doc.get("candidates", []) if c.get("order_lock_recommended") is True
    ]
    manifest_doc = json.loads(manifest_json.read_text(encoding="utf-8")) if manifest_json.is_file() else {"candidates": []}
    manifest_by_cid = {str(c.get("catcher_id")): c for c in manifest_doc.get("candidates", []) if c.get("catcher_id")}

    aa_reg, p1_meta_by_name, _opt2_meta_by_name = load_tested_aa_registry(phase1_root, opt2_root, done_dir)
    seen_order_aa: dict[tuple[str, str], tuple[int, str]] = {}
    msa_bundle = None

    dispositions: list[dict[str, Any]] = []
    enqueued_cids: list[str] = []

    for rank, oc in enumerate(candidates, 1):
        cid = str(oc["catcher_id"])
        resolved = resolve_candidate(oc, manifest_by_cid, p1_meta_by_name)
        aa_key = (resolved["catcher_aa"], resolved["raw_tag"])

        # 1. Canonical AA duplicate against an earlier entry in order_ready (e.g. #09 == #07, #10 == #03)
        if aa_key in seen_order_aa:
            orig_rank, orig_cid = seen_order_aa[aa_key]
            dispositions.append({
                "rank": rank,
                "catcher_id": cid,
                "short_name": resolved["short_name"],
                "status": "skipped_aa_duplicate",
                "duplicate_of_rank": orig_rank,
                "duplicate_of_cid": orig_cid,
            })
            continue
        seen_order_aa[aa_key] = (rank, cid)

        # 2. Already tested in Phase 1, Option-2 (+GS), or auto_queue done/
        if aa_key in aa_reg:
            reg_info = aa_reg[aa_key]
            dispositions.append({
                "rank": rank,
                "catcher_id": cid,
                "short_name": resolved["short_name"],
                "status": "already_tested",
                "source": reg_info["source"],
                "tested_name": reg_info["tested_name"],
                "verdict": reg_info["verdict"],
                "phase1_verdict": reg_info.get("phase1_verdict"),
                "opt2_verdict": reg_info.get("opt2_verdict"),
            })
            continue

        # 3. Already queued / running (idempotent re-sync)
        pending_meta_p = pending_dir / f"{cid}.meta.json"
        pending_json_p = pending_dir / f"{cid}.json"
        running_meta_p = running_dir / f"{cid}.meta.json"
        if pending_meta_p.is_file() or running_meta_p.is_file():
            st = "already_running" if running_meta_p.is_file() else "already_queued"
            existing_meta = json.loads(
                (running_meta_p if running_meta_p.is_file() else pending_meta_p).read_text(encoding="utf-8")
            )
            dispositions.append({
                "rank": rank,
                "catcher_id": cid,
                "short_name": resolved["short_name"],
                "status": st,
                "staged_json": str(pending_json_p if pending_json_p.is_file() else existing_meta.get("json_path")),
                "spacer_n": existing_meta.get("spacer_n"),
                "spacer_c": existing_meta.get("spacer_c"),
                "padded_tag": existing_meta.get("padded_tag"),
                "c3_len": existing_meta.get("c3_len"),
                "dll4_len": existing_meta.get("dll4_len"),
            })
            continue

        # 4. New unique untested finalist -> compute Spy-matched spacers & stage Option-2 (+GS) JSON
        hb_res, hb_source, hb_fracs = _resolve_tag_hbonds_for_candidate(resolved, fin_dir)
        sp_n, sp_c, sp_info = compute_spy_matched_spacers(resolved["raw_tag"], hb_res)
        built = build_opt2_construct(
            resolved["catcher_aa"],
            resolved["raw_tag"],
            sp_n,
            sp_c,
            resolved["k_cat_1b"],
            resolved["e_cat_1b"],
            resolved["d_cat_1b"],
        )
        job_name = make_job_name(cid)
        msa_stats: dict[str, int] = {}
        json_size_mb: float | None = None
        if write_af3_json:
            if msa_bundle is None:
                msa_bundle = _load_cached_msa_bundle(cached_data_json)
            payload, msa_stats = build_af3_input_payload(job_name, built, msa_bundle, seed=101)
            _atomic_write_json(pending_json_p, payload, indent=None)
            json_size_mb = round(pending_json_p.stat().st_size / 1e6, 2)

        meta = {
            "order_rank": rank,
            "catcher_id": cid,
            "short_name": resolved["short_name"],
            "job_name": job_name,
            "json_path": str(pending_json_p),
            "json_size_MB": json_size_mb,
            "enqueued_utc": _utc_now(),
            "c3_n_prefix": C3_N_PREFIX_OPT2,
            "catcher_aa": resolved["catcher_aa"],
            "raw_tag": resolved["raw_tag"],
            "triad_local_1b": {
                "K": resolved["k_cat_1b"],
                "E": resolved["e_cat_1b"],
                "D": resolved["d_cat_1b"],
            },
            "hb_source": hb_source,
            "hb_fracs": hb_fracs,
            "spacer_info": sp_info,
            "msa_stats": msa_stats,
            "chemistry": resolved.get("chemistry"),
            "stage2_logit": resolved.get("stage2_logit"),
            "gates_version": order_doc.get("gates_version"),
            "gates_sha256": order_doc.get("gates_sha256"),
            **built,
        }
        _atomic_write_json(pending_meta_p, meta)
        enqueued_cids.append(cid)
        dispositions.append({
            "rank": rank,
            "catcher_id": cid,
            "short_name": resolved["short_name"],
            "status": "enqueued",
            "job_name": job_name,
            "staged_json": str(pending_json_p),
            "json_size_MB": json_size_mb,
            "c3_len": built["c3_len"],
            "dll4_len": built["dll4_len"],
            "spacer_n": sp_n,
            "raw_tag": resolved["raw_tag"],
            "spacer_c": sp_c,
            "padded_tag": built["padded_tag"],
            "padded_tag_len": built["padded_tag_len"],
            "catcher_tag_cys_count": built["catcher_tag_cys_count"],
            "hb_source": hb_source,
            "hb_bounds_1b": sp_info["hb_bounds_1b"],
            "triad_full_1b": built["triad_full_1b"],
        })
        _log(
            f"ENQUEUED #{rank:02d} {resolved['short_name']} | A={built['c3_len']} B={built['dll4_len']} | "
            f"tag={sp_n or '-'}+{resolved['raw_tag']}+{sp_c or '-'} ({built['padded_tag_len']}aa, 0-Cys) | "
            f"hb={sp_info['hb_bounds_1b']} ({hb_source.split(':')[0]}) -> {pending_json_p.name}"
        )

    summary = {
        "synced_utc": _utc_now(),
        "order_json": str(order_json),
        "n_order_locked": len(candidates),
        "n_enqueued": len(enqueued_cids),
        "enqueued_cids": enqueued_cids,
        "dispositions": dispositions,
    }
    _atomic_write_json(queue_root / "last_sync.json", summary)
    return summary


# ---------------------------------------------------------------------------
# GPU Execution, Scoring, PyMOL Rendering & Notification
# ---------------------------------------------------------------------------
def _query_free_vram_mib(gpu_device: int) -> int:
    proc = subprocess.run(
        ["nvidia-smi", f"--id={int(gpu_device)}", "--query-gpu=memory.free", "--format=csv,noheader,nounits"],
        capture_output=True,
        text=True,
        check=True,
        timeout=15,
    )
    return int(float(proc.stdout.strip().splitlines()[0].strip()))


def _wait_for_vram(gpu_device: int, min_free_mib: int, label: str, timeout_s: float = VRAM_WAIT_TIMEOUT_SEC) -> int:
    deadline = time.monotonic() + timeout_s
    attempt = 0
    while not _STOP_REQUESTED:
        free_mib = _query_free_vram_mib(gpu_device)
        if free_mib >= min_free_mib:
            if attempt > 0:
                _log(f"[VRAM-GUARD] {label}: gpu:{gpu_device} recovered to {free_mib} MiB free.")
            return free_mib
        attempt += 1
        if time.monotonic() >= deadline:
            raise TimeoutError(f"gpu:{gpu_device} free VRAM {free_mib} MiB < {min_free_mib} MiB after {timeout_s:.0f}s")
        if attempt == 1 or attempt % 10 == 0:
            _log(f"[VRAM-GUARD] {label}: gpu:{gpu_device} free={free_mib} MiB < {min_free_mib} MiB (waiting {int(VRAM_POLL_SEC)}s)...")
        time.sleep(VRAM_POLL_SEC)
    raise SystemExit(143)


def _run_af3_single(json_path: Path, pred_out_dir: Path, job_name: str, gpu_device: int, done_flag: Path) -> None:
    if done_flag.is_file():
        _log(f"[SKIP] AF3 already completed: {done_flag}")
        return
    _wait_for_vram(gpu_device, MIN_FREE_VRAM_MIB, job_name)
    pred_out_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="dll4c3_af3_in_") as tmp_in:
        link_p = Path(tmp_in) / json_path.name
        os.symlink(str(json_path.resolve()), str(link_p))
        env = dict(os.environ)
        env["PATH"] = f"{AF3_PY.parent}:{env.get('PATH', '')}"
        env["CUDA_VISIBLE_DEVICES"] = str(int(gpu_device))
        env["TMPDIR"] = "<DATA_ROOT>/tmp" if Path("<DATA_ROOT>/tmp").is_dir() else env.get("TMPDIR", "/tmp")
        env["JAX_COMPILATION_CACHE_DIR"] = str(AF3_JAX_CACHE)
        env["JAX_PERSISTENT_CACHE_MIN_COMPILE_TIME_SECS"] = "0"
        env["XLA_PYTHON_CLIENT_PREALLOCATE"] = "false"
        env["XLA_PYTHON_CLIENT_MEM_FRACTION"] = "0.65"
        cmd = [
            str(AF3_PY),
            str(AF3_SCRIPT),
            f"--input_dir={tmp_in}",
            f"--output_dir={pred_out_dir}",
            f"--model_dir={AF3_MODEL_DIR}",
            f"--jax_compilation_cache_dir={AF3_JAX_CACHE}",
            "--norun_data_pipeline",
            "--run_inference",
            "--num_diffusion_samples=5",
            "--force_output_dir=true",
            "--gpu_device=0",
            "--buckets=512,768,1024",
        ]
        _log(f"START AF3 1x5 for {job_name} on gpu:{gpu_device}")
        t0 = time.monotonic()
        rc, _out, err = _run_subprocess_pg(cmd, env=env, timeout_s=AF3_TIMEOUT_SEC)
        wall = time.monotonic() - t0
        if rc != 0:
            raise RuntimeError(f"AF3 failed rc={rc} for {job_name} after {wall:.1f}s: {err}")
        _log(f"DONE  AF3 1x5 for {job_name} in {wall:.1f}s")
    _atomic_write_text(done_flag, f"rc=0\nwall_sec={wall:.2f}\nutc={_utc_now()}\n")


def _analyze_done_job(meta: dict[str, Any], pred_dir: Path, phase1_root: Path, out_json: Path) -> dict[str, Any]:
    """Run exact Phase-1/Opt-2 parity 5-sample analysis and write analysis.json."""
    sys.path.insert(0, str(phase1_root / "bin"))
    import analyze_results as p1_an  # noqa: E402
    import numpy as np

    p1_analysis = json.loads((phase1_root / "analysis.json").read_text(encoding="utf-8"))
    ref_sasa_best = p1_analysis["controls_ref"]["his6_sasa_best"]
    ref_sasa_mean = p1_analysis["controls_ref"]["his6_sasa_mean5"]

    job_dir = pred_dir / meta["job_name"]
    if not job_dir.is_dir():
        raise FileNotFoundError(f"Missing AF3 output dir: {job_dir}")
    sample_dirs = sorted(job_dir.glob("seed-*_sample-*"))
    if len(sample_dirs) != 5:
        raise RuntimeError(f"{meta['job_name']}: expected 5 AF3 samples, got {len(sample_dirs)}")

    samples_data = []
    with tempfile.TemporaryDirectory(prefix="dll4c3_auto_sasa_") as td:
        tmp_dir = Path(td)
        for sd in sample_dirs:
            cif = sd / "model.cif"
            conf = sd / "confidences.json"
            summ = sd / "summary_confidences.json"
            if not cif.exists():
                cif = next(sd.glob("*_model.cif"))
                conf = next(x for x in sd.glob("*_confidences.json") if "summary_confidences" not in x.name)
                summ = next(sd.glob("*_summary_confidences.json"))
            samples_data.append(p1_an.analyze_sample(cif, conf, summ, meta, tmp_dir, f"{meta['short_name']}_{sd.name}"))

    def _mean(key: str) -> float:
        vals = [s[key] for s in samples_data if not math.isnan(s[key])]
        return round(float(np.mean(vals)), 3) if vals else float("nan")

    his6_mean: dict[str, Any] = {}
    for hname in ("C3_N_His6", "C3_C_His6", "DLL4_C_His6"):
        his6_mean[hname] = {
            "sasa_A2_mean": round(float(np.mean([s["his6"][hname]["sasa_A2"] for s in samples_data])), 1),
            "pct_vs_iso_mean": round(float(np.mean([s["his6"][hname]["pct_vs_iso"] for s in samples_data])), 1),
            "hb_to_catcher_mean": round(float(np.mean([s["his6"][hname]["hb_to_catcher"] for s in samples_data])), 2),
            "min_d_catcher_mean": round(float(np.mean([s["his6"][hname]["min_d_catcher_A"] for s in samples_data])), 2),
        }

    m5 = {
        "ranking_score": _mean("ranking_score"),
        "pair_iptm_AB": _mean("pair_iptm_AB"),
        "ipsae_catcher_tag": _mean("ipsae_catcher_tag"),
        "plddt_catcher": _mean("plddt_catcher"),
        "plddt_tag_core": _mean("plddt_tag_core"),
        "d_nz_cg_A": _mean("d_nz_cg_A"),
        "d_glu_lys_A": _mean("d_glu_lys_A"),
        "d_glu_asp_cg_A": _mean("d_glu_asp_cg_A"),
        "clashes_lt2p2_total": _mean("clashes_lt2p2_total"),
        "min_d_cat_dll4_A": _mean("min_d_cat_dll4_A"),
        "min_d_cat_c3_A": _mean("min_d_cat_c3_A"),
        "docked_count_le4p5": sum(1 for s in samples_data if s["d_nz_cg_A"] <= 4.5),
        "his6": his6_mean,
    }
    best = max(samples_data, key=lambda r: r["ranking_score"])
    docked_n = m5["docked_count_le4p5"]

    flags: list[str] = []
    if best["d_nz_cg_A"] > 4.5:
        flags.append(f"HIGH_dKD({best['d_nz_cg_A']:.2f})")
    if best["clashes_lt2p2_total"] > 0:
        flags.append(f"CLASH({best['clashes_lt2p2_total']})")
    if best["ipsae_catcher_tag"] < 0.60:
        flags.append(f"LOW_ipSAE({best['ipsae_catcher_tag']:.2f})")

    for hname in ("C3_N_His6", "C3_C_His6", "DLL4_C_His6"):
        pb = 100.0 * best["his6"][hname]["sasa_A2"] / ref_sasa_best[hname]
        pm = 100.0 * m5["his6"][hname]["sasa_A2_mean"] / ref_sasa_mean[hname]
        best["his6"][hname]["pct_vs_spy_ctrl"] = round(pb, 1)
        m5["his6"][hname]["pct_vs_spy_ctrl_mean"] = round(pm, 1)
        if pm < 50.0:
            flags.append(f"BURIED_{hname}({pm:.0f}%)")
        if m5["his6"][hname]["hb_to_catcher_mean"] >= 2.0 or best["his6"][hname]["hb_to_catcher"] >= 3:
            flags.append(f"HB_CAT_{hname}({best['his6'][hname]['hb_to_catcher']})")
        elif best["his6"][hname]["min_d_catcher_A"] < 3.0:
            flags.append(f"NEAR_CAT_{hname}({best['his6'][hname]['min_d_catcher_A']:.1f}A)")

    verdict = "PASS" if not flags else "FLAG:" + ";".join(flags)
    pass_label = f"PASS {docked_n}/5" if docked_n >= 1 else "FAIL 0/5"
    rec = {
        "catcher_id": meta["catcher_id"],
        "short_name": meta["short_name"],
        "job_name": meta["job_name"],
        "analyzed_utc": _utc_now(),
        "controls_ref_source": str(phase1_root / "analysis.json"),
        "c3_n_prefix": meta["c3_n_prefix"],
        "spacer_n": meta["spacer_n"],
        "spacer_c": meta["spacer_c"],
        "padded_tag": meta["padded_tag"],
        "padded_tag_len": meta["padded_tag_len"],
        "docked_count_le4p5": docked_n,
        "pass_label": pass_label,
        "verdict": verdict,
        "flags": flags,
        "best_sample": best,
        "mean_5": m5,
        "samples": samples_data,
    }
    _atomic_write_json(out_json, rec)
    return rec


def _build_temp_pse_path(pse_path: Path) -> Path:
    """Return an atomic temp path ending in `.pse` (PyMOL rejects `.tmp` export suffixes)."""
    return pse_path.with_name(f".{pse_path.stem}.building.pse")


def _render_pymol_pse(meta: dict[str, Any], analysis: dict[str, Any], pse_path: Path) -> dict[str, Any]:
    """Render & reload-verify a 5-sample PyMOL `.pse` matching Opt-2 styling."""
    pse_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_pse_path = _build_temp_pse_path(pse_path)
    helper_code = r"""
import json, sys, traceback
from pathlib import Path
import pymol
from pymol import cmd

meta = json.loads(Path(sys.argv[1]).read_text())
arec = json.loads(Path(sys.argv[2]).read_text())
pse_p = Path(sys.argv[3])
tmp_pse = Path(sys.argv[4])
verify_p = Path(sys.argv[5])

def _range_expr(p): return f"{p[0]}-{p[1]}"
def _resi_expr(ns): return "+".join(str(x) for x in ns)

def _style(obj, rng, tri, prefix):
    sel_c3 = f"{prefix}_C3_core"
    sel_dll4 = f"{prefix}_DLL4_core"
    sel_cat = f"{prefix}_Catcher"
    sel_tag = f"{prefix}_Tag_core"
    sel_la = f"{prefix}_C3_linker"
    sel_lb = f"{prefix}_DLL4_linker"
    sel_nh = f"{prefix}_C3_N_His6"
    sel_ch = f"{prefix}_C3_C_His6"
    sel_bh = f"{prefix}_DLL4_C_His6"
    sel_tk = f"{prefix}_Cat_Lys"
    sel_te = f"{prefix}_Cat_Glu"
    sel_td = f"{prefix}_Cat_Asp"
    cmd.select(sel_c3, f"({obj}) and chain A and resi {_range_expr(rng['A_C3_core'])}")
    cmd.select(sel_dll4, f"({obj}) and chain B and resi {_range_expr(rng['B_DLL4_core'])}")
    cmd.select(sel_cat, f"({obj}) and chain A and resi {_range_expr(rng['A_catcher'])}")
    cmd.select(sel_tag, f"({obj}) and chain B and resi {_range_expr(rng['B_tag_core'])}")
    cmd.select(sel_la, f"({obj}) and chain A and resi {_range_expr(rng['A_linker'])}")
    cmd.select(sel_lb, f"({obj}) and chain B and resi {_range_expr(rng['B_linker'])}")
    cmd.select(sel_nh, f"({obj}) and chain A and resi {_resi_expr(rng['A_N_his6'])}")
    cmd.select(sel_ch, f"({obj}) and chain A and resi {_resi_expr(rng['A_C_his6'])}")
    cmd.select(sel_bh, f"({obj}) and chain B and resi {_resi_expr(rng['B_C_his6'])}")
    cmd.select(sel_tk, f"({obj}) and chain A and resi {tri['K_A']}")
    cmd.select(sel_te, f"({obj}) and chain A and resi {tri['E_A']}")
    cmd.select(sel_td, f"({obj}) and chain B and resi {tri['D_B']}")
    cmd.hide("everything", obj)
    cmd.show("cartoon", obj)
    cmd.color("gray80", sel_c3)
    cmd.color("palegreen", sel_dll4)
    cmd.color("marine", sel_cat)
    cmd.color("warmpink", sel_tag)
    cmd.color("white", f"{sel_la} or {sel_lb}")
    sp_parts = []
    if rng.get("A_N_added_GS"):
        sp_parts.append(f"(chain A and resi {_range_expr(rng['A_N_added_GS'])})")
    b_sp = []
    if rng.get("B_spacer_n"):
        b_sp.extend(range(rng["B_spacer_n"][0], rng["B_spacer_n"][1] + 1))
    if rng.get("B_spacer_c"):
        b_sp.extend(range(rng["B_spacer_c"][0], rng["B_spacer_c"][1] + 1))
    if b_sp:
        sp_parts.append(f"(chain B and resi {_resi_expr(b_sp)})")
    if sp_parts:
        sel_sp = f"{prefix}_Added_Spacers"
        cmd.select(sel_sp, f"({obj}) and (" + " or ".join(sp_parts) + ")")
        cmd.show("sticks", sel_sp)
        cmd.color("yellow", sel_sp)
    all_his = f"{sel_nh} or {sel_ch} or {sel_bh}"
    cmd.show("sticks", all_his)
    cmd.color("magenta", all_his)
    cmd.show("surface", all_his)
    cmd.set("surface_color", "magenta", obj)
    cmd.set("transparency", 0.55, obj)
    cmd.show("sticks", f"{sel_tk} or {sel_te} or {sel_td}")
    cmd.color("red", sel_tk)
    cmd.color("blue", sel_te)
    cmd.color("yellow", sel_td)
    hb = f"{prefix}_hb_tag_cat"
    cmd.distance(hb, sel_tag, sel_cat, cutoff=3.5, mode=2)
    cmd.color("cyan", hb)
    cmd.hide("labels", hb)

try:
    pymol.finish_launching(["pymol", "-cq"])
    cmd.reinitialize()
    cmd.bg_color("white")
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("stick_radius", 0.20)
    cmd.set("dash_radius", 0.09)

    rng = meta["ranges_1b"]
    tri = meta["triad_full_1b"]
    best_cif = arec["best_sample"]["cif_path"]
    name = meta["short_name"]
    ref_sel = None
    for si, srec in enumerate(arec["samples"]):
        is_best = (srec["cif_path"] == best_cif)
        s_lbl = srec["sample"].split("_")[-1]
        obj = f"{name}_{s_lbl}" + ("_BEST" if is_best else "")
        cmd.load(srec["cif_path"], obj)
        if si == 0:
            ref_sel = f"({obj}) and chain A and resi {_range_expr(rng['A_catcher'])} and name CA"
        else:
            cmd.super(f"({obj}) and chain A and resi {_range_expr(rng['A_catcher'])} and name CA", ref_sel)
        _style(obj, rng, tri, s_lbl)
        if not is_best:
            cmd.disable(obj)
            cmd.disable(f"{s_lbl}_hb_tag_cat")
        cmd.deselect()

    cmd.zoom(f"chain A and resi {_range_expr(rng['A_catcher'])}", buffer=16)
    if not str(tmp_pse).endswith(".pse"):
        raise ValueError(f"Temp PSE path must end with .pse, got {tmp_pse}")
    cmd.save(str(tmp_pse))
    tmp_pse.replace(pse_p)

    cmd.reinitialize()
    cmd.load(str(pse_p))
    objs = cmd.get_object_list()
    n_atoms = cmd.count_atoms("all")
    fsize = pse_p.stat().st_size
    ok = (len(objs) >= 5 and n_atoms > 10000 and fsize > 100000)
    payload = {"ok": ok, "objs": len(objs), "atoms": n_atoms, "bytes": fsize}
    verify_p.write_text(json.dumps(payload), encoding="utf-8")
    print("PYMOL_VERIFY:" + json.dumps(payload), flush=True)
    if not ok:
        sys.exit(2)
except Exception as exc:
    traceback.print_exc(file=sys.stderr)
    sys.stderr.flush()
    if tmp_pse.exists():
        try:
            tmp_pse.unlink()
        except OSError:
            pass
    sys.exit(2)
"""
    with tempfile.TemporaryDirectory(prefix="dll4c3_pymol_") as td:
        mp = Path(td) / "meta.json"
        ap = Path(td) / "analysis.json"
        vp = Path(td) / "verify.json"
        hp = Path(td) / "render_pse.py"
        mp.write_text(json.dumps(meta), encoding="utf-8")
        ap.write_text(json.dumps(analysis), encoding="utf-8")
        hp.write_text(helper_code, encoding="utf-8")
        rc, out, err = _run_subprocess_pg(
            [str(PY_PYMOL), str(hp), str(mp), str(ap), str(pse_path), str(tmp_pse_path), str(vp)],
            timeout_s=PYMOL_TIMEOUT_SEC,
            capture=True,
        )
        if rc != 0:
            raise RuntimeError(f"PyMOL render failed rc={rc}: {(out + err)[-1200:]}")
        if vp.is_file():
            v = json.loads(vp.read_text(encoding="utf-8"))
            if not v.get("ok"):
                raise RuntimeError(f"PyMOL reload verification failed: {v}")
            return v
        for line in out.splitlines():
            if line.startswith("PYMOL_VERIFY:"):
                v = json.loads(line[len("PYMOL_VERIFY:") :])
                if not v.get("ok"):
                    raise RuntimeError(f"PyMOL reload verification failed: {v}")
                return v
    raise RuntimeError(f"Missing PYMOL_VERIFY marker (out={out[-300:]!r}, err={err[-300:]!r})")


def _symlink_into_fin(pse_path: Path, fin_dir: Path, cid: str) -> str | None:
    match_dir = _find_fin_matching_dir(fin_dir, cid)
    if match_dir is None:
        return None
    link_p = match_dir / pse_path.name
    rel_target = os.path.relpath(str(pse_path), str(match_dir))
    if link_p.is_symlink() or link_p.exists():
        link_p.unlink()
    os.symlink(rel_target, str(link_p))
    return f"deliverables/pymol/fin/{match_dir.name}/{pse_path.name}"


def ring_df_vmlinux_alarm(note: dict[str, Any]) -> tuple[int, str]:
    title = f"DLL4-C3 (+GS) {note['pass_label']}: {note['short_name']}"
    loc = note.get("fin_symlink") or note.get("pse_path") or ""
    body = (
        f"ipSAE={note.get('ipsae_best', 'n/a')} | clashes={note.get('clashes_best', 'n/a')} | "
        f"dKD={note.get('d_nz_cg_best', 'n/a')}A | {note.get('verdict', '')} | {loc}"
    )
    remote_cmd = (
        f"{ALARM_SOUND_CMD} && "
        f'(export DBUS_SESSION_BUS_ADDRESS="unix:path=/run/user/$(id -u)/bus"; '
        f"command -v notify-send >/dev/null 2>&1 && "
        f"notify-send -u critical {shlex.quote(title)} {shlex.quote(body)} >/dev/null 2>&1 || true)"
    )
    cmd = ["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=6", ALARM_HOST, remote_cmd]
    rc, _out, err = _run_subprocess_pg(cmd, timeout_s=25, capture=True)
    return rc, err.strip()


def run_pending(
    *,
    queue_root: Path = DEFAULT_QUEUE_ROOT,
    phase1_root: Path = DEFAULT_PHASE1_ROOT,
    pymol_out_dir: Path = DEFAULT_PYMOL_OUT_DIR,
    fin_dir: Path = DEFAULT_FIN_DIR,
    gpu_device: int = 0,
    try_alarm: bool = True,
) -> dict[str, Any]:
    disabled = _read_disabled_sentinel(queue_root)
    if disabled is not None:
        return {**disabled, "completed": [], "failed": []}
    pending_dir = queue_root / "pending"
    running_dir = queue_root / "running"
    done_dir = queue_root / "done"
    failed_dir = queue_root / "failed"
    for d in (pending_dir, running_dir, done_dir, failed_dir, pymol_out_dir):
        d.mkdir(parents=True, exist_ok=True)

    lock_p = queue_root / ".run.lock"
    with open(lock_p, "a+", encoding="utf-8") as lfh:
        try:
            fcntl.flock(lfh.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            _log("Another dll4_c3_auto_queue --run-pending is active; skipping.")
            return {"status": "locked_busy", "completed": [], "failed": []}

        # Requeue any stale running/ items left by an unexpected crash
        for rmeta in sorted(running_dir.glob("*.meta.json")):
            cid = rmeta.name[: -len(".meta.json")]
            os.replace(rmeta, pending_dir / rmeta.name)
            rjson = running_dir / f"{cid}.json"
            if rjson.is_file():
                os.replace(rjson, pending_dir / rjson.name)

        meta_files = sorted(
            pending_dir.glob("*.meta.json"),
            key=lambda p: (
                int(json.loads(p.read_text(encoding="utf-8")).get("order_rank", 9999)),
                p.name,
            ),
        )
        if not meta_files:
            return {"status": "empty", "completed": [], "failed": []}

        completed: list[dict[str, Any]] = []
        failed: list[dict[str, Any]] = []
        for pm in meta_files:
            if _STOP_REQUESTED:
                break
            cid = pm.name[: -len(".meta.json")]
            pj = pending_dir / f"{cid}.json"
            meta = json.loads(pm.read_text(encoding="utf-8"))
            job_dir = done_dir / cid
            job_dir.mkdir(parents=True, exist_ok=True)

            # Move metadata/JSON to running/
            rm = running_dir / pm.name
            rj = running_dir / pj.name
            os.replace(pm, rm)
            if pj.is_file():
                os.replace(pj, rj)
                meta["json_path"] = str(rj)
            _atomic_write_json(job_dir / "meta.json", meta)

            pred_dir = job_dir / "preds"
            done_af3 = job_dir / ".done_af3"
            done_an = job_dir / ".done_analysis"
            done_pse = job_dir / ".done_pymol"
            analysis_p = job_dir / "analysis.json"
            pse_p = pymol_out_dir / f"{cid}_dll4_c3_nGS.pse"

            try:
                _run_af3_single(Path(meta["json_path"]), pred_dir, meta["job_name"], gpu_device, done_af3)

                if done_an.is_file() and analysis_p.is_file():
                    arec = json.loads(analysis_p.read_text(encoding="utf-8"))
                else:
                    arec = _analyze_done_job(meta, pred_dir, phase1_root, analysis_p)
                    _atomic_write_text(done_an, f"utc={_utc_now()}\nverdict={arec['verdict']}\n")

                if done_pse.is_file() and pse_p.is_file():
                    pymol_verify = json.loads(done_pse.read_text(encoding="utf-8"))
                else:
                    pymol_verify = _render_pymol_pse(meta, arec, pse_p)
                    _atomic_write_json(done_pse, pymol_verify)

                fin_link = _symlink_into_fin(pse_p, fin_dir, cid)
                b = arec["best_sample"]
                note = {
                    "catcher_id": cid,
                    "short_name": meta["short_name"],
                    "pass_label": arec["pass_label"],
                    "verdict": arec["verdict"],
                    "docked_count_le4p5": arec["docked_count_le4p5"],
                    "ipsae_best": b["ipsae_catcher_tag"],
                    "d_nz_cg_best": b["d_nz_cg_A"],
                    "clashes_best": b["clashes_lt2p2_total"],
                    "pse_path": str(pse_p),
                    "fin_symlink": fin_link,
                    "completed_utc": _utc_now(),
                    "notified": False,
                }
                if try_alarm:
                    rc, err = ring_df_vmlinux_alarm(note)
                    if rc == 0:
                        note["notified"] = True
                        note["notified_utc"] = _utc_now()
                    else:
                        note["notify_deferred_reason"] = err or f"rc={rc}"
                        _log(f"Alarm deferred for {cid} ({note['notify_deferred_reason']}); saved notify_pending.json")
                _atomic_write_json(job_dir / ("notify_sent.json" if note["notified"] else "notify_pending.json"), note)

                # Archive finished input pointers cleanly (keep AF3 JSON out of running/)
                for rp in (rm, rj):
                    if rp.is_file():
                        rp.unlink()

                completed.append(note)
                _log(f"COMPLETE {meta['short_name']}: {arec['pass_label']} | {arec['verdict']} | fin={fin_link}")
            except Exception as exc:
                _log(f"FAILED {cid}: {exc}")
                err_p = failed_dir / f"{cid}.error.json"
                _atomic_write_json(err_p, {"catcher_id": cid, "error": str(exc), "utc": _utc_now()})
                # Put back into failed/ so we don't infinite-loop burning GPU
                if rm.is_file():
                    os.replace(rm, failed_dir / rm.name)
                if rj.is_file():
                    os.replace(rj, failed_dir / rj.name)
                failed.append({"catcher_id": cid, "error": str(exc)})

        return {"status": "ok", "completed": completed, "failed": failed}


def sync_and_run(
    *,
    order_json: Path = DEFAULT_ORDER_JSON,
    manifest_json: Path = DEFAULT_MANIFEST_JSON,
    phase1_root: Path = DEFAULT_PHASE1_ROOT,
    opt2_root: Path = DEFAULT_OPT2_ROOT,
    cached_data_json: Path = DEFAULT_CACHED_DATA_JSON,
    queue_root: Path = DEFAULT_QUEUE_ROOT,
    pymol_out_dir: Path = DEFAULT_PYMOL_OUT_DIR,
    fin_dir: Path = DEFAULT_FIN_DIR,
    gpu_device: int = 0,
    try_alarm: bool = True,
    write_af3_json: bool = True,
) -> dict[str, Any]:
    """Sync queue and run pending AF3 jobs unless disabled by `<queue_root>/DISABLED`."""
    disabled = _read_disabled_sentinel(queue_root)
    if disabled is not None:
        return disabled
    sync_res = sync_queue(
        order_json=order_json,
        manifest_json=manifest_json,
        phase1_root=phase1_root,
        opt2_root=opt2_root,
        cached_data_json=cached_data_json,
        queue_root=queue_root,
        fin_dir=fin_dir,
        write_af3_json=write_af3_json,
    )
    run_res = run_pending(
        queue_root=queue_root,
        phase1_root=phase1_root,
        pymol_out_dir=pymol_out_dir,
        fin_dir=fin_dir,
        gpu_device=gpu_device,
        try_alarm=try_alarm,
    )
    return {
        "status": run_res.get("status", "ok"),
        "n_enqueued": int(sync_res.get("n_enqueued", 0)),
        "n_ran": len(run_res.get("completed", [])) + len(run_res.get("failed", [])),
        "sync": sync_res,
        "run": run_res,
    }


def notify_pending(queue_root: Path = DEFAULT_QUEUE_ROOT) -> dict[str, Any]:
    done_dir = queue_root / "done"
    sent: list[str] = []
    still_pending: list[str] = []
    if not done_dir.is_dir():
        return {"sent": sent, "still_pending": still_pending}
    for np_file in sorted(done_dir.glob("*/notify_pending.json")):
        note = json.loads(np_file.read_text(encoding="utf-8"))
        rc, err = ring_df_vmlinux_alarm(note)
        if rc == 0:
            note["notified"] = True
            note["notified_utc"] = _utc_now()
            _atomic_write_json(np_file.with_name("notify_sent.json"), note)
            np_file.unlink()
            sent.append(note["catcher_id"])
            _log(f"ALARM SENT for {note['short_name']}: {note['pass_label']}")
        else:
            still_pending.append(f"{note['catcher_id']}: {err}")
    return {"sent": sent, "still_pending": still_pending}


def get_status(
    *,
    queue_root: Path = DEFAULT_QUEUE_ROOT,
    phase1_root: Path = DEFAULT_PHASE1_ROOT,
    opt2_root: Path = DEFAULT_OPT2_ROOT,
) -> dict[str, Any]:
    pending = sorted(p.name[: -len(".meta.json")] for p in (queue_root / "pending").glob("*.meta.json"))
    running = sorted(p.name[: -len(".meta.json")] for p in (queue_root / "running").glob("*.meta.json"))
    done = sorted(p.parent.name for p in (queue_root / "done").glob("*/analysis.json"))
    failed = sorted(p.name[: -len(".error.json")] for p in (queue_root / "failed").glob("*.error.json"))
    notify_pend = sorted(p.parent.name for p in (queue_root / "done").glob("*/notify_pending.json"))
    aa_reg, _, _ = load_tested_aa_registry(phase1_root, opt2_root, queue_root / "done")
    return {
        "utc": _utc_now(),
        "queue_root": str(queue_root),
        "n_unique_tested_aa": len(aa_reg),
        "pending": pending,
        "running": running,
        "done": done,
        "failed": failed,
        "notify_pending": notify_pend,
    }


def _print_sync_summary(summary: dict[str, Any]) -> None:
    print(f"=== DLL4-C3 Auto-Queue Sync ({summary['synced_utc']}) ===")
    print(f"ORDER-LOCKED={summary['n_order_locked']} | ENQUEUED={summary['n_enqueued']}")
    for d in summary["dispositions"]:
        r = d["rank"]
        st = d["status"]
        if st == "already_tested":
            extra = f"[{d['source']}] {d['tested_name']} -> {d['verdict']}"
        elif st == "skipped_aa_duplicate":
            extra = f"of #{d['duplicate_of_rank']:02d} {d['duplicate_of_cid']}"
        elif st == "enqueued":
            extra = (
                f"A={d['c3_len']} B={d['dll4_len']} "
                f"sp_n={d['spacer_n']!r} tag={d['raw_tag']!r} sp_c={d['spacer_c']!r} "
                f"({d['padded_tag_len']}aa, cys={d['catcher_tag_cys_count']}) "
                f"hb={d['hb_bounds_1b']} ({d['hb_source'].split(':')[0]}) -> {d['staged_json']}"
            )
        else:
            extra = f"staged={d.get('staged_json')}"
        print(f"  #{r:02d} {d['short_name']:24s} | {st:20s} | {extra}")


def main() -> int:
    signal.signal(signal.SIGTERM, _handle_signal)
    signal.signal(signal.SIGINT, _handle_signal)

    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--sync-only", action="store_true")
    mode.add_argument("--run-pending", action="store_true")
    mode.add_argument("--sync-and-run", action="store_true")
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--notify-pending", action="store_true")

    ap.add_argument("--gpu-device", type=int, default=0)
    ap.add_argument("--order-json", type=Path, default=DEFAULT_ORDER_JSON)
    ap.add_argument("--manifest-json", type=Path, default=DEFAULT_MANIFEST_JSON)
    ap.add_argument("--phase1-root", type=Path, default=DEFAULT_PHASE1_ROOT)
    ap.add_argument("--opt2-root", type=Path, default=DEFAULT_OPT2_ROOT)
    ap.add_argument("--cached-data-json", type=Path, default=DEFAULT_CACHED_DATA_JSON)
    ap.add_argument("--queue-root", type=Path, default=DEFAULT_QUEUE_ROOT)
    ap.add_argument("--pymol-out-dir", type=Path, default=DEFAULT_PYMOL_OUT_DIR)
    ap.add_argument("--fin-dir", type=Path, default=DEFAULT_FIN_DIR)
    ap.add_argument("--no-alarm", action="store_true")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    if args.status:
        st = get_status(queue_root=args.queue_root, phase1_root=args.phase1_root, opt2_root=args.opt2_root)
        disabled = _read_disabled_sentinel(args.queue_root)
        if disabled is not None:
            st["disabled"] = True
            st["disabled_reason"] = disabled["reason"]
        print(json.dumps(st, indent=2))
        return 0

    disabled = _read_disabled_sentinel(args.queue_root)
    if disabled is not None:
        print(json.dumps(disabled), flush=True)
        return 0

    if args.notify_pending:
        res = notify_pending(queue_root=args.queue_root)
        print(json.dumps(res, indent=2))
        return 0

    if args.sync_and_run:
        combined = sync_and_run(
            order_json=args.order_json,
            manifest_json=args.manifest_json,
            phase1_root=args.phase1_root,
            opt2_root=args.opt2_root,
            cached_data_json=args.cached_data_json,
            queue_root=args.queue_root,
            pymol_out_dir=args.pymol_out_dir,
            fin_dir=args.fin_dir,
            gpu_device=args.gpu_device,
            try_alarm=not args.no_alarm,
        )
        if not args.json:
            _print_sync_summary(combined["sync"])
            run_res = combined["run"]
            print(f"RUN_STATUS={run_res['status']} completed={len(run_res['completed'])} failed={len(run_res['failed'])}")
        if combined["run"]["failed"]:
            if args.json:
                print(json.dumps(combined, indent=2))
            return 1
        if args.json:
            print(json.dumps(combined, indent=2))
        return 0

    out: dict[str, Any] = {}
    if args.sync_only:
        sync_res = sync_queue(
            order_json=args.order_json,
            manifest_json=args.manifest_json,
            phase1_root=args.phase1_root,
            opt2_root=args.opt2_root,
            cached_data_json=args.cached_data_json,
            queue_root=args.queue_root,
            fin_dir=args.fin_dir,
        )
        out["sync"] = sync_res
        if not args.json:
            _print_sync_summary(sync_res)

    if args.run_pending:
        run_res = run_pending(
            queue_root=args.queue_root,
            phase1_root=args.phase1_root,
            pymol_out_dir=args.pymol_out_dir,
            fin_dir=args.fin_dir,
            gpu_device=args.gpu_device,
            try_alarm=not args.no_alarm,
        )
        out["run"] = run_res
        if not args.json:
            print(f"RUN_STATUS={run_res['status']} completed={len(run_res['completed'])} failed={len(run_res['failed'])}")
        if run_res["failed"]:
            if args.json:
                print(json.dumps(out, indent=2))
            return 1

    if args.json:
        print(json.dumps(out, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
