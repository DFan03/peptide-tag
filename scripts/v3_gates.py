#!/usr/bin/env python3
"""Single-source-of-truth loader & evaluators for config/gates_v3_1_1_locked.yaml (with legacy v3.1.0/v3.0 fallback)."""
from __future__ import annotations

import hashlib
import math
import subprocess
from pathlib import Path
from typing import Any, Mapping, MutableMapping

try:
    import yaml  # type: ignore
except ImportError:
    yaml = None

REPO_ROOT = Path(__file__).resolve().parent.parent
GATES_V311_YAML = REPO_ROOT / "config" / "gates_v3_1_1_locked.yaml"
GATES_V31_YAML = REPO_ROOT / "config" / "gates_v3_1_locked.yaml"
GATES_V30_YAML = REPO_ROOT / "config" / "gates_v3_0_locked.yaml"
DEFAULT_GATES_YAML = (
    GATES_V311_YAML
    if GATES_V311_YAML.is_file()
    else (GATES_V31_YAML if GATES_V31_YAML.is_file() else GATES_V30_YAML)
)
_CACHE: dict[Path, tuple[dict[str, Any], str]] = {}


def _is_finite(val: Any) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        return math.isfinite(float(val))
    except (TypeError, ValueError):
        return False


def _fval(val: Any) -> float | None:
    if not _is_finite(val):
        return None
    return float(val)


def chem_key(chemistry: str) -> str:
    s = str(chemistry or "KD").strip().lower()
    if "asn" in s or s == "kn":
        return "KN"
    return "KD"


def _parse_yaml_scalar(token: str) -> Any:
    s = token.strip()
    if (s.startswith('"') and s.endswith('"')) or (s.startswith("'") and s.endswith("'")):
        return s[1:-1]
    low = s.lower()
    if low == "true":
        return True
    if low == "false":
        return False
    if low in ("null", "none", "~"):
        return None
    if s.startswith("{") and s.endswith("}"):
        out: dict[str, Any] = {}
        inner = s[1:-1].strip()
        if inner:
            for item in inner.split(","):
                k, v = item.split(":", 1)
                out[k.strip()] = _parse_yaml_scalar(v)
        return out
    if s.startswith("[") and s.endswith("]"):
        inner = s[1:-1].strip()
        if not inner:
            return []
        return [_parse_yaml_scalar(item) for item in inner.split(",")]
    try:
        if "." in s or "e" in low:
            return float(s)
        return int(s)
    except ValueError:
        return s


def _strip_yaml_comment(line: str) -> str:
    in_quote: str | None = None
    for i, ch in enumerate(line):
        if ch in ('"', "'"):
            if in_quote is None:
                in_quote = ch
            elif in_quote == ch:
                in_quote = None
        elif ch == "#" and in_quote is None:
            return line[:i]
    return line


def _fallback_safe_load_yaml(text: str) -> dict[str, Any]:
    """Minimal indentation-based YAML loader supporting dicts and '- item' lists when PyYAML is absent."""
    raw_lines: list[tuple[int, str]] = []
    for raw in text.splitlines():
        cleaned = _strip_yaml_comment(raw).rstrip()
        if not cleaned.strip():
            continue
        indent = len(cleaned) - len(cleaned.lstrip(" "))
        raw_lines.append((indent, cleaned.lstrip(" ")))

    root: dict[str, Any] = {}
    stack: list[tuple[int, Any]] = [(-1, root)]
    for idx, (indent, body) in enumerate(raw_lines):
        while len(stack) > 1 and indent <= stack[-1][0]:
            stack.pop()
        parent = stack[-1][1]
        if body.startswith("- ") or body == "-":
            if not isinstance(parent, list):
                raise ValueError(f"Unexpected YAML list item at indent {indent}: {body}")
            item_s = body[2:].strip() if body.startswith("- ") else ""
            parent.append(_parse_yaml_scalar(item_s) if item_s else None)
            continue
        key, val_s = body.split(":", 1)
        key = key.strip()
        val_s = val_s.strip()
        if not val_s:
            # Peek next non-empty line to distinguish list vs nested dict
            next_is_list = False
            if idx + 1 < len(raw_lines):
                n_ind, n_body = raw_lines[idx + 1]
                if n_ind > indent and (n_body.startswith("- ") or n_body == "-"):
                    next_is_list = True
            child: Any = [] if next_is_list else {}
            if not isinstance(parent, dict):
                raise ValueError(f"Expected dict parent for key {key!r}")
            parent[key] = child
            stack.append((indent, child))
        else:
            if not isinstance(parent, dict):
                raise ValueError(f"Expected dict parent for key {key!r}")
            parent[key] = _parse_yaml_scalar(val_s)
    return root


def _resolve_gates_path(path: Path | None = None) -> Path:
    if path is not None:
        p = Path(path).resolve()
        if p.is_file():
            return p
        # Safe fallback for in-flight legacy Colab tarballs bundling older gates YAMLs
        if p.name == GATES_V311_YAML.name:
            if GATES_V31_YAML.is_file():
                return GATES_V31_YAML.resolve()
            if GATES_V30_YAML.is_file():
                return GATES_V30_YAML.resolve()
        if p.name == GATES_V31_YAML.name and GATES_V30_YAML.is_file():
            return GATES_V30_YAML.resolve()
        return p
    if GATES_V311_YAML.is_file():
        return GATES_V311_YAML.resolve()
    if GATES_V31_YAML.is_file():
        return GATES_V31_YAML.resolve()
    return GATES_V30_YAML.resolve()


def compute_gates_sha256(path: Path | None = None) -> str:
    return hashlib.sha256(_resolve_gates_path(path).read_bytes()).hexdigest()


def load_gates_v3(path: Path | None = None, *, use_cache: bool = True) -> dict[str, Any]:
    p = _resolve_gates_path(path)
    if use_cache and p in _CACHE:
        return _CACHE[p][0]
    raw_bytes = p.read_bytes()
    text = raw_bytes.decode("utf-8")
    data = yaml.safe_load(text) if yaml is not None else _fallback_safe_load_yaml(text)
    if not isinstance(data, dict) or "gates_version" not in data:
        raise ValueError(f"Invalid gates YAML: {p}")
    sha = hashlib.sha256(raw_bytes).hexdigest()
    _CACHE[p] = (data, sha)
    return data


def get_gates_metadata(path: Path | None = None) -> dict[str, str]:
    p = _resolve_gates_path(path)
    cfg = load_gates_v3(p)
    sha = compute_gates_sha256(p)
    return {
        "gates_version": str(cfg["gates_version"]),
        "gates_sha256": sha,
    }


def stamp_gates_metadata(
    payload: MutableMapping[str, Any],
    path: Path | None = None,
) -> MutableMapping[str, Any]:
    """Stamp gates_version and gates_sha256 in-place and return payload."""
    meta = get_gates_metadata(path)
    payload["gates_version"] = meta["gates_version"]
    payload["gates_sha256"] = meta["gates_sha256"]
    return payload


def assert_gates_yaml_clean(
    *,
    allow_dirty: bool = False,
    path: Path | None = None,
    repo_root: Path = REPO_ROOT,
) -> dict[str, str]:
    """Fail closed if active frozen gates YAML has uncommitted git edits."""
    p = _resolve_gates_path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Missing frozen gates YAML: {p}")
    meta = get_gates_metadata(p)
    if allow_dirty:
        return meta
    try:
        rel = p.relative_to(repo_root.resolve())
    except ValueError:
        rel = Path("config") / p.name
    proc = subprocess.run(
        ["git", "status", "--porcelain", "--", str(rel)],
        cwd=str(repo_root),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"git status check failed for {rel}: {proc.stderr.strip()}")
    if proc.stdout.strip():
        raise RuntimeError(
            f"Refusing to run with uncommitted edits to {rel}:\n{proc.stdout.strip()}"
        )
    return meta


def eval_hard_hygiene_v3(
    *,
    cys_count: int = 0,
    has_nxst_sequon: bool = False,
    has_furin_site: bool = False,
    clean_fto: bool = True,
    isoelectric_point: float | None = None,
    camsol_min7: float | None = None,
    gates: Mapping[str, Any] | None = None,
) -> tuple[bool, list[str]]:
    cfg = (gates or load_gates_v3())["hard_hygiene"]
    fails: list[str] = []
    if int(cys_count) > int(cfg["max_cys"]):
        fails.append("HAS_CYS")
    if bool(cfg["forbid_nxst_sequon"]) and bool(has_nxst_sequon):
        fails.append("HAS_NGLYCAN")
    if bool(cfg["forbid_furin_site"]) and bool(has_furin_site):
        fails.append("HAS_FURIN")
    if bool(cfg["clean_fto_required"]) and not bool(clean_fto):
        fails.append("FTO_FAIL")
    pi_v = _fval(isoelectric_point)
    if pi_v is None or pi_v > float(cfg["max_isoelectric_point"]):
        fails.append("PI_ABOVE_MAX")
    cs_v = _fval(camsol_min7)
    if cs_v is not None and cs_v < float(cfg["camsol_min7_blowout_floor"]):
        fails.append("CAMSOL_BLOWOUT")
    return len(fails) == 0, fails


def eval_pre_af3_harvest_v3(
    *,
    ros_dG: float | None,
    ros_pack: float | None,
    pka_acid: float | None,
    dpka: float | None,
    cycA: float | None,
    intA: float | None,
    rism_ion: float | None = None,
    chemistry: str = "KD",
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cfg = (gates or load_gates_v3())["pre_af3_harvest"]
    ck = chem_key(chemistry)
    dg = _fval(ros_dG)
    pk = _fval(ros_pack)
    pa = _fval(pka_acid)
    dp = _fval(dpka)
    ca = _fval(cycA)
    ia = _fval(intA)
    rv = _fval(rism_ion)
    fails: list[str] = []
    if dg is None or dg > float(cfg["ros_dG_max"]):
        fails.append("ROS_DG")
    if dg is not None and dg < float(cfg["ros_dG_overpack_warn"]):
        fails.append("ROS_DG_OVERPACK")
    if pk is None or pk < float(cfg["ros_pack_min"]):
        fails.append("ROS_PACK")
    if pa is None or pa < float(cfg["pka_acid_min"]):
        fails.append("PKA_ACID")
    if dp is None or dp > float(cfg["dpka_max"][ck]):
        fails.append("DPKA")
    if ck == "KD":
        if ca is None or ca > float(cfg["cycA_max"]):
            fails.append("CYCA")
        if ia is None or ia < float(cfg["intA_min"]):
            fails.append("INTA")
    if rv is not None and bool(cfg.get("rism_required", True)) and rv > float(cfg["rism_ion_max"]):
        fails.append("RISM_ION")
    return {"pass": len(fails) == 0, "fails": fails, "chem_key": ck}


def eval_stage1a_v3(
    *,
    apo1x_ptm_mean: float | None = None,
    holo_ipsae_mean: float | None = None,
    apo2x_ipsae: float | None = None,
    apo2x_ipsae_3s_mean: float | None = None,
    apo2x_iptm_3s_mean: float | None = None,
    scr_ipsae_mean: float | None = None,
    p0b_nnHB: float | None = None,
    ros_dG: float | None = None,
    ros_pack: float | None = None,
    ros_sc: float | None = None,
    pka_acid: float | None = None,
    dpka: float | None = None,
    cycA: float | None = None,
    rism_ion: float | None = None,
    qC_x_qT: float | None = None,
    is_denovo: bool = True,
    chemistry: str = "KD",
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    g_all = gates or load_gates_v3()
    cfg = g_all["stage1a_post_af3"]
    has_layer_b_v31 = "layer_b_v31" in g_all
    ck = chem_key(chemistry)
    fails: list[str] = []
    soft_flags: list[str] = []

    ptm = _fval(apo1x_ptm_mean)
    if is_denovo and (ptm is None or ptm < float(cfg["apo1x_ptm_mean_min"])):
        fails.append("APO1X_PTM")

    hip = _fval(holo_ipsae_mean)
    if hip is None or hip < float(cfg["holo_ipsae_mean_min"]):
        fails.append("HOLO_IPSAE")

    a2 = _fval(apo2x_ipsae)
    a2_1s_max = float(cfg.get("apo2x_ipsae_1s_max", cfg.get("apo2x_ipsae_blowout_max", 0.60)))
    a2_gz_lo_raw = cfg.get("apo2x_ipsae_grayzone_low")
    if a2 is None or a2 >= a2_1s_max:
        fails.append("APO2X_BLOWOUT")
    elif a2_gz_lo_raw is not None:
        a2_gz_lo = float(a2_gz_lo_raw)
        if is_denovo and a2 >= a2_gz_lo:
            a2_3s = _fval(apo2x_ipsae_3s_mean)
            it_3s = _fval(apo2x_iptm_3s_mean)
            a2_3s_max = float(cfg.get("apo2x_ipsae_3s_mean_max", 0.40))
            it_3s_max = float(cfg.get("apo2x_iptm_3s_mean_max", 0.50))
            if not (a2_3s is not None and a2_3s < a2_3s_max and it_3s is not None and it_3s < it_3s_max):
                fails.append("APO2X_GRAYZONE_NEEDS_3S")
    elif a2 >= float(cfg.get("apo2x_soft_penalty_low", 0.30)):
        soft_flags.append("APO2X_SOFT_PENALTY")

    if scr_ipsae_mean is not None:
        scr_v = _fval(scr_ipsae_mean)
        scr_max = float(cfg.get("scr_ipsae_mean_max", 0.35))
        if scr_v is None or scr_v >= scr_max:
            fails.append("SCR_IPSAE")

    rv = _fval(rism_ion)
    nnhb = _fval(p0b_nnHB)
    if is_denovo and nnhb is not None:
        max_nnhb = float(cfg["p0b_max_nnHB"])
        if not bool(cfg.get("rism_required", True)) or (rv is not None and rv <= 0.50):
            if nnhb > max_nnhb:
                fails.append("P0B_NNHB")
        else:
            if nnhb >= max_nnhb:
                fails.append("P0B_NNHB")

    dg = _fval(ros_dG)
    if dg is None or dg > float(cfg["ros_dG_max"]):
        fails.append("ROS_DG")
    sc = _fval(ros_sc)
    if sc is None or sc < float(cfg["ros_sc_min"]):
        fails.append("ROS_SC")

    # Bug 6A fix: in v3.1.x (layer_b_v31 present), enforce Layer A floors ONLY;
    # retired v3.0 binary cliffs on ros_pack / pka_acid / dpka / cycA run ONLY on legacy v3.0 YAML.
    if not has_layer_b_v31:
        pk = _fval(ros_pack)
        if pk is None or pk < float(cfg["ros_pack_min"]):
            fails.append("ROS_PACK")
        pa = _fval(pka_acid)
        if pa is None or pa < float(cfg["pka_acid_min"]):
            fails.append("PKA_ACID")
        dp = _fval(dpka)
        if dp is None or dp > float(cfg["dpka_max"][ck]):
            fails.append("DPKA")
        if ck == "KD":
            ca = _fval(cycA)
            if ca is None or ca > float(cfg["cycA_max"]):
                fails.append("CYCA")
    if bool(cfg.get("rism_required", True)):
        if rv is None or rv > float(cfg["rism_ion_max"]):
            fails.append("RISM_ION")
    if bool(cfg.get("use_qC_x_qT_hard_gate", False)):
        qq = _fval(qC_x_qT)
        if qq is None or qq >= 0.0:
            fails.append("QC_X_QT")

    return {
        "stage1a_pass": len(fails) == 0,
        "fails": fails,
        "soft_flags": soft_flags,
        "chem_key": ck,
    }


def eval_stage2a_b1_holo_neut_v3(
    *,
    chemistry: str = "KD",
    glu_ok: bool,
    min_img_gate_pass: bool,
    p_tag_retained_lt4A: float | None = None,
    mean_tag_aligned_rmsd_A: float | None = None,
    b1_tag_int_mean: float | None = None,
    allow_missing_tag_int: bool = False,
    d_nz_cg_mean_A: float | None,
    wat4: float | None,
    d_glu_leave: float | None,
    hb_tri: float | None = None,
    hb_prot: float | None = None,
    dir_he2_od2: float | None = None,
    d_glu_lys: float | None = None,
    b1_p_dnz_lt4p5: float | None = None,
    b1_fitcore_b_rmsd_A: float | None = None,
    b1_p_dnz_lt4p5_reps: list[float] | None = None,
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    g_all = gates or load_gates_v3()
    cfg = g_all["stage2a_b1_holo_neut_10ns"]
    com = cfg["common"]
    ck = chem_key(chemistry)

    p_ret = _fval(p_tag_retained_lt4A)
    p_dnz = _fval(b1_p_dnz_lt4p5)
    fc_rmsd = _fval(b1_fitcore_b_rmsd_A)
    tag_r = _fval(mean_tag_aligned_rmsd_A)
    tag_int = _fval(b1_tag_int_mean)
    d_nz = _fval(d_nz_cg_mean_A)
    w4 = _fval(wat4)
    dl = _fval(d_glu_leave)
    hbt = _fval(hb_tri) or 0.0
    hbp = _fval(hb_prot) or 0.0
    hb_tot = hbt + hbp
    dir_f = _fval(dir_he2_od2)
    dgl = _fval(d_glu_lys)

    # v3.1 core-aligned retention + pivot-guard check when v3.1 keys exist
    has_v31_b1 = "b1_p_dnz_lt4p5_min" in com
    triage = cfg.get("sequential_triage", {})
    if has_v31_b1 and p_dnz is not None:
        p_dnz_min = float(com["b1_p_dnz_lt4p5_min"])
        z2_lo = float(triage.get("zone2_p_dnz_lo", 0.65))
        if p_dnz >= p_dnz_min:
            ret_ok = True
        elif p_dnz < z2_lo:
            ret_ok = False
        elif b1_p_dnz_lt4p5_reps and len(b1_p_dnz_lt4p5_reps) >= 3:
            rvals = [float(x) for x in b1_p_dnz_lt4p5_reps if _is_finite(x)]
            mean3_min = float(triage.get("zone2_rep3_mean_min", 0.80))
            rep_floor = float(triage.get("zone2_rep3_rep_floor", 0.75))
            min_reps = int(triage.get("zone2_rep3_min_reps", 2))
            ret_ok = (
                len(rvals) >= 3
                and (sum(rvals) / len(rvals)) >= mean3_min
                and sum(1 for x in rvals if x >= rep_floor) >= min_reps
            )
        else:
            ret_ok = False
    else:
        ret_ok = p_ret is not None and p_ret >= float(com["p_tag_retained_lt4A_min"])

    if has_v31_b1 and fc_rmsd is not None:
        fitcore_ok = fc_rmsd <= float(com["b1_fitcore_b_rmsd_A_max"])
    else:
        fitcore_ok = True

    # v3.1.1 replaces raw mean_tag_aligned_rmsd_A <= 3.5 with b1_tag_int_mean <= 3.50
    if "mean_tag_aligned_rmsd_A_max" in com:
        tag_geom_ok = tag_r is not None and tag_r <= float(com["mean_tag_aligned_rmsd_A_max"])
    elif "b1_tag_int_mean_max" in com:
        if tag_int is not None:
            tag_geom_ok = tag_int <= float(com["b1_tag_int_mean_max"])
        else:
            tag_geom_ok = bool(allow_missing_tag_int)
    else:
        tag_geom_ok = True

    common_ok = (
        (bool(glu_ok) if bool(com["glu_ok"]) else True)
        and (bool(min_img_gate_pass) if bool(com["min_img_gate_pass"]) else True)
        and ret_ok
        and fitcore_ok
        and tag_geom_ok
        and (d_nz is not None and d_nz <= float(com["d_nz_cg_mean_A_max"]))
        and (w4 is not None and w4 <= float(com["wat4_max"][ck]))
    )

    primary_ok = False
    bridge_ok = False
    if ck == "KD":
        kd = cfg["kd_triad"]
        kd_br = kd["bridge_fallback"]
        primary_ok = (
            (dl is not None and dl <= float(kd["primary_d_glu_leave_max"]))
            and (hb_tot >= float(kd["primary_hb_total_min"]))
            and (
                (hbt >= float(kd["primary_hb_tri_min"]))
                or (dir_f is not None and dir_f >= float(kd["primary_dir_he2_od2_min"]))
            )
        )
        bridge_ret_val = p_dnz if (has_v31_b1 and p_dnz is not None) else p_ret
        bridge_ok = (
            (dl is not None and dl <= float(kd_br["d_glu_leave_max"]))
            and (w4 is not None and w4 <= float(kd_br["wat4_max"]))
            and (hbt >= float(kd_br["hb_tri_min"]))
            and (dgl is not None and dgl <= float(kd_br["d_glu_lys_max"]))
            and (ret_ok if (has_v31_b1 and p_dnz is not None) else (bridge_ret_val is not None and bridge_ret_val >= float(kd_br["p_tag_retained_lt4A_min"])))
        )
    else:
        kn = cfg["kn_triad"]
        kn_br = kn["bridge_fallback"]
        primary_ok = dl is not None and dl <= float(kn["primary_d_glu_leave_max"])
        bridge_ok = (
            (hbt >= float(kn_br["hb_tri_min"]))
            and (dgl is not None and dgl <= float(kn_br["d_glu_lys_max"]))
        )

    return {
        "pass": bool(common_ok and (primary_ok or bridge_ok)),
        "common_ok": bool(common_ok),
        "primary_ok": bool(primary_ok),
        "bridge_ok": bool(bridge_ok),
        "fitcore_ok": bool(fitcore_ok),
        "retention_ok": bool(ret_ok),
        "tag_geom_ok": bool(tag_geom_ok),
        "chem_key": ck,
    }


def eval_stage2b_ti_v3(
    *,
    chemistry: str = "KD",
    ti_wat4_med: float | None,
    ti_d_leave_med: float | None,
    ti_hb_tot_med: float | None = None,
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cfg = (gates or load_gates_v3())["stage2b_ti_3x2ns"]
    ck = chem_key(chemistry)
    w4 = _fval(ti_wat4_med)
    dl = _fval(ti_d_leave_med)
    hb = _fval(ti_hb_tot_med)
    fails: list[str] = []
    if w4 is None or w4 > float(cfg["ti_wat4_med_max"][ck]):
        fails.append("TI_WAT4")
    if dl is None or dl > float(cfg["ti_d_leave_med_max"][ck]):
        fails.append("TI_D_LEAVE")
    if "ti_hb_tot_med_min" in cfg:
        if hb is None or hb < float(cfg["ti_hb_tot_med_min"][ck]):
            fails.append("TI_HB_TOT")
    return {"pass": len(fails) == 0, "fails": fails, "chem_key": ck}


def eval_stage2c_apo_v3(
    *,
    apo310_core_rmsd: float | None = None,
    apo350_last_half_core_rmsd: float | None = None,
    apo350_last_half_hyd_sasa: float | None = None,
    apo350_last_half_max_patch: float | None = None,
    gates: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    cfg = (gates or load_gates_v3())["stage2c_apo_5ns"]
    fails: list[str] = []
    soft_flags: list[str] = []
    r310 = _fval(apo310_core_rmsd)
    if r310 is not None and r310 > float(cfg["apo310_core_rmsd_max"]):
        fails.append("APO310_CORE_RMSD")
    r350 = _fval(apo350_last_half_core_rmsd)
    if r350 is not None and r350 > float(cfg["apo350_last_half_core_rmsd_blowout_max"]):
        fails.append("APO350_LH_CORE_RMSD_BLOWOUT")
    s350 = _fval(apo350_last_half_hyd_sasa)
    if s350 is not None:
        if s350 > float(cfg["apo350_last_half_hyd_sasa_blowout_max"]):
            fails.append("APO350_LH_HYD_SASA_BLOWOUT")
        elif s350 > 21.0:
            soft_flags.append("APO350_LH_HYD_SASA_SOFT")
    p350 = _fval(apo350_last_half_max_patch)
    if p350 is not None:
        if p350 > float(cfg["apo350_last_half_max_patch_blowout_max"]):
            fails.append("APO350_LH_MAX_PATCH_BLOWOUT")
        elif p350 > 700.0:
            soft_flags.append("APO350_LH_MAX_PATCH_SOFT")
    return {"pass": len(fails) == 0, "fails": fails, "soft_flags": soft_flags}


def is_fold_kill_1rep(
    *,
    p_tag_retained_lt4A: float | None,
    tag_rmsd_last5ns: float | None = None,
    wat4: float | None = None,
    b1_p_dnz_lt4p5: float | None = None,
    b1_fitcore_b_rmsd_A: float | None = None,
    gates: Mapping[str, Any] | None = None,
) -> bool:
    cfg = (gates or load_gates_v3())["stage2a_b1_holo_neut_10ns"]["sequential_triage"]
    p_dnz = _fval(b1_p_dnz_lt4p5)
    fc = _fval(b1_fitcore_b_rmsd_A)
    if p_dnz is not None and "fold_kill_1rep_p_dnz_max" in cfg:
        if p_dnz < float(cfg["fold_kill_1rep_p_dnz_max"]):
            return True
    if fc is not None and "fold_kill_1rep_fitcore_b_rmsd_max" in cfg:
        if fc > float(cfg["fold_kill_1rep_fitcore_b_rmsd_max"]):
            return True
    p_ret = _fval(p_tag_retained_lt4A)
    tr = _fval(tag_rmsd_last5ns)
    w4 = _fval(wat4)
    if p_ret is None or p_ret > float(cfg["fold_kill_1rep_pRet_max"]):
        return False
    return (tr is not None and tr >= 3.80) or (w4 is not None and w4 >= 0.35)


def is_fold_kill_2sib(
    *,
    p_ret_sib2: float | None,
    tag_core_rmsd_sib2: float | None = None,
    gates: Mapping[str, Any] | None = None,
) -> bool:
    cfg = (gates or load_gates_v3())["stage2a_b1_holo_neut_10ns"]["sequential_triage"]
    p_ret = _fval(p_ret_sib2)
    tcr = _fval(tag_core_rmsd_sib2)
    if p_ret is not None and p_ret < float(cfg["fold_kill_2sib_pRet_max"]):
        return True
    if tcr is not None and tcr > 2.50:
        return True
    return False
