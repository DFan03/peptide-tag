#!/usr/bin/env python3
"""Render or verify the locked gates table in AGENTS.md from config/gates_v3_1_1_locked.yaml."""
from __future__ import annotations

import argparse
from pathlib import Path
import sys

SCRIPT_DIR = Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent
if str(SCRIPT_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPT_DIR))

from v3_gates import DEFAULT_GATES_YAML, get_gates_metadata, load_gates_v3

START_MARKER = "<!-- GATES_V3_TABLE_START -->"
END_MARKER = "<!-- GATES_V3_TABLE_END -->"
DEFAULT_AGENTS_MD = REPO_ROOT / "AGENTS.md"


def render_table(yaml_path: Path = DEFAULT_GATES_YAML) -> str:
    cfg = load_gates_v3(yaml_path, use_cache=False)
    meta = get_gates_metadata(yaml_path)
    ver = meta["gates_version"]
    hh = cfg["hard_hygiene"]
    pre = cfg["pre_af3_harvest"]
    s1a = cfg["stage1a_post_af3"]
    s2a = cfg["stage2a_b1_holo_neut_10ns"]
    s2b = cfg["stage2b_ti_3x2ns"]
    s2c = cfg["stage2c_apo_5ns"]
    p0b = cfg.get("p0b_v31")
    lb = cfg.get("layer_b_v31")
    qc = cfg.get("qc_warnings")
    af3b = cfg.get("af3_seed_budget")
    short_ver = f"v{ver[:5]}" if ver.startswith("3.1.1") else ("v3.1" if ver.startswith("3.1") else "v3.0")
    src_name = f"config/{Path(yaml_path).name}"

    lines = [
        START_MARKER,
        f"### Locked Gate Table (`v{ver}` · `{cfg['status']}` · sha256 `{meta['gates_sha256'][:12]}`)",
        f"> Auto-generated from `{src_name}` by `scripts/render_gates_doc.py` — do NOT hand-edit.",
        "",
        f"| Stage | Metric | Locked Threshold (`{short_ver}`) |",
        "|---|---|---|",
    ]
    if af3b:
        lines.append(
            f"| AF3 Seed Budget | `holo` / `apo1x` / `apo2x` / `sel_tag_scr_v2` (total) | "
            f"`{af3b['holo']}` / `{af3b['apo1x']}` / `{af3b['apo2x']}` / `{af3b['sel_tag_scr_v2']}` (`{af3b['total']}` seeds) |"
        )
    lines.extend([
        f"| Hard Hygiene | `max_cys` / `forbid_nxst_sequon` / `forbid_furin_site` / `clean_fto_required` | `{hh['max_cys']}` / `{hh['forbid_nxst_sequon']}` / `{hh['forbid_furin_site']}` / `{hh['clean_fto_required']}` |",
        f"| Hard Hygiene | `max_isoelectric_point` / `camsol_min7_blowout_floor` | `<= {hh['max_isoelectric_point']}` / `>= {hh['camsol_min7_blowout_floor']}` |",
        f"| Pre-AF3 Harvest | `ros_dG` / `ros_pack` / `rism_required` | `[{pre['ros_dG_overpack_warn']}, {pre['ros_dG_max']}]` / `>= {pre['ros_pack_min']}` / `{pre.get('rism_required', True)}` |",
        f"| Pre-AF3 Harvest | `pka_acid` / `dpka` (KD, KN) / `cycA` / `intA` | `>= {pre['pka_acid_min']}` / `<= {pre['dpka_max']['KD']}, {pre['dpka_max']['KN']}` / `<= {pre['cycA_max']}` / `>= {pre['intA_min']}` |",
        f"| Pre-AF3 Harvest | `max_seqs_per_parent_backbone` / `target_af3_batch_cap` | `{pre['max_seqs_per_parent_backbone']}` / `{pre['target_af3_batch_cap']}` |",
    ])
    if p0b:
        lines.append(
            f"| Pillar 0b (`p0b_v31`) | `ptm` / `dgap_mean,p10,p90` / `wHB` / `nnHB` / `hb_frac` / `wall>=75` / `S1A frac` | "
            f"`>= {p0b['ptm_min']}` / `±{p0b['abs_dgap_mean_max']},{p0b['dgap_p10_min']},{p0b['dgap_p90_max']}` / `< {p0b['wHB_core_lt']}` / `<= {p0b['core_nnHB_max']}` / `>= {p0b['unmasked_core_hb_frac_min']}` / `>= {p0b['frac_wall_ge75_min']}` / `>= {p0b['s1a_pass_frac_min']}` (S2 superseded by apo MD) |"
        )
    a2_1s = s1a.get("apo2x_ipsae_1s_max", s1a.get("apo2x_ipsae_blowout_max", 0.6))
    a2_gz = s1a.get("apo2x_ipsae_grayzone_low")
    if a2_gz is not None:
        a2_txt = f"< {a2_1s} (gz [{a2_gz}, {a2_1s}) -> 3s<{s1a.get('apo2x_ipsae_3s_mean_max', 0.4)}, iptm3<{s1a.get('apo2x_iptm_3s_mean_max', 0.5)})"
    else:
        a2_txt = f"< {a2_1s}"
    lines.append(
        f"| Stage-1A Layer A | `apo1x_ptm` / `holo_ipsae` / `frac_cat_comp_15` / `apo2x_1s` / `scr_ipsae` | "
        f"`>= {s1a['apo1x_ptm_mean_min']}` / `>= {s1a['holo_ipsae_mean_min']}` / `>= {s1a.get('frac_cat_comp_15_min', 0.5)}` / `{a2_txt}` / `< {s1a.get('scr_ipsae_mean_max', 0.35)}` |"
    )
    lines.append(
        f"| Stage-1A Layer A | `n_charged4_af3` / `ros_dG` / `ros_sc` / `max_shell1_farep` / `d_E_D_postrelax` | "
        f"`<= {s1a.get('n_charged4_af3_max', 0)}` / `<= {s1a['ros_dG_max']}` / `>= {s1a['ros_sc_min']}` / `<= {s1a.get('max_shell1_farep_max', 4.0)}` / `<= {s1a.get('d_E_D_postrelax_max', 4.0)}` |"
    )
    lines.append(
        f"| Stage-1A Retired | `rism_required` / `aimnet2_required` / `use_qC_x_qT_hard_gate` | "
        f"`{s1a.get('rism_required', True)}` / `{s1a.get('aimnet2_required', True)}` / `{s1a['use_qC_x_qT_hard_gate']}` |"
    )
    if lb:
        th = lb["thresholds"]
        lines.append(
            f"| Layer B Logit Thresholds | `tau_s1a_route` / `tau_s1a_high_conf` / `tau_s2_lock` / `borderline_floor` | "
            f"`>= {th['tau_s1a_route']}` / `>= {th['tau_s1a_high_conf']}` / `>= {th['tau_s2_lock']}` / `[{th['tau_s2_borderline_floor']}, {th['tau_s2_lock']})` |"
        )
    if qc:
        lines.append(
            f"| QC Warnings (non-blocking) | `HIGH_PKA_DESOLVATION` (cap) / `NEGATIVE_DEGHOST_DPKA` / `LOW_KD_ACID_COUPLING` | "
            f"`pKa > {qc['high_pka_desolvation_gt']}` (`<= {qc['high_pka_portfolio_cap']}` genes) / `dpka_deghost < {qc['negative_deghost_dpka_lt']}` / `W_EA < {qc['low_kd_acid_coupling_w_ea_lt']}` |"
        )
    tag_geom_label = "`tagR`" if "mean_tag_aligned_rmsd_A_max" in s2a["common"] else "`b1_tag_int`"
    tag_geom_val = (
        f"<= {s2a['common']['mean_tag_aligned_rmsd_A_max']}"
        if "mean_tag_aligned_rmsd_A_max" in s2a["common"]
        else f"<= {s2a['common'].get('b1_tag_int_mean_max', 3.5)}"
    )
    ti_hb_label = " / `hb_tot`" if "ti_hb_tot_med_min" in s2b else ""
    ti_hb_val = f" / `>= {s2b['ti_hb_tot_med_min']['KD']}`" if "ti_hb_tot_med_min" in s2b else ""
    lines.extend([
        f"| Stage-2A (`b1_holo_neut`) | Common: `b1_p_dnz_lt4p5` / {tag_geom_label} / `fitcore_b_rmsd` / `d_nz_cg` / `wat4` (KD, KN) | `>= {s2a['common'].get('b1_p_dnz_lt4p5_min', s2a['common']['p_tag_retained_lt4A_min'])}` / `{tag_geom_val}` / `<= {s2a['common'].get('b1_fitcore_b_rmsd_A_max', 4.0)}` / `<= {s2a['common']['d_nz_cg_mean_A_max']}` / `<= {s2a['common']['wat4_max']['KD']}, {s2a['common']['wat4_max']['KN']}` |",
        f"| Stage-2A (`b1_holo_neut`) | KD Primary: `d_glu_leave` / `hb_tot` / (`hb_tri` or `dir_he2_od2`) | `<= {s2a['kd_triad']['primary_d_glu_leave_max']}` / `>= {s2a['kd_triad']['primary_hb_total_min']}` / `>= {s2a['kd_triad']['primary_hb_tri_min']}` or `>= {s2a['kd_triad']['primary_dir_he2_od2_min']}` |",
        f"| Stage-2A (`b1_holo_neut`) | KD Bridge: `dl` / `wat4` / `hb_tri` / `d_glu_lys` / `pRet` | `<= {s2a['kd_triad']['bridge_fallback']['d_glu_leave_max']}` / `<= {s2a['kd_triad']['bridge_fallback']['wat4_max']}` / `>= {s2a['kd_triad']['bridge_fallback']['hb_tri_min']}` / `<= {s2a['kd_triad']['bridge_fallback']['d_glu_lys_max']}` / `>= {s2a['kd_triad']['bridge_fallback']['p_tag_retained_lt4A_min']}` |",
        f"| Stage-2A (`b1_holo_neut`) | KN Primary / Bridge: `dl` / (`hb_tri` & `d_glu_lys`) | `<= {s2a['kn_triad']['primary_d_glu_leave_max']}` / (`>= {s2a['kn_triad']['bridge_fallback']['hb_tri_min']}` & `<= {s2a['kn_triad']['bridge_fallback']['d_glu_lys_max']}`) |",
        f"| Stage-2A Triage | `kill_1rep_p_dnz` / `kill_1rep_fitcore` / `zone2_3rep` | `< {s2a['sequential_triage'].get('fold_kill_1rep_p_dnz_max', 0.65)}` / `> {s2a['sequential_triage'].get('fold_kill_1rep_fitcore_b_rmsd_max', 4.5)}` / `mean3 >= {s2a['sequential_triage'].get('zone2_rep3_mean_min', 0.8)} & >= {s2a['sequential_triage'].get('zone2_rep3_min_reps', 2)}/3 >= {s2a['sequential_triage'].get('zone2_rep3_rep_floor', 0.75)}` |",
        f"| Stage-2B (`ti_3x2ns`) | `min_reps` / `wat4` (KD, KN) / `dl` (KD, KN){ti_hb_label} | `>= {s2b['min_reps_pass']}/3` / `<= {s2b['ti_wat4_med_max']['KD']}, {s2b['ti_wat4_med_max']['KN']}` / `<= {s2b['ti_d_leave_med_max']['KD']}, {s2b['ti_d_leave_med_max']['KN']}`{ti_hb_val} |",
        f"| Stage-2C (`apo_5ns`) | `apo310_core_rmsd` / `apo350_lh_rmsd` / `sasa` / `patch` | `<= {s2c['apo310_core_rmsd_max']}` / `<= {s2c['apo350_last_half_core_rmsd_blowout_max']}` / `<= {s2c['apo350_last_half_hyd_sasa_blowout_max']}` / `<= {s2c['apo350_last_half_max_patch_blowout_max']}` |",
        END_MARKER,
    ])
    return "\n".join(lines) + "\n"


def _replace_block(text: str, block: str) -> str:
    if START_MARKER in text and END_MARKER in text:
        i0 = text.index(START_MARKER)
        i1 = text.index(END_MARKER) + len(END_MARKER)
        if i1 < len(text) and text[i1 : i1 + 1] == "\n":
            i1 += 1
        return text[:i0] + block + text[i1:]
    sep = "\n" if text.endswith("\n") else "\n\n"
    return text + sep + block


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--yaml", type=Path, default=DEFAULT_GATES_YAML)
    ap.add_argument("--agents-md", type=Path, default=DEFAULT_AGENTS_MD)
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--print", dest="do_print", action="store_true")
    mode.add_argument("--write", dest="do_write", action="store_true")
    mode.add_argument("--check", dest="do_check", action="store_true")
    args = ap.parse_args()

    block = render_table(args.yaml)
    if args.do_print:
        sys.stdout.write(block)
        return 0

    agents_md = Path(args.agents_md)
    if not agents_md.is_file():
        print(f"ERROR: missing {agents_md}", file=sys.stderr)
        return 2
    current = agents_md.read_text(encoding="utf-8")

    if args.do_write:
        updated = _replace_block(current, block)
        agents_md.write_text(updated, encoding="utf-8")
        print(f"WROTE {agents_md} ({len(block)} bytes table block)")
        return 0

    if START_MARKER not in current or END_MARKER not in current:
        print(f"STALE: markers missing in {agents_md}", file=sys.stderr)
        return 1
    i0 = current.index(START_MARKER)
    i1 = current.index(END_MARKER) + len(END_MARKER)
    existing = current[i0:i1].strip()
    if existing != block.strip():
        print(f"STALE: table in {agents_md} does not match {args.yaml}", file=sys.stderr)
        return 1
    print(f"OK: {agents_md} matches {args.yaml}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
