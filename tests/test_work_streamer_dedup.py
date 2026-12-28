"""Unit tests for CA-coordinate hash & (cseq, tseq) deduplication in work_per_bb_streamer_to_cloud2."""
from __future__ import annotations

import json
from pathlib import Path
import sys

import pytest

SCRIPTS_BURST = Path(__file__).resolve().parents[1] / "scripts" / "burst"
if str(SCRIPTS_BURST) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_BURST))

import work_per_bb_streamer_to_cloud2 as streamer  # noqa: E402


def _make_pdb(
    path: Path,
    coords: list[tuple[str, int, float, float, float]],
    *,
    header: str = "HEADER    TEST A                                  22-DEC-26",
    bfactor: float = 20.00,
    include_non_ca: bool = True,
) -> Path:
    lines = [header, "CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1"]
    atom_id = 1
    for ch, resseq, x, y, z in coords:
        if include_non_ca:
            lines.append(
                f"ATOM  {atom_id:5d}  N   ALA {ch:1s}{resseq:4d}    "
                f"{x - 1.2:8.3f}{y:8.3f}{z:8.3f}  1.00{bfactor:6.2f}           N"
            )
            atom_id += 1
        lines.append(
            f"ATOM  {atom_id:5d}  CA  ALA {ch:1s}{resseq:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfactor:6.2f}           C"
        )
        atom_id += 1
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def _make_cif(
    path: Path,
    coords: list[tuple[str, int, float, float, float]],
    *,
    entry_id: str = "sample_a",
    date: str = "2026-12-22",
    time_str: str = "01:02:03",
    author: str = "root",
) -> Path:
    lines = [
        f"data_{entry_id}",
        "#",
        f"_entry.id       {entry_id}",
        f"_entry.author   {author}",
        f"_entry.date     {date}",
        f"_entry.time     {time_str}",
        "#",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_asym_id",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.pdbx_PDB_model_num",
    ]
    for ch, resseq, x, y, z in coords:
        lines.append(
            f"ATOM N N . ALA {ch} {resseq} {resseq} {ch} {x - 1.2:.4f} {y:.4f} {z:.4f} 1"
        )
        lines.append(
            f"ATOM C CA . ALA {ch} {resseq} {resseq} {ch} {x:.4f} {y:.4f} {z:.4f} 1"
        )
    lines.append("#")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_ca_hash_ignores_pdb_and_cif_headers_and_bfactors(tmp_path: Path) -> None:
    coords = [("A", 1, 1.234, -2.341, 0.001), ("A", 2, 4.560, 5.670, -0.001), ("B", 1, 9.0, 8.0, 7.0)]

    pdb1 = _make_pdb(tmp_path / "p1.pdb", coords, header="HEADER    RUN_1", bfactor=10.0)
    pdb2 = _make_pdb(tmp_path / "p2.pdb", coords, header="HEADER    RUN_2", bfactor=88.5, include_non_ca=False)
    cif1 = _make_cif(tmp_path / "c1.cif", coords, entry_id="one", date="2026-12-19", time_str="00:05:02", author="a")
    cif2 = _make_cif(tmp_path / "c2.cif", coords, entry_id="two", date="2026-12-22", time_str="19:45:11", author="b")

    h_p1 = streamer.ca_coord_hash(pdb1)
    h_p2 = streamer.ca_coord_hash(pdb2)
    h_c1 = streamer.ca_coord_hash(cif1)
    h_c2 = streamer.ca_coord_hash(cif2)

    assert h_p1 == h_p2
    assert h_c1 == h_c2
    assert h_p1 == h_c1


def test_ca_hash_separates_0p5_angstrom_perturbation(tmp_path: Path) -> None:
    base_coords = [("A", 1, 1.234, -2.341, 3.456), ("A", 2, 4.560, 5.670, 6.780)]
    pert_coords = [("A", 1, 1.234, -2.341, 3.456), ("A", 2, 5.060, 5.670, 6.780)]

    p_base = _make_pdb(tmp_path / "base.pdb", base_coords)
    p_pert = _make_pdb(tmp_path / "pert.pdb", pert_coords)
    c_base = _make_cif(tmp_path / "base.cif", base_coords)
    c_pert = _make_cif(tmp_path / "pert.cif", pert_coords)

    assert streamer.ca_coord_hash(p_base) != streamer.ca_coord_hash(p_pert)
    assert streamer.ca_coord_hash(c_base) != streamer.ca_coord_hash(c_pert)


def test_ca_hash_normalizes_signed_zero_and_fails_closed_on_empty(tmp_path: Path) -> None:
    p_neg0 = _make_pdb(tmp_path / "neg0.pdb", [("A", 1, -0.001, 0.0, 1.0)])
    p_pos0 = _make_pdb(tmp_path / "pos0.pdb", [("A", 1, 0.001, -0.002, 1.0)])
    assert streamer.ca_coord_hash(p_neg0) == streamer.ca_coord_hash(p_pos0)

    empty_pdb = tmp_path / "empty.pdb"
    empty_pdb.write_text("HEADER EMPTY\nEND\n", encoding="utf-8")
    with pytest.raises(ValueError):
        streamer.ca_coord_hash(empty_pdb)

    with pytest.raises(FileNotFoundError):
        streamer.ca_coord_hash(tmp_path / "missing.cif")


def test_dedup_prefers_already_done_canonical_backbone(tmp_path: Path) -> None:
    dup_coords = [("A", 1, 0.0, 1.0, 2.0), ("A", 2, 3.8, 1.0, 2.0)]
    uniq_coords = [("A", 1, 0.0, 1.0, 2.0), ("A", 2, 4.3, 1.0, 2.0)]

    p_dup1 = _make_pdb(tmp_path / "dup1.pdb", dup_coords)
    p_dup2 = _make_pdb(tmp_path / "dup2.pdb", dup_coords)
    p_dup3 = _make_pdb(tmp_path / "dup3.pdb", dup_coords)
    p_uniq = _make_pdb(tmp_path / "uniq.pdb", uniq_coords)

    queue = [
        {"uid": "bb_dup_1", "pdb": str(p_dup1), "group": "g1"},
        {"uid": "bb_uniq", "pdb": str(p_uniq), "group": "g1"},
        {"uid": "bb_dup_2_done", "pdb": str(p_dup2), "group": "g1"},
        {"uid": "bb_dup_3", "pdb": str(p_dup3), "group": "g2"},
    ]

    deduped, stats = streamer.deduplicate_queue_by_ca_hash(queue, done_uids={"bb_dup_2_done"})
    assert [r["uid"] for r in deduped] == ["bb_uniq", "bb_dup_2_done"]
    assert stats["n_input"] == 4
    assert stats["n_unique_ca_hashes"] == 2
    assert stats["dedup_skipped_n"] == 2
    assert stats["n_dup_groups"] == 1
    assert stats["max_group_size"] == 3
    assert stats["n_done_preferred"] == 1


def test_bundle_stream_wave_deduplicates_seq_pairs(tmp_path: Path) -> None:
    rel_pdb = tmp_path / "relaxed.pdb"
    rel_pdb.write_text("ATOM" + (" " * 2000) + "\n", encoding="utf-8")

    gver = streamer.EXPECTED_GATES_VERSION
    gsha = streamer.EXPECTED_GATES_SHA256

    def _entry(cid: str, uid: str, cseq: str, tseq: str) -> dict:
        return {
            "entry": {
                "catcher_id": cid,
                "uid": uid,
                "chemistry": "Lys-Asp",
                "L_T": len(tseq),
                "idx_k": 5,
                "idx_e": 10,
                "idx_d": 3,
                "lys": ["A", 5],
                "glu": ["A", 10],
                "asx": ["B", 3],
                "cseq": cseq,
                "tseq": tseq,
                "scr_v2": tseq[::-1],
                "track_c_score": 9.5,
                "composite_feasibility": 1.2,
                "relaxed_pdb": str(rel_pdb),
                "gates_version": gver,
                "gates_sha256": gsha,
            },
            "tier": "trackc",
            "source_tag": "w10o_unused",
            "ss_class": "all_alpha",
        }

    batch = [
        _entry("c1", "u1", "ACDEFGHIK", "LMNPQRST"),
        _entry("c2", "u2", "ACDEFGHIK", "LMNPQRST"),  # duplicate (cseq, tseq)
        _entry("c3", "u3", "ACDEFGHIL", "LMNPQRST"),
    ]
    bundle_dir, meta = streamer.bundle_stream_wave(
        wave_id="test_wave_0001",
        entries_with_meta=batch,
        waves_root=tmp_path / "waves",
        gates_meta={"gates_version": gver, "gates_sha256": gsha},
        cloud2_inbox="/tmp/inbox",
        schema_ref_json=None,
    )
    selected = json.loads((bundle_dir / "preaf3" / "selected_catchers_w12a_v3.json").read_text())
    assert [r["catcher_id"] for r in selected] == ["c1", "c3"]
    assert meta["n_selected"] == 2
    assert meta["n_seq_dups_dropped"] == 1
