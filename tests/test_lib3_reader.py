"""Tests for `.lib3` specification artifacts, peak codec, reader, queries, and CLI."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import numpy as np
import pytest

from masster_format import (
    LIB3_FORMAT,
    LIB3_MSN_VERSION,
    LIB3_VERSION,
    Lib3Reader,
    NotSqlite5Error,
    UnsupportedFormatError,
    inspect_lib3,
    is_lib3,
    load_lib3,
    open_lib3_db,
    pack_peaks,
    query_lib3_by_mz,
    unpack_peaks,
)
from masster_format._cli import main as cli_main

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_lib3_spec_ddl_and_schema_json_valid():
    ddl_path = REPO_ROOT / "spec" / "lib3_ddl.sql"
    schema_path = REPO_ROOT / "spec" / "lib3_schema.json"

    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    assert schema["format"] == LIB3_FORMAT
    assert schema["version"] == LIB3_VERSION
    assert schema["msn_version"] == LIB3_MSN_VERSION
    assert set(schema["tables"]) == {"lib", "ms2", "msn"}

    con = sqlite3.connect(":memory:")
    try:
        con.executescript(ddl_path.read_text(encoding="utf-8"))
        tables = {
            row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")
        }
        indexes = {
            row[0]
            for row in con.execute(
                "SELECT name FROM sqlite_master WHERE type = 'index' AND name NOT LIKE 'sqlite_autoindex_%'"
            )
        }
    finally:
        con.close()

    assert {"meta", "lib", "ms2", "msn"} <= tables
    assert indexes == {
        "idx_lib_pol_mz",
        "idx_lib_z_mz",
        "idx_lib_inchikey",
        "idx_msn_root",
        "idx_msn_parent",
        "idx_msn_cmpd",
    }


def test_pack_unpack_peaks_roundtrip_and_limits():
    # Unsorted peak order is preserved verbatim; 5-decimal m/z values are exact.
    mz = np.array([188.07061, 118.06512, 146.06003])
    inty = np.array([1000.0, 350.0, 650.0])
    mz_b, inty_b, base = pack_peaks(mz, inty)
    assert base == pytest.approx(1000.0)
    assert len(inty_b) == 2 * len(mz)

    mz_out, inty_out = unpack_peaks(mz_b, inty_b, base)
    assert np.allclose(mz_out, mz, atol=1e-12)
    assert np.allclose(inty_out, inty, rtol=1e-4)

    # Empty spectrum
    mz_e, inty_e, base_e = pack_peaks(np.array([]), np.array([]))
    assert base_e == 0.0
    assert inty_e == b""
    mz_e_out, inty_e_out = unpack_peaks(mz_e, inty_e, base_e)
    assert mz_e_out.size == 0
    assert inty_e_out.size == 0

    # All-zero intensities
    mz_z, inty_z, base_z = pack_peaks(np.array([100.1, 200.2]), np.array([0.0, 0.0]))
    assert base_z == 0.0
    mz_z_out, inty_z_out = unpack_peaks(mz_z, inty_z, base_z)
    assert np.allclose(mz_z_out, [100.1, 200.2])
    assert np.array_equal(inty_z_out, [0.0, 0.0])

    # Reject non-finite and out-of-range m/z
    with pytest.raises(ValueError, match="Non-finite"):
        pack_peaks(np.array([100.0, np.nan]), np.array([1.0, 2.0]))
    with pytest.raises(ValueError, match="21475"):
        pack_peaks(np.array([25000.0]), np.array([1.0]))

    # Corrupt blob length detection
    with pytest.raises(ValueError, match="inty blob length"):
        unpack_peaks(mz_b, inty_b[:-2], base)


def test_lib3_detection_and_open_errors(tmp_path: Path, demo_lib3: Path, dda_sample5: Path):
    assert is_lib3(demo_lib3)
    assert not is_lib3(dda_sample5)

    with pytest.raises(FileNotFoundError):
        open_lib3_db(tmp_path / "missing.lib3")

    h5 = tmp_path / "legacy.lib5"
    h5.write_bytes(b"\x89HDF\r\n\x1a\n" + b"\x00" * 32)
    assert not is_lib3(h5)
    with pytest.raises(NotSqlite5Error, match="HDF5"):
        open_lib3_db(h5)

    junk = tmp_path / "junk.lib3"
    junk.write_bytes(b"not sqlite")
    with pytest.raises(NotSqlite5Error):
        open_lib3_db(junk)

    with pytest.raises(UnsupportedFormatError, match="lib"):
        open_lib3_db(dda_sample5)

    bad_ver = tmp_path / "v2.lib3"
    con = sqlite3.connect(str(bad_ver))
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute("CREATE TABLE lib (lib_id INTEGER PRIMARY KEY)")
    con.execute("CREATE TABLE ms2 (lib_id INTEGER PRIMARY KEY, mz BLOB, inty BLOB, base REAL)")
    con.executemany("INSERT INTO meta VALUES (?, ?)", [("format", "lib3"), ("version", "99")])
    con.commit()
    con.close()
    with pytest.raises(UnsupportedFormatError, match="version"):
        open_lib3_db(bad_ver)


def test_load_lib3_full_and_polarity_filtered(demo_lib3: Path, demo_lib3_ms2_only: Path):
    full = load_lib3(demo_lib3)
    assert full.version == "1"
    assert full.msn_version == "1"
    assert len(full.lib_df) == 4
    assert len(full.lib_ms2) == 7
    assert full.lib_msn is not None and len(full.lib_msn) == 3
    assert full.lib_msn_peaks is not None and len(full.lib_msn_peaks) == 6

    # Entry without MS2 has null span indices and returns None from get_ms2
    entry4 = full.get_entry(4)
    assert entry4["name"] == "NoMS2Entry"
    assert entry4["ms2_start_idx"] is None
    assert entry4["ms2_end_idx"] is None
    assert full.get_ms2(4) is None

    spec1 = full.get_ms2(1)
    assert spec1 is not None
    assert np.allclose(spec1.mz, [118.0651, 146.0600, 188.0706])
    assert np.allclose(spec1.inty, [350.0, 650.0, 1000.0], rtol=1e-4)
    assert spec1.precursor_mz == pytest.approx(205.09715)

    tree1 = full.get_msn_tree(1)
    assert tree1["ms_level"].to_list() == [2, 3]
    assert tree1["parent_id"].to_list() == [None, 1]

    # Polarity filtering pushes down to lib, ms2, and msn
    pos = load_lib3(demo_lib3, polarity="positive")
    assert pos.lib_df["lib_id"].to_list() == [1, 2, 4]
    assert pos.lib_df["ms2_start_idx"].to_list() == [0, 3, None]
    assert pos.lib_df["ms2_end_idx"].to_list() == [2, 4, None]
    assert len(pos.lib_ms2) == 5
    assert pos.lib_msn is not None and pos.lib_msn["msn_id"].to_list() == [1, 2]

    neg = load_lib3(demo_lib3, polarity="negative")
    assert neg.lib_df["lib_id"].to_list() == [3]
    assert len(neg.lib_ms2) == 2
    assert neg.lib_msn is not None and neg.lib_msn["msn_id"].to_list() == [3]

    # MS2-only library omits msn table
    ms2_only = load_lib3(demo_lib3_ms2_only)
    assert ms2_only.msn_version is None
    assert ms2_only.lib_msn is None
    assert ms2_only.lib_msn_peaks is None
    assert len(ms2_only.lib_df) == 4


def test_lib3_indexed_queries_and_query_plans(demo_lib3: Path):
    # Verify SQLite uses idx_lib_pol_mz and idx_lib_inchikey
    con = open_lib3_db(demo_lib3)
    try:
        plan_mz = " ".join(
            row[3]
            for row in con.execute(
                "EXPLAIN QUERY PLAN SELECT * FROM lib "
                "WHERE (CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END) = 1 "
                "AND mz >= 200.0 AND mz <= 210.0"
            ).fetchall()
        )
        plan_ik = " ".join(
            row[3]
            for row in con.execute(
                "EXPLAIN QUERY PLAN SELECT * FROM lib WHERE inchikey = 'QIVBCDIJIAJPQS-VIFPVBQESA-N'"
            ).fetchall()
        )
    finally:
        con.close()
    assert "idx_lib_pol_mz" in plan_mz
    assert "idx_lib_inchikey" in plan_ik

    df_pos, ms2_pos = query_lib3_by_mz(demo_lib3, 200.0, 210.0, polarity="positive")
    assert df_pos["lib_id"].to_list() == [1]
    assert np.allclose(ms2_pos["mz"].to_numpy(), [118.0651, 146.0600, 188.0706])

    df_empty, ms2_empty = query_lib3_by_mz(demo_lib3, 900.0, 950.0, polarity="positive")
    assert df_empty.is_empty()
    assert ms2_empty.is_empty()
    assert "ms2_start_idx" in df_empty.columns

    with Lib3Reader(demo_lib3) as reader:
        ik_df, ik_ms2 = reader.query_by_inchikey("QIVBCDIJIAJPQS-VIFPVBQESA-N")
        assert ik_df["lib_id"].to_list() == [1, 3]
        assert len(ik_ms2) == 5

        single = reader.read_ms2_spectrum(2)
        assert single is not None
        assert np.allclose(single.mz, [110.0713, 138.0662])
        assert reader.read_ms2_spectrum(4) is None

        tree_df, tree_peaks = reader.read_msn_tree(1)
        assert tree_df["ms_level"].to_list() == [2, 3]
        assert len(tree_peaks) == 4


def test_lib3_inspect_and_cli(demo_lib3: Path, capsys: pytest.CaptureFixture[str]):
    info = inspect_lib3(demo_lib3)
    assert info["format"] == "lib3"
    assert info["version"] == "1"
    assert info["msn_version"] == "1"
    assert info["n_entries"] == 4
    assert info["n_positive"] == 3
    assert info["n_negative"] == 1
    assert info["n_ms2_entries"] == 3
    assert info["has_msn"] is True
    assert info["n_msn_entries"] == 3
    assert "idx_lib_pol_mz" in info["indexes"]

    assert cli_main([str(demo_lib3)]) == 0
    out = capsys.readouterr().out
    assert "Format:   lib3 v1 (msn v1)" in out
    assert "MSn:" in out

    assert cli_main([str(demo_lib3), "--json"]) == 0
    parsed = json.loads(capsys.readouterr().out)
    assert parsed["format"] == "lib3"
    assert parsed["n_entries"] == 4


def test_lib3_rejects_wrong_intensity_lengths_even_when_batch_total_matches(demo_lib3: Path):
    with sqlite3.connect(demo_lib3) as con:
        # Swap the two- and three-peak intensity blobs without changing the batch size.
        first, second = con.execute("SELECT inty FROM ms2 ORDER BY lib_id LIMIT 2")
        con.executemany("UPDATE ms2 SET inty = ? WHERE lib_id = ?", [(second[0], 1), (first[0], 2)])
    with pytest.raises(ValueError, match="inty blob length"):
        load_lib3(demo_lib3)
    with pytest.raises(ValueError, match="inty blob length"):
        query_lib3_by_mz(demo_lib3, 0.0, 1000.0)
