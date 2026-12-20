"""Low-level container, codec, URI, and edge-case tests for masster_format.sqlite5."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

import numpy as np
import polars as pl
import pytest

from masster_format import (
    SAMPLE_FORMAT,
    STUDY_FORMAT,
    FrameNotFoundError,
    NotSqlite5Error,
    UnsupportedFormatError,
    inspect_file,
    is_legacy_hdf5,
    is_sqlite5,
    list_frames,
    open_db,
    read_frame,
    undelta,
)
from masster_format.sqlite5 import decode_objects


def _delta(values: np.ndarray) -> np.ndarray:
    a = np.ascontiguousarray(values)
    return np.diff(a.view(f"<i{a.itemsize}").astype(np.int64), prepend=np.int64(0))


@pytest.mark.parametrize("dtype", [np.float64, np.float32])
def test_undelta_bit_exact_roundtrip(dtype):
    values = np.array(
        [0.0, 50.0001234, 100.0, 100.00001, 999.9999, 12.345, -0.5, 0.0],
        dtype=dtype,
    )
    decoded = undelta(_delta(values), dtype)
    assert decoded.dtype == dtype
    assert np.array_equal(
        decoded.view(f"<u{decoded.itemsize}"), values.view(f"<u{values.itemsize}")
    )


def test_undelta_empty():
    out = undelta(np.empty(0, dtype=np.int64), "float64")
    assert out.dtype == np.float64
    assert out.size == 0


def test_magic_detection_and_open_errors(tmp_path: Path, dda_sample5: Path):
    assert is_sqlite5(dda_sample5)
    assert not is_legacy_hdf5(dda_sample5)

    # Missing file
    with pytest.raises(FileNotFoundError):
        open_db(tmp_path / "does_not_exist.sample5")

    # Legacy HDF5 signature
    h5_fake = tmp_path / "old.sample5"
    h5_fake.write_bytes(b"\x89HDF\r\n\x1a\n" + b"\x00" * 32)
    assert is_legacy_hdf5(h5_fake)
    assert not is_sqlite5(h5_fake)
    with pytest.raises(NotSqlite5Error, match="legacy HDF5"):
        open_db(h5_fake)

    # Arbitrary non-SQLite file
    junk = tmp_path / "junk.sample5"
    junk.write_bytes(b"not a database at all")
    with pytest.raises(NotSqlite5Error):
        open_db(junk)

    # Plain SQLite DB without meta/blob tables
    plain_db = tmp_path / "plain.sqlite"
    con = sqlite3.connect(str(plain_db))
    con.execute("CREATE TABLE other (id INTEGER)")
    con.commit()
    con.close()
    with pytest.raises(UnsupportedFormatError, match="meta"):
        open_db(plain_db)

    # Wrong expected_format
    with pytest.raises(UnsupportedFormatError, match="Expected format"):
        open_db(dda_sample5, expected_format=STUDY_FORMAT)

    # Wrong format_version
    bad_ver = tmp_path / "v9.sample5"
    con = sqlite3.connect(str(bad_ver))
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute(
        "CREATE TABLE blob (name TEXT, part INTEGER, lo REAL, hi REAL, nrows INTEGER, data BLOB)"
    )
    con.executemany(
        "INSERT INTO meta VALUES (?, ?)",
        [("format", json.dumps(SAMPLE_FORMAT)), ("format_version", json.dumps("9.0"))],
    )
    con.commit()
    con.close()
    with pytest.raises(UnsupportedFormatError, match="format_version"):
        open_db(bad_ver, expected_format=SAMPLE_FORMAT)


def test_uri_special_characters_and_spaces(tmp_path: Path, builder_module):
    special_dir = tmp_path / "dir with spaces #1"
    special_dir.mkdir()
    path = builder_module.build_dda_sample5(special_dir / "run #2.sample5")
    con = open_db(path, expected_format=SAMPLE_FORMAT)
    try:
        frames = list_frames(con)
        assert "features" in frames
        assert frames["ms1"].n_parts == 2
    finally:
        con.close()


def test_decode_objects_out_of_order_pos_json_and_masks():
    # Simulates mzforge sorting spectra by (pos, scan_index, row) so rows are interleaved
    # and explicitly tests out-of-order _pos, _json_ attributes, and partial _has_ masks.
    mz_all = np.array([200.0, 210.0, 100.0, 150.0, 300.0])
    hdr = pl.DataFrame(
        {
            "_row": [0, 0, 1],
            "_pos": [1, 0, 0],  # intentionally reversed _pos for row 0
            "_n": [2, 2, 1],
            "precursor_mz": [500.0, 500.0, 600.0],
            "_has_weight": [True, False, True],
            "_json_tags": ['["second"]', '["first"]', None],
            "_dtype": ["float64", "float64", "float64"],
        }
    )
    vals = pl.DataFrame(
        {
            "mz@delta": _delta(mz_all),
            "inty": np.array([20.0, 21.0, 10.0, 15.0, 30.0], dtype=np.float32),
            "weight": np.array([0.8, 0.9, 1.0, 1.0, 0.5], dtype=np.float64),
        }
    )
    decoded = decode_objects({"": hdr, "#v": vals}, kind="specs", nrows=3)
    assert len(decoded) == 3
    assert decoded[2] is None

    # Row 0 must be sorted by _pos: pos=0 first, pos=1 second
    row0 = decoded[0]
    assert len(row0) == 2
    assert row0[0].tags == ["first"]
    assert np.array_equal(row0[0].mz, [100.0, 150.0])
    assert row0[0].inty.dtype == np.float32
    assert getattr(row0[0], "weight", None) is None

    assert row0[1].tags == ["second"]
    assert np.array_equal(row0[1].mz, [200.0, 210.0])
    assert np.array_equal(row0[1].weight, [0.8, 0.9])

    # Row 1
    assert len(decoded[1]) == 1
    assert decoded[1][0].tags is None
    assert np.array_equal(decoded[1][0].weight, [0.5])


def test_decode_objects_empty_header():
    empty_hdr = pl.DataFrame(
        schema={"_row": pl.Int64, "_pos": pl.Int64, "_n": pl.Int64, "_shape": pl.List(pl.Int64)}
    )
    empty_vals = pl.DataFrame(schema={"v": pl.Float64})
    assert decode_objects({"": empty_hdr, "#v": empty_vals}, kind="array", nrows=4) == [None] * 4


def test_inspect_file_and_required_frame_error(dda_sample5: Path):
    info = inspect_file(dda_sample5)
    assert info["format"] == SAMPLE_FORMAT
    assert info["format_version"] == "4.0"
    assert set(info["frames"]) == {"scans", "ms1", "features", "ms2_all"}
    assert info["frames"]["ms1"]["n_parts"] == 2
    assert info["frames"]["ms1"]["min_lo"] == 10.0
    assert info["frames"]["ms1"]["max_hi"] == 25.0

    con = open_db(dda_sample5, expected_format=SAMPLE_FORMAT)
    try:
        assert read_frame(con, "nonexistent") is None
        with pytest.raises(FrameNotFoundError):
            read_frame(con, "nonexistent", required=True)
        with pytest.raises(ValueError, match="Unknown column"):
            read_frame(con, "scans", columns=["not_a_col"])
    finally:
        con.close()
