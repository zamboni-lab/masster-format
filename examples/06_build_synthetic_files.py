#!/usr/bin/env python3
"""Example 06: Build synthetic conformant SQLite3 v4.0 `.sample5` (DDA & DIA) and `.study5` files.

Useful for testing downstream tools or trying all examples without vendor raw data.
"""

from __future__ import annotations

import io
import json
import sqlite3
import sys
import zlib
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl


def _pq(df: pl.DataFrame) -> bytes:
    buf = io.BytesIO()
    df.write_parquet(buf, compression="zstd", statistics=False)
    return buf.getvalue()


def _delta(values: np.ndarray) -> np.ndarray:
    a = np.ascontiguousarray(values)
    return np.diff(a.view(f"<i{a.itemsize}").astype(np.int64), prepend=np.int64(0))


def _grid_encode(values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    grid, idx = np.unique(values, return_inverse=True)
    return _delta(grid), np.diff(idx.astype(np.int64), prepend=np.int64(0))


def _create_db(path: Path, fmt: str) -> sqlite3.Connection:
    if path.exists():
        path.unlink()
    con = sqlite3.connect(str(path))
    con.execute("PRAGMA page_size = 65536")
    con.execute("PRAGMA journal_mode = OFF")
    con.execute("PRAGMA synchronous = OFF")
    con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
    con.execute(
        "CREATE TABLE blob (name TEXT, part INTEGER, lo REAL, hi REAL, nrows INTEGER, data BLOB, "
        "PRIMARY KEY (name, part))"
    )
    con.executemany(
        "INSERT INTO meta VALUES (?, ?)",
        [("format", json.dumps(fmt)), ("format_version", json.dumps("4.0"))],
    )
    return con


def _put_meta(con: sqlite3.Connection, **items: Any) -> None:
    con.executemany(
        "INSERT OR REPLACE INTO meta VALUES (?, ?)",
        [(k, json.dumps(v)) for k, v in items.items()],
    )


def _put_frame_desc(
    con: sqlite3.Connection,
    name: str,
    columns: list[str],
    objects: dict[str, str] | None = None,
    delta: dict[str, str] | None = None,
) -> None:
    _put_meta(
        con,
        **{
            f"frame:{name}": {
                "columns": columns,
                "objects": objects or {},
                "delta": delta or {},
            }
        },
    )


def _put_blob(
    con: sqlite3.Connection,
    name: str,
    part: int,
    df: pl.DataFrame,
    lo: float | None = None,
    hi: float | None = None,
) -> None:
    con.execute(
        "INSERT INTO blob VALUES (?, ?, ?, ?, ?, ?)",
        (name, part, lo, hi, len(df), _pq(df)),
    )


def build_dda_sample5(path: Path) -> Path:
    """Create a synthetic DDA `.sample5` with multi-part MS1, chromatograms, MS2, and ms2_all."""
    con = _create_db(path, "masster-sample")
    try:
        _put_meta(
            con,
            file_path=str(path),
            file_source="demo_dda.mzML",
            timestamp="2026-01-15T10:00:00",
            file_type="dda",
            label="demo_dda",
            parameters={
                "sample": {"polarity": "pos", "type": "dda"},
                "find_features": {"level": 1, "tol_ppm": 10.0},
            },
        )

        scans = pl.DataFrame(
            {
                "scan_id": [0, 1, 2, 3, 4, 5],
                "cycle": [1, 1, 2, 2, 3, 4],
                "ms_level": [1, 2, 1, 2, 1, 1],
                "rt": [10.0, 10.2, 15.0, 15.3, 20.0, 25.0],
                "inty_tot": [1e5, 2e4, 2e5, 3e4, 1.5e5, 8e4],
                "inty_max": [5e4, 1e4, 9e4, 1.5e4, 7e4, 4e4],
                "prec_mz": [None, 205.0972, None, 312.1450, None, None],
                "energy": [None, 30.0, None, 35.0, None, None],
                "feature_id": [-1, 0, -1, 1, -1, -1],
                "ms_analyzer": ["FTMS", "FTMS", "FTMS", "FTMS", "FTMS", "FTMS"],
                "ms_analyzer_class": ["hrms", "hrms", "hrms", "hrms", "hrms", "hrms"],
            }
        )
        _put_frame_desc(con, "scans", scans.columns)
        _put_blob(con, "scans", 0, scans)

        # Two RT-indexed MS1 partitions (demonstrating partial RT-window reads)
        ms1_p0 = pl.DataFrame(
            {
                "cycle": pl.Series([1, 1, 2, 2], dtype=pl.Int32),
                "scan_id": [0, 0, 2, 2],
                "rt": [10.0, 10.0, 15.0, 15.0],
                "mz": _delta(np.array([205.0972, 312.1450, 205.0973, 312.1451])),
                "inty": [5e4, 1e4, 9e4, 6e4],
            }
        )
        ms1_p1 = pl.DataFrame(
            {
                "cycle": pl.Series([3, 3, 4, 4], dtype=pl.Int32),
                "scan_id": [4, 4, 5, 5],
                "rt": [20.0, 20.0, 25.0, 25.0],
                "mz": _delta(np.array([205.0971, 312.1449, 205.0972, 312.1452])),
                "inty": [7e4, 4e4, 3e4, 1e4],
            }
        )
        _put_frame_desc(con, "ms1", ms1_p0.columns, delta={"mz": "float64"})
        _put_blob(con, "ms1", 0, ms1_p0, lo=10.0, hi=15.0)
        _put_blob(con, "ms1", 1, ms1_p1, lo=20.0, hi=25.0)

        features = pl.DataFrame(
            {
                "feature_id": [0, 1],
                "feature_uid": [
                    "01950000-0000-7000-8000-000000000001",
                    "01950000-0000-7000-8000-000000000002",
                ],
                "mz": [205.0972, 312.1450],
                "rt": [15.0, 20.0],
                "rt_original": [15.0, 20.0],
                "rt_start": [10.0, 15.0],
                "rt_end": [20.0, 25.0],
                "rt_delta": [10.0, 10.0],
                "inty": [2.4e5, 1.2e5],
                "charge": [1, 1],
                "iso": [0, 0],
                "iso_of": [0, 1],
                "adduct": ["[M+H]+", "[M+H]+"],
                "ms2_scans": pl.Series([[1], [3]], dtype=pl.List(pl.Int64)),
                "ms2_frags": [3, 2],
            }
        )
        all_cols = [
            "feature_id",
            "feature_uid",
            "mz",
            "rt",
            "rt_original",
            "rt_start",
            "rt_end",
            "rt_delta",
            "inty",
            "charge",
            "iso",
            "iso_of",
            "adduct",
            "chrom",
            "ms1_spec",
            "ms2_scans",
            "ms2_specs",
            "ms2_frags",
        ]
        _put_frame_desc(
            con,
            "features",
            all_cols,
            objects={
                "chrom": "chrom",
                "ms1_spec": "array",
                "ms2_scans": "list",
                "ms2_specs": "specs",
            },
        )
        _put_blob(con, "features", 0, features)

        # Chromatograms via grid encoding
        rt_all = np.array([10.0, 15.0, 20.0, 25.0, 10.0, 15.0, 20.0, 25.0])
        grid_deltas, idx_deltas = _grid_encode(rt_all)
        _put_blob(
            con,
            "features.chrom",
            0,
            pl.DataFrame(
                {
                    "_row": [0, 1],
                    "_pos": [0, 0],
                    "_n": [4, 4],
                    "label": ["EIC mz=205.0972", "EIC mz=312.1450"],
                    "rt_unit": ["sec", "sec"],
                    "mz": [205.0972, 312.1450],
                    "feature_apex": [15.0, 20.0],
                    "_dtype": ["float64", "float64"],
                }
            ),
        )
        _put_blob(
            con,
            "features.chrom#v",
            0,
            pl.DataFrame(
                {
                    "inty": [5e4, 9e4, 7e4, 3e4, 1e4, 6e4, 4e4, 1e4],
                    "rt@grid": idx_deltas,
                }
            ),
        )
        _put_blob(con, "features.chrom#g", 0, pl.DataFrame({"g": grid_deltas}))

        # ms1_spec isotope envelope array on row 0 only
        _put_blob(
            con,
            "features.ms1_spec",
            0,
            pl.DataFrame(
                {
                    "_row": [0],
                    "_pos": [0],
                    "_n": [4],
                    "_shape": pl.Series([[2, 2]], dtype=pl.List(pl.Int64)),
                }
            ),
        )
        _put_blob(
            con,
            "features.ms1_spec#v",
            0,
            pl.DataFrame({"v": [205.0972, 9e4, 206.1006, 1.1e4]}),
        )

        # Linked MS2 spectra via @delta encoding
        ms2_mz = np.array([118.0651, 146.0600, 188.0706, 154.0862, 294.1344])
        ms2_inty = np.array([4200.0, 9800.0, 15000.0, 8100.0, 12400.0])
        _put_blob(
            con,
            "features.ms2_specs",
            0,
            pl.DataFrame(
                {
                    "_row": [0, 1],
                    "_pos": [0, 0],
                    "_n": [3, 2],
                    "label": ["MS2 of 205.0972 @ 10.2s", "MS2 of 312.1450 @ 15.3s"],
                    "ms_level": [2, 2],
                    "centroided": [True, True],
                    "precursor_mz": [205.0972, 312.1450],
                    "rt": [10.2, 15.3],
                    "energy": [30.0, 35.0],
                    "_dtype": ["float64", "float64"],
                }
            ),
        )
        _put_blob(
            con,
            "features.ms2_specs#v",
            0,
            pl.DataFrame({"inty": ms2_inty, "mz@delta": _delta(ms2_mz)}),
        )

        # Optional ms2_all catalogue
        _put_frame_desc(con, "ms2_all", ["scan_id", "spec"], objects={"spec": "spec"})
        _put_blob(con, "ms2_all", 0, pl.DataFrame({"scan_id": [1, 3]}))
        _put_blob(
            con,
            "ms2_all.spec",
            0,
            pl.DataFrame(
                {
                    "_row": [0, 1],
                    "_pos": [0, 0],
                    "_n": [3, 2],
                    "ms_level": [2, 2],
                    "precursor_mz": [205.0972, 312.1450],
                    "rt": [10.2, 15.3],
                    "_dtype": ["float64", "float64"],
                }
            ),
        )
        _put_blob(
            con,
            "ms2_all.spec#v",
            0,
            pl.DataFrame({"inty": ms2_inty, "mz@delta": _delta(ms2_mz)}),
        )

        con.commit()
    finally:
        con.close()
    return path


def build_dia_sample5(path: Path) -> Path:
    """Create a synthetic DIA Level-2 `.sample5` with `ms2_features`, `mz@grid`, and per-peak weights."""
    con = _create_db(path, "masster-sample")
    try:
        _put_meta(
            con,
            file_path=str(path),
            file_source="demo_dia.wiff2",
            timestamp="2026-01-16T11:30:00",
            file_type="ztscan",
            label="demo_dia",
            parameters={
                "sample": {"polarity": "neg", "type": "ztscan"},
                "find_features": {"level": 2, "tol_ppm": 15.0},
            },
        )
        scans = pl.DataFrame(
            {"scan_id": [0, 1], "cycle": [1, 1], "ms_level": [1, 2], "rt": [12.0, 12.1]}
        )
        _put_frame_desc(con, "scans", scans.columns)
        _put_blob(con, "scans", 0, scans)

        features = pl.DataFrame(
            {
                "feature_id": [0, 1],
                "feature_uid": [
                    "01950000-0000-7000-8000-000000000101",
                    "01950000-0000-7000-8000-000000000102",
                ],
                "mz": [301.1420, 303.1580],
                "rt": [12.1, 12.1],
                "inty": [50000.0, 28000.0],
                "area": [50000.0, 28000.0],
                "fwhm": [3.2, 2.9],
                "window_id": [0, 0],
                "iso_center": [302.5, 302.5],
                "iso_lower": [300.0, 300.0],
                "iso_upper": [305.0, 305.0],
                "n_fragments": [2, 2],
                "mz_source": ["ms1", "ms1"],
                "ms1_matched": [True, True],
                "ms2_scans": pl.Series([[1], [1]], dtype=pl.List(pl.Int64)),
                "ms2_feature_ids": pl.Series([[0, 1], [1, 2]], dtype=pl.List(pl.Int64)),
            }
        )
        cols = [*features.columns, "ms2_specs"]
        _put_frame_desc(
            con,
            "features",
            cols,
            objects={
                "ms2_scans": "list",
                "ms2_feature_ids": "list",
                "ms2_specs": "specs",
            },
        )
        _put_blob(con, "features", 0, features)

        # Shared fragment m/z encoded with mz@grid + per-peak weight/eic_corr/q1_ratio
        all_mz = np.array([121.0295, 165.0557, 165.0557, 211.0976])
        grid_deltas, idx_deltas = _grid_encode(all_mz)
        _put_blob(
            con,
            "features.ms2_specs",
            0,
            pl.DataFrame(
                {
                    "_row": [0, 1],
                    "_pos": [0, 0],
                    "_n": [2, 2],
                    "label": ["DIA pseudo-MS2 feat 0", "DIA pseudo-MS2 feat 1"],
                    "ms_level": [2, 2],
                    "precursor_mz": [301.1420, 303.1580],
                    "rt": [12.1, 12.1],
                    "_has_q1_ratio": [True, False],
                    "_dtype": ["float64", "float64"],
                }
            ),
        )
        _put_blob(
            con,
            "features.ms2_specs#v",
            0,
            pl.DataFrame(
                {
                    "inty": [18000.0, 9500.0, 6200.0, 11000.0],
                    "mz@grid": idx_deltas,
                    "weight": [0.92, 0.65, 0.48, 0.89],
                    "eic_corr": [0.97, 0.81, 0.74, 0.95],
                    "q1_ratio": [0.94, 0.78, 1.0, 1.0],
                }
            ),
        )
        _put_blob(con, "features.ms2_specs#g", 0, pl.DataFrame({"g": grid_deltas}))

        ms2_features = pl.DataFrame(
            {
                "ms2_feature_id": [0, 1, 2],
                "feature_id": [0, 0, 1],
                "window_id": [0, 0, 0],
                "iso_center": [302.5, 302.5, 302.5],
                "iso_lower": [300.0, 300.0, 300.0],
                "iso_upper": [305.0, 305.0, 305.0],
                "frag_mz": [121.0295, 165.0557, 211.0976],
                "rt": [12.1, 12.1, 12.15],
                "inty": [18000.0, 9500.0, 11000.0],
                "area": [42000.0, 21000.0, 26000.0],
                "is_unfragmented_prec": [False, False, False],
                "cluster_corr": [0.97, 0.81, 0.95],
            }
        )
        _put_frame_desc(con, "ms2_features", ms2_features.columns)
        _put_blob(con, "ms2_features", 0, ms2_features)

        con.commit()
    finally:
        con.close()
    return path


def build_study5(path: Path) -> Path:
    """Create a synthetic `.study5` partitioned by `sample_id` with consensus, MS2, IDs, and diff."""
    con = _create_db(path, "masster-study")
    try:
        _put_meta(
            con,
            folder="/data/demo_study",
            label="demo_study",
            parameters={"study": {"polarity": "pos", "align": True}},
        )

        samples = pl.DataFrame(
            {
                "sample_id": [1, 2],
                "sample_name": ["ctrl_01", "treat_01"],
                "sample_path": ["ctrl_01.sample5", "treat_01.sample5"],
                "sample_type": ["sample", "sample"],
                "sample_uid": ["s-uid-1", "s-uid-2"],
                "sample_group": ["control", "treated"],
                "sample_batch": [1, 1],
                "sample_sequence": [1, 2],
                "num_features": [2, 1],
                "num_ms1": [4, 4],
                "num_ms2": [2, 1],
            }
        )
        _put_frame_desc(con, "samples", samples.columns)
        _put_blob(con, "samples", 0, samples)

        # features partitioned by sample_id (lo = hi = sample_id)
        f_s1 = pl.DataFrame(
            {
                "feature_id": [0, 1],
                "feature_uid": ["f-1-0", "f-1-1"],
                "sample_id": [1, 1],
                "mz": [205.0972, 312.1450],
                "rt": [15.0, 20.0],
                "inty": [2.4e5, 1.2e5],
                "chrom_area": [2.4e5, 1.2e5],
                "filled": [False, False],
            }
        )
        f_s2 = pl.DataFrame(
            {
                "feature_id": [0],
                "feature_uid": ["f-2-0"],
                "sample_id": [2],
                "mz": [205.0973],
                "rt": [15.1],
                "inty": [4.8e5],
                "chrom_area": [4.8e5],
                "filled": [False],
            }
        )
        _put_frame_desc(con, "features", [*f_s1.columns, "chrom"], objects={"chrom": "chrom"})
        _put_blob(con, "features", 0, f_s1, lo=1.0, hi=1.0)
        _put_blob(con, "features", 1, f_s2, lo=2.0, hi=2.0)

        # Chromatograms for each sample partition
        for part, n_rows, rts in (
            (0, 2, np.array([10.0, 15.0, 20.0, 15.0, 20.0, 25.0])),
            (1, 1, np.array([10.0, 15.1, 20.0])),
        ):
            g_deltas, idx_deltas = _grid_encode(rts)
            _put_blob(
                con,
                "features.chrom",
                part,
                pl.DataFrame(
                    {
                        "_row": list(range(n_rows)),
                        "_pos": [0] * n_rows,
                        "_n": [3] * n_rows,
                        "rt_unit": ["sec"] * n_rows,
                        "_dtype": ["float64"] * n_rows,
                    }
                ),
            )
            _put_blob(
                con,
                "features.chrom#v",
                part,
                pl.DataFrame(
                    {
                        "inty": np.linspace(1e4, 9e4, len(rts)),
                        "rt@grid": idx_deltas,
                    }
                ),
            )
            _put_blob(con, "features.chrom#g", part, pl.DataFrame({"g": g_deltas}))

        consensus = pl.DataFrame(
            {
                "consensus_id": [0, 1],
                "consensus_uid": ["c-uid-0", "c-uid-1"],
                "mz": [205.09725, 312.1450],
                "rt": [15.05, 20.0],
                "number_samples": [2, 1],
                "number_ms2": [1, 0],
                "inty_mean": [3.6e5, 1.2e5],
                "id_top_name": ["L-Tryptophan", None],
                "id_top_formula": ["C11H12N2O2", None],
                "id_top_score": [0.94, None],
            }
        )
        _put_frame_desc(con, "consensus", consensus.columns)
        _put_blob(con, "consensus", 0, consensus)

        mapping = pl.DataFrame(
            {
                "consensus_id": [0, 0, 1],
                "feature_id": [0, 0, 1],
                "sample_id": [1, 2, 1],
            }
        )
        _put_frame_desc(con, "consensus_mapping", mapping.columns)
        _put_blob(con, "consensus_mapping", 0, mapping)

        cms2 = pl.DataFrame(
            {
                "consensus_id": [0],
                "feature_id": [0],
                "sample_id": [1],
                "scan_id": [1],
                "energy": [30.0],
                "number_frags": [3],
                "ms2_analyzer": ["FTMS"],
                "ms2_analyzer_class": ["hrms"],
                "ms2_quality_score": [0.95],
            }
        )
        _put_frame_desc(
            con,
            "consensus_ms2",
            [*cms2.columns, "spec"],
            objects={"spec": "spec"},
        )
        _put_blob(con, "consensus_ms2", 0, cms2)
        _put_blob(
            con,
            "consensus_ms2.spec",
            0,
            pl.DataFrame(
                {
                    "_row": [0],
                    "_pos": [0],
                    "_n": [3],
                    "label": ["Consensus 0 MS2"],
                    "ms_level": [2],
                    "precursor_mz": [205.09725],
                    "rt": [15.05],
                    "energy": [30.0],
                    "_dtype": ["float64"],
                }
            ),
        )
        _put_blob(
            con,
            "consensus_ms2.spec#v",
            0,
            pl.DataFrame(
                {
                    "inty": [4200.0, 9800.0, 15000.0],
                    "mz@delta": _delta(np.array([118.0651, 146.0600, 188.0706])),
                }
            ),
        )

        lib = pl.DataFrame(
            {
                "lib_id": [10],
                "name": ["L-Tryptophan"],
                "formula": ["C11H12N2O2"],
                "adduct": ["[M+H]+"],
                "mz": [205.09715],
                "z": [1],
            }
        )
        _put_frame_desc(con, "lib", lib.columns)
        _put_blob(con, "lib", 0, lib)

        lib_ms2 = pl.DataFrame(
            {
                "lib_id": [10, 10],
                "mz": [146.0600, 188.0706],
                "inty": [65.0, 100.0],
            }
        )
        _put_frame_desc(con, "lib_ms2", lib_ms2.columns)
        _put_blob(con, "lib_ms2", 0, lib_ms2)

        id_df = pl.DataFrame(
            {
                "consensus_id": [0],
                "consensus_uid": ["c-uid-0"],
                "lib_id": [10],
                "iso": [0],
                "matcher": ["ms2_cosine"],
                "id_source": ["gnps"],
                "mz_delta": [0.0001],
                "rt_delta": [None],
                "score": [0.94],
            }
        )
        _put_frame_desc(con, "id", id_df.columns)
        _put_blob(con, "id", 0, id_df)

        diff = pl.DataFrame(
            {
                "diff_id": ["treated_vs_control"],
                "pairing": [None],
                "samples": pl.Series([["treat_01"]], dtype=pl.List(pl.String)),
                "refs": pl.Series([["ctrl_01"]], dtype=pl.List(pl.String)),
            }
        )
        _put_frame_desc(con, "diff", diff.columns)
        _put_blob(con, "diff", 0, diff)

        con.commit()
    finally:
        con.close()
    return path


def _pack_lib3_peaks(mz: np.ndarray, inty: np.ndarray) -> tuple[bytes, bytes, float]:
    q = np.round(np.asarray(mz, dtype=np.float64) * 1e5).astype(np.int64)
    diffs = np.diff(q, prepend=0) if len(q) else np.empty(0, dtype=np.int64)
    inty_arr = np.asarray(inty, dtype=np.float64)
    base = float(np.float32(np.abs(inty_arr).max() if len(inty_arr) else 0.0))
    rel = inty_arr / base * 32767 if base > 0 else np.zeros(len(inty_arr))
    return (
        zlib.compress(diffs.astype("<i4").tobytes(), 6),
        np.round(rel).astype("<i2").tobytes(),
        base,
    )


def build_lib3(path: Path, *, include_msn: bool = True) -> Path:
    """Create a synthetic conformant SQLite3 `.lib3` spectral library (optionally with `msn`)."""
    if path.exists():
        path.unlink()
    con = sqlite3.connect(str(path))
    try:
        con.execute("PRAGMA journal_mode = OFF")
        con.execute("PRAGMA synchronous = OFF")
        con.execute("CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT)")
        con.execute(
            "CREATE TABLE lib ("
            'lib_id INTEGER PRIMARY KEY, "cmpd_id" INTEGER, "lib_source" TEXT, '
            '"name" TEXT, "shortname" TEXT, "class" TEXT, "smiles" TEXT, "inchi" TEXT, '
            '"inchikey" TEXT, "formula" TEXT, "neutral_mass" REAL, "iso" INTEGER, '
            '"adduct" TEXT, "probability" REAL, "stars" INTEGER, "m" REAL, "z" INTEGER, '
            '"mz" REAL, "rt" REAL, "quant_group" INTEGER, "db" TEXT, "db_id" TEXT, '
            '"activation" TEXT, "energy" REAL)'
        )
        con.execute("CREATE TABLE ms2 (lib_id INTEGER PRIMARY KEY, mz BLOB, inty BLOB, base REAL)")
        con.executemany("INSERT INTO meta VALUES (?, ?)", [("format", "lib3"), ("version", "1")])

        lib_rows = [
            (
                1,
                1,
                "demo.msp",
                "L-Tryptophan",
                "Trp",
                "Amino acid",
                "O=C(O)C(N)Cc1c[nH]c2ccccc12",
                "",
                "QIVBCDIJIAJPQS-VIFPVBQESA-N",
                "C11H12N2O2",
                204.08988,
                0,
                "[M+H]+",
                1.0,
                3,
                205.09715,
                1,
                205.09715,
                150.5,
                1,
                "HMDB",
                "HMDB0000929",
                "HCD",
                30.0,
            ),
            (
                2,
                2,
                "demo.msp",
                "Caffeine",
                "Caf",
                "Alkaloid",
                "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
                "",
                "RYYVLZVUVIJVGH-UHFFFAOYSA-N",
                "C8H10N4O2",
                194.08038,
                0,
                "[M+H]+",
                1.0,
                2,
                195.08765,
                1,
                195.08765,
                210.0,
                2,
                "GNPS",
                "CCMSLIB00000001",
                "CID",
                25.0,
            ),
            (
                3,
                1,
                "demo.msp",
                "L-Tryptophan",
                "Trp",
                "Amino acid",
                "O=C(O)C(N)Cc1c[nH]c2ccccc12",
                "",
                "QIVBCDIJIAJPQS-VIFPVBQESA-N",
                "C11H12N2O2",
                204.08988,
                0,
                "[M-H]-",
                1.0,
                3,
                203.08260,
                -1,
                203.08260,
                150.5,
                3,
                "HMDB",
                "HMDB0000929",
                "HCD",
                20.0,
            ),
            (
                4,
                3,
                "demo.msp",
                "NoMS2Entry",
                "",
                "",
                "",
                "",
                "ZZZZZZZZZZZZZZ-UHFFFAOYSA-N",
                "C6H12O6",
                180.06339,
                0,
                "[M+H]+",
                1.0,
                0,
                181.07066,
                1,
                181.07066,
                95.0,
                4,
                "",
                "",
                "CID",
                None,
            ),
        ]
        con.executemany(f"INSERT INTO lib VALUES ({','.join('?' * 24)})", lib_rows)

        ms2_spectra = [
            (1, np.array([118.0651, 146.0600, 188.0706]), np.array([350.0, 650.0, 1000.0])),
            (2, np.array([110.0713, 138.0662]), np.array([420.0, 980.0])),
            (3, np.array([116.0506, 159.0928]), np.array([800.0, 500.0])),
        ]
        con.executemany(
            "INSERT INTO ms2 VALUES (?, ?, ?, ?)",
            ((lid, *_pack_lib3_peaks(mzs, intys)) for lid, mzs, intys in ms2_spectra),
        )

        con.execute(
            "CREATE INDEX IF NOT EXISTS idx_lib_pol_mz ON lib("
            "(CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END), mz)"
        )
        con.execute("CREATE INDEX IF NOT EXISTS idx_lib_z_mz ON lib(z, mz)")
        con.execute("CREATE INDEX IF NOT EXISTS idx_lib_inchikey ON lib(inchikey)")

        if include_msn:
            con.execute("INSERT INTO meta VALUES (?, ?)", ("msn_version", "1"))
            con.execute(
                "CREATE TABLE msn ("
                "msn_id INTEGER PRIMARY KEY, root_lib_id INTEGER, parent_id INTEGER, "
                "cmpd_id INTEGER, tree_id INTEGER, ms_level INTEGER, z INTEGER, "
                "precursor_mz REAL, stage_mz REAL, activation TEXT, energy REAL, "
                "msn_mzs TEXT, msn_energies TEXT, msn_methods TEXT, "
                "mz BLOB, inty BLOB, base REAL)"
            )
            msn_rows = [
                (
                    1,
                    1,
                    None,
                    1,
                    1,
                    2,
                    1,
                    205.09715,
                    205.09715,
                    "HCD",
                    30.0,
                    "[205.09715]",
                    "[30.0]",
                    '["HCD"]',
                    *_pack_lib3_peaks(np.array([146.0600, 188.0706]), np.array([650.0, 1000.0])),
                ),
                (
                    2,
                    1,
                    1,
                    1,
                    1,
                    3,
                    1,
                    205.09715,
                    188.0706,
                    "HCD",
                    45.0,
                    "[205.09715,188.0706]",
                    "[30.0,45.0]",
                    '["HCD","HCD"]',
                    *_pack_lib3_peaks(np.array([118.0651, 146.0600]), np.array([350.0, 400.0])),
                ),
                (
                    3,
                    3,
                    None,
                    1,
                    3,
                    2,
                    -1,
                    203.08260,
                    203.08260,
                    "HCD",
                    20.0,
                    "[203.0826]",
                    "[20.0]",
                    '["HCD"]',
                    *_pack_lib3_peaks(np.array([116.0506, 159.0928]), np.array([800.0, 500.0])),
                ),
            ]
            con.executemany(f"INSERT INTO msn VALUES ({','.join('?' * 17)})", msn_rows)
            con.execute("CREATE INDEX idx_msn_root ON msn(root_lib_id)")
            con.execute("CREATE INDEX idx_msn_parent ON msn(parent_id)")
            con.execute("CREATE INDEX idx_msn_cmpd ON msn(cmpd_id)")

        con.commit()
    finally:
        con.close()
    return path


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("./synthetic_sqlite5")
    out.mkdir(parents=True, exist_ok=True)
    p1 = build_dda_sample5(out / "demo_dda.sample5")
    p2 = build_dia_sample5(out / "demo_dia.sample5")
    p3 = build_study5(out / "demo.study5")
    p4 = build_lib3(out / "demo.lib3")
    print(f"Wrote:\n  {p1}\n  {p2}\n  {p3}\n  {p4}")
