"""Optional interoperability tests against full `masster.sqlite5` writer.

Skipped automatically when `masster` is not installed in the test environment.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl
import pytest

from masster_format import load_sample5, load_study5, read_ms1, read_ms2_all

masster = pytest.importorskip("masster")


def test_interop_with_full_masster_sample5(tmp_path: Path, monkeypatch):
    from masster import sqlite5
    from masster.chromatogram import Chromatogram as FullChrom
    from masster.spectrum import Spectrum as FullSpec

    monkeypatch.setattr(sqlite5, "MS1_PART_ROWS", 100)
    rng = np.random.default_rng(7)

    s = masster.Sample(log_level="ERROR")
    s.file_path = str(tmp_path / "real.raw")
    s.file_source = str(tmp_path / "real.raw")
    s.label, s.type = "interop_sample", "dda"

    rt_grid = np.arange(10.0, 20.0, 0.5)
    sp_a = FullSpec(
        mz=np.sort(rng.uniform(50, 900, 6)),
        inty=rng.uniform(1, 1e5, 6).astype(np.float32),
        ms_level=2,
        centroided=True,
    )
    sp_a.precursor_mz = 345.678
    sp_a.q1_ratio = rng.uniform(0, 1, 6).astype(np.float32)
    sp_a.extra = [1.0, 2.0]

    sp_b = FullSpec(
        mz=np.sort(rng.uniform(50, 900, 4)),
        inty=rng.uniform(1, 1e5, 4).astype(np.float32),
        ms_level=2,
        centroided=True,
    )
    sp_b.q1_ratio = None

    s.features_df = pl.DataFrame(
        {
            "feature_id": [0, 1, 2],
            "mz": [200.1, 300.2, 400.3],
            "rt": [12.0, 14.0, 16.0],
            "chrom": pl.Series(
                [
                    FullChrom(rt=rt_grid[:6], inty=rng.uniform(1, 1e4, 6), mz=200.1),
                    None,
                    FullChrom(rt=rt_grid[2:8], inty=rng.uniform(1, 1e4, 6), mz=400.3),
                ],
                dtype=pl.Object,
            ),
            "ms2_scans": pl.Series([[10, 11], None, []], dtype=pl.Object),
            "ms2_specs": pl.Series([[sp_a, sp_b], None, []], dtype=pl.Object),
            "ms1_spec": pl.Series([rng.uniform(0, 1, (3, 2)), None, None], dtype=pl.Object),
        }
    )
    scan = np.repeat(np.arange(20), 25)
    s.ms1_df = pl.DataFrame(
        {
            "scan_id": scan,
            "rt": scan * 1.5,
            "mz": rng.uniform(50, 1000, len(scan)),
            "inty": rng.uniform(0, 1e6, len(scan)),
        }
    )
    s.scans_df = pl.DataFrame({"scan_id": np.arange(30), "ms_level": [1] * 20 + [2] * 10})
    s.ms2_all = {21: sp_a, 22: None}

    out = tmp_path / "interop.sample5"
    s.save(str(out))

    loaded = load_sample5(out, include_ms2_all=True)
    assert loaded.label == "interop_sample"
    assert loaded.ms1_df.equals(s.ms1_df)
    assert loaded.scans_df.equals(s.scans_df)
    assert loaded.features_df["ms2_scans"].to_list() == [[10, 11], None, []]

    # Bit-exact chromatogram & MS2 verification
    c0 = loaded.get_chrom(0)
    assert np.array_equal(c0.rt, rt_grid[:6])
    assert loaded.get_chrom(1) is None

    specs0 = loaded.get_ms2(0)
    assert len(specs0) == 2
    assert np.array_equal(specs0[0].mz, sp_a.mz)
    assert specs0[0].inty.dtype == np.float32
    assert np.array_equal(specs0[0].q1_ratio, sp_a.q1_ratio)
    assert specs0[0].extra == [1.0, 2.0]
    assert getattr(specs0[1], "q1_ratio", None) is None

    # Partial RT read matches Polars filter
    sub = read_ms1(out, rt_range=(6.0, 12.0))
    assert sub.equals(s.ms1_df.filter(pl.col("rt").is_between(6.0, 12.0)))
    assert np.array_equal(read_ms2_all(out)[21].mz, sp_a.mz)
    assert read_ms2_all(out)[22] is None


def test_interop_with_full_masster_study5(tmp_path: Path):
    st = masster.Study(folder=str(tmp_path), log_level="ERROR")
    st.samples_df = pl.DataFrame({"sample_id": [1, 2], "sample_name": ["a", "b"]})
    st.features_df = pl.DataFrame(
        {"sample_id": [1, 1, 2], "feature_id": [0, 1, 0], "mz": [100.0, 200.0, 300.0]}
    )
    out = tmp_path / "interop.study5"
    st.save(filename=str(out), add_timestamp=False)

    loaded = load_study5(out)
    assert loaded.samples_df.equals(st.samples_df)
    assert loaded.features_df.equals(st.features_df)

    sub = load_study5(out, samples=[2])
    assert sub.features_df["mz"].to_list() == [300.0]
