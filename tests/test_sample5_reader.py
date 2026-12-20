"""Tests for Sample5Reader, load_sample5, exports, and CLI on DDA & DIA `.sample5` files."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import polars as pl

from masster_format import (
    CHROM_DTYPE,
    Sample5Reader,
    load_sample5,
    read_ms1,
    read_ms2_all,
)
from masster_format._cli import main as cli_main


def test_sample5_full_and_partial_loads(dda_sample5: Path):
    sample = load_sample5(dda_sample5, include_ms2_all=True)
    assert sample.label == "demo_dda"
    assert sample.file_type == "dda"
    assert sample.polarity == "pos"
    assert sample.history == sample.parameters
    assert len(sample.scans_df) == 6
    assert len(sample.ms1_df) == 8
    assert len(sample.features_df) == 2

    # Check decoded chromatogram, ms1_spec array, ms2_scans list, and ms2_specs
    chrom0 = sample.get_chrom(0)
    assert chrom0 is not None
    assert np.array_equal(chrom0.rt, [10.0, 15.0, 20.0, 25.0])
    assert chrom0.rt_unit == "sec"
    assert chrom0.mz == 205.0972

    ms1_env = sample.get_feature(0)["ms1_spec"]
    assert ms1_env.shape == (2, 2)
    assert np.isclose(ms1_env[0, 0], 205.0972)
    assert sample.get_feature(1)["ms1_spec"] is None

    specs0 = sample.get_ms2(0)
    assert specs0 is not None and len(specs0) == 1
    assert np.allclose(specs0[0].mz, [118.0651, 146.0600, 188.0706])
    assert specs0[0].precursor_mz == 205.0972

    assert sample.ms2_all is not None
    assert set(sample.ms2_all) == {1, 3}
    assert np.allclose(sample.ms2_all[3].mz, [154.0862, 294.1344])

    # Partial reads: skip MS1, skip chrom & ms2, or features=False
    no_ms1 = load_sample5(dda_sample5, ms1=False, chrom=False, ms2=False)
    assert no_ms1.ms1_df is None
    assert no_ms1.features_df["chrom"].to_list() == [None, None]
    assert no_ms1.features_df["ms2_specs"].to_list() == [None, None]

    ms1_only = load_sample5(dda_sample5, features=False)
    assert ms1_only.features_df is None
    assert len(ms1_only.ms1_df) == 8


def test_sample5_rt_windowed_ms1_and_compact_chrom(dda_sample5: Path):
    # Window overlapping only part 1 (20..25 s)
    sub = read_ms1(dda_sample5, rt_range=(19.0, 22.0))
    assert sub is not None
    assert sub["rt"].to_list() == [20.0, 20.0]
    assert np.allclose(sub["mz"].to_numpy(), [205.0971, 312.1449])

    # Empty RT window preserves schema cleanly
    empty = read_ms1(dda_sample5, rt_range=(500.0, 600.0))
    assert empty is not None
    assert empty.is_empty()
    assert empty.columns == ["cycle", "scan_id", "rt", "mz", "inty"]
    assert empty.schema["mz"] == pl.Float64

    # Compact Polars Struct chromatogram mode
    compact = load_sample5(dda_sample5, ms1=False, compact_chrom=True)
    assert compact.features_df.schema["chrom"] == CHROM_DTYPE
    c0 = compact.features_df["chrom"][0]
    assert c0["rt"] == [10.0, 15.0, 20.0, 25.0]
    assert c0["mz"] == 205.0972

    # Standalone ms2_all reader
    ms2_cat = read_ms2_all(dda_sample5)
    assert ms2_cat is not None and len(ms2_cat) == 2


def test_dia_sample5_grid_ms2_weights_and_ms2_features(dia_sample5: Path):
    sample = load_sample5(dia_sample5)
    assert sample.file_type == "ztscan"
    assert sample.polarity == "neg"
    assert sample.ms2_features_df is not None
    assert len(sample.ms2_features_df) == 3

    sp0 = sample.get_ms2(0)[0]
    sp1 = sample.get_ms2(1)[0]
    assert np.allclose(sp0.mz, [121.0295, 165.0557])
    assert np.allclose(sp1.mz, [165.0557, 211.0976])
    assert np.allclose(sp0.weight, [0.92, 0.65])
    assert np.allclose(sp0.eic_corr, [0.97, 0.81])
    assert np.allclose(sp0.q1_ratio, [0.94, 0.78])
    # Partial mask _has_q1_ratio is False on feature 1
    assert getattr(sp1, "q1_ratio", None) is None

    # Link features.ms2_feature_ids -> ms2_features.ms2_feature_id
    with Sample5Reader(dia_sample5) as reader:
        feats = reader.read_features(columns=["feature_id", "ms2_feature_ids"])
        assert feats["ms2_feature_ids"].to_list() == [[0, 1], [1, 2]]


def test_sample5_exports_and_cli(dda_sample5: Path, tmp_path: Path, capsys):
    sample = load_sample5(dda_sample5, ms1=False)
    mgf_path = tmp_path / "out.mgf"
    csv_path = tmp_path / "features.csv"
    pq_path = tmp_path / "features.parquet"

    n_written = sample.export_mgf(mgf_path)
    assert n_written == 2
    mgf_text = mgf_path.read_text(encoding="utf-8")
    assert "PEPMASS=205.097200" in mgf_text
    assert "COLLISION_ENERGY=30" in mgf_text

    sample.export_csv(csv_path)
    assert pl.read_csv(csv_path).height == 2
    sample.export_parquet(pq_path)
    assert pl.read_parquet(pq_path).height == 2

    # CLI JSON & text output
    assert cli_main([str(dda_sample5), "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["format"] == "masster-sample"

    assert cli_main([str(dda_sample5)]) == 0
    text = capsys.readouterr().out
    assert "masster-sample v4.0" in text
    assert "features" in text
