"""Tests for Study5Reader, load_study5, per-sample partial reads, and exports."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import polars as pl

from masster_format import CHROM_DTYPE, Study5Reader, load_study5


def test_study5_full_load_and_relations(demo_study5: Path):
    study = load_study5(demo_study5)
    info = study.info()
    assert info["label"] == "demo_study"
    assert info["n_samples"] == 2
    assert info["n_features"] == 3
    assert info["n_consensus"] == 2
    assert info["n_consensus_ms2"] == 1
    assert info["n_ids"] == 1
    assert info["n_diffs"] == 1

    assert study.get_sample(1)["sample_name"] == "ctrl_01"
    assert study.get_consensus(0)["id_top_name"] == "L-Tryptophan"

    members = study.get_consensus_features(0)
    assert len(members) == 2
    assert set(members["sample_id"].to_list()) == {1, 2}

    specs = study.get_consensus_ms2(0)
    assert len(specs) == 1
    assert np.allclose(specs[0].mz, [118.0651, 146.0600, 188.0706])

    assert study.lib_df is not None and len(study.lib_df) == 1
    assert study.lib_ms2 is not None and len(study.lib_ms2) == 2
    assert study.diff_df is not None and study.diff_df["diff_id"].to_list() == [
        "treated_vs_control"
    ]


def test_study5_partial_sample_reads_and_compact_chrom(demo_study5: Path):
    # Only sample_id=2 (reads only blob part 1 where lo=2)
    partial = load_study5(demo_study5, samples=[2], compact_chrom=True)
    assert partial.features_df is not None
    assert partial.features_df["sample_id"].to_list() == [2]
    assert partial.features_df.schema["chrom"] == CHROM_DTYPE
    assert partial.features_df["chrom"][0]["rt"] == [10.0, 15.1, 20.0]

    # Non-matching sample_id returns an empty frame with the full schema
    with Study5Reader(demo_study5) as reader:
        empty = reader.read_features(samples=[999])
        assert empty is not None and empty.is_empty()
        assert "feature_uid" in empty.columns

        empty_list = reader.read_features(samples=[])
        assert empty_list is not None and empty_list.is_empty()


def test_study5_exports(demo_study5: Path, tmp_path: Path):
    study = load_study5(demo_study5, chrom=False)
    mgf_path = tmp_path / "consensus.mgf"
    csv_path = tmp_path / "consensus.csv"
    pq_path = tmp_path / "consensus.parquet"

    assert study.export_mgf(mgf_path) == 1
    assert "Consensus 0 MS2" in mgf_path.read_text(encoding="utf-8")

    study.export_csv(csv_path, table="consensus")
    assert pl.read_csv(csv_path).height == 2
    study.export_parquet(pq_path, table="consensus")
    assert pl.read_parquet(pq_path).height == 2
