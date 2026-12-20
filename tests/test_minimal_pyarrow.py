"""Verify that the standalone zero-Polars PyArrow reader matches masster_format bit-for-bit."""

from __future__ import annotations

from pathlib import Path
from types import ModuleType

import numpy as np
import pytest

from masster_format import load_sample5, load_study5

pytest.importorskip("pyarrow")


def test_pyarrow_reader_matches_sample5_dda_and_dia(
    dda_sample5: Path,
    dia_sample5: Path,
    pyarrow_example_module: ModuleType,
):
    # DDA sample5
    ref = load_sample5(dda_sample5)
    con, meta = pyarrow_example_module.open_sqlite5(dda_sample5)
    try:
        assert meta["format"] == "masster-sample"
        ms1_tbl, _ = pyarrow_example_module.read_frame_arrow(con, "ms1")
        assert np.array_equal(
            ms1_tbl["mz"].to_numpy(zero_copy_only=False),
            ref.ms1_df["mz"].to_numpy(),
        )
        feat_tbl, feat_objs = pyarrow_example_module.read_frame_arrow(con, "features")
        assert feat_tbl.num_rows == len(ref.features_df)
        assert np.array_equal(feat_objs["chrom"][0].rt, ref.get_chrom(0).rt)
        assert np.array_equal(feat_objs["ms2_specs"][0][0].mz, ref.get_ms2(0)[0].mz)
        assert np.array_equal(feat_objs["ms1_spec"][0], ref.get_feature(0)["ms1_spec"])
    finally:
        con.close()

    # DIA sample5 with mz@grid & partial peak arrays
    ref_dia = load_sample5(dia_sample5)
    con, _ = pyarrow_example_module.open_sqlite5(dia_sample5)
    try:
        _, objs = pyarrow_example_module.read_frame_arrow(con, "features")
        sp0 = objs["ms2_specs"][0][0]
        sp1 = objs["ms2_specs"][1][0]
        assert np.array_equal(sp0.mz, ref_dia.get_ms2(0)[0].mz)
        assert np.array_equal(sp0.peak_arrays["weight"], ref_dia.get_ms2(0)[0].weight)
        assert "q1_ratio" in sp0.peak_arrays
        assert "q1_ratio" not in sp1.peak_arrays
    finally:
        con.close()


def test_pyarrow_reader_matches_study5_and_pandas(
    demo_study5: Path,
    pyarrow_example_module: ModuleType,
):
    ref = load_study5(demo_study5)
    con, meta = pyarrow_example_module.open_sqlite5(demo_study5)
    try:
        assert meta["format"] == "masster-study"
        # Partial per-sample read via SQL predicate
        feat_tbl, feat_objs = pyarrow_example_module.read_frame_arrow(
            con, "features", where="AND lo = ?", args=(2,)
        )
        assert feat_tbl.num_rows == 1
        assert np.array_equal(feat_objs["chrom"][0].rt, [10.0, 15.1, 20.0])

        cms2_tbl, cms2_objs = pyarrow_example_module.read_frame_arrow(con, "consensus_ms2")
        assert cms2_tbl.num_rows == 1
        assert np.array_equal(cms2_objs["spec"][0].mz, ref.get_consensus_ms2(0)[0].mz)

        # Verify clean conversion to Pandas when pandas is installed
        pd = pytest.importorskip("pandas")
        pdf = feat_tbl.to_pandas()
        pdf["chrom"] = feat_objs["chrom"]
        assert isinstance(pdf, pd.DataFrame)
        assert len(pdf) == 1
    finally:
        con.close()
