#!/usr/bin/env python3
"""Example 02: Full and partial reading of a SQLite3 v4.0 `.sample5` file."""

from __future__ import annotations

import sys
from pathlib import Path

from masster_format import Sample5Reader, load_sample5


def main(path: Path) -> None:
    print(f"=== Loading {path.name} (metadata + tables without raw MS1) ===")
    sample = load_sample5(path, ms1=False)
    for k, v in sample.info().items():
        print(f"  {k:<16s}: {v}")

    if sample.features_df is not None and not sample.features_df.is_empty():
        print(f"\nFirst features ({len(sample.features_df)} total):")
        preview_cols = [
            c
            for c in ("feature_id", "feature_uid", "mz", "rt", "inty", "adduct", "ms2_frags")
            if c in sample.features_df.columns
        ]
        print(sample.features_df.select(preview_cols).head(5))

        # Inspect decoded Chromatogram and MS2 Spectrum objects on row 0
        fid = int(sample.features_df["feature_id"][0])
        chrom = sample.get_chrom(fid)
        if chrom is not None:
            print(
                f"\nFeature {fid} chromatogram: {len(chrom)} points, "
                f"RT {chrom.rt[0]:.2f}..{chrom.rt[-1]:.2f} {chrom.rt_unit}, "
                f"max inty={chrom.inty.max():.1f}"
            )
        specs = sample.get_ms2(fid)
        if specs:
            sp = specs[0]
            extra_arrays = [
                k for k in ("weight", "eic_corr", "q1_ratio") if getattr(sp, k, None) is not None
            ]
            print(
                f"Feature {fid} MS2[0]: {len(sp)} peaks, "
                f"precursor_mz={getattr(sp, 'precursor_mz', None)}, "
                f"rt={getattr(sp, 'rt', None)}, extra_arrays={extra_arrays}"
            )

    if sample.ms2_features_df is not None:
        print(f"\nDIA Level-2 ms2_features table: {len(sample.ms2_features_df)} fragment traces")
        print(sample.ms2_features_df.head(5))

    print("\n=== Targeted partial reads via Sample5Reader ===")
    with Sample5Reader(path) as reader:
        print("Stored frames:", sorted(reader.frames()))

        # Read only a narrow RT slice of MS1 peaks (reads only overlapping SQLite blobs)
        ms1_slice = reader.read_ms1(rt_range=(10.0, 25.0))
        if ms1_slice is not None:
            print(f"MS1 peaks in RT [10, 25] s: {len(ms1_slice):,}")

        # Project only scalar columns from features (skips chrom & ms2_specs side-blobs)
        scalar_cols = [
            c
            for c in ("feature_id", "mz", "rt", "inty")
            if c in reader.frames().get("features", object()).__dict__.get("columns", [])
        ]
        if scalar_cols:
            slim = reader.read_features(columns=scalar_cols)
            print(f"Projected features columns={slim.columns}, rows={len(slim)}")

        # Optional full MS2 scan catalogue
        if reader.has_ms2_all():
            catalogue = reader.read_ms2_all() or {}
            non_null = sum(1 for v in catalogue.values() if v is not None)
            print(f"ms2_all catalogue: {len(catalogue)} scans ({non_null} with spectra)")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"Usage: {sys.argv[0]} <file.sample5>")
    main(Path(sys.argv[1]))
