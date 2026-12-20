#!/usr/bin/env python3
"""Example 03: Full and per-sample partial reading of a SQLite3 v4.0 `.study5` file."""

from __future__ import annotations

import sys
from pathlib import Path

from masster_format import Study5Reader, load_study5


def main(path: Path) -> None:
    print(f"=== Loading {path.name} (compact chromatograms) ===")
    study = load_study5(path, compact_chrom=True)
    for k, v in study.info().items():
        print(f"  {k:<16s}: {v}")

    if study.samples_df is not None:
        print("\nSamples table:")
        print(study.samples_df)

    if study.consensus_df is not None and not study.consensus_df.is_empty():
        print("\nTop consensus features:")
        cols = [
            c
            for c in (
                "consensus_id",
                "mz",
                "rt",
                "number_samples",
                "number_ms2",
                "id_top_name",
                "id_top_score",
            )
            if c in study.consensus_df.columns
        ]
        print(study.consensus_df.select(cols).head(5))

        cid = int(study.consensus_df["consensus_id"][0])
        if study.consensus_mapping_df is not None and study.features_df is not None:
            members = study.get_consensus_features(cid)
            print(f"\nConsensus {cid} member sample features: {len(members)} rows")
        specs = study.get_consensus_ms2(cid)
        if specs:
            print(
                f"Consensus {cid} representative MS2[0]: {len(specs[0])} peaks, "
                f"mz={specs[0].mz[:3].round(4)}..."
            )

    if study.diff_df is not None and not study.diff_df.is_empty():
        print("\nDifferential analysis comparisons (diff):")
        print(study.diff_df)

    print("\n=== Indexed per-sample partial read via Study5Reader ===")
    with Study5Reader(path) as reader:
        samples_df = reader.read_samples()
        if samples_df is not None and not samples_df.is_empty():
            first_sid = int(samples_df["sample_id"][0])
            # Reads ONLY the SQLite blob partition(s) where lo = first_sid!
            sub_features = reader.read_features(
                samples=[first_sid],
                chrom=False,
                ms2=False,
            )
            n = 0 if sub_features is None else len(sub_features)
            print(f"Loaded features for sample_id={first_sid} only: {n} rows")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"Usage: {sys.argv[0]} <file.study5>")
    main(Path(sys.argv[1]))
