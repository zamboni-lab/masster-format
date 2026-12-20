#!/usr/bin/env python3
"""Example 05: Export MS2 spectra (MGF) and tabular data (CSV/Parquet) from .sample5 or .study5."""

from __future__ import annotations

import sys
from pathlib import Path

from masster_format import (
    SAMPLE_FORMAT,
    STUDY_FORMAT,
    inspect_file,
    load_sample5,
    load_study5,
)


def main(src: Path, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    info = inspect_file(src)
    fmt = info["format"]

    if fmt == SAMPLE_FORMAT:
        sample = load_sample5(src, ms1=False)
        sample.export_csv(out_dir / f"{src.stem}_scans.csv", table="scans")
        if sample.features_df is not None:
            sample.export_csv(out_dir / f"{src.stem}_features.csv", table="features")
            sample.export_parquet(out_dir / f"{src.stem}_features.parquet", table="features")
            n_mgf = sample.export_mgf(out_dir / f"{src.stem}_ms2.mgf")
            print(f"Exported sample features + {n_mgf} MS2 spectra to {out_dir}")
    elif fmt == STUDY_FORMAT:
        study = load_study5(src, chrom=False)
        if study.samples_df is not None:
            study.export_csv(out_dir / f"{src.stem}_samples.csv", table="samples")
        if study.consensus_df is not None:
            study.export_csv(out_dir / f"{src.stem}_consensus.csv", table="consensus")
            study.export_parquet(out_dir / f"{src.stem}_consensus.parquet", table="consensus")
        if study.consensus_ms2 is not None:
            n_mgf = study.export_mgf(out_dir / f"{src.stem}_consensus_ms2.mgf")
            print(f"Exported study consensus + {n_mgf} consensus MS2 spectra to {out_dir}")
    else:
        raise SystemExit(f"Unsupported format {fmt!r}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(f"Usage: {sys.argv[0]} <file.sample5|file.study5> <output_dir>")
    main(Path(sys.argv[1]), Path(sys.argv[2]))
