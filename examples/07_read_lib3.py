#!/usr/bin/env python3
"""Example 07: Inspect, query, and load a SQLite3 `.lib3` spectral library."""

from __future__ import annotations

import sys
from pathlib import Path

from masster_format import Lib3Reader, inspect_lib3, load_lib3


def main(path: Path) -> None:
    info = inspect_lib3(path)
    print("=== .lib3 Summary ===")
    print(
        f"  format={info['format']} v{info['version']}  "
        f"entries={info['n_entries']} (pos={info['n_positive']}, neg={info['n_negative']})  "
        f"with_ms2={info['n_ms2_entries']}  has_msn={info['has_msn']} ({info['n_msn_entries']} stages)"
    )
    print(f"  indexes={info['indexes']}")

    print("\n=== Indexed Precursor m/z Query (positive, 200..210 Da) ===")
    with Lib3Reader(path) as reader:
        hits_df, hits_ms2 = reader.query_by_mz(200.0, 210.0, polarity="positive")
        print(
            hits_df.select(["lib_id", "name", "adduct", "mz", "rt", "ms2_start_idx", "ms2_end_idx"])
        )
        print(f"  unpacked {len(hits_ms2)} MS2 fragment peaks")

        if reader.has_msn() and len(hits_df) > 0:
            root_id = int(hits_df["lib_id"][0])
            msn_df, msn_peaks = reader.read_msn_tree(root_id)
            print(f"\n=== MS^n Fragmentation Tree for root_lib_id={root_id} ===")
            print(
                msn_df.select(
                    [
                        "msn_id",
                        "parent_id",
                        "ms_level",
                        "stage_mz",
                        "activation",
                        "energy",
                        "msn_mzs",
                    ]
                )
            )
            print(f"  unpacked {len(msn_peaks)} MS^n peaks")

    print("\n=== Full Polarity-Filtered Load (positive) ===")
    lib = load_lib3(path, polarity="positive")
    print(f"  {lib.info()}")
    first_id = int(lib.lib_df["lib_id"][0])
    spec = lib.get_ms2(first_id)
    if spec is not None:
        print(f"  lib_id={first_id} MS2: {len(spec)} peaks, mz={spec.mz.tolist()}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"Usage: {sys.argv[0]} <library.lib3>")
    main(Path(sys.argv[1]))
