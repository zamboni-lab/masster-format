#!/usr/bin/env python3
"""Example 01: Inspect any SQLite3 v4.0 .sample5 / .study5 file using ONLY Python's stdlib.

No Polars, PyArrow, or NumPy required — demonstrates the exact `meta` and `blob` SQLite
tables documented in `spec/sqlite5_ddl.sql` and `spec/sqlite5_format.md`.
"""

from __future__ import annotations

import json
import sqlite3
import sys
from pathlib import Path

SQLITE_MAGIC = b"SQLite format 3\x00"


def inspect_raw_sqlite5(path: Path) -> None:
    header = path.read_bytes()[:20]
    if header[:16] != SQLITE_MAGIC:
        raise SystemExit(f"Not a SQLite3 v4.0 file: {path} (header={header[:8]!r})")
    journal_bytes = (header[18], header[19])
    print(f"File: {path} ({path.stat().st_size:,} bytes)")
    print(f"SQLite journal header bytes [18..19]: {journal_bytes} (expected (1, 1) rollback)")

    uri = path.resolve().as_uri() + "?mode=ro&nolock=1"
    con = sqlite3.connect(uri, uri=True)
    try:
        print("\n=== File Metadata (meta WHERE key NOT LIKE 'frame:%') ===")
        for key, raw_val in con.execute(
            "SELECT key, value FROM meta WHERE key NOT LIKE 'frame:%' ORDER BY key"
        ):
            val = json.loads(raw_val)
            preview = json.dumps(val)
            if len(preview) > 100:
                preview = preview[:97] + "..."
            print(f"  {key:<18s} = {preview}")

        print("\n=== Frame Descriptors (meta WHERE key LIKE 'frame:%') ===")
        for key, raw_val in con.execute(
            "SELECT key, value FROM meta WHERE key LIKE 'frame:%' ORDER BY key"
        ):
            desc = json.loads(raw_val)
            print(
                f"  {key[6:]:<20s} cols={len(desc['columns']):>2d} "
                f"objects={desc.get('objects', {})} delta={desc.get('delta', {})}"
            )

        print("\n=== Blob Inventory (GROUP BY name) ===")
        print(f"  {'blob.name':<28s} {'parts':>5s} {'nrows':>10s} {'lo..hi':>18s} {'bytes':>10s}")
        for name, n_parts, nrows, lo, hi, nbytes in con.execute(
            """
            SELECT name, COUNT(*), SUM(nrows), MIN(lo), MAX(hi), SUM(length(data))
            FROM blob
            GROUP BY name
            ORDER BY name
            """
        ):
            rng = "-" if lo is None and hi is None else f"{lo:g}..{hi:g}"
            print(f"  {name:<28s} {n_parts:>5d} {nrows:>10,d} {rng:>18s} {nbytes:>10,d}")
    finally:
        con.close()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"Usage: {sys.argv[0]} <file.sample5|file.study5>")
    inspect_raw_sqlite5(Path(sys.argv[1]))
