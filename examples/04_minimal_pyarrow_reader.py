#!/usr/bin/env python3
"""Example 04: Minimal self-contained SQLite3 v4.0 reader using ONLY sqlite3 + pyarrow + numpy.

Zero Polars and zero ``masster_format`` dependency. Drop this module into any
PyArrow- or Pandas-based pipeline to decode `.sample5` and `.study5` files directly.
"""

from __future__ import annotations

import io
import json
import sqlite3
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

SQLITE_MAGIC = b"SQLite format 3\x00"


@dataclass
class SimpleChromatogram:
    rt: np.ndarray
    inty: np.ndarray
    attrs: dict[str, Any]


@dataclass
class SimpleSpectrum:
    mz: np.ndarray
    inty: np.ndarray
    attrs: dict[str, Any]
    peak_arrays: dict[str, np.ndarray]


def undelta(deltas: np.ndarray, dtype: str) -> np.ndarray:
    """Bit-exact inverse of IEEE-754 bit-pattern delta encoding."""
    target = np.dtype(dtype)
    arr = np.asarray(deltas)
    if arr.size == 0:
        return np.empty(0, dtype=target)
    bits = np.cumsum(arr.astype(np.uint64), dtype=np.uint64)
    return bits.astype(f"<u{target.itemsize}").view(target)


def _read_parquet_blob(data: bytes, columns: list[str] | None = None) -> pa.Table:
    return pq.read_table(io.BytesIO(data), columns=columns)


def open_sqlite5(path: str | Path) -> tuple[sqlite3.Connection, dict[str, Any]]:
    file_path = Path(path)
    if file_path.read_bytes()[:16] != SQLITE_MAGIC:
        raise ValueError(f"Not a SQLite3 v4.0 file: {file_path}")
    uri = file_path.resolve().as_uri() + "?mode=ro&nolock=1"
    con = sqlite3.connect(uri, uri=True)
    meta = {
        k: json.loads(v)
        for k, v in con.execute("SELECT key, value FROM meta WHERE key NOT LIKE 'frame:%'")
    }
    return con, meta


def _decode_side_objects(
    blobs: dict[str, pa.Table],
    kind: str,
    nrows: int,
) -> list[Any]:
    hdr = blobs[""]
    vals = blobs["#v"]
    out: list[Any] = [None] * nrows
    if hdr.num_rows == 0:
        return out

    lengths = hdr["_n"].to_numpy(zero_copy_only=False).astype(np.int64)
    cut = np.cumsum(lengths)[:-1]
    rows = hdr["_row"].to_pylist()
    positions = hdr["_pos"].to_pylist() if "_pos" in hdr.column_names else [0] * len(rows)

    if kind == "array":
        flat = vals["v"].to_numpy(zero_copy_only=False)
        for r, shape, chunk in zip(
            rows, hdr["_shape"].to_pylist(), np.split(flat, cut), strict=True
        ):
            out[r] = chunk.reshape(shape)
        return out

    dtype = hdr["_dtype"][0].as_py()
    arrays: dict[str, np.ndarray] = {}
    for col in vals.column_names:
        raw = vals[col].to_numpy(zero_copy_only=False)
        if col.endswith("@delta"):
            arrays[col[:-6]] = undelta(raw, dtype)
        elif col.endswith("@grid"):
            grid = undelta(blobs["#g"]["g"].to_numpy(zero_copy_only=False), dtype)
            arrays[col[:-5]] = (
                np.empty(0, dtype=grid.dtype)
                if raw.size == 0
                else grid[np.cumsum(raw, dtype=np.int64)]
            )
        else:
            arrays[col] = raw

    split_arrays: dict[str, list[np.ndarray | None]] = {
        k: list(np.split(arr, cut)) for k, arr in arrays.items()
    }
    for k in list(split_arrays):
        if f"_has_{k}" in hdr.column_names:
            masks = hdr[f"_has_{k}"].to_pylist()
            split_arrays[k] = [
                a if bool(h) else None for a, h in zip(split_arrays[k], masks, strict=True)
            ]

    scalar_cols = {c: hdr[c].to_pylist() for c in hdr.column_names if not c.startswith("_")}
    for c in hdr.column_names:
        if c.startswith("_json_"):
            scalar_cols[c[6:]] = [None if v is None else json.loads(v) for v in hdr[c].to_pylist()]

    objs: list[Any] = []
    for i in range(len(rows)):
        attrs = {k: col[i] for k, col in scalar_cols.items()}
        if kind == "chrom":
            objs.append(
                SimpleChromatogram(
                    rt=split_arrays["rt"][i],
                    inty=split_arrays["inty"][i],
                    attrs=attrs,
                )
            )
        else:
            extras = {
                k: v[i]
                for k, v in split_arrays.items()
                if k not in ("mz", "inty") and v[i] is not None
            }
            objs.append(
                SimpleSpectrum(
                    mz=split_arrays["mz"][i],
                    inty=split_arrays["inty"][i],
                    attrs=attrs,
                    peak_arrays=extras,
                )
            )

    if kind == "specs":
        grouped: dict[int, list[tuple[int, Any]]] = {}
        for r, pos, obj in zip(rows, positions, objs, strict=True):
            grouped.setdefault(r, []).append((pos, obj))
        for r, items in grouped.items():
            items.sort(key=lambda pair: pair[0])
            out[r] = [obj for _, obj in items]
    else:
        for r, obj in zip(rows, objs, strict=True):
            out[r] = obj
    return out


def read_frame_arrow(
    con: sqlite3.Connection,
    name: str,
    *,
    where: str = "",
    args: tuple[Any, ...] = (),
    decode_objects: bool = True,
) -> tuple[pa.Table | None, dict[str, list[Any]]]:
    """Read a frame into a PyArrow Table plus a dict of decoded Python object columns.

    Returns ``(arrow_table, decoded_objects)``. Convert to Pandas via::

        pdf = arrow_table.to_pandas()
        for col, values in decoded_objects.items():
            pdf[col] = values
    """
    row = con.execute("SELECT value FROM meta WHERE key = ?", (f"frame:{name}",)).fetchone()
    if row is None:
        return None, {}
    desc = json.loads(row[0])
    objects: dict[str, str] = desc.get("objects", {})
    delta: dict[str, str] = desc.get("delta", {})

    sel = con.execute(
        f"SELECT part, nrows, data FROM blob WHERE name = ? {where} ORDER BY part",
        (name, *args),
    ).fetchall()
    if not sel:
        first = con.execute("SELECT data FROM blob WHERE name = ? AND part = 0", (name,)).fetchone()
        if first is None:
            return pa.table({}), {}
        empty = _read_parquet_blob(first[0]).slice(0, 0)
        for col, dt in delta.items():
            if col in empty.column_names:
                idx = empty.schema.get_field_index(col)
                empty = empty.set_column(idx, col, pa.array(np.empty(0, dtype=np.dtype(dt))))
        return empty, {}

    tables: list[pa.Table] = []
    for _, _, data in sel:
        tbl = _read_parquet_blob(data)
        for col, dt in delta.items():
            if col in tbl.column_names:
                idx = tbl.schema.get_field_index(col)
                decoded = undelta(tbl[col].to_numpy(zero_copy_only=False), dt)
                tbl = tbl.set_column(idx, col, pa.array(decoded))
        tables.append(tbl)
    table = pa.concat_tables(tables, promote_options="default")

    decoded_objs: dict[str, list[Any]] = {}
    if decode_objects:
        part_ids = [int(p) for p, _, _ in sel]
        part_nrows = [int(n) for _, n, _ in sel]
        placeholders = ",".join("?" * len(part_ids))
        for col, kind in objects.items():
            if kind == "json":
                decoded_objs[col] = [
                    None if v is None else json.loads(v) for v in table[col].to_pylist()
                ]
            elif kind == "list":
                continue  # already an Arrow list column inside `table`
            else:
                prefix_len = len(name) + len(col) + 1
                side: dict[int, dict[str, pa.Table]] = {}
                for bname, p, data in con.execute(
                    f"SELECT name, part, data FROM blob "
                    f"WHERE name IN (?, ?, ?) AND part IN ({placeholders})",
                    (f"{name}.{col}", f"{name}.{col}#v", f"{name}.{col}#g", *part_ids),
                ):
                    side.setdefault(int(p), {})[bname[prefix_len:]] = _read_parquet_blob(data)
                vals_all: list[Any] = []
                for p, n in zip(part_ids, part_nrows, strict=True):
                    if p in side and "" in side[p] and "#v" in side[p]:
                        vals_all.extend(_decode_side_objects(side[p], kind, n))
                    else:
                        vals_all.extend([None] * n)
                decoded_objs[col] = vals_all
    return table, decoded_objs


def main(path: Path) -> None:
    con, meta = open_sqlite5(path)
    try:
        print(f"Opened {path.name}: format={meta.get('format')} v{meta.get('format_version')}")
        frame_names = [
            row[0][6:]
            for row in con.execute("SELECT key FROM meta WHERE key LIKE 'frame:%' ORDER BY key")
        ]
        for fname in frame_names:
            table, objs = read_frame_arrow(con, fname)
            n_rows = 0 if table is None else table.num_rows
            print(
                f"  frame={fname:<18s} rows={n_rows:>8,d} "
                f"arrow_cols={len(table.column_names) if table else 0:>2d} "
                f"decoded_obj_cols={sorted(objs)}"
            )
    finally:
        con.close()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(f"Usage: {sys.argv[0]} <file.sample5|file.study5>")
    main(Path(sys.argv[1]))
