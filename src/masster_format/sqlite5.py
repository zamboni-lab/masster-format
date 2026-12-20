"""Low-level reader for masster SQLite3 v4.0 (`.sample5` / `.study5`) containers.

This module implements the complete read path defined in ``spec/sqlite5_format.md``:

* Lock-free read-only SQLite URI opening (``?mode=ro&nolock=1``) safe on CIFS/NFS
  network mounts and paths containing spaces or ``#``.
* Bit-exact IEEE-754 delta (``@delta``) and grid-index (``@grid`` + ``#g``) decoding
  for both ``float64`` and ``float32`` arrays.
* Ragged side-blob reconstruction for ``chrom``, ``spec``, ``specs``, and ``array``
  object columns, including partial per-point masks (``_has_<attr>``), JSON object
  attributes (``_json_<attr>``), and ``_pos`` ordering across multi-part frames.
* Indexed partial reads by partition range (``lo``/``hi``), column projection, and
  optional compact Polars ``Struct`` chromatogram decoding.
"""

from __future__ import annotations

import io
import json
import sqlite3
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl

from masster_format.errors import (
    FrameNotFoundError,
    NotSqlite5Error,
    UnsupportedFormatError,
)
from masster_format.models import (
    CHROM_DTYPE,
    CHROM_FLOAT_FIELDS,
    CHROM_STR_FIELDS,
    Chromatogram,
    Spectrum,
)

SQLITE_MAGIC = b"SQLite format 3\x00"
HDF5_MAGIC = b"\x89HDF\r\n\x1a\n"

FORMAT_VERSION = "4.0"
SAMPLE_FORMAT = "masster-sample"
STUDY_FORMAT = "masster-study"

_OBJECT_KINDS: dict[str, tuple[type, dict[str, Any]]] = {
    "chrom": (Chromatogram, {"label": None, "rt_unit": "sec"}),
    "spec": (Spectrum, {"ms_level": None, "label": None}),
    "specs": (Spectrum, {"ms_level": None, "label": None}),
}


@dataclass(frozen=True)
class FrameInfo:
    """Container-level summary of one stored dataframe."""

    name: str
    columns: list[str]
    objects: dict[str, str]
    delta: dict[str, str]
    n_parts: int
    total_rows: int
    min_lo: float | None
    max_hi: float | None
    total_bytes: int
    side_blobs: dict[str, int]


def _read_magic(path: str | Path) -> bytes:
    with Path(path).open("rb") as fh:
        return fh.read(16)


def is_sqlite5(path: str | Path) -> bool:
    """Return True if *path* begins with the 16-byte SQLite3 file header."""
    try:
        return _read_magic(path) == SQLITE_MAGIC
    except OSError:
        return False


def is_legacy_hdf5(path: str | Path) -> bool:
    """Return True if *path* begins with the 8-byte HDF5 signature (pre-v4.0)."""
    try:
        return _read_magic(path).startswith(HDF5_MAGIC)
    except OSError:
        return False


def _sqlite_ro_uri(path: str | Path) -> str:
    """Build a percent-encoded read-only, lock-free SQLite URI."""
    return Path(path).resolve().as_uri() + "?mode=ro&nolock=1"


def read_meta(con: sqlite3.Connection) -> dict[str, Any]:
    """Read all file-level metadata entries from ``meta`` (excluding ``frame:*``)."""
    return {
        key: json.loads(value)
        for key, value in con.execute(
            "SELECT key, value FROM meta WHERE key NOT LIKE 'frame:%' ORDER BY key"
        )
    }


def open_db(
    path: str | Path,
    expected_format: str | None = None,
) -> sqlite3.Connection:
    """Open a SQLite3 v4.0 `.sample5`/`.study5` database read-only and validate its header.

    Args:
        path: Path to the `.sample5` or `.study5` file.
        expected_format: Optional expected ``meta['format']`` value
            (``SAMPLE_FORMAT`` or ``STUDY_FORMAT``).

    Raises:
        FileNotFoundError: If *path* does not exist.
        NotSqlite5Error: If *path* is not a SQLite3 file (e.g., legacy HDF5).
        UnsupportedFormatError: If ``format`` or major ``format_version`` does not match.
    """
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")
    if not is_sqlite5(file_path):
        if is_legacy_hdf5(file_path):
            raise NotSqlite5Error(
                f"{file_path} is a legacy HDF5 file (pre-v4.0), not SQLite3 v4.0."
            )
        raise NotSqlite5Error(f"{file_path} is not a SQLite3 file.")

    con = sqlite3.connect(_sqlite_ro_uri(file_path), uri=True)
    try:
        tables = {
            row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")
        }
        if not {"meta", "blob"} <= tables:
            raise UnsupportedFormatError(
                f"{file_path} is a SQLite database without masster 'meta'/'blob' tables."
            )
        meta = read_meta(con)
        fmt = meta.get("format")
        if expected_format is not None and fmt != expected_format:
            raise UnsupportedFormatError(
                f"Expected format {expected_format!r}, found {fmt!r} in {file_path}"
            )
        version = str(meta.get("format_version", ""))
        if not version.startswith("4."):
            raise UnsupportedFormatError(
                f"Unsupported format_version {version!r} in {file_path} (expected 4.x)"
            )
    except Exception:
        con.close()
        raise
    return con


def _unpq(data: bytes, columns: list[str] | None = None) -> pl.DataFrame:
    return pl.read_parquet(io.BytesIO(data), columns=columns)


def undelta(deltas: np.ndarray, dtype: str | np.dtype[Any]) -> np.ndarray:
    """Losslessly invert bit-pattern delta encoding for float64/float32 arrays.

    Uses wrapping unsigned 64-bit cumulative sum to match two's-complement int64
    subtraction across both Python (`numpy`) and Rust (`wrapping_sub`) writers.
    """
    target = np.dtype(dtype)
    if target.itemsize not in (4, 8):
        raise ValueError(f"Unsupported delta float dtype: {target}")
    arr = np.asarray(deltas)
    if arr.size == 0:
        return np.empty(0, dtype=target)
    bits = np.cumsum(arr.astype(np.uint64), dtype=np.uint64)
    return bits.astype(f"<u{target.itemsize}").view(target)


def decode_objects(
    parts: dict[str, pl.DataFrame],
    kind: str,
    nrows: int,
) -> list[Any]:
    """Decode one partition of a ragged object column (``chrom``, ``spec``, ``specs``, ``array``)."""
    hdr = parts[""]
    vals = parts["#v"]
    out: list[Any] = [None] * nrows
    if hdr.is_empty():
        return out

    lengths = hdr["_n"].to_numpy().astype(np.int64, copy=False)
    cut = np.cumsum(lengths)[:-1]
    rows = hdr["_row"].to_list()
    positions = hdr["_pos"].to_list() if "_pos" in hdr.columns else [0] * len(rows)

    if kind == "array":
        flat = vals["v"].to_numpy()
        chunks = np.split(flat, cut)
        for row_idx, shape, chunk in zip(rows, hdr["_shape"].to_list(), chunks, strict=True):
            out[row_idx] = chunk.reshape(shape)
        return out

    if kind not in _OBJECT_KINDS:
        raise UnsupportedFormatError(f"Unknown side-blob object kind: {kind!r}")

    cls, defaults = _OBJECT_KINDS[kind]
    dtype = hdr["_dtype"][0]
    arrays: dict[str, Any] = {}
    for col_name in vals.columns:
        if col_name.endswith("@delta"):
            arrays[col_name[:-6]] = undelta(vals[col_name].to_numpy(), dtype)
        elif col_name.endswith("@grid"):
            if "#g" not in parts:
                raise UnsupportedFormatError(
                    f"Column {col_name!r} requires missing '#g' grid blob."
                )
            grid = undelta(parts["#g"]["g"].to_numpy(), dtype)
            idx_deltas = vals[col_name].to_numpy()
            if idx_deltas.size == 0:
                arrays[col_name[:-5]] = np.empty(0, dtype=grid.dtype)
            else:
                indices = np.cumsum(idx_deltas, dtype=np.int64)
                arrays[col_name[:-5]] = grid[indices]
        else:
            arrays[col_name] = vals[col_name].to_numpy()

    split_arrays: dict[str, list[np.ndarray | None]] = {
        key: list(np.split(arr, cut)) for key, arr in arrays.items()
    }
    for key in list(split_arrays):
        mask_col = f"_has_{key}"
        if mask_col in hdr.columns:
            masks = hdr[mask_col].to_list()
            split_arrays[key] = [
                arr if bool(flag) else None
                for arr, flag in zip(split_arrays[key], masks, strict=True)
            ]

    scalar_names = [c for c in hdr.columns if not c.startswith("_")]
    scalar_cols = [hdr[c].to_list() for c in scalar_names]
    for c in hdr.columns:
        if c.startswith("_json_"):
            scalar_names.append(c[6:])
            scalar_cols.append([None if v is None else json.loads(v) for v in hdr[c].to_list()])

    objs: list[Any] = []
    for i in range(len(rows)):
        state = dict(defaults)
        for name, col_vals in zip(scalar_names, scalar_cols, strict=True):
            state[name] = col_vals[i]
        for name, arr_list in split_arrays.items():
            if arr_list[i] is not None:
                state[name] = arr_list[i]
        obj: Any = object.__new__(cls)
        obj.__dict__ = state
        objs.append(obj)

    if kind == "specs":
        grouped: dict[int, list[tuple[int, Any]]] = {}
        for row_idx, pos, obj in zip(rows, positions, objs, strict=True):
            grouped.setdefault(row_idx, []).append((pos, obj))
        for row_idx, items in grouped.items():
            # Preserve _pos ordering even when writers group spectra by scan_index.
            items.sort(key=lambda pair: pair[0])
            out[row_idx] = [obj for _, obj in items]
    else:
        for row_idx, obj in zip(rows, objs, strict=True):
            out[row_idx] = obj
    return out


def decode_chrom_struct(parts: dict[str, pl.DataFrame], nrows: int) -> pl.Series:
    """Decode a chromatogram side-blob partition into a compact Polars ``Struct`` Series.

    Avoids instantiating Python ``Chromatogram`` objects for large tables.
    """
    hdr = parts[""]
    if hdr.is_empty():
        return pl.Series("chrom", [None] * nrows, dtype=CHROM_DTYPE)

    vals = parts["#v"]
    dtype = hdr["_dtype"][0]
    if "rt@grid" in vals.columns:
        grid = undelta(parts["#g"]["g"].to_numpy(), dtype)
        idx_deltas = vals["rt@grid"].to_numpy()
        rt = (
            np.empty(0, dtype=np.float64)
            if idx_deltas.size == 0
            else grid[np.cumsum(idx_deltas, dtype=np.int64)].astype(np.float64, copy=False)
        )
    elif "rt@delta" in vals.columns:
        rt = undelta(vals["rt@delta"].to_numpy(), dtype).astype(np.float64, copy=False)
    else:
        rt = vals["rt"].to_numpy().astype(np.float64, copy=False)
    inty = vals["inty"].to_numpy().astype(np.float64, copy=False)

    rows = hdr["_row"].to_list()
    lengths = hdr["_n"].to_numpy().astype(np.int64, copy=False)
    cut = np.cumsum(lengths)[:-1]
    rt_splits = np.split(rt, cut)
    inty_splits = np.split(inty, cut)

    rt_col: list[np.ndarray | None] = [None] * nrows
    inty_col: list[np.ndarray | None] = [None] * nrows
    valid = [False] * nrows
    for row_idx, r_arr, i_arr in zip(rows, rt_splits, inty_splits, strict=True):
        rt_col[row_idx] = r_arr
        inty_col[row_idx] = i_arr
        valid[row_idx] = True

    cols: dict[str, pl.Series] = {
        "rt": pl.Series("rt", rt_col, dtype=pl.List(pl.Float64)),
        "inty": pl.Series("inty", inty_col, dtype=pl.List(pl.Float64)),
    }
    row_idx_series = pl.Series(rows, dtype=pl.UInt32)
    for field in CHROM_STR_FIELDS:
        full = pl.Series(field, [None] * nrows, dtype=pl.String)
        if field in hdr.columns:
            full = full.scatter(row_idx_series, hdr[field].cast(pl.String, strict=False))
        cols[field] = full
    for field in CHROM_FLOAT_FIELDS:
        full = pl.Series(field, [None] * nrows, dtype=pl.Float64)
        if field in hdr.columns:
            full = full.scatter(row_idx_series, hdr[field].cast(pl.Float64, strict=False))
        cols[field] = full

    df = pl.DataFrame(cols)
    return (
        df.select(pl.when(pl.Series(valid)).then(pl.struct(df.columns)).alias("chrom"))
        .to_series()
        .cast(CHROM_DTYPE)
    )


def list_frames(con: sqlite3.Connection) -> dict[str, FrameInfo]:
    """Return metadata and storage statistics for every frame in the container."""
    blob_stats: dict[str, tuple[int, int, float | None, float | None, int]] = {}
    for name, n_parts, total_rows, min_lo, max_hi, total_bytes in con.execute(
        """
        SELECT name, COUNT(*), COALESCE(SUM(nrows), 0), MIN(lo), MAX(hi),
               COALESCE(SUM(length(data)), 0)
        FROM blob
        GROUP BY name
        """
    ):
        blob_stats[name] = (
            int(n_parts),
            int(total_rows),
            min_lo,
            max_hi,
            int(total_bytes),
        )

    frames: dict[str, FrameInfo] = {}
    for key, raw_desc in con.execute(
        "SELECT key, value FROM meta WHERE key LIKE 'frame:%' ORDER BY key"
    ):
        name = key[6:]
        desc = json.loads(raw_desc)
        n_parts, total_rows, min_lo, max_hi, total_bytes = blob_stats.get(
            name, (0, 0, None, None, 0)
        )
        prefix = f"{name}."
        side_blobs = {
            bname: stats[4]
            for bname, stats in sorted(blob_stats.items())
            if bname.startswith(prefix)
        }
        frames[name] = FrameInfo(
            name=name,
            columns=list(desc.get("columns", [])),
            objects=dict(desc.get("objects", {})),
            delta=dict(desc.get("delta", {})),
            n_parts=n_parts,
            total_rows=total_rows,
            min_lo=min_lo,
            max_hi=max_hi,
            total_bytes=total_bytes + sum(side_blobs.values()),
            side_blobs=side_blobs,
        )
    return frames


def inspect_file(path: str | Path) -> dict[str, Any]:
    """Inspect a `.sample5` or `.study5` file without decoding its Parquet payloads."""
    file_path = Path(path)
    con = open_db(file_path)
    try:
        meta = read_meta(con)
        frames = list_frames(con)
    finally:
        con.close()
    return {
        "path": str(file_path),
        "size_bytes": file_path.stat().st_size,
        "format": meta.get("format"),
        "format_version": meta.get("format_version"),
        "meta": meta,
        "frames": {
            name: {
                "n_parts": info.n_parts,
                "total_rows": info.total_rows,
                "min_lo": info.min_lo,
                "max_hi": info.max_hi,
                "total_bytes": info.total_bytes,
                "columns": info.columns,
                "objects": info.objects,
                "delta": info.delta,
                "side_blobs": info.side_blobs,
            }
            for name, info in frames.items()
        },
    }


def read_frame(
    con: sqlite3.Connection,
    name: str,
    *,
    where: str = "",
    args: tuple[Any, ...] = (),
    columns: list[str] | tuple[str, ...] | None = None,
    skip_objects: tuple[str, ...] | list[str] | set[str] = (),
    compact: tuple[str, ...] | list[str] | set[str] = (),
    required: bool = False,
) -> pl.DataFrame | None:
    """Read a stored dataframe (or selected parts/columns) from an open container.

    Args:
        con: Open SQLite connection returned by :func:`open_db`.
        name: Logical frame name (e.g. ``"ms1"``, ``"features"``, ``"consensus"``).
        where: Optional extra SQL predicate appended to ``WHERE name = ?``
            (referencing ``part``, ``lo``, ``hi``), e.g. ``"AND hi >= ? AND lo <= ?"``.
        args: Bound parameter tuple for *where*.
        columns: Optional subset/order of columns to load.
        skip_objects: Side-blob object columns to skip (populated with ``None``).
        compact: Chromatogram columns (e.g. ``("chrom",)``) to decode as compact
            Polars ``Struct`` values instead of Python ``Chromatogram`` instances.
        required: If True, raise :class:`FrameNotFoundError` when *name* is absent.
    """
    row = con.execute(
        "SELECT value FROM meta WHERE key = ?",
        (f"frame:{name}",),
    ).fetchone()
    if row is None:
        if required:
            raise FrameNotFoundError(f"Frame {name!r} not found in container.")
        return None

    desc = json.loads(row[0])
    all_columns: list[str] = desc["columns"]
    requested = list(all_columns) if columns is None else list(columns)
    unknown = [c for c in requested if c not in all_columns]
    if unknown:
        raise ValueError(f"Unknown column(s) {unknown} in frame {name!r}")

    objects: dict[str, str] = {c: k for c, k in desc.get("objects", {}).items() if c in requested}
    delta: dict[str, str] = desc.get("delta", {})
    plain = [c for c in requested if c not in objects or objects[c] in ("json", "list")]
    skip_set = set(skip_objects)
    compact_set = set(compact)

    sel = con.execute(
        f"SELECT part, nrows, data FROM blob WHERE name = ? {where} ORDER BY part",
        (name, *args),
    ).fetchall()

    def _load_plain(data: bytes) -> pl.DataFrame:
        if not plain:
            return pl.DataFrame()
        df_part = _unpq(data, columns=plain)
        delta_exprs = [
            pl.Series(c, undelta(df_part[c].to_numpy(), t)) for c, t in delta.items() if c in plain
        ]
        return df_part.with_columns(delta_exprs) if delta_exprs else df_part

    if sel:
        df = (
            pl.concat([_load_plain(data) for _, _, data in sel], how="vertical_relaxed")
            if plain
            else pl.DataFrame()
        )
    else:
        # Preserve stored schema when a partition predicate matches 0 parts.
        first = con.execute(
            "SELECT data FROM blob WHERE name = ? AND part = 0",
            (name,),
        ).fetchone()
        df = _load_plain(first[0]).clear() if first is not None else pl.DataFrame()

    part_ids = [int(p) for p, _, _ in sel]
    part_nrows = [int(n) for _, n, _ in sel]
    total_rows = sum(part_nrows)

    extra_series: list[pl.Series] = []
    for col_name, kind in objects.items():
        if kind == "json":
            parsed = [None if v is None else json.loads(v) for v in df[col_name].to_list()]
            extra_series.append(pl.Series(col_name, parsed, dtype=pl.Object))
            continue
        if kind == "list":
            # Keep native Polars List column (identical .to_list(), Arrow/Parquet compatible).
            continue
        if col_name in skip_set or not part_ids:
            if col_name in compact_set and kind == "chrom":
                extra_series.append(pl.Series(col_name, [None] * total_rows, dtype=CHROM_DTYPE))
            else:
                extra_series.append(pl.Series(col_name, [None] * total_rows, dtype=pl.Object))
            continue

        placeholders = ",".join("?" * len(part_ids))
        prefix_len = len(name) + len(col_name) + 1
        side_blobs: dict[int, dict[str, pl.DataFrame]] = {}
        for bname, part_id, data in con.execute(
            f"SELECT name, part, data FROM blob "
            f"WHERE name IN (?, ?, ?) AND part IN ({placeholders})",
            (
                f"{name}.{col_name}",
                f"{name}.{col_name}#v",
                f"{name}.{col_name}#g",
                *part_ids,
            ),
        ):
            side_blobs.setdefault(int(part_id), {})[bname[prefix_len:]] = _unpq(data)

        if col_name in compact_set and kind == "chrom":
            decoded_parts = [
                decode_chrom_struct(side_blobs[p], n)
                if p in side_blobs and "" in side_blobs[p]
                else pl.Series(col_name, [None] * n, dtype=CHROM_DTYPE)
                for p, n in zip(part_ids, part_nrows, strict=True)
            ]
            extra_series.append(pl.concat(decoded_parts).alias(col_name))
            continue

        values: list[Any] = []
        for p, n in zip(part_ids, part_nrows, strict=True):
            part_map = side_blobs.get(p)
            if part_map is None or "" not in part_map or "#v" not in part_map:
                values.extend([None] * n)
            else:
                values.extend(decode_objects(part_map, kind, n))
        extra_series.append(pl.Series(col_name, values, dtype=pl.Object))

    if extra_series:
        df = df.with_columns(extra_series) if df.width else pl.DataFrame(extra_series)
    return df.select(requested) if requested else df
