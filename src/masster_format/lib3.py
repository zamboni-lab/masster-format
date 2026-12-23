"""Reference reader and peak codec for masster SQLite3 `.lib3` spectral libraries.

Implements the complete `.lib3` v1 (and optional `msn` v1) specification defined in
``spec/lib3_format.md`` and ``spec/lib3_ddl.sql``:

* Lock-free read-only SQLite URI opening (``?mode=ro&nolock=1``) safe on CIFS/NFS mounts.
* Plain-text ``meta`` validation (``format = 'lib3'``, ``version = '1'``).
* Compact peak blob codec: ``zlib(delta int32)`` m/z at 1e-5 Da + uncompressed ``int16``
  intensities relative to ``float32`` ``base``.
* Full or polarity-filtered loads (``lib_df``, ``lib_ms2``, optional ``lib_msn`` and
  ``lib_msn_peaks``) with derived ``*_start_idx`` / ``*_end_idx`` reconstruction.
* Indexed SQL range lookups by ``(polarity, mz)`` and ``inchikey`` without loading
  the entire library into memory.
"""

from __future__ import annotations

import sqlite3
import zlib
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl

from masster_format.errors import NotSqlite5Error, UnsupportedFormatError
from masster_format.models import Spectrum
from masster_format.sqlite5 import _sqlite_ro_uri, is_legacy_hdf5, is_sqlite5

LIB3_FORMAT = "lib3"
LIB3_VERSION = "1"
LIB3_MSN_VERSION = "1"

LIB3_MZ_SCALE = 1e5
LIB3_MZ_LIMIT = 2**31 / LIB3_MZ_SCALE
LIB3_INTY_SCALE = 32767
_SQLITE_IN_BATCH = 500

LIB3_STANDARD_SCHEMA: dict[str, pl.DataType] = {
    "lib_id": pl.Int64,
    "cmpd_id": pl.Int64,
    "lib_source": pl.String,
    "name": pl.String,
    "shortname": pl.String,
    "class": pl.String,
    "smiles": pl.String,
    "inchi": pl.String,
    "inchikey": pl.String,
    "formula": pl.String,
    "neutral_mass": pl.Float64,
    "iso": pl.Int64,
    "adduct": pl.String,
    "probability": pl.Float64,
    "stars": pl.Int64,
    "m": pl.Float64,
    "z": pl.Int8,
    "mz": pl.Float64,
    "rt": pl.Float64,
    "quant_group": pl.Int64,
    "db": pl.String,
    "db_id": pl.String,
    "activation": pl.String,
    "energy": pl.Float64,
}

LIB3_MSN_META_COLS: tuple[str, ...] = (
    "msn_id",
    "root_lib_id",
    "parent_id",
    "cmpd_id",
    "tree_id",
    "ms_level",
    "z",
    "precursor_mz",
    "stage_mz",
    "activation",
    "energy",
    "msn_mzs",
    "msn_energies",
    "msn_methods",
)

LIB3_MSN_SCHEMA: dict[str, pl.DataType] = {
    "msn_id": pl.Int64,
    "root_lib_id": pl.Int64,
    "parent_id": pl.Int64,
    "cmpd_id": pl.Int64,
    "tree_id": pl.Int64,
    "ms_level": pl.Int64,
    "z": pl.Int8,
    "precursor_mz": pl.Float64,
    "stage_mz": pl.Float64,
    "activation": pl.String,
    "energy": pl.Float64,
    "msn_mzs": pl.String,
    "msn_energies": pl.String,
    "msn_methods": pl.String,
}

_MS2_SCHEMA = pl.Schema({"lib_id": pl.Int64, "mz": pl.Float64, "inty": pl.Float64})
_MSN_PEAKS_SCHEMA = pl.Schema({"msn_id": pl.Int64, "mz": pl.Float64, "inty": pl.Float64})


def _polarity_sign(polarity: str | None) -> int | None:
    if polarity is None:
        return None
    pol = polarity.strip().lower()
    if pol in {"pos", "positive", "+"} or pol.startswith("pos"):
        return 1
    if pol in {"neg", "negative", "-"} or pol.startswith("neg"):
        return -1
    if pol == "":
        return None
    raise ValueError(f"Unsupported polarity {polarity!r}; expected 'positive', 'negative', or None")


def pack_peaks(mz: np.ndarray, inty: np.ndarray) -> tuple[bytes, bytes, float]:
    """Encode fragment ``(mz, inty)`` arrays into ``.lib3`` ``(mz_blob, inty_blob, base)``."""
    mz_arr = np.asarray(mz, dtype=np.float64)
    inty_arr = np.asarray(inty, dtype=np.float64)
    if mz_arr.ndim != 1 or inty_arr.ndim != 1 or len(mz_arr) != len(inty_arr):
        raise ValueError("mz and inty must be 1-D arrays of equal length")
    if len(mz_arr):
        if not np.all(np.isfinite(mz_arr)):
            raise ValueError("Non-finite fragment m/z cannot be stored in lib3")
        if float(np.abs(mz_arr).max()) >= LIB3_MZ_LIMIT:
            raise ValueError(f"Fragment m/z >= {LIB3_MZ_LIMIT:.0f} cannot be stored in lib3")
    q = np.round(mz_arr * LIB3_MZ_SCALE).astype(np.int64)
    diffs = np.diff(q, prepend=0) if len(q) else np.empty(0, dtype=np.int64)
    if len(diffs) and int(np.abs(diffs).max()) >= 2**31:
        raise ValueError("Fragment m/z delta exceeds int32 range for lib3 packing")
    base = float(np.float32(np.abs(inty_arr).max() if len(inty_arr) else 0.0))
    rel = inty_arr / base * LIB3_INTY_SCALE if base > 0 else np.zeros(len(inty_arr))
    return (
        zlib.compress(diffs.astype("<i4").tobytes(), 6),
        np.round(rel).astype("<i2").tobytes(),
        base,
    )


def _peak_count(mz_raw: bytes, inty_blob: bytes) -> int:
    if len(mz_raw) % 4 != 0:
        raise ValueError(f"Corrupt lib3 mz blob length: {len(mz_raw)} (not divisible by 4)")
    n = len(mz_raw) // 4
    if len(inty_blob) != 2 * n:
        raise ValueError(f"Corrupt lib3 inty blob length: {len(inty_blob)} != {2 * n}")
    return n


def unpack_peaks(mz_blob: bytes, inty_blob: bytes, base: float) -> tuple[np.ndarray, np.ndarray]:
    """Decode one ``.lib3`` ``(mz_blob, inty_blob, base)`` triple into ``(mz, inty)`` float64 arrays."""
    mz_raw = zlib.decompress(mz_blob)
    n = _peak_count(mz_raw, inty_blob)
    if n == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    deltas = np.frombuffer(mz_raw, dtype="<i4")
    mz = np.cumsum(deltas, dtype=np.int64) / LIB3_MZ_SCALE
    inty = np.frombuffer(inty_blob, dtype="<i2") * (float(base) / LIB3_INTY_SCALE)
    return mz, inty


def _unpack_many(rows: list[tuple[Any, ...]]) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Batch-decode ``(id, mz_blob, inty_blob, base)`` rows."""
    mz_raw = [zlib.decompress(r[1]) for r in rows]
    counts = (_peak_count(raw, row[2]) for raw, row in zip(mz_raw, rows, strict=True))
    n = np.fromiter(counts, np.int64, len(rows))
    inty_raw = b"".join(r[2] for r in rows)
    csum = np.cumsum(np.frombuffer(b"".join(mz_raw), "<i4"), dtype=np.int64)
    first = np.cumsum(n) - n
    before = np.concatenate(([0], csum))[first]
    mz = (csum - np.repeat(before, n)) / LIB3_MZ_SCALE
    base = np.fromiter((float(r[3]) for r in rows), np.float64, len(rows)) / LIB3_INTY_SCALE
    return n, mz, np.frombuffer(inty_raw, "<i2") * np.repeat(base, n)


def _unpack_peak_frame(
    rows: list[tuple[Any, ...]],
    id_col: str,
    schema: pl.Schema,
    start_col: str,
    end_col: str,
    *,
    step: int = 100_000,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    ids = np.array([r[0] for r in rows], dtype=np.int64)
    parts = [_unpack_many(rows[i : i + step]) for i in range(0, len(rows), step)]
    counts = np.concatenate([p[0] for p in parts]) if parts else np.array([], dtype=np.int64)
    ends = np.cumsum(counts) - 1
    peaks = pl.DataFrame(
        {
            id_col: np.repeat(ids, counts),
            "mz": np.concatenate([p[1] for p in parts])
            if parts
            else np.array([], dtype=np.float64),
            "inty": (
                np.concatenate([p[2] for p in parts]) if parts else np.array([], dtype=np.float64)
            ),
        }
    ).cast(schema)
    starts_raw = ends - counts + 1
    spans = pl.DataFrame(
        {
            id_col: ids,
            start_col: pl.Series(
                [
                    int(s) if c > 0 else None
                    for s, c in zip(starts_raw.tolist(), counts.tolist(), strict=True)
                ],
                dtype=pl.Int64,
            ),
            end_col: pl.Series(
                [
                    int(e) if c > 0 else None
                    for e, c in zip(ends.tolist(), counts.tolist(), strict=True)
                ],
                dtype=pl.Int64,
            ),
        }
    )
    return peaks, spans


def is_lib3(path: str | Path) -> bool:
    """Return True if *path* is a SQLite3 `.lib3` spectral library."""
    file_path = Path(path)
    if not file_path.exists() or not is_sqlite5(file_path):
        return False
    con = sqlite3.connect(_sqlite_ro_uri(file_path), uri=True)
    try:
        tables = {
            row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")
        }
        if not {"meta", "lib", "ms2"} <= tables:
            return False
        row = con.execute("SELECT value FROM meta WHERE key = 'format'").fetchone()
        return row is not None and row[0] == LIB3_FORMAT
    except sqlite3.Error:
        return False
    finally:
        con.close()


def open_lib3_db(path: str | Path) -> sqlite3.Connection:
    """Open a SQLite3 `.lib3` spectral library read-only (``?mode=ro&nolock=1``) and validate it."""
    file_path = Path(path)
    if not file_path.exists():
        raise FileNotFoundError(f"File not found: {file_path}")
    if not is_sqlite5(file_path):
        if is_legacy_hdf5(file_path):
            raise NotSqlite5Error(
                f"{file_path} is a legacy HDF5 file (e.g. .lib5), not a SQLite3 .lib3 file."
            )
        raise NotSqlite5Error(f"{file_path} is not a SQLite3 file.")

    con = sqlite3.connect(_sqlite_ro_uri(file_path), uri=True)
    try:
        tables = {
            row[0] for row in con.execute("SELECT name FROM sqlite_master WHERE type = 'table'")
        }
        if not {"meta", "lib", "ms2"} <= tables:
            raise UnsupportedFormatError(
                f"{file_path} is a SQLite database without .lib3 'meta'/'lib'/'ms2' tables."
            )
        meta = dict(con.execute("SELECT key, value FROM meta").fetchall())
        fmt = meta.get("format")
        if fmt != LIB3_FORMAT:
            raise UnsupportedFormatError(
                f"Expected format {LIB3_FORMAT!r}, found {fmt!r} in {file_path}"
            )
        ver = str(meta.get("version", ""))
        if ver != LIB3_VERSION:
            raise UnsupportedFormatError(
                f"Unsupported .lib3 version {ver!r} in {file_path} (expected {LIB3_VERSION!r})"
            )
    except Exception:
        con.close()
        raise
    return con


def inspect_lib3(path: str | Path) -> dict[str, Any]:
    """Inspect metadata, entry counts, indexes, and blob sizes of a `.lib3` file without unpacking peaks."""
    file_path = Path(path)
    con = open_lib3_db(file_path)
    try:
        meta = dict(con.execute("SELECT key, value FROM meta ORDER BY key").fetchall())
        lib_cols = [row[1] for row in con.execute("PRAGMA table_info(lib)").fetchall()]
        n_entries = int(con.execute("SELECT COUNT(*) FROM lib").fetchone()[0])
        n_ms2_entries, ms2_bytes = con.execute(
            "SELECT COUNT(*), COALESCE(SUM(length(mz) + length(inty)), 0) FROM ms2"
        ).fetchone()
        if "z" in lib_cols:
            n_pos, n_neg = con.execute(
                "SELECT COALESCE(SUM(CASE WHEN z > 0 THEN 1 ELSE 0 END), 0), "
                "COALESCE(SUM(CASE WHEN z < 0 THEN 1 ELSE 0 END), 0) FROM lib"
            ).fetchone()
        else:
            n_pos, n_neg = 0, 0
        has_msn = (
            con.execute(
                "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'msn'"
            ).fetchone()
            is not None
        )
        n_msn_entries = 0
        msn_bytes = 0
        if has_msn:
            n_msn_entries, msn_bytes = con.execute(
                "SELECT COUNT(*), COALESCE(SUM(length(mz) + length(inty)), 0) FROM msn"
            ).fetchone()
        indexes = [
            row[0]
            for row in con.execute(
                "SELECT name FROM sqlite_master WHERE type = 'index' AND name NOT LIKE 'sqlite_autoindex_%' ORDER BY name"
            ).fetchall()
        ]
    finally:
        con.close()
    return {
        "path": str(file_path),
        "size_bytes": file_path.stat().st_size,
        "format": meta.get("format"),
        "version": meta.get("version"),
        "msn_version": meta.get("msn_version"),
        "meta": meta,
        "n_entries": n_entries,
        "n_ms2_entries": int(n_ms2_entries),
        "n_positive": int(n_pos),
        "n_negative": int(n_neg),
        "ms2_blob_bytes": int(ms2_bytes),
        "has_msn": has_msn,
        "n_msn_entries": int(n_msn_entries),
        "msn_blob_bytes": int(msn_bytes),
        "lib_columns": lib_cols,
        "indexes": indexes,
    }


def _fetch_ms2_for_ids(con: sqlite3.Connection, lib_ids: list[int]) -> list[tuple[Any, ...]]:
    rows: list[tuple[Any, ...]] = []
    for lo in range(0, len(lib_ids), _SQLITE_IN_BATCH):
        chunk = lib_ids[lo : lo + _SQLITE_IN_BATCH]
        ph = ",".join("?" * len(chunk))
        rows.extend(
            con.execute(
                f"SELECT lib_id, mz, inty, base FROM ms2 WHERE lib_id IN ({ph}) ORDER BY lib_id",
                chunk,
            ).fetchall()
        )
    return rows


def _build_lib_df(names: list[str], rows: list[tuple[Any, ...]]) -> pl.DataFrame:
    overrides = {c: LIB3_STANDARD_SCHEMA[c] for c in names if c in LIB3_STANDARD_SCHEMA}
    if not rows:
        schema = {c: overrides.get(c, pl.Null) for c in names}
        return pl.DataFrame(schema=schema)
    return pl.DataFrame(rows, schema=names, schema_overrides=overrides, orient="row", strict=False)


@dataclass
class Lib3:
    """In-memory view of a loaded SQLite3 `.lib3` spectral library."""

    path: str
    version: str
    msn_version: str | None
    lib_df: pl.DataFrame
    lib_ms2: pl.DataFrame
    lib_msn: pl.DataFrame | None = None
    lib_msn_peaks: pl.DataFrame | None = None

    def info(self) -> dict[str, Any]:
        """Return a concise summary dictionary of loaded library contents."""
        return {
            "path": self.path,
            "version": self.version,
            "msn_version": self.msn_version,
            "n_entries": len(self.lib_df),
            "n_ms2_peaks": len(self.lib_ms2),
            "n_msn_entries": 0 if self.lib_msn is None else len(self.lib_msn),
            "n_msn_peaks": 0 if self.lib_msn_peaks is None else len(self.lib_msn_peaks),
        }

    def get_entry(self, lib_id: int) -> dict[str, Any]:
        """Fetch a single metadata row from ``lib_df`` by ``lib_id``."""
        sub = self.lib_df.filter(pl.col("lib_id") == lib_id)
        if sub.is_empty():
            raise KeyError(f"No library entry with lib_id={lib_id}")
        return dict(sub.row(0, named=True))

    def get_ms2(self, lib_id: int) -> Spectrum | None:
        """Return the unpacked MS2 :class:`Spectrum` for *lib_id*, or ``None`` if absent."""
        entry = self.get_entry(lib_id)
        s = entry.get("ms2_start_idx")
        e = entry.get("ms2_end_idx")
        if s is None or e is None:
            return None
        sl = self.lib_ms2.slice(int(s), int(e) - int(s) + 1)
        spec = Spectrum(
            mz=sl["mz"].to_numpy(),
            inty=sl["inty"].to_numpy(),
            ms_level=2,
            label=entry.get("name"),
        )
        if entry.get("mz") is not None:
            spec.precursor_mz = float(entry["mz"])
        if entry.get("rt") is not None:
            spec.rt = float(entry["rt"])
        if entry.get("energy") is not None:
            spec.energy = float(entry["energy"])
        return spec

    def get_msn_tree(self, root_lib_id: int) -> pl.DataFrame:
        """Return all ``lib_msn`` stage rows belonging to ``root_lib_id``."""
        if self.lib_msn is None or self.lib_msn.is_empty():
            return pl.DataFrame(
                schema={**LIB3_MSN_SCHEMA, "msn_start_idx": pl.Int64, "msn_end_idx": pl.Int64}
            )
        return self.lib_msn.filter(pl.col("root_lib_id") == root_lib_id).sort(
            ["ms_level", "msn_id"]
        )


class Lib3Reader:
    """Context-managed read-only reader for SQLite3 `.lib3` spectral libraries."""

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self._con: sqlite3.Connection = open_lib3_db(self.path)
        self._meta: dict[str, str] = dict(
            self._con.execute("SELECT key, value FROM meta ORDER BY key").fetchall()
        )

    def __enter__(self) -> Lib3Reader:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Close the underlying read-only SQLite connection."""
        self._con.close()

    @property
    def meta(self) -> dict[str, str]:
        """Plain-text key/value pairs from the ``meta`` table."""
        return dict(self._meta)

    def has_msn(self) -> bool:
        """Return True if the optional multi-stage ``msn`` table is present."""
        return (
            self._con.execute(
                "SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'msn'"
            ).fetchone()
            is not None
        )

    def read_ms2_spectrum(self, lib_id: int) -> Spectrum | None:
        """Read and unpack a single MS2 spectrum by ``lib_id`` directly from SQLite."""
        row = self._con.execute(
            "SELECT mz, inty, base FROM ms2 WHERE lib_id = ?", (int(lib_id),)
        ).fetchone()
        if row is None:
            return None
        mz, inty = unpack_peaks(row[0], row[1], float(row[2]))
        return Spectrum(mz=mz, inty=inty, ms_level=2)

    def query_by_mz(
        self,
        mz_min: float,
        mz_max: float,
        *,
        polarity: str | None = None,
    ) -> tuple[pl.DataFrame, pl.DataFrame]:
        """Query entries in ``[mz_min, mz_max]`` (using ``idx_lib_pol_mz`` when polarity is set)."""
        sign = _polarity_sign(polarity)
        if sign is not None:
            cur = self._con.execute(
                "SELECT * FROM lib "
                "WHERE (CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END) = ? "
                "AND mz >= ? AND mz <= ? ORDER BY lib_id",
                (sign, float(mz_min), float(mz_max)),
            )
        else:
            cur = self._con.execute(
                "SELECT * FROM lib WHERE mz >= ? AND mz <= ? ORDER BY lib_id",
                (float(mz_min), float(mz_max)),
            )
        names = [d[0] for d in cur.description]
        fetched = cur.fetchall()
        df = _build_lib_df(names, fetched)
        if df.is_empty():
            return (
                df.with_columns(
                    pl.lit(None, dtype=pl.Int64).alias("ms2_start_idx"),
                    pl.lit(None, dtype=pl.Int64).alias("ms2_end_idx"),
                ),
                pl.DataFrame(schema=_MS2_SCHEMA),
            )
        lib_ids = [int(v) for v in df["lib_id"].to_list()]
        ms2_rows = _fetch_ms2_for_ids(self._con, lib_ids)
        ms2, spans = _unpack_peak_frame(
            ms2_rows, "lib_id", _MS2_SCHEMA, "ms2_start_idx", "ms2_end_idx"
        )
        return df.join(spans, on="lib_id", how="left"), ms2

    def query_by_inchikey(self, inchikey: str) -> tuple[pl.DataFrame, pl.DataFrame]:
        """Query library entries matching *inchikey* (using ``idx_lib_inchikey``)."""
        cur = self._con.execute("SELECT * FROM lib WHERE inchikey = ? ORDER BY lib_id", (inchikey,))
        names = [d[0] for d in cur.description]
        fetched = cur.fetchall()
        df = _build_lib_df(names, fetched)
        if df.is_empty():
            return (
                df.with_columns(
                    pl.lit(None, dtype=pl.Int64).alias("ms2_start_idx"),
                    pl.lit(None, dtype=pl.Int64).alias("ms2_end_idx"),
                ),
                pl.DataFrame(schema=_MS2_SCHEMA),
            )
        lib_ids = [int(v) for v in df["lib_id"].to_list()]
        ms2_rows = _fetch_ms2_for_ids(self._con, lib_ids)
        ms2, spans = _unpack_peak_frame(
            ms2_rows, "lib_id", _MS2_SCHEMA, "ms2_start_idx", "ms2_end_idx"
        )
        return df.join(spans, on="lib_id", how="left"), ms2

    def read_msn_tree(self, root_lib_id: int) -> tuple[pl.DataFrame, pl.DataFrame]:
        """Query all individual MS^n stages belonging to *root_lib_id* (using ``idx_msn_root``)."""
        empty_meta = pl.DataFrame(
            schema={**LIB3_MSN_SCHEMA, "msn_start_idx": pl.Int64, "msn_end_idx": pl.Int64}
        )
        empty_peaks = pl.DataFrame(schema=_MSN_PEAKS_SCHEMA)
        if not self.has_msn():
            return empty_meta, empty_peaks
        rows = self._con.execute(
            f"SELECT {', '.join(LIB3_MSN_META_COLS)}, mz, inty, base "
            "FROM msn WHERE root_lib_id = ? ORDER BY ms_level, msn_id",
            (int(root_lib_id),),
        ).fetchall()
        if not rows:
            return empty_meta, empty_peaks
        meta_tuples = [r[:14] for r in rows]
        blob_tuples = [(r[0], r[14], r[15], r[16]) for r in rows]
        peaks_df, spans = _unpack_peak_frame(
            blob_tuples, "msn_id", _MSN_PEAKS_SCHEMA, "msn_start_idx", "msn_end_idx"
        )
        meta_df = pl.DataFrame(
            meta_tuples,
            schema=list(LIB3_MSN_META_COLS),
            schema_overrides=LIB3_MSN_SCHEMA,
            orient="row",
            strict=False,
        )
        return meta_df.join(spans, on="msn_id", how="left"), peaks_df

    def load(
        self,
        *,
        polarity: str | None = None,
        load_msn: bool = True,
    ) -> Lib3:
        """Load the library (optionally filtered by *polarity*) into a :class:`Lib3` object."""
        sign = _polarity_sign(polarity)
        cond = "z > 0" if sign == 1 else "z < 0" if sign == -1 else "1"
        cur = self._con.execute(f"SELECT * FROM lib WHERE {cond} ORDER BY lib_id")
        names = [d[0] for d in cur.description]
        df = _build_lib_df(names, cur.fetchall())
        ms2_rows = self._con.execute(
            f"SELECT lib_id, mz, inty, base FROM ms2 WHERE lib_id IN "
            f"(SELECT lib_id FROM lib WHERE {cond}) ORDER BY lib_id"
        ).fetchall()
        ms2, spans = _unpack_peak_frame(
            ms2_rows, "lib_id", _MS2_SCHEMA, "ms2_start_idx", "ms2_end_idx"
        )
        lib_df = df.join(spans, on="lib_id", how="left")

        lib_msn: pl.DataFrame | None = None
        lib_msn_peaks: pl.DataFrame | None = None
        if load_msn and self.has_msn():
            msn_rows = self._con.execute(
                f"SELECT {', '.join(LIB3_MSN_META_COLS)}, mz, inty, base "
                f"FROM msn WHERE {cond} ORDER BY msn_id"
            ).fetchall()
            if msn_rows:
                msn_meta_tuples = [r[:14] for r in msn_rows]
                msn_blob_tuples = [(r[0], r[14], r[15], r[16]) for r in msn_rows]
                lib_msn_peaks, msn_spans = _unpack_peak_frame(
                    msn_blob_tuples,
                    "msn_id",
                    _MSN_PEAKS_SCHEMA,
                    "msn_start_idx",
                    "msn_end_idx",
                )
                msn_meta_df = pl.DataFrame(
                    msn_meta_tuples,
                    schema=list(LIB3_MSN_META_COLS),
                    schema_overrides=LIB3_MSN_SCHEMA,
                    orient="row",
                    strict=False,
                )
                lib_msn = msn_meta_df.join(msn_spans, on="msn_id", how="left")
            else:
                lib_msn = pl.DataFrame(
                    schema={**LIB3_MSN_SCHEMA, "msn_start_idx": pl.Int64, "msn_end_idx": pl.Int64}
                )
                lib_msn_peaks = pl.DataFrame(schema=_MSN_PEAKS_SCHEMA)

        return Lib3(
            path=str(self.path),
            version=self._meta.get("version", LIB3_VERSION),
            msn_version=self._meta.get("msn_version"),
            lib_df=lib_df,
            lib_ms2=ms2,
            lib_msn=lib_msn,
            lib_msn_peaks=lib_msn_peaks,
        )


def load_lib3(
    path: str | Path,
    *,
    polarity: str | None = None,
    load_msn: bool = True,
) -> Lib3:
    """Load a SQLite3 `.lib3` spectral library into a :class:`Lib3` instance."""
    with Lib3Reader(path) as reader:
        return reader.load(polarity=polarity, load_msn=load_msn)


def query_lib3_by_mz(
    path: str | Path,
    mz_min: float,
    mz_max: float,
    *,
    polarity: str | None = None,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Query a `.lib3` file by ``(polarity, mz)`` range using SQL indexes."""
    with Lib3Reader(path) as reader:
        return reader.query_by_mz(mz_min, mz_max, polarity=polarity)
