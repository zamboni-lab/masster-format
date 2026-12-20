"""Exemplary high-level and streaming/partial reader for SQLite3 v4.0 `.sample5` files."""

from __future__ import annotations

import sqlite3
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import polars as pl

from masster_format.errors import FrameNotFoundError
from masster_format.export import export_csv, export_mgf, export_parquet
from masster_format.models import Chromatogram, Spectrum
from masster_format.sqlite5 import (
    SAMPLE_FORMAT,
    FrameInfo,
    list_frames,
    open_db,
    read_frame,
    read_meta,
)


@dataclass
class Sample5:
    """In-memory view of a loaded SQLite3 v4.0 `.sample5` file."""

    file_path: str
    file_source: str
    timestamp: str | None
    file_type: str
    label: str
    parameters: dict[str, Any] = field(default_factory=dict)
    scans_df: pl.DataFrame = field(default_factory=pl.DataFrame)
    features_df: pl.DataFrame | None = None
    ms1_df: pl.DataFrame | None = None
    ms2_features_df: pl.DataFrame | None = None
    lib_df: pl.DataFrame | None = None
    lib_ms2: pl.DataFrame | None = None
    id_df: pl.DataFrame | None = None
    ms2_all: dict[int, Spectrum | None] | None = None

    @property
    def history(self) -> dict[str, Any]:
        """Alias for :attr:`parameters` (matches ``masster-light`` naming)."""
        return self.parameters

    @property
    def polarity(self) -> str | None:
        """Sample polarity from ``parameters['sample']['polarity']``, if recorded."""
        sample_params = self.parameters.get("sample")
        if isinstance(sample_params, dict):
            val = sample_params.get("polarity")
            return None if val is None else str(val)
        return None

    def info(self) -> dict[str, Any]:
        """Return a concise summary dictionary of loaded sample contents."""
        return {
            "file_path": self.file_path,
            "file_source": self.file_source,
            "timestamp": self.timestamp,
            "file_type": self.file_type,
            "polarity": self.polarity,
            "label": self.label,
            "n_scans": len(self.scans_df),
            "n_features": 0 if self.features_df is None else len(self.features_df),
            "n_ms1_peaks": 0 if self.ms1_df is None else len(self.ms1_df),
            "n_ms2_features": (0 if self.ms2_features_df is None else len(self.ms2_features_df)),
            "n_ids": 0 if self.id_df is None else len(self.id_df),
            "has_ms2_all": self.ms2_all is not None,
        }

    def get_scan(self, scan_id: int, *, id_column: str = "scan_id") -> dict[str, Any]:
        """Fetch a single scan row by ``scan_id``."""
        if self.scans_df.is_empty():
            raise FrameNotFoundError("No scans_df loaded.")
        row = self.scans_df.filter(pl.col(id_column) == scan_id)
        if row.is_empty():
            raise KeyError(f"No scan with {id_column}={scan_id}")
        return dict(row.row(0, named=True))

    def get_feature(
        self,
        feature_id: int | str,
        *,
        id_column: str = "feature_id",
    ) -> dict[str, Any]:
        """Fetch a single feature row by ``feature_id`` or ``feature_uid``."""
        if self.features_df is None or self.features_df.is_empty():
            raise FrameNotFoundError("No features_df loaded.")
        row = self.features_df.filter(pl.col(id_column) == feature_id)
        if row.is_empty():
            raise KeyError(f"No feature with {id_column}={feature_id!r}")
        return dict(row.row(0, named=True))

    def get_chrom(self, feature_id: int) -> Chromatogram | dict[str, Any] | None:
        """Return the decoded chromatogram for *feature_id*."""
        return self.get_feature(feature_id).get("chrom")

    def get_ms2(self, feature_id: int) -> list[Spectrum] | None:
        """Return the decoded MS2 spectrum list for *feature_id*."""
        return self.get_feature(feature_id).get("ms2_specs")

    def _get_table(self, table: str) -> pl.DataFrame:
        tables: dict[str, pl.DataFrame | None] = {
            "scans": self.scans_df,
            "features": self.features_df,
            "ms1": self.ms1_df,
            "ms2_features": self.ms2_features_df,
            "lib": self.lib_df,
            "lib_ms2": self.lib_ms2,
            "id": self.id_df,
        }
        if table not in tables:
            raise ValueError(f"Unknown table {table!r}; choose from {sorted(tables)}")
        df = tables[table]
        if df is None:
            raise FrameNotFoundError(f"Table {table!r} is not present or was not loaded.")
        return df

    def export_csv(self, path: str | Path, *, table: str = "features") -> None:
        """Export one loaded table to CSV (dropping Object/List/Struct columns)."""
        export_csv(self._get_table(table), path)

    def export_parquet(self, path: str | Path, *, table: str = "features") -> None:
        """Export one loaded table to Parquet (dropping Python Object columns)."""
        export_parquet(self._get_table(table), path)

    def export_mgf(self, path: str | Path) -> int:
        """Export all linked feature MS2 spectra to an MGF file."""
        if self.features_df is None or "ms2_specs" not in self.features_df.columns:
            raise FrameNotFoundError("No features_df['ms2_specs'] column loaded.")
        spectra: list[Spectrum] = []
        for item in self.features_df["ms2_specs"].to_list():
            if item is not None:
                spectra.extend(item)
        return export_mgf(spectra, path, title_prefix="feature_ms2")


class Sample5Reader:
    """Context-managed read-only reader for SQLite3 v4.0 `.sample5` files.

    Enables targeted partial reads (RT-windowed MS1, feature column projection,
    skipping chromatograms or MS2 spectra, reading ``ms2_all`` alone) without
    materializing the full sample into memory.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self._con: sqlite3.Connection = open_db(self.path, expected_format=SAMPLE_FORMAT)
        self._meta: dict[str, Any] = read_meta(self._con)

    def __enter__(self) -> Sample5Reader:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def close(self) -> None:
        """Close the underlying read-only SQLite connection."""
        self._con.close()

    @property
    def meta(self) -> dict[str, Any]:
        """File-level JSON metadata from the ``meta`` table."""
        return dict(self._meta)

    def frames(self) -> dict[str, FrameInfo]:
        """List all stored frames and their storage statistics."""
        return list_frames(self._con)

    def has_frame(self, name: str) -> bool:
        """Return True if logical frame *name* is stored in this file."""
        return (
            self._con.execute("SELECT 1 FROM meta WHERE key = ?", (f"frame:{name}",)).fetchone()
            is not None
        )

    def read_frame(
        self,
        name: str,
        *,
        where: str = "",
        args: tuple[Any, ...] = (),
        columns: list[str] | tuple[str, ...] | None = None,
        skip_objects: tuple[str, ...] | list[str] | set[str] = (),
        compact: tuple[str, ...] | list[str] | set[str] = (),
        required: bool = False,
    ) -> pl.DataFrame | None:
        """Read any logical frame with optional partition filtering and column projection."""
        return read_frame(
            self._con,
            name,
            where=where,
            args=args,
            columns=columns,
            skip_objects=skip_objects,
            compact=compact,
            required=required,
        )

    def read_scans(self, *, columns: list[str] | tuple[str, ...] | None = None) -> pl.DataFrame:
        """Read the ``scans`` frame."""
        df = self.read_frame("scans", columns=columns)
        return pl.DataFrame() if df is None else df

    def read_ms1(
        self,
        rt_range: tuple[float, float] | None = None,
        *,
        columns: list[str] | tuple[str, ...] | None = None,
    ) -> pl.DataFrame | None:
        """Read ``ms1`` peaks, optionally restricting to overlapping ``rt_range=(lo, hi)`` (seconds)."""
        if rt_range is not None:
            rt_lo, rt_hi = float(rt_range[0]), float(rt_range[1])
            where, args = "AND hi >= ? AND lo <= ?", (rt_lo, rt_hi)
            # Ensure 'rt' is available for row-level trimming even if caller projected it out.
            req_cols = (
                None if columns is None else list(columns) + (["rt"] if "rt" not in columns else [])
            )
            df = self.read_frame("ms1", where=where, args=args, columns=req_cols)
            if df is None:
                return None
            df = df.filter(pl.col("rt").is_between(rt_lo, rt_hi))
            return df.select(list(columns)) if columns is not None else df
        return self.read_frame("ms1", columns=columns)

    def read_features(
        self,
        *,
        chrom: bool = True,
        ms2: bool = True,
        columns: list[str] | tuple[str, ...] | None = None,
        compact_chrom: bool = False,
    ) -> pl.DataFrame | None:
        """Read ``features``, optionally skipping ``chrom``/``ms2_specs`` or using compact ``chrom``."""
        skip = [c for c, keep in (("chrom", chrom), ("ms2_specs", ms2)) if not keep]
        compact = ("chrom",) if compact_chrom else ()
        return self.read_frame(
            "features",
            columns=columns,
            skip_objects=skip,
            compact=compact,
        )

    def read_ms2_features(self) -> pl.DataFrame | None:
        """Read the optional DIA Level-2 ``ms2_features`` fragment table."""
        return self.read_frame("ms2_features")

    def read_lib(self) -> pl.DataFrame | None:
        """Read the optional matched library table ``lib``."""
        return self.read_frame("lib")

    def read_lib_ms2(self) -> pl.DataFrame | None:
        """Read the optional library MS2 peak table ``lib_ms2``."""
        return self.read_frame("lib_ms2")

    def read_id(self) -> pl.DataFrame | None:
        """Read the optional identification hit table ``id``."""
        return self.read_frame("id")

    def has_ms2_all(self) -> bool:
        """Return True if the full MS2 catalogue frame ``ms2_all`` is stored."""
        return self.has_frame("ms2_all")

    def read_ms2_all(self) -> dict[int, Spectrum | None] | None:
        """Read the optional MS2 catalogue as ``{scan_id: Spectrum | None}``."""
        df = self.read_frame("ms2_all")
        if df is None:
            return None
        return dict(zip(df["scan_id"].to_list(), df["spec"].to_list(), strict=True))

    def load(
        self,
        *,
        ms1: bool = True,
        ms2: bool = True,
        chrom: bool = True,
        features: bool = True,
        rt_range: tuple[float, float] | None = None,
        include_ms2_all: bool = False,
        compact_chrom: bool = False,
    ) -> Sample5:
        """Materialize a :class:`Sample5` with fine-grained control over loaded components."""
        meta = self._meta
        label = meta.get("label") or self.path.stem
        return Sample5(
            file_path=str(self.path),
            file_source=str(meta.get("file_source") or meta.get("file_path") or self.path),
            timestamp=meta.get("timestamp") or None,
            file_type=str(meta.get("file_type") or ""),
            label=str(label),
            parameters=meta.get("parameters") or {},
            scans_df=self.read_scans(),
            features_df=(
                self.read_features(chrom=chrom, ms2=ms2, compact_chrom=compact_chrom)
                if features
                else None
            ),
            ms1_df=self.read_ms1(rt_range=rt_range) if ms1 else None,
            ms2_features_df=self.read_ms2_features() if features else None,
            lib_df=self.read_lib(),
            lib_ms2=self.read_lib_ms2(),
            id_df=self.read_id(),
            ms2_all=self.read_ms2_all() if include_ms2_all else None,
        )


def load_sample5(
    path: str | Path,
    *,
    ms1: bool = True,
    ms2: bool = True,
    chrom: bool = True,
    features: bool = True,
    rt_range: tuple[float, float] | None = None,
    include_ms2_all: bool = False,
    compact_chrom: bool = False,
) -> Sample5:
    """Load a SQLite3 v4.0 `.sample5` file into a :class:`Sample5` instance."""
    with Sample5Reader(path) as reader:
        return reader.load(
            ms1=ms1,
            ms2=ms2,
            chrom=chrom,
            features=features,
            rt_range=rt_range,
            include_ms2_all=include_ms2_all,
            compact_chrom=compact_chrom,
        )


def read_ms1(
    path: str | Path,
    rt_range: tuple[float, float] | None = None,
) -> pl.DataFrame | None:
    """Convenience function to read only ``ms1`` (optionally RT-windowed) from a `.sample5` file."""
    with Sample5Reader(path) as reader:
        return reader.read_ms1(rt_range=rt_range)


def read_ms2_all(path: str | Path) -> dict[int, Spectrum | None] | None:
    """Convenience function to read only the ``ms2_all`` catalogue from a `.sample5` file."""
    with Sample5Reader(path) as reader:
        return reader.read_ms2_all()
