"""Exemplary high-level and partial reader for SQLite3 v4.0 `.study5` files."""

from __future__ import annotations

import sqlite3
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import polars as pl

from masster_format.errors import FrameNotFoundError
from masster_format.export import export_csv, export_mgf, export_parquet
from masster_format.models import Spectrum
from masster_format.sqlite5 import (
    STUDY_FORMAT,
    FrameInfo,
    list_frames,
    open_db,
    read_frame,
    read_meta,
)


@dataclass
class Study5:
    """In-memory view of a loaded SQLite3 v4.0 `.study5` file."""

    filename: str
    folder: str | None
    label: str
    parameters: dict[str, Any] = field(default_factory=dict)
    samples_df: pl.DataFrame | None = None
    features_df: pl.DataFrame | None = None
    consensus_df: pl.DataFrame | None = None
    consensus_mapping_df: pl.DataFrame | None = None
    consensus_ms2: pl.DataFrame | None = None
    lib_df: pl.DataFrame | None = None
    lib_ms2: pl.DataFrame | None = None
    id_df: pl.DataFrame | None = None
    diff_df: pl.DataFrame | None = None

    @property
    def history(self) -> dict[str, Any]:
        """Alias for :attr:`parameters` (matches ``masster-light`` naming)."""
        return self.parameters

    def info(self) -> dict[str, Any]:
        """Return a concise summary dictionary of loaded study contents."""
        return {
            "filename": self.filename,
            "folder": self.folder,
            "label": self.label,
            "n_samples": 0 if self.samples_df is None else len(self.samples_df),
            "n_features": 0 if self.features_df is None else len(self.features_df),
            "n_consensus": 0 if self.consensus_df is None else len(self.consensus_df),
            "n_consensus_ms2": (0 if self.consensus_ms2 is None else len(self.consensus_ms2)),
            "n_ids": 0 if self.id_df is None else len(self.id_df),
            "n_diffs": 0 if self.diff_df is None else len(self.diff_df),
        }

    def get_sample(
        self,
        sample_id: int | str,
        *,
        id_column: str = "sample_id",
    ) -> dict[str, Any]:
        """Fetch a single sample metadata row."""
        if self.samples_df is None or self.samples_df.is_empty():
            raise FrameNotFoundError("No samples_df loaded.")
        row = self.samples_df.filter(pl.col(id_column) == sample_id)
        if row.is_empty():
            raise KeyError(f"No sample with {id_column}={sample_id!r}")
        return dict(row.row(0, named=True))

    def get_consensus(
        self,
        consensus_id: int | str,
        *,
        id_column: str = "consensus_id",
    ) -> dict[str, Any]:
        """Fetch a single consensus feature row."""
        if self.consensus_df is None or self.consensus_df.is_empty():
            raise FrameNotFoundError("No consensus_df loaded.")
        row = self.consensus_df.filter(pl.col(id_column) == consensus_id)
        if row.is_empty():
            raise KeyError(f"No consensus feature with {id_column}={consensus_id!r}")
        return dict(row.row(0, named=True))

    def get_consensus_features(self, consensus_id: int) -> pl.DataFrame:
        """Join ``consensus_mapping_df`` with ``features_df`` for one *consensus_id*."""
        if self.consensus_mapping_df is None or self.features_df is None:
            raise FrameNotFoundError("Both consensus_mapping_df and features_df must be loaded.")
        mapping = self.consensus_mapping_df.filter(pl.col("consensus_id") == consensus_id).select(
            "sample_id", "feature_id"
        )
        return self.features_df.join(mapping, on=["sample_id", "feature_id"], how="inner")

    def get_consensus_ms2(self, consensus_id: int) -> list[Spectrum]:
        """Return all representative MS2 spectra linked to *consensus_id*."""
        if self.consensus_ms2 is None or self.consensus_ms2.is_empty():
            return []
        rows = self.consensus_ms2.filter(pl.col("consensus_id") == consensus_id)
        if rows.is_empty() or "spec" not in rows.columns:
            return []
        return [s for s in rows["spec"].to_list() if s is not None]

    def _get_table(self, table: str) -> pl.DataFrame:
        tables: dict[str, pl.DataFrame | None] = {
            "samples": self.samples_df,
            "features": self.features_df,
            "consensus": self.consensus_df,
            "consensus_mapping": self.consensus_mapping_df,
            "consensus_ms2": self.consensus_ms2,
            "lib": self.lib_df,
            "lib_ms2": self.lib_ms2,
            "id": self.id_df,
            "diff": self.diff_df,
        }
        if table not in tables:
            raise ValueError(f"Unknown table {table!r}; choose from {sorted(tables)}")
        df = tables[table]
        if df is None:
            raise FrameNotFoundError(f"Table {table!r} is not present or was not loaded.")
        return df

    def export_csv(self, path: str | Path, *, table: str = "consensus") -> None:
        """Export one loaded table to CSV (dropping Object/List/Struct columns)."""
        export_csv(self._get_table(table), path)

    def export_parquet(self, path: str | Path, *, table: str = "consensus") -> None:
        """Export one loaded table to Parquet (dropping Python Object columns)."""
        export_parquet(self._get_table(table), path)

    def export_mgf(self, path: str | Path, *, table: str = "consensus_ms2") -> int:
        """Export MS2 spectra from ``consensus_ms2`` (``spec``) or ``features`` (``ms2_specs``)."""
        df = self._get_table(table)
        spectra: list[Spectrum] = []
        if "spec" in df.columns:
            spectra.extend(s for s in df["spec"].to_list() if s is not None)
        elif "ms2_specs" in df.columns:
            for item in df["ms2_specs"].to_list():
                if item is not None:
                    spectra.extend(item)
        else:
            raise FrameNotFoundError(f"Table {table!r} contains neither 'spec' nor 'ms2_specs'.")
        return export_mgf(spectra, path, title_prefix=f"{table}_ms2")


class Study5Reader:
    """Context-managed read-only reader for SQLite3 v4.0 `.study5` files.

    Supports indexed partial loading of ``features`` for a subset of ``sample_id``
    values (via ``WHERE name = 'features' AND lo IN (...)``) as well as skipping
    chromatograms or MS2 spectra.
    """

    def __init__(self, path: str | Path) -> None:
        self.path = Path(path)
        self._con: sqlite3.Connection = open_db(self.path, expected_format=STUDY_FORMAT)
        self._meta: dict[str, Any] = read_meta(self._con)

    def __enter__(self) -> Study5Reader:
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

    def read_samples(self) -> pl.DataFrame | None:
        """Read the ``samples`` metadata frame."""
        return self.read_frame("samples")

    def read_features(
        self,
        *,
        samples: Sequence[int] | None = None,
        chrom: bool = True,
        ms2: bool = True,
        columns: list[str] | tuple[str, ...] | None = None,
        compact_chrom: bool = False,
    ) -> pl.DataFrame | None:
        """Read ``features``, optionally restricted to specific ``sample_id`` values."""
        where = ""
        args: tuple[Any, ...] = ()
        if samples is not None:
            sample_ids = tuple(int(s) for s in samples)
            if not sample_ids:
                where = "AND 1 = 0"
            else:
                placeholders = ",".join("?" * len(sample_ids))
                where = f"AND lo IN ({placeholders})"
                args = sample_ids
        skip = [c for c, keep in (("chrom", chrom), ("ms2_specs", ms2)) if not keep]
        compact = ("chrom",) if compact_chrom else ()
        return self.read_frame(
            "features",
            where=where,
            args=args,
            columns=columns,
            skip_objects=skip,
            compact=compact,
        )

    def read_consensus(self) -> pl.DataFrame | None:
        """Read the ``consensus`` feature frame."""
        return self.read_frame("consensus")

    def read_consensus_mapping(self) -> pl.DataFrame | None:
        """Read the ``consensus_mapping`` join frame."""
        return self.read_frame("consensus_mapping")

    def read_consensus_ms2(self) -> pl.DataFrame | None:
        """Read the ``consensus_ms2`` representative spectrum frame."""
        return self.read_frame("consensus_ms2")

    def read_lib(self) -> pl.DataFrame | None:
        """Read the ``lib`` library frame."""
        return self.read_frame("lib")

    def read_lib_ms2(self) -> pl.DataFrame | None:
        """Read the ``lib_ms2`` library MS2 peaks frame."""
        return self.read_frame("lib_ms2")

    def read_id(self) -> pl.DataFrame | None:
        """Read the ``id`` identification hit frame."""
        return self.read_frame("id")

    def read_diff(self) -> pl.DataFrame | None:
        """Read the ``diff`` differential comparison definition frame."""
        return self.read_frame("diff")

    def load(
        self,
        *,
        chrom: bool = True,
        ms2: bool = True,
        samples: Sequence[int] | None = None,
        compact_chrom: bool = False,
    ) -> Study5:
        """Materialize a :class:`Study5` with optional sample/object filtering."""
        meta = self._meta
        label = meta.get("label") or self.path.stem
        return Study5(
            filename=str(self.path),
            folder=meta.get("folder") or None,
            label=str(label),
            parameters=meta.get("parameters") or {},
            samples_df=self.read_samples(),
            features_df=self.read_features(
                samples=samples,
                chrom=chrom,
                ms2=ms2,
                compact_chrom=compact_chrom,
            ),
            consensus_df=self.read_consensus(),
            consensus_mapping_df=self.read_consensus_mapping(),
            consensus_ms2=self.read_consensus_ms2(),
            lib_df=self.read_lib(),
            lib_ms2=self.read_lib_ms2(),
            id_df=self.read_id(),
            diff_df=self.read_diff(),
        )


def load_study5(
    path: str | Path,
    *,
    chrom: bool = True,
    ms2: bool = True,
    samples: Sequence[int] | None = None,
    compact_chrom: bool = False,
) -> Study5:
    """Load a SQLite3 v4.0 `.study5` file into a :class:`Study5` instance."""
    with Study5Reader(path) as reader:
        return reader.load(
            chrom=chrom,
            ms2=ms2,
            samples=samples,
            compact_chrom=compact_chrom,
        )
