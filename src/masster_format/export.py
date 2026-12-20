"""Export helpers for decoded `.sample5` and `.study5` tables and spectra."""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path
from typing import Any

import polars as pl

from masster_format.models import Spectrum


def export_mgf(
    spectra: Iterable[Spectrum],
    path: str | Path,
    *,
    title_prefix: str = "spectrum",
) -> int:
    """Write an iterable of :class:`Spectrum` instances to Mascot Generic Format (MGF).

    Preserves ``precursor_mz`` (``PEPMASS``), ``rt`` (``RTINSECONDS``), and ``energy``
    (``COLLISION_ENERGY``) when present on each spectrum. Returns the number of written
    spectra.
    """
    out_path = Path(path)
    count = 0
    with out_path.open("w", encoding="utf-8", newline="\n") as fh:
        for idx, spec in enumerate(spectra):
            if spec is None or len(spec) == 0:
                continue
            fh.write("BEGIN IONS\n")
            title = spec.label or f"{title_prefix}_{idx}"
            fh.write(f"TITLE={title}\n")
            precursor_mz = getattr(spec, "precursor_mz", None)
            if precursor_mz is not None:
                fh.write(f"PEPMASS={float(precursor_mz):.6f}\n")
            rt = getattr(spec, "rt", None)
            if rt is not None:
                fh.write(f"RTINSECONDS={float(rt):.4f}\n")
            energy = getattr(spec, "energy", None)
            if energy is not None:
                fh.write(f"COLLISION_ENERGY={float(energy):g}\n")
            for mz_val, inty_val in zip(spec.mz.tolist(), spec.inty.tolist(), strict=True):
                fh.write(f"{mz_val:.6f} {inty_val:.4f}\n")
            fh.write("END IONS\n\n")
            count += 1
    return count


def _drop_columns_by_dtype(
    df: pl.DataFrame,
    *,
    drop_objects: bool = True,
    drop_nested: bool = False,
) -> pl.DataFrame:
    keep: list[str] = []
    for name, dtype in df.schema.items():
        if drop_objects and dtype == pl.Object:
            continue
        if drop_nested and isinstance(dtype, (pl.List, pl.Struct, pl.Array)):
            continue
        keep.append(name)
    return df.select(keep)


def export_csv(
    df: pl.DataFrame,
    path: str | Path,
    *,
    drop_nested: bool = True,
) -> None:
    """Export a dataframe to CSV, optionally dropping Object/List/Struct columns."""
    out = _drop_columns_by_dtype(df, drop_objects=True, drop_nested=drop_nested)
    out.write_csv(path)


def export_parquet(
    df: pl.DataFrame,
    path: str | Path,
    *,
    drop_objects: bool = True,
    compression: Any = "zstd",
) -> None:
    """Export a dataframe to Apache Parquet, optionally dropping Python Object columns."""
    out = _drop_columns_by_dtype(df, drop_objects=drop_objects, drop_nested=False)
    out.write_parquet(path, compression=compression)
