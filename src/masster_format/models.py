"""Lightweight domain models for decoded Chromatogram and Spectrum objects."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import polars as pl

CHROM_STR_FIELDS: tuple[str, ...] = ("label", "rt_unit", "file", "baseline_policy")
CHROM_FLOAT_FIELDS: tuple[str, ...] = (
    "bl",
    "feature_start",
    "feature_end",
    "feature_apex",
    "feature_area",
    "feature_sanity",
    "feature_gaussianity",
    "feature_coherence",
    "chrom_bl_local",
    "chrom_bl_contour",
    "chrom_bl_flank",
    "chrom_bl_ms1_background",
    "chrom_fwhm",
    "eic_background_baseline",
    "lib_rt",
    "mz",
    "mz_tol",
    "baseline_flank_quantile",
    "baseline_contour_floor_factor",
)
CHROM_DTYPE: pl.DataType = pl.Struct(
    {
        "rt": pl.List(pl.Float64),
        "inty": pl.List(pl.Float64),
        **dict.fromkeys(CHROM_STR_FIELDS, pl.String),
        **dict.fromkeys(CHROM_FLOAT_FIELDS, pl.Float64),
    }
)


def _as_float_array(values: Any) -> np.ndarray:
    arr = np.asarray(values)
    if arr.dtype.kind not in ("f",):
        return arr.astype(np.float64)
    return arr


@dataclass
class Chromatogram:
    """Extracted ion chromatogram (EIC) decoded from a `.sample5` or `.study5` file.

    Additional scalar or JSON attributes written by `masster` or `mzforge` (such as
    `mz`, `mz_tol`, `feature_start`, `feature_end`, `feature_apex`, `chrom_bl_local`,
    `file`) are attached directly as instance attributes.
    """

    rt: np.ndarray
    inty: np.ndarray
    label: str | None = None
    rt_unit: str = "sec"

    def __post_init__(self) -> None:
        self.rt = _as_float_array(self.rt)
        self.inty = _as_float_array(self.inty)

    def __len__(self) -> int:
        return int(self.rt.size)

    def to_dict(self) -> dict[str, Any]:
        """Serialize arrays and scalar attributes to JSON-friendly primitives."""
        out: dict[str, Any] = {}
        for key, value in self.__dict__.items():
            if isinstance(value, np.ndarray):
                out[key] = value.tolist()
            elif isinstance(value, np.generic):
                out[key] = value.item()
            else:
                out[key] = value
        return out


@dataclass
class Spectrum:
    """Mass spectrum decoded from a `.sample5` or `.study5` file.

    Additional scalar attributes (`precursor_mz`, `rt`, `energy`, `centroided`, `bl`,
    `size`, ...) and optional per-peak arrays (`weight`, `eic_corr`, `q1_ratio`,
    `width`, `prominence`) are preserved directly on the instance.
    """

    mz: np.ndarray
    inty: np.ndarray
    ms_level: int | None = None
    label: str | None = None

    def __post_init__(self) -> None:
        self.mz = _as_float_array(self.mz)
        self.inty = _as_float_array(self.inty)

    def __len__(self) -> int:
        return int(self.mz.size)

    def to_dict(self) -> dict[str, Any]:
        """Serialize arrays and scalar attributes to JSON-friendly primitives."""
        out: dict[str, Any] = {}
        for key, value in self.__dict__.items():
            if isinstance(value, np.ndarray):
                out[key] = value.tolist()
            elif isinstance(value, np.generic):
                out[key] = value.item()
            else:
                out[key] = value
        return out
