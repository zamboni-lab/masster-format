"""SQLite3 v4.0 reference readers and models for masster `.sample5` and `.study5` files."""

from masster_format.errors import (
    FrameNotFoundError,
    MassterFormatError,
    NotSqlite5Error,
    UnsupportedFormatError,
)
from masster_format.export import export_csv, export_mgf, export_parquet
from masster_format.models import CHROM_DTYPE, Chromatogram, Spectrum
from masster_format.sample5 import (
    Sample5,
    Sample5Reader,
    load_sample5,
    read_ms1,
    read_ms2_all,
)
from masster_format.sqlite5 import (
    FORMAT_VERSION,
    SAMPLE_FORMAT,
    STUDY_FORMAT,
    FrameInfo,
    inspect_file,
    is_legacy_hdf5,
    is_sqlite5,
    list_frames,
    open_db,
    read_frame,
    read_meta,
    undelta,
)
from masster_format.study5 import Study5, Study5Reader, load_study5

__all__ = [
    "CHROM_DTYPE",
    "FORMAT_VERSION",
    "SAMPLE_FORMAT",
    "STUDY_FORMAT",
    "Chromatogram",
    "FrameInfo",
    "FrameNotFoundError",
    "MassterFormatError",
    "NotSqlite5Error",
    "Sample5",
    "Sample5Reader",
    "Spectrum",
    "Study5",
    "Study5Reader",
    "UnsupportedFormatError",
    "export_csv",
    "export_mgf",
    "export_parquet",
    "inspect_file",
    "is_legacy_hdf5",
    "is_sqlite5",
    "list_frames",
    "load_sample5",
    "load_study5",
    "open_db",
    "read_frame",
    "read_meta",
    "read_ms1",
    "read_ms2_all",
    "undelta",
]
