"""Exceptions raised when reading or validating SQLite3 v4.0 .sample5/.study5 files."""

from __future__ import annotations


class MassterFormatError(Exception):
    """Base error for masster SQLite3 v4.0 container and schema operations."""


class NotSqlite5Error(MassterFormatError):
    """Raised when a file is not a SQLite3 v4.0 .sample5/.study5 container (e.g. legacy HDF5)."""


class UnsupportedFormatError(MassterFormatError):
    """Raised when the container `format` or `format_version` is incompatible."""


class FrameNotFoundError(MassterFormatError, KeyError):
    """Raised when a requested logical frame is not stored in the file."""
