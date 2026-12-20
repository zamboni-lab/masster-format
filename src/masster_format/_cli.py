"""Command-line inspector for SQLite3 v4.0 `.sample5` and `.study5` files."""

from __future__ import annotations

import argparse
import json
from collections.abc import Sequence
from pathlib import Path

from masster_format.sqlite5 import inspect_file


def _fmt_bytes(num_bytes: int) -> str:
    size = float(num_bytes)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if size < 1024.0 or unit == "GiB":
            return f"{size:.1f} {unit}" if unit != "B" else f"{int(size)} B"
        size /= 1024.0
    return f"{num_bytes} B"


def _fmt_range(lo: float | None, hi: float | None) -> str:
    if lo is None and hi is None:
        return "-"
    return f"{lo:g}..{hi:g}"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="masster-format-info",
        description="Inspect metadata, frames, and blob statistics of a SQLite3 v4.0 .sample5/.study5 file.",
    )
    parser.add_argument("path", type=Path, help="Path to a .sample5 or .study5 file")
    parser.add_argument(
        "--json",
        action="store_true",
        dest="as_json",
        help="Emit machine-readable JSON instead of a human-readable summary",
    )
    args = parser.parse_args(argv)

    info = inspect_file(args.path)
    if args.as_json:
        print(json.dumps(info, indent=2, default=str))
        return 0

    print(f"File:    {info['path']} ({_fmt_bytes(info['size_bytes'])})")
    print(f"Format:  {info['format']} v{info['format_version']}")
    meta = info["meta"]
    for key in ("label", "file_type", "timestamp", "file_source", "folder"):
        if meta.get(key):
            print(f"{key.capitalize() + ':':8s} {meta[key]}")

    frames = info["frames"]
    print(f"\nFrames ({len(frames)}):")
    header = (
        f"  {'name':<20s} {'parts':>5s} {'rows':>10s} {'key range':>16s} "
        f"{'size':>10s}  objects / delta"
    )
    print(header)
    print("  " + "-" * (len(header) - 2))
    for name, f in frames.items():
        tags = [f"{col}:{kind}" for col, kind in f["objects"].items()]
        tags.extend(f"{col}@delta({dt})" for col, dt in f["delta"].items())
        tag_str = ", ".join(tags) if tags else "-"
        print(
            f"  {name:<20s} {f['n_parts']:>5d} {f['total_rows']:>10,d} "
            f"{_fmt_range(f['min_lo'], f['max_hi']):>16s} "
            f"{_fmt_bytes(f['total_bytes']):>10s}  {tag_str}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
