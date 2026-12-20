# masster-format

Authoritative **SQLite3 (v4.0) specification, schemas, and exemplary Python readers** for [masster](https://github.com/zamboni-lab/masster) `.sample5` (single LC-MS/MS sample) and `.study5` (multi-sample study) files, covering files written by both **`masster`** and **`mzforge`**.

> **Scope:** SQLite3 format `v4.0` only (no HDF5 or plotting dependencies). Inspired by `masster-light`, refactored into a minimal, dependency-light reference reader (`sqlite3` + `polars` + `numpy`) plus a zero-Polars PyArrow/Pandas standalone example.

---

## Repository Contents

| Path | Description |
|---|---|
| [`spec/sqlite5_format.md`](spec/sqlite5_format.md) | Complete container specification: SQLite header & `nolock=1`, `meta`/`blob` tables, ZSTD Parquet payloads, lossless bit-pattern `@delta` & `@grid` codecs, ragged side-blobs, partitioning, and `masster`/`mzforge` compatibility |
| [`spec/sqlite5_ddl.sql`](spec/sqlite5_ddl.sql) | Exact SQLite3 DDL, writer PRAGMAs, and canonical read queries |
| [`spec/sample5_schema.md`](spec/sample5_schema.md) / [`.json`](spec/sample5_schema.json) | Complete `.sample5` schema (`scans`, `ms1`, `features` [MS1 & DIA L2], `ms2_features`, `lib`, `lib_ms2`, `id`, `ms2_all`, `Chromatogram` & `Spectrum`) |
| [`spec/study5_schema.md`](spec/study5_schema.md) / [`.json`](spec/study5_schema.json) | Complete `.study5` schema (`samples`, `features`, `consensus`, `consensus_mapping`, `consensus_ms2`, `lib`, `lib_ms2`, `id`, `diff`) |
| [`src/masster_format/`](src/masster_format/) | Installable Python reference reader package (`Sample5Reader`, `Study5Reader`, `load_sample5`, `load_study5`, `export_mgf`, `masster-format-info` CLI) |
| [`examples/`](examples/) | Runnable example scripts (pure stdlib `sqlite3` inspector, `Sample5`/`Study5` readers, standalone PyArrow/Pandas reader, exports, synthetic file builder) |
| [`tests/`](tests/) | Unit, edge-case, PyArrow parity, and optional `masster` interoperability tests |

---

## Installation

```bash
# Using uv
uv pip install -e .

# With PyArrow / Pandas and dev tools
uv pip install -e ".[dev]"
```

---

## Quick Start

### Inspect a file (CLI or Python)

```bash
masster-format-info path/to/run.sample5
masster-format-info path/to/experiment.study5 --json
```

```python
from masster_format import inspect_file

info = inspect_file("run.sample5")
print(info["format"], info["format_version"], list(info["frames"]))
```

### Read a `.sample5` file (full or partial)

```python
from masster_format import Sample5Reader, load_sample5

# Load everything except raw MS1 peaks
sample = load_sample5("run.sample5", ms1=False)
print(sample.info())

# Or use the context-managed reader for selective / RT-windowed reads
with Sample5Reader("run.sample5") as reader:
    ms1_window = reader.read_ms1(rt_range=(120.0, 180.0))  # seconds
    features = reader.read_features(chrom=False, columns=["feature_id", "mz", "rt", "ms2_specs"])
    ms2_catalogue = reader.read_ms2_all()  # optional full MS2 scan catalogue
```

### Read a `.study5` file (full or per-sample partial read)

```python
from masster_format import Study5Reader, load_study5

# Load only features from sample_id 1 and 3, skipping chromatograms
study = load_study5("experiment.study5", samples=[1, 3], chrom=False)
print(study.info())

# Join consensus feature 42 back to its member sample features & MS2 spectra
member_features = study.get_consensus_features(42)
consensus_spectra = study.get_consensus_ms2(42)

# Or stream individual tables
with Study5Reader("experiment.study5") as reader:
    consensus = reader.read_consensus()
    id_hits = reader.read_id()
```

### Minimal Reader Without Polars (PyArrow / Pandas)

If you want to embed a `.sample5`/`.study5` reader in a project that uses PyArrow or Pandas instead of Polars, see the self-contained [`examples/04_minimal_pyarrow_reader.py`](examples/04_minimal_pyarrow_reader.py) (~180 lines, zero `masster_format` or Polars imports).

---

## Container at a Glance

```sql
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,  -- JSON-encoded metadata + 'frame:<name>' descriptors
    value TEXT
);

CREATE TABLE blob (
    name  TEXT,              -- frame name or side-blob ('features.chrom', '#v', '#g')
    part  INTEGER,           -- 0-based partition index
    lo    REAL,              -- inclusive key lower bound (RT in s for ms1; sample_id for study features)
    hi    REAL,              -- inclusive key upper bound
    nrows INTEGER,           -- row count inside this Parquet blob
    data  BLOB,              -- zstd-compressed Apache Parquet bytes
    PRIMARY KEY (name, part)
);
```

## Running Tests

```bash
uv run pytest
uv run ruff check src examples tests
```
