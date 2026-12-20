# masster-format

Authoritative **SQLite3 specifications, schemas, and exemplary Python readers** for [masster](https://github.com/zamboni-lab/masster) `.sample5` (single LC-MS/MS sample, v4.0), `.study5` (multi-sample study, v4.0), and `.lib3` (MS/MS & MS^n spectral library, v1) files, covering files written by both **`masster`** and **`mzforge`**.

---

## Background & Origins

**`.sample5`**, **`.study5`**, and **`.lib3`** are the native binary storage formats of **MASSter** ([`zamboni-lab/masster-dist`](https://github.com/zamboni-lab/masster-dist)), an untargeted and large-scale LC-MS/MS metabolomics processing toolbox developed by the **Zamboni Lab at ETH Zurich** (started in 2025). MASSter handles DDA, DIA/SWATH, and DIA/ZTScan workflows across instrument vendors—from single injections up to multi-thousand-sample studies—with a focus on FAIR, scriptable, reproducible processing.

The three formats mirror MASSter's data model:

- **`.sample5`** stores a **single processed LC-MS/MS injection** (scan metadata, centroided MS1 peaks, detected MS1 or DIA Level-2 features, extracted ion chromatograms, linked/deconvolved MS2 spectra, optional identifications and full MS2 scan catalogue, plus complete processing parameters and provenance). Caching raw vendor runs into `.sample5` lets downstream workflows and interactive notebooks work cross-platform without ever re-reading proprietary vendor files. `.sample5` v4.0 files are produced by both **MASSter** (`masster.sqlite5`) and **`mzforge`** (`mzforge-sample5`).
- **`.study5`** stores an **aggregated multi-sample study** (experimental sample metadata, RT-aligned per-sample features partitioned by `sample_id`, merged consensus features, sample-to-consensus mappings, representative/fused consensus MS2 spectra, spectral library matches, and differential comparison definitions) in one portable archive.
- **`.lib3`** stores a **compact MS/MS (and optional multi-stage $MS^n$) spectral library** in SQLite 3: compound/adduct metadata in an indexed relational `lib` table (for fast `(polarity, mz)` and `inchikey` lookups) paired with delta-coded `zlib(int32)` $m/z$ and `int16` relative-intensity peak blobs in `ms2` (and optional `msn`), replacing legacy HDF5 `.lib5` at roughly half the disk footprint.

### Why the `5` Suffix — and Why SQLite3 (v4.0)?

Early versions (`.sample5` v1–v2 and `.study5` v1–v3) used **HDF5** as their container—giving the formats their `.sample5` / `.study5` extensions. Starting with **format v4.0** (default since `masster` v0.16.0), both formats moved to **SQLite 3** carrying **Zstandard-compressed Apache Parquet** blobs while retaining the same extensions (readers distinguish v4.0 SQLite from legacy HDF5 via the 16-byte file header).

Moving to SQLite 3 + Parquet provides:
- **Single portable file** with atomic crash-safe writes and lock-free read-only access on network shares (`?mode=ro&nolock=1`).
- **Indexed partial reads** without deserializing the whole file (e.g. a narrow RT window of MS1 peaks in `.sample5`, or a subset of `sample_id`s from a large `.study5`).
- **Bit-exact lossless storage** using IEEE-754 bit-pattern delta (`@delta`) and shared-axis grid (`@grid`) codecs.
- **In-place updates** (e.g. appending or replacing the `ms2_all` scan catalogue in a single SQLite transaction).

---

## Ecosystem & PyPI Package (`masster-light`)

Choose the right tool depending on your use case:

| Package / Repo | Where to Get It | Best For |
|---|---|---|
| **[`masster-light`](https://pypi.org/project/masster-light/)** *(PyPI)* | `pip install masster-light` / `uv add masster-light` | **End users & analysts** who want a ready-to-use Python 3.11+ package to open, filter, visualize (Bokeh), and export results from both **SQLite v4.0** and **legacy HDF5** `.sample5`/`.study5` files—no raw-file/processing stack required. |
| **[`masster`](https://github.com/zamboni-lab/masster-dist)** *(Full distribution)* | `pip install --extra-index-url https://zamboni-lab.github.io/masster-dist/simple masster` | Full end-to-end LC-MS/MS processing from raw/mzML/mz5 data to `.sample5` and `.study5` studies. |
| **`masster-format`** *(this repo)* | Clone / `pip install -e .` | **Format documentation & tool builders**: formal v4.0 (SQLite) spec, SQL DDL, JSON schemas, and minimal reference readers (Polars + NumPy, pure stdlib `sqlite3`, and zero-Polars PyArrow/Pandas) with no HDF5 or plotting dependencies. |

---

## Repository Contents

| Path | Description |
|---|---|
| [`spec/sqlite5_format.md`](spec/sqlite5_format.md) | Complete container specification: SQLite header & `nolock=1`, `meta`/`blob` tables, ZSTD Parquet payloads, lossless bit-pattern `@delta` & `@grid` codecs, ragged side-blobs, partitioning, and `masster`/`mzforge` compatibility |
| [`spec/sqlite5_ddl.sql`](spec/sqlite5_ddl.sql) | Exact SQLite3 DDL, writer PRAGMAs, and canonical read queries |
| [`spec/sample5_schema.md`](spec/sample5_schema.md) / [`.json`](spec/sample5_schema.json) | Complete `.sample5` schema (`scans`, `ms1`, `features` [MS1 & DIA L2], `ms2_features`, `lib`, `lib_ms2`, `id`, `ms2_all`, `Chromatogram` & `Spectrum`) |
| [`spec/study5_schema.md`](spec/study5_schema.md) / [`.json`](spec/study5_schema.json) | Complete `.study5` schema (`samples`, `features`, `consensus`, `consensus_mapping`, `consensus_ms2`, `lib`, `lib_ms2`, `id`, `diff`) |
| [`spec/lib3_format.md`](spec/lib3_format.md) / [`lib3_ddl.sql`](spec/lib3_ddl.sql) / [`lib3_schema.json`](spec/lib3_schema.json) | Complete `.lib3` v1 spectral library specification, SQLite3 DDL & indexes, JSON schema, compact peak blob codec (`zlib(delta int32)` + `int16`), and optional multi-stage $MS^n$ (`msn`) extension |
| [`src/masster_format/`](src/masster_format/) | Installable Python reference reader package (`Sample5Reader`, `Study5Reader`, `Lib3Reader`, `load_sample5`, `load_study5`, `load_lib3`, `query_lib3_by_mz`, `export_mgf`, `masster-format-info` CLI) |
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
masster-format-info path/to/library.lib3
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

### Read or query a `.lib3` spectral library

```python
from masster_format import Lib3Reader, load_lib3, query_lib3_by_mz

# Indexed SQL precursor m/z lookup (positive mode) without loading the full library
hits_df, hits_ms2 = query_lib3_by_mz("library.lib3", 200.0, 210.0, polarity="positive")

# Or load one polarity (plus optional MS^n trees) into memory
lib = load_lib3("library.lib3", polarity="positive")
print(lib.info())
spec = lib.get_ms2(1)

# Or use the context-managed reader for InChIKey / MS^n tree queries
with Lib3Reader("library.lib3") as reader:
    ik_df, ik_ms2 = reader.query_by_inchikey("QIVBCDIJIAJPQS-VIFPVBQESA-N")
    msn_df, msn_peaks = reader.read_msn_tree(1)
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
