# masster SQLite3 Storage Format Specification (v4.0)

`.sample5` (single LC-MS/MS injection) and `.study5` (multi-sample LC-MS/MS study) are the native persistence formats of **MASSter** ([`zamboni-lab/masster-dist`](https://github.com/zamboni-lab/masster-dist)), developed by the **Zamboni Lab at ETH Zurich** for untargeted and large-scale metabolomics. Starting with **format version `4.0`** (default since `masster` v0.16.0), both formats share a single SQLite 3 container specification while keeping the `.sample5` and `.study5` extensions inherited from earlier HDF5-based versions (v1–v3).

SQLite 3 acts as the indexed container (single portable file, atomic writes, lock-free partial reads, in-place frame replacement), while every logical dataframe is stored as one or more **zstd-compressed Apache Parquet** blobs partitioned along the primary query key. Storage is **lossless**: every IEEE-754 floating-point value is preserved bit-for-bit.

This specification covers files written by both **`masster`** (`masster.sqlite5`) and **`mzforge`** (`mzforge-sample5`). For an off-the-shelf Python reader that supports both v4.0 SQLite and legacy HDF5 files (plus Bokeh visualization), see [`masster-light`](https://pypi.org/project/masster-light/) on PyPI.

---

## 1. File Identification & SQLite Header Requirements

Legacy `.sample5` (v1/v2) and `.study5` (v1–v3) files use HDF5 while keeping the same extensions. Readers **must** distinguish SQLite v4.0 files from legacy HDF5 by inspecting the first 16 bytes:

| Format | Bytes `0..15` (hex / ASCII) |
|---|---|
| SQLite v4.0 | `53 51 4c 69 74 65 20 66 6f 72 6d 61 74 20 33 00` (`SQLite format 3\0`) |
| Legacy HDF5 | `89 48 44 46 0d 0a 1a 0a` (8-byte HDF5 signature) |

### Rollback-Journal Mode & Lock-Free Reads

- Writers create the file with `PRAGMA page_size = 65536` (64 KiB pages to minimize overflow pages for large Parquet blobs) and **rollback-journal format** (header bytes 18 and 19 equal to `0x01, 0x01`, **not** WAL `0x02, 0x02`).
  - `masster` sets `PRAGMA journal_mode = OFF; PRAGMA synchronous = OFF` on a temporary file `<path>.tmp`, commits, closes, and atomically replaces `<path>`.
  - `mzforge` (using `turso`) checkpoints the WAL (`PRAGMA wal_checkpoint(TRUNCATE)`), verifies 0 pending WAL bytes, resets header bytes 18..19 to `[1, 1]`, deletes the empty WAL, and atomically renames `<path>.tmp` to `<path>`.
- Readers **should** open files read-only via a percent-encoded `file:` URI with `mode=ro&nolock=1`:
  ```python
  uri = Path(path).resolve().as_uri() + "?mode=ro&nolock=1"
  con = sqlite3.connect(uri, uri=True)
  ```
  Using `nolock=1` ensures reliable reads on CIFS/SMB and NFS network mounts where POSIX/flock locks fail with `"database is locked"`. Using `Path.as_uri()` ensures paths containing spaces, `#`, or `?` work across Windows, macOS, and Linux.

---

## 2. SQLite Tables

See [`sqlite5_ddl.sql`](./sqlite5_ddl.sql) for the exact DDL.

### `meta` Table

```sql
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);
```

Every `value` is a UTF-8 **JSON-encoded** scalar, object, or array.

#### Required Container Keys

| Key | JSON Type | Value |
|---|---|---|
| `format` | string | `"masster-sample"` for `.sample5` or `"masster-study"` for `.study5` |
| `format_version` | string | `"4.0"` |

Readers **must** validate `format` against the expected file kind (and inspect `format_version`).

#### File-Level Metadata Keys

- For `.sample5`: `file_path`, `file_source`, `timestamp`, `file_type`, `label`, `parameters` (nested JSON object with `sample`, processing history entries such as `find_features`, `find_adducts`, `find_iso`, `find_ms2`, and optional `environment`). See [`sample5_schema.md`](./sample5_schema.md).
- For `.study5`: `folder`, `label`, `parameters` (study parameters, processing history, optional `environment`). See [`study5_schema.md`](./study5_schema.md).

#### Per-Frame Descriptor Keys (`frame:<name>`)

For every dataframe `<name>` stored in `blob`, `meta` contains a key `frame:<name>` with JSON value:

```json
{
  "columns": ["feature_id", "feature_uid", "mz", "rt", "chrom", "ms2_scans", "ms2_specs"],
  "objects": {
    "chrom": "chrom",
    "ms2_scans": "list",
    "ms2_specs": "specs"
  },
  "delta": {
    "mz": "float64"
  }
}
```

| Field | Meaning |
|---|---|
| `columns` | Ordered list of logical column names in the reconstructed dataframe. |
| `objects` | Map of `{column_name: kind}` for non-primitive columns. `kind` is one of `"chrom"`, `"spec"`, `"specs"`, `"array"`, `"list"`, or `"json"`. |
| `delta` | Map of `{column_name: numpy_dtype_str}` (e.g. `"float64"`, `"float32"`) for primitive columns in the main blob encoded with the lossless bit-pattern delta codec. |

### `blob` Table

```sql
CREATE TABLE blob (
    name  TEXT,
    part  INTEGER,
    lo    REAL,
    hi    REAL,
    nrows INTEGER,
    data  BLOB,
    PRIMARY KEY (name, part)
);
```

| Column | Meaning |
|---|---|
| `name` | Either a logical frame name (e.g. `"ms1"`, `"features"`) or a ragged side-blob name (`"<frame>.<col>"`, `"<frame>.<col>#v"`, `"<frame>.<col>#g"`). |
| `part` | 0-based partition index. Concatenating parts `0, 1, ..., n-1` in ascending `part` order reconstructs the full frame. |
| `lo`, `hi` | Optional inclusive min/max range of the partition key for indexed partial reads (`NULL` when unpartitioned or not range-indexed). |
| `nrows` | Number of rows stored inside `data`. For a frame blob, equals the row count of that partition. |
| `data` | Complete, standalone Apache Parquet file bytes compressed with **Zstandard (ZSTD)** (statistics disabled by default). |

---

## 3. Frame Partitioning & Partial Reads

| File | Frame | Partitioning (`lo` / `hi`) | Partial-Read Query |
|---|---|---|---|
| `.sample5` | `ms1` | ~262,144 peaks/part cut at scan boundaries; `lo` = min `rt` (s), `hi` = max `rt` (s) | `WHERE name = 'ms1' AND hi >= :rt_lo AND lo <= :rt_hi` (then filter rows `rt BETWEEN rt_lo AND rt_hi`) |
| `.sample5` | `features` | 1 part in `masster`; split at ~4,000,000 MS2 peaks/part in `mzforge` (`lo = hi = NULL`) | Skip object columns (`chrom`, `ms2_specs`) or project specific `columns` |
| `.sample5` | `scans`, `ms2_features`, `lib`, `lib_ms2`, `id`, `ms2_all` | 1 part (`part = 0`, `lo = hi = NULL`) | Read individual frame by name |
| `.study5` | `features` | 1 part per contiguous run of `sample_id`; `lo = hi = sample_id` | `WHERE name = 'features' AND lo IN (...)` |
| `.study5` | `samples`, `consensus`, `consensus_mapping`, `consensus_ms2`, `lib`, `lib_ms2`, `id`, `diff` | 1 part (`part = 0`, `lo = hi = NULL`) | Read individual frame by name |

> **Note on empty selections:** When a `WHERE` filter matches 0 parts, readers can reconstruct an empty dataframe with the exact stored schema by reading `part = 0` of `name` (if present) and clearing its rows.

---

## 4. Lossless Bit-Pattern Codecs

Two lossless encodings dramatically improve ZSTD compression on sorted floating-point arrays (`m/z`, `rt`) while preserving every bit of IEEE-754 precision.

### 4.1 Bit-Pattern Delta (`delta` / `@delta`)

Used for:
- Primitive columns listed in `frame:<name>.delta` (e.g. `ms1.mz`), stored directly under the original column name as `Int64`.
- Object main arrays in `#v` side-blobs named `<attr>@delta` (e.g. `mz@delta`), stored as `Int64`.

**Encoding** (for contiguous float array `a` of element size `B` bytes, where `B = 8` for `float64` or `B = 4` for `float32`):
1. Reinterpret the raw little-endian bytes of `a` as signed integer `<iB` and widen to `int64` (`bits`).
2. Compute first differences with `prepend = 0`:
   $$\Delta_0 = \text{bits}_0, \qquad \Delta_k = \text{bits}_k - \text{bits}_{k-1} \pmod{2^{64}}.$$

**Decoding** (given `int64` array `d` and target float dtype `T` of size `B` bytes):
1. Compute wrapping cumulative sum in unsigned 64-bit arithmetic (avoids signed-overflow traps while matching two's-complement `int64` wrapping identically):
   ```python
   dtype = np.dtype(target_dtype)
   bits = np.cumsum(np.asarray(d, dtype=np.uint64), dtype=np.uint64)
   values = bits.astype(f"<u{dtype.itemsize}").view(dtype)
   ```
2. The result `values` has exact dtype `T` and bit-identical IEEE-754 representation to the original array.

### 4.2 Grid + Index-Delta (`@grid` + `#g`)

Used when many objects in a part share values from a common axis:
- Chromatograms (`features.chrom#v`: `rt@grid` + `features.chrom#g`: `g`) — every feature's EIC shares the sample's MS1 retention-time vector.
- Shared-scan MS2 spectra (`features.ms2_specs#v`: `mz@grid` + `features.ms2_specs#g`: `g`) — written by `mzforge` when multiple MS1 features link to the same MS2 scan (e.g., DIA/ZTScan windows).

**Encoding**:
1. Extract the sorted unique values `grid` from the concatenated array `a`, along with 0-based inverse indices `idx` such that `grid[idx] == a`.
2. Store `grid` in side-blob `<frame>.<col>#g` with a single `Int64` column `g = delta_bits(grid)`.
3. Store `idx` in side-blob `<frame>.<col>#v` as `Int64` column `<attr>@grid = diff(idx, prepend=0)`.

**Decoding**:
```python
grid = undelta(grid_df["g"].to_numpy(), dtype)
indices = np.cumsum(vals_df[f"{attr}@grid"].to_numpy(), dtype=np.int64)
values = grid[indices]
```

> **Important:** Readers **must** inspect the columns of `<frame>.<col>#v` dynamically (`endswith("@delta")`, `endswith("@grid")`, or plain column name) rather than assuming `chrom` is always `@grid` or `specs` is always `@delta`. Both `masster` and `mzforge` can produce either encoding for any object column.

---

## 5. Object Column Storage

Columns listed in `frame:<name>.objects` are divided into **inline** kinds (stored inside the main frame blob) and **ragged side-blob** kinds (omitted from the main frame blob and stored in companion blobs sharing the same `part` numbers).

### 5.1 Inline Object Kinds

| Kind | Main-Blob Parquet Type | Reconstruction |
|---|---|---|
| `list` | Native Parquet `List<...>` (e.g. `List<Int64>` for `ms2_scans`, `ms2_feature_ids`) | Read directly as a list column (or convert to Python lists). |
| `json` | Parquet `String` (`Utf8`) | `json.loads(v)` for non-null cells; `None` for null cells. |

### 5.2 Ragged Side-Blob Kinds (`chrom`, `spec`, `specs`, `array`)

For each side-blob column `<col>` of frame `<frame>` and each `part`, up to three blobs exist with the same `part` integer:

1. **`<frame>.<col>` (Header blob)** — one row per non-null object (for `specs`, one row per `Spectrum` inside each row's list).
2. **`<frame>.<col>#v` (Values blob)** — flattened concatenation of per-point arrays across all header rows in the part.
3. **`<frame>.<col>#g` (Grid blob, optional)** — present whenever `#v` contains a `*@grid` column; single `Int64` column `g`.

#### Common Header Columns

| Column | Type | Meaning |
|---|---|---|
| `_row` | `Int64` | 0-based row index **within this `part`** (`0 <= _row < nrows` of the main blob part). |
| `_pos` | `Int64` | 0-based index within a list of objects (`0` for `chrom`/`spec`/`array`; `0, 1, 2, ...` for `specs`). Readers should order a row's spectra by `_pos`. |
| `_n` | `Int64` | Number of elements belonging to this object in the `#v` blob. Slicing `#v` at `np.cumsum(_n)[:-1]` partitions all value arrays per object. |

#### Kind `"array"` (e.g. `features.ms1_spec`, a `(k, 2)` NumPy array)

- Header `<frame>.<col>`: `_row`, `_pos`, `_n`, `_shape` (`List<Int64>`, e.g. `[3, 2]`).
- Values `<frame>.<col>#v`: single column `v` containing the flattened ravelled elements.
- Reconstruction: slice `v` by `_n` and call `.reshape(shape)` for each `_row`. Rows absent from `_row` decode as `None`.

#### Kinds `"chrom"`, `"spec"`, `"specs"`

- Header `<frame>.<col>`:
  - `_row`, `_pos`, `_n`
  - `_dtype` (`String`): NumPy dtype string of the main array (`"float64"` or `"float32"`), used to decode `@delta` / `@grid`.
  - **Scalar attributes**: any column whose name does **not** start with `_` (e.g. `label`, `rt_unit`, `mz`, `precursor_mz`, `energy`, `rt`, `ms_level`, `centroided`).
  - **JSON attributes**: columns named `_json_<attr>` (`String`), decoded via `json.loads` into attribute `<attr>` (for list/dict attributes on an object).
  - **Per-point presence masks**: columns named `_has_<attr>` (`Boolean`). Present when only a subset of objects in the part carry an optional per-point array `<attr>` (e.g. `_has_weight`, `_has_eic_corr`, `_has_q1_ratio`). When `_has_<attr>` is `False` for an object, that attribute decodes as `None` (ignoring placeholder values in `#v`). When `_has_<attr>` is absent, every object in the part receives its slice of `<attr>`.
- Values `<frame>.<col>#v`:
  - Main array (`rt@grid`, `rt@delta`, or `rt` for `chrom`; `mz@delta`, `mz@grid`, or `mz` for `spec`/`specs`).
  - `inty` (float64 or float32).
  - Any additional per-point arrays of length `_n` (e.g. `weight`, `eic_corr`, `q1_ratio`, `width`, `prominence`).
- **Omitted / non-persisted attributes**: `history`, `feature_area_diff`, and non-per-point ndarray attributes (such as `Chromatogram.peak_*` arrays).
- **Empty list semantics for `specs`**: An empty list `[]` in a `specs` column produces no header rows and therefore decodes as `None`.
- **Empty header blob**: When no row in a part has a non-null object (e.g. `features.ms1_spec` with 0 multi-isotope envelopes), writers still emit 0-row header and `#v` Parquet blobs; readers return `[None] * nrows`.

---

## 6. Atomic Writes & In-Place Updates

- **Full save**: Written in a single transaction to `<path>.tmp`, closed (and rollback-journal header verified), then atomically moved over `<path>` (`os.replace` / `std::fs::rename`).
- **In-place MS2 catalogue update (`ms2_all`)**: In `.sample5`, `ms2_all` can be added or replaced in one SQLite transaction (`DELETE FROM meta WHERE key = 'frame:ms2_all'`, `DELETE FROM blob WHERE name = 'ms2_all' OR name LIKE 'ms2_all.%'`, then `put_frame`) without rewriting `ms1` or `features`.

---

## 7. Writer Compatibility Matrix (`masster` vs `mzforge`)

| Aspect | `masster` (`masster.sqlite5`) | `mzforge` (`mzforge-sample5`) |
|---|---|---|
| Files written | `.sample5`, `.study5` | `.sample5` |
| SQLite engine | Python `sqlite3` (`journal_mode=OFF`) | Pure-Rust `turso` (WAL checkpointed & header reset to rollback `[1, 1]`) |
| `features` parts | 1 part (`part = 0`) | 1+ parts (~4M MS2 peaks/part) |
| `features.chrom` RT encoding | `rt@grid` + `#g` | `rt@grid` + `#g` |
| `features.ms2_specs` m/z encoding | `mz@delta` | `mz@delta` or `mz@grid` + `#g` (when MS2 scans are shared across features, e.g. DIA/ZTScan) |
| `features.ms2_specs` extra per-peak arrays | Optional (`q1_ratio`, `eic_corr`, `width`, `prominence`, etc.) | Optional (`weight`, `eic_corr`, `q1_ratio` with `_has_*` masks when partial) |
| DIA Level-2 tables | `features` (DIA cols) + `ms2_features` | `features` (DIA cols) + `ms2_features` |
| Retention time unit | **Seconds** (`rt`, `rt_start`, `rt_end`, `Chromatogram.rt`, `Spectrum.rt`) | **Seconds** |
