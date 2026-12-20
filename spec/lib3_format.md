# `.lib3` Spectral Library Format Specification (v1 / SQLite3)

**`.lib3`** is the compact SQLite 3 spectral library format of **MASSter** ([`zamboni-lab/masster-dist`](https://github.com/zamboni-lab/masster-dist)), developed by the **Zamboni Lab at ETH Zurich**. A single `.lib3` file stores one MS/MS compound and spectral library: the compound/adduct metadata table (`lib`), compact per-entry MS2 fragment peak blobs (`ms2`), SQL indexes for fast polarity/precursor-$m/z$/InChIKey lookup, and an optional multi-stage fragmentation tree table (`msn`) for $MS^2, MS^3, MS^4, \dots$ spectra.

Compared to the legacy HDF5 `.lib5` library format, `.lib3` is roughly half the size on disk (e.g., ~534 MB vs. ~1,016 MB on a 960k-entry, 79M-fragment library) while loading at comparable speed and enabling direct SQL queries without loading the full library into memory.

All retention times (`rt`) are in **seconds**. All masses and mass-to-charge ratios (`neutral_mass`, `m`, `mz`, `precursor_mz`, `stage_mz`, and fragment peak `mz`) are in **Da (Th)**. Collision energies (`energy`, `msn_energies`) are in **eV** (or numeric instrument energy values from the source library).

---

## 1. File Identification & SQLite Header Requirements

Legacy `.lib5` libraries use HDF5, whereas `.lib3` libraries are standard SQLite 3 databases. Readers can distinguish `.lib3` from legacy HDF5 `.lib5` by inspecting the first 16 bytes:

| Format | Extension | Bytes `0..15` (hex / ASCII) |
|---|---|---|
| SQLite3 `.lib3` | `.lib3` | `53 51 4c 69 74 65 20 66 6f 72 6d 61 74 20 33 00` (`SQLite format 3\0`) |
| Legacy HDF5 `.lib5` | `.lib5` | `89 48 44 46 0d 0a 1a 0a` (8-byte HDF5 signature) |

### Atomic Writes, Journal Mode & Lock-Free Reads

- Writers create a temporary database (`<path>.<pid>.<hex8>.tmp`) with:
  ```sql
  PRAGMA journal_mode = OFF;
  PRAGMA synchronous = OFF;
  ```
  then commit, close, `fsync` the file descriptor, and atomically replace `<path>` (`os.replace`). Because `journal_mode = OFF` uses rollback-journal format (SQLite header bytes 18..19 equal to `0x01, 0x01`, **not** WAL `0x02, 0x02`), the resulting file is self-contained with no `-wal`/`-shm` sidecar files.
- Unlike `.sample5`/`.study5` (which set `PRAGMA page_size = 65536` for multi-megabyte Parquet blobs), `.lib3` writers use SQLite's default page size (typically 4,096 bytes), which suits small per-entry peak blobs and B-tree index lookups.
- Readers **should** open `.lib3` files read-only via a percent-encoded `file:` URI with `mode=ro&nolock=1`:
  ```python
  uri = Path(path).resolve().as_uri() + "?mode=ro&nolock=1"
  con = sqlite3.connect(uri, uri=True)
  ```
  Using `nolock=1` ensures reliable read-only access on CIFS/SMB and NFS network mounts where file locking fails with `"database is locked"`.

### Comparison with `.sample5` / `.study5` (v4.0)

Although `.lib3` and `.sample5`/`.study5` are both SQLite 3 files, their internal layouts are distinct:

| Aspect | `.lib3` (v1) | `.sample5` / `.study5` (v4.0) |
|---|---|---|
| Container tables | `meta`, `lib`, `ms2`, optional `msn` | `meta`, `blob` (ZSTD-compressed Parquet payloads) |
| `meta.value` encoding | **Plain unquoted `TEXT`** (e.g. `lib3`, `1`) | **JSON-encoded `TEXT`** (e.g. `"masster-sample"`, `"4.0"`) |
| Metadata storage | Native SQLite relational table (`lib`) with SQL indexes | Parquet blobs partitioned by RT / `sample_id` |
| Peak storage | Per-entry `BLOB`s: `zlib(delta int32)` $m/z$ + raw `int16` relative intensity + `float32` `base` | Bit-exact IEEE-754 `@delta` / `@grid` inside ZSTD Parquet |
| Numeric fidelity | $10^{-5}$ Da $m/z$ resolution; 15-bit relative intensity | Bit-exact IEEE-754 `float64` / `float32` |

> **Important:** Do **not** call `json.loads()` on `meta.value` in a `.lib3` file — values are plain strings (`"lib3"`, `"1"`), not JSON literals. (The three lineage columns `msn_mzs`, `msn_energies`, and `msn_methods` inside the optional `msn` table *do* store JSON arrays.)

---

## 2. SQLite Tables & Indexes

See [`lib3_ddl.sql`](./lib3_ddl.sql) for the exact executable SQLite 3 DDL and canonical queries, and [`lib3_schema.json`](./lib3_schema.json) for the machine-readable schema.

### Tables Overview

| Table | Required? | Primary Key | Notes |
|---|---|---|---|
| `meta` | Yes | `key` | Format identifier and version strings (plain `TEXT`, not JSON) |
| `lib` | Yes | `lib_id` | One row per MS2 library entry (or per flattened $MS^n$ tree when `msn` is present) |
| `ms2` | Yes | `lib_id` | One row per `lib` entry that has MS2 fragments; entries without fragments are omitted |
| `msn` | Optional | `msn_id` | One row per individual $MS^2 \dots MS^n$ ($n \ge 2$) stage spectrum in a fragmentation tree |

### Relational Key Map

```text
lib (lib_id PK, cmpd_id, quant_group, z, mz, inchikey, ...)
 ├── 0..1 ──> ms2 (lib_id PK/FK -> lib.lib_id, mz BLOB, inty BLOB, base REAL)
 └── 0..N ──> msn (msn_id PK, root_lib_id FK -> lib.lib_id, parent_id FK -> msn.msn_id,
                   cmpd_id, tree_id, ms_level, z, ..., mz BLOB, inty BLOB, base REAL)
```

---

### 2.1 `meta` Table

```sql
CREATE TABLE meta (
    key   TEXT PRIMARY KEY,
    value TEXT
);
```

| Key | Value (plain `TEXT`) | Required | Meaning |
|---|---|---|---|
| `format` | `lib3` | Yes | Format identifier; readers **must** reject any other value |
| `version` | `1` | Yes | Format version string (`"1"`) |
| `msn_version` | `1` | No | Present when the optional `msn` table is stored in the database |

---

### 2.2 `lib` Table

One row per library entry, ordered by `lib_id`. The `lib` table mirrors `masster.lib.Lib.lib_df` in column order, **excluding** the two derived index columns (`ms2_start_idx` and `ms2_end_idx`), which are reconstructed on load.

#### SQLite Column Type Mapping

When writing `lib_df`, writers map column types as follows:
- Floating-point dtypes (`Float32`, `Float64`) $\rightarrow$ `REAL`
- Integer dtypes (`Int8`..`Int64`, `UInt8`..`UInt64`) $\rightarrow$ `INTEGER`
- All other dtypes (`String`/`Utf8`, etc.) $\rightarrow$ `TEXT`
- Missing values and IEEE-754 `NaN` floats are stored as SQL `NULL` (and load back as null).

#### Standard Columns

| Column | SQLite Type | Logical / Polars Dtype | Unit | Nullable | Description |
|---|---|---|---|---|---|
| `lib_id` | `INTEGER PRIMARY KEY` | `Int64` | — | No | Unique library entry identifier (1-based in standard MSP imports) |
| `cmpd_id` | `INTEGER` | `Int64` | — | Yes | Compound identifier grouping entries of the same compound (e.g. sharing InChIKey) |
| `lib_source` | `TEXT` | `String` | — | Yes | Originating library/source filename or tag |
| `name` | `TEXT` | `String` | — | Yes | Compound name |
| `shortname` | `TEXT` | `String` | — | Yes | Short display name |
| `class` | `TEXT` | `String` | — | Yes | Chemical class / ontology annotation |
| `smiles` | `TEXT` | `String` | — | Yes | SMILES structure string |
| `inchi` | `TEXT` | `String` | — | Yes | InChI structure string |
| `inchikey` | `TEXT` | `String` | — | Yes | InChIKey (indexed via `idx_lib_inchikey`) |
| `formula` | `TEXT` | `String` | — | Yes | Neutral molecular formula |
| `neutral_mass` | `REAL` | `Float64` | Da | Yes | Neutral monoisotopic mass |
| `iso` | `INTEGER` | `Int64` | — | Yes | Isotopologue index (`0` = monoisotopic) |
| `adduct` | `TEXT` | `String` | — | Yes | Ion adduct notation (e.g. `"[M+H]+"`, `"[M-H]-"`) |
| `probability` | `REAL` | `Float64` | 0–1 | Yes | Prior adduct formation probability |
| `stars` | `INTEGER` | `Int64` | — | Yes | Curation / quality star rating |
| `m` | `REAL` | `Float64` | Da | Yes | Ion mass (including adduct) |
| `z` | `INTEGER` | `Int8` | — | Yes | Signed precursor charge (`> 0` positive mode, `< 0` negative mode) |
| `mz` | `REAL` | `Float64` | Da | Yes | Precursor mass-to-charge ratio |
| `rt` | `REAL` | `Float64` | s | Yes | Retention time in seconds |
| `quant_group` | `INTEGER` | `Int64` | — | Yes | Quantification or MSn tree group ID (matches `msn.tree_id` for MSn trees) |
| `db` | `TEXT` | `String` | — | Yes | External database name (e.g. `"HMDB"`, `"GNPS"`, `"MassBank"`) |
| `db_id` | `TEXT` | `String` | — | Yes | External database accession identifier |
| `activation` | `TEXT` | `String` | — | Yes | Fragmentation activation method (e.g. `"CID"`, `"HCD"`) |
| `energy` | `REAL` | `Float64` | eV | Yes | Collision energy |

**Custom / extra columns:** Writers preserve any additional columns present on `lib_df` using the SQLite type mapping above; readers append any extra columns after the standard columns.

**Derived in-memory columns (not stored in SQLite):**
- `ms2_start_idx` (`Int64`, nullable): 0-based inclusive start row index in reconstructed `lib_ms2` (`NULL` if no fragments).
- `ms2_end_idx` (`Int64`, nullable): 0-based inclusive end row index in reconstructed `lib_ms2` (`NULL` if no fragments).

#### Indexes on `lib`

Writers create the following indexes conditionally when the referenced columns are present in `lib`:

```sql
-- Expression index for polarity-sign + precursor m/z range queries (SQLite >= 3.9.0)
CREATE INDEX IF NOT EXISTS idx_lib_pol_mz
    ON lib((CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END), mz);

-- Composite index for exact signed charge + precursor m/z range queries
CREATE INDEX IF NOT EXISTS idx_lib_z_mz
    ON lib(z, mz);

-- Lookup index by InChIKey
CREATE INDEX IF NOT EXISTS idx_lib_inchikey
    ON lib(inchikey);
```

*(Older v1 `.lib3` files written before index creation was added may omit these indexes; readers do not depend on their existence for correctness, only for query speed.)*

---

### 2.3 `ms2` Table

```sql
CREATE TABLE ms2 (
    lib_id INTEGER PRIMARY KEY,
    mz     BLOB,
    inty   BLOB,
    base   REAL
);
```

| Column | SQLite Type | Description |
|---|---|---|
| `lib_id` | `INTEGER PRIMARY KEY` | Foreign key to `lib.lib_id` |
| `mz` | `BLOB` | `zlib`-compressed little-endian `int32` deltas of `round(mz * 1e5)` (see Section 3) |
| `inty` | `BLOB` | Uncompressed little-endian `int16` intensities scaled to `[-32767, 32767]` relative to `base` |
| `base` | `REAL` | Entry's largest absolute fragment intensity, quantized to IEEE-754 `float32` precision |

- Entries with no MS2 peaks (i.e. `ms2_start_idx` or `ms2_end_idx` is null) have **no row** in `ms2`.
- On load, `lib_ms2` (`lib_id: Int64`, `mz: Float64`, `inty: Float64`) is reconstructed by concatenating unpacked peaks in ascending `lib_id` order, producing contiguous `[ms2_start_idx, ms2_end_idx]` inclusive row slices per entry.

---

### 2.4 `msn` Table (Optional Multi-Stage $MS^n$ Extension)

Omitted when a library contains only standard $MS^2$ spectra, so $MS^2$-only readers remain completely unaffected.

When a library includes multi-stage fragmentation trees ($MS^2, MS^3, MS^4, \dots$):
1. `meta` includes `('msn_version', '1')`.
2. `lib` and `ms2` contain **one flattened entry per $MS^n$ tree** combining fragments across all stages $MS^2 \dots MS^n$ (so standard $MS^2$ matching still operates seamlessly on `lib` + `ms2`).
3. `msn` preserves every individual $MS^2 \dots MS^n$ ($n \ge 2$) stage spectrum together with full tree lineage metadata.

```sql
CREATE TABLE msn (
    msn_id       INTEGER PRIMARY KEY,
    root_lib_id  INTEGER,
    parent_id    INTEGER,
    cmpd_id      INTEGER,
    tree_id      INTEGER,
    ms_level     INTEGER,
    z            INTEGER,
    precursor_mz REAL,
    stage_mz     REAL,
    activation   TEXT,
    energy       REAL,
    msn_mzs      TEXT,
    msn_energies TEXT,
    msn_methods  TEXT,
    mz           BLOB,
    inty         BLOB,
    base         REAL
);

CREATE INDEX idx_msn_root   ON msn(root_lib_id);
CREATE INDEX idx_msn_parent ON msn(parent_id);
CREATE INDEX idx_msn_cmpd   ON msn(cmpd_id);
```

| Column | SQLite Type | Logical / Polars Dtype | Unit | Nullable | Description |
|---|---|---|---|---|---|
| `msn_id` | `INTEGER PRIMARY KEY` | `Int64` | — | No | Unique 1-based identifier for each individual $MS^n$ ($n \ge 2$) stage spectrum |
| `root_lib_id` | `INTEGER` | `Int64` | — | No | Foreign key to `lib.lib_id` for the flattened tree entry in `lib` / `ms2` |
| `parent_id` | `INTEGER` | `Int64` | — | Yes | Foreign key to `msn.msn_id` of the immediate parent $MS^{n-1}$ spectrum (`NULL` for $MS^2$ roots or orphan stages) |
| `cmpd_id` | `INTEGER` | `Int64` | — | Yes | Compound identifier matching `lib.cmpd_id` |
| `tree_id` | `INTEGER` | `Int64` | — | Yes | Acquisition tree identifier matching `lib.quant_group` |
| `ms_level` | `INTEGER` | `Int64` | — | No | Tandem MS stage $n \ge 2$ (`2` = $MS^2$, `3` = $MS^3$, `4` = $MS^4$, ...) |
| `z` | `INTEGER` | `Int8` | — | Yes | Signed precursor charge state matching `lib.z` (enables SQL polarity filtering `z > 0` / `z < 0`) |
| `precursor_mz` | `REAL` | `Float64` | Da | Yes | Intact $MS^1$ precursor $m/z$ |
| `stage_mz` | `REAL` | `Float64` | Da | Yes | Immediate isolated ion $m/z$ selected at stage $n-1$ (`msn_mzs[-1]`; equals `precursor_mz` when `ms_level = 2`) |
| `activation` | `TEXT` | `String` | — | Yes | Fragmentation method at stage $n$ (e.g. `"HCD"`, `"CID"`) |
| `energy` | `REAL` | `Float64` | eV | Yes | Collision energy at stage $n$ |
| `msn_mzs` | `TEXT` | `String` (JSON array) | Da | Yes | JSON array of precursor $m/z$ values along the tree path `[mz_1, mz_2, ..., mz_{n-1}]` |
| `msn_energies` | `TEXT` | `String` (JSON array) | eV | Yes | JSON array of collision energies along the tree path `[e_2, e_3, ..., e_n]` |
| `msn_methods` | `TEXT` | `String` (JSON array) | — | Yes | JSON array of activation methods along the tree path `["HCD", ...]` |
| `mz` | `BLOB` | *(unpacked)* | Da | No | Packed fragment $m/z$ blob (identical codec to `ms2.mz`) |
| `inty` | `BLOB` | *(unpacked)* | — | No | Packed fragment intensity blob (identical codec to `ms2.inty`) |
| `base` | `REAL` | *(unpacked)* | — | No | Base peak intensity at `float32` precision (identical to `ms2.base`) |

- Unlike `ms2` (which omits rows with 0 fragments), `msn` retains a metadata row even if a stage has 0 peaks, storing empty packed blobs (`mz = zlib.compress(b"", 6)`, `inty = b""`, `base = 0.0`).
- On load, readers reconstruct:
  - `lib_msn`: the 14 metadata columns plus derived `msn_start_idx` (`Int64`, nullable) and `msn_end_idx` (`Int64`, nullable) — both `NULL` when the unpacked peak count is 0.
  - `lib_msn_peaks`: (`msn_id: Int64`, `mz: Float64`, `inty: Float64`) concatenated in ascending `msn_id` order.
- Readers should detect the optional table via `SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'msn'` (rather than relying solely on `meta.msn_version`).

---

## 3. Compact Peak Blob Codec

Both `ms2` and `msn` encode each spectrum's $n$ peaks `(mz[0..n-1], inty[0..n-1])` into `(mz BLOB, inty BLOB, base REAL)`. Peak ordering is preserved verbatim (peaks are not required to be sorted, although ascending $m/z$ order improves zlib compression ratios).

### Constants

| Constant | Value | Meaning |
|---|---|---|
| `MZ_SCALE` | `100_000` (`1e5`) | Fixed-point $m/z$ quantization factor ($10^{-5}$ Da step) |
| `MZ_LIMIT` | $2^{31} / 10^5 = 21{,}474.83648$ | Strict upper bound on $|\text{mz}|$ and $|\Delta\text{mz}|$ (Da) |
| `INTY_SCALE` | `32_767` ($2^{15} - 1$) | Signed 16-bit relative intensity full-scale factor |
| `ZLIB_LEVEL` | `6` | Default zlib (RFC 1950) compression level for `mz` |

### 3.1 Encoding (`pack`)

Given 1-D arrays `mz` and `inty` of equal length $n$:

1. **Validate `mz`** (when $n > 0$):
   - Every element must be finite (`isfinite(mz)`).
   - $\max_k |\text{mz}_k| < 2^{31} / 10^5$.
2. **Quantize and delta-encode `mz`**:
   - $q_k = \operatorname{round}(\text{mz}_k \times 10^5)$ as signed `int64` (IEEE-754 round-half-to-even).
   - $d_0 = q_0$, $d_k = q_k - q_{k-1}$ for $k = 1 \dots n-1$ (empty array if $n = 0$).
   - Verify $\max_k |d_k| < 2^{31}$ so every delta fits in signed 32-bit integer (`int32`).
   - Pack `d` as little-endian 32-bit signed integers (`<i4`, $4n$ bytes) and compress with zlib (RFC 1950, level 6).
3. **Compute `base` and quantize `inty`**:
   - $\text{base} = \operatorname{float64}(\operatorname{float32}(\max_k |\text{inty}_k|))$ if $n > 0$ else `0.0`.
   - If $\text{base} > 0$: $r_k = \operatorname{round}(\text{inty}_k / \text{base} \times 32767)$ cast to little-endian signed 16-bit integers (`<i2`, $2n$ bytes), stored **uncompressed**.
   - If $\text{base} = 0$: $n$ zero `<i2` integers ($2n$ bytes; empty `b""` when $n = 0$).

Reference Python implementation:

```python
import zlib
import numpy as np

MZ_SCALE = 1e5
MZ_LIMIT = 2**31 / MZ_SCALE
INTY_SCALE = 32767

def pack_peaks(mz: np.ndarray, inty: np.ndarray) -> tuple[bytes, bytes, float]:
    mz = np.asarray(mz, dtype=np.float64)
    inty = np.asarray(inty, dtype=np.float64)
    if len(mz):
        if not np.all(np.isfinite(mz)):
            raise ValueError("Non-finite fragment m/z cannot be stored in lib3")
        if np.abs(mz).max() >= MZ_LIMIT:
            raise ValueError(f"Fragment m/z >= {MZ_LIMIT:.0f} cannot be stored in lib3")
    q = np.round(mz * MZ_SCALE).astype(np.int64)
    diffs = np.diff(q, prepend=0) if len(q) else np.empty(0, dtype=np.int64)
    if len(diffs) and np.abs(diffs).max() >= 2**31:
        raise ValueError("Fragment m/z delta exceeds int32 range for lib3 packing")
    base = float(np.float32(np.abs(inty).max() if len(inty) else 0.0))
    rel = inty / base * INTY_SCALE if base > 0 else np.zeros(len(inty))
    return (
        zlib.compress(diffs.astype("<i4").tobytes(), 6),
        np.round(rel).astype("<i2").tobytes(),
        base,
    )
```

### 3.2 Decoding (`unpack`)

Given `(mz_blob, inty_blob, base)` for one spectrum:

1. `mz_raw = zlib.decompress(mz_blob)` — byte length must be a multiple of 4, giving peak count $n = \text{len}(\text{mz\_raw}) / 4$.
2. `inty_blob` must have byte length $2n$.
3. Reconstruct `mz` (`float64`):
   $$\text{mz}_k = \frac{1}{10^5} \sum_{j=0}^{k} \text{int64}(d_j), \qquad d = \text{frombuffer}(\text{mz\_raw}, \text{"<i4"}).$$
   *(Summing in `int64` prevents any intermediate 32-bit overflow.)*
4. Reconstruct `inty` (`float64`):
   $$\text{inty}_k = \text{frombuffer}(\text{inty\_blob}, \text{"<i2"})_k \times \frac{\text{float64}(\text{base})}{32767}.$$

Reference Python implementation (single spectrum):

```python
def unpack_peaks(mz_blob: bytes, inty_blob: bytes, base: float) -> tuple[np.ndarray, np.ndarray]:
    mz_raw = zlib.decompress(mz_blob)
    if len(mz_raw) % 4 != 0:
        raise ValueError(f"Corrupt lib3 mz blob length: {len(mz_raw)}")
    n = len(mz_raw) // 4
    if len(inty_blob) != 2 * n:
        raise ValueError(f"Corrupt lib3 inty blob length: {len(inty_blob)} != {2 * n}")
    if n == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64)
    deltas = np.frombuffer(mz_raw, dtype="<i4")
    mz = np.cumsum(deltas, dtype=np.int64) / 1e5
    inty = np.frombuffer(inty_blob, dtype="<i2") * (float(base) / 32767.0)
    return mz, inty
```

For bulk loading hundreds of thousands of spectra, readers can batch-concatenate `mz_raw` and `inty_blob` across chunks (e.g. 100,000 rows per batch), compute a single vectorized `np.cumsum` adjusted by per-entry prefix offsets, and multiply intensities with `np.repeat(base / 32767.0, counts)`.

---

## 4. Canonical Loading & Query Patterns

### 4.1 Full Load with Optional Polarity Filtering

Polarity filtering pushes down into SQL on the sign of `z`:
- **Positive** (`pos` / `positive`): `WHERE z > 0`
- **Negative** (`neg` / `negative`): `WHERE z < 0`
- **All polarities**: no filter (`WHERE 1`)

Only rows matching the predicate are fetched from `lib`, `ms2` (via `WHERE lib_id IN (SELECT lib_id FROM lib WHERE <cond>) ORDER BY lib_id`), and — if present — `msn` (`WHERE <cond> ORDER BY msn_id`).

### 4.2 Indexed `(polarity, mz)` Precursor Range Query

To look up candidate library entries within `[mz_min, mz_max]` without reading the full database, query `lib` using the exact expression matching `idx_lib_pol_mz`:

```sql
SELECT *
FROM lib
WHERE (CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END) = :pol_sign
  AND mz >= :mz_min
  AND mz <= :mz_max
ORDER BY lib_id;
```

where `:pol_sign` is `1` (positive) or `-1` (negative). Then fetch matching `ms2` blobs in batches of at most 500 `lib_id`s per `IN (?, ?, ...)` query to stay safely below SQLite's `SQLITE_MAX_VARIABLE_NUMBER` limit.

---

## 5. Precision, Limits & Compatibility Notes

- **$m/z$ resolution & range:** Fragment $m/z$ is rounded to $10^{-5}$ Da (exact for libraries reported to $\le 5$ decimal places). Absolute fragment $m/z$ and consecutive fragment deltas must be strictly less than $2^{31} / 10^5 = 21{,}474.83648$ Da; non-finite values (`NaN`, `±Inf`) are rejected at write time.
- **Intensity quantization:** Stored relative to `base` (itself stored at `float32` precision) in signed 16-bit integers, giving resolution $\approx 3.05 \times 10^{-5} \cdot \text{base}$ (maximum rounding error $\approx 1.53 \times 10^{-5} \cdot \text{base}$). Peaks below $\approx 1.53 \times 10^{-5} \cdot \text{base}$ quantize to `0.0`.
- **`NaN` handling:** SQLite stores IEEE-754 `NaN` in `REAL` columns as `NULL`; readers receive null rather than `NaN`.
- **Versioning:** Writers must emit `format = 'lib3'` and `version = '1'` (and `msn_version = '1'` when `msn` is written). Readers must reject files whose `meta.format` is not `'lib3'`.
- **Backward compatibility:** Libraries without an `msn` table are valid MS2-only `.lib3` files. Libraries *with* an `msn` table remain readable by MS2-only readers because `lib` and `ms2` hold the flattened tree spectra.
