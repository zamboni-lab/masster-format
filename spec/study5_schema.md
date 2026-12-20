# `.study5` Schema Specification (Format v4.0 / SQLite3)

A `.study5` file stores a multi-sample LC-MS/MS study (sample metadata, aligned per-sample features, merged consensus features, mappings, consensus MS2 spectra, identifications, and differential comparison definitions) inside the [SQLite3 v4.0 container](./sqlite5_format.md).

All retention times (`rt`, `rt_start`, `rt_end`, `rt_original`, `rt_min`, `rt_max`, `Chromatogram.rt`, `Spectrum.rt`) are in **seconds**. All mass-to-charge ratios (`mz`, `mz_min`, `mz_max`, `Spectrum.mz`) are in **Da (Th)**.

---

## 1. File-Level `meta` Keys

Each value in `meta` is stored as JSON text (`key NOT LIKE 'frame:%'`).

| Key | JSON Type | Required | Description |
|---|---|---|---|
| `format` | `string` | Yes | Always `"masster-study"` |
| `format_version` | `string` | Yes | `"4.0"` |
| `folder` | `string` | No | Study folder path on the originating filesystem |
| `label` | `string` | No | Human-readable study label |
| `parameters` | `object` | No | Study parameters, alignment/merge/fill/integration history, and `environment` snapshot |

---

## 2. Stored Frames Overview

| Frame (`blob.name`) | Optional? | Partitioning (`lo` / `hi`) | Object Columns | Description |
|---|---|---|---|---|
| `samples` | No | 1 part (`NULL` / `NULL`) | — | Sample table, experimental design metadata, and per-sample counts |
| `features` | Optional | **1 part per contiguous `sample_id` run** (`lo = hi = sample_id`) | `chrom` (`chrom`), `ms1_spec` (`array`), `ms2_scans` (`list`), `ms2_specs` (`specs`) | All sample features combined and aligned across the study |
| `consensus` | Optional | 1 part (`NULL` / `NULL`) | `adducts` (`list`/`json`), `iso` (`list`/`json`) | Merged consensus features across samples |
| `consensus_mapping` | Optional | 1 part (`NULL` / `NULL`) | — | Many-to-one link table (`consensus_id`, `feature_id`, `sample_id`) |
| `consensus_ms2` | Optional | 1 part (`NULL` / `NULL`) | `spec` (`spec`) | Representative / fused MS2 spectra linked to consensus features |
| `lib` | Optional | 1 part (`NULL` / `NULL`) | — | Library entries used for identification |
| `lib_ms2` | Optional | 1 part (`NULL` / `NULL`) | — | Reference MS2 peaks for `lib` entries |
| `id` | Optional | 1 part (`NULL` / `NULL`) | — | Consensus-feature identification hits |
| `diff` | Optional | 1 part (`NULL` / `NULL`) | — | Registered differential analysis comparisons (`samples` vs `refs`) |

### Relational Key Map

```text
samples (sample_id PK, sample_uid)
   │
   ├── 1:N ──> features (sample_id FK, feature_id, feature_uid PK)
   │                 │
   └── 1:N ──> consensus_mapping (consensus_id FK, feature_id FK, sample_id FK)
                     │
                     └── N:1 ──> consensus (consensus_id PK, consensus_uid)
                                    │
                                    ├── 1:N ──> consensus_ms2 (consensus_id FK, spec)
                                    └── 1:N ──> id (consensus_id FK, lib_id FK)
                                                   │
                                                   └── N:1 ──> lib (lib_id PK) ── 1:N ──> lib_ms2 (lib_id FK)
```

---

## 3. Frame Schemas

### 3.1 `samples`

One row per sample registered in the study. Users may also attach custom experimental metadata columns beyond the standard columns listed below.

| Column | Dtype | Description |
|---|---|---|
| `sample_id` | `Int64` | Numeric sample identifier (PK, matches `features` partition key `blob.lo`/`blob.hi`) |
| `sample_name` | `String` | Human-readable sample name |
| `sample_path` | `String` | Path to the associated `.sample5` file |
| `sample_type` | `String` | Sample role/type (e.g. `"sample"`, `"qc"`, `"blank"`, `"dda"`, `"dia"`) |
| `sample_uid` | `String` | Stable sample UUID |
| `sample_source` | `String` | Path to originating raw file |
| `sample_color` | `String` | Hex/CSS display color for plots |
| `sample_group` | `String` | Experimental condition / cohort label |
| `sample_batch` | `Int64` | Analytical batch number |
| `sample_sequence` | `Int64` | Injection order index |
| `num_features` | `Int64` | Number of detected features in the sample |
| `num_ms1` | `Int64` | Number of MS1 scans |
| `num_ms2` | `Int64` | Number of MS2 scans |
| `sample_timestamp` | `String` | Acquisition timestamp (ISO-8601) |

---

### 3.2 `features`

Per-sample features concatenated across the study, partitioned into one SQLite `blob` part per contiguous run of `sample_id` (`lo = hi = sample_id`) so readers can load a subset of samples via `WHERE name = 'features' AND lo IN (...)`.

| Column | Dtype | Unit | Object Kind | Description |
|---|---|---|---|---|
| `feature_id` | `Int64` | — | — | Per-sample numeric feature ID |
| `feature_uid` | `String` | — | — | Globally unique feature UUID (PK) |
| `sample_id` | `Int64` | — | — | Foreign key to `samples.sample_id` (partition key) |
| `mz`, `mz_start`, `mz_end` | `Float64` | Da | — | Feature m/z and bounds |
| `rt`, `rt_original`, `rt_start`, `rt_end`, `rt_delta` | `Float64` | s | — | Aligned RT, original RT, start, end, width |
| `inty` | `Float64` / `Int64` | counts | — | Peak intensity / raw abundance |
| `chrom_area` | `Float64` | counts·s | — | Integrated chromatogram peak area |
| `chrom_area_norm`, `area_norm` | `Float64` | — | — | Normalized peak area |
| `chrom_bl` | `Float64` | counts | — | Chromatogram baseline |
| `chrom_start`, `chrom_end` | `Float64` | s | — | Refined chromatogram integration bounds |
| `qc_oddity`, `qc_oddity_reason` | `Float64` / `String` | 0–1 | — | Per-feature oddity score vs consensus peers and reason |
| `qc_coherence`, `qc_prominence_sc`, `qc_sanity`, `qc_gaussianity` | `Float64` | — | — | Chromatographic quality metrics |
| `qc_area_diff_10`, `_20`, `_left_10`, `_left_20`, `_right_10`, `_right_20` | `Float64` | fraction | — | Window-widening area sensitivity QC |
| `charge` | `Int32` / `Int64` | — | — | Ion charge |
| `iso`, `iso_of` | `Int32`/`Int64`, `Int64` | — | — | Isotopologue index and parent `feature_id` |
| `adduct`, `adduct_charge`, `adduct_mass_shift`, `adduct_mass_neutral`, `adduct_group` | `String`/`Int64`/`Float64` | Da | — | Adduct annotations |
| `chrom` | `Object` (`Chromatogram`) or `Struct` (`CHROM_DTYPE`) | — | **`chrom`** | Extracted ion chromatogram (`features.chrom`, `#v`, `#g`) |
| `ms1_spec` | `Object` (`ndarray[k, 2]`) | — | **`array`** | Optional MS1 isotope envelope |
| `ms2_scans` | `List<Int64>` | — | **`list`** | Linked MS2 scan IDs |
| `ms2_specs` | `Object` (`list[Spectrum]`) | — | **`specs`** | Linked MS2 spectra (`features.ms2_specs`, `#v`, optional `#g`) |
| `ms2_prec_inty_ratio`, `ms2_prec_inty_uniqueness`, `ms2_prec_purity`, `ms2_prec_mz_delta` | `Float64` | — | — | MS2 precursor quality metrics |
| `filled` | `Boolean` | — | — | True if gap-filled across samples |

---

### 3.3 `consensus`

One row per aligned, merged consensus feature across the study.

| Column | Dtype | Unit | Object Kind | Description |
|---|---|---|---|---|
| `consensus_id` | `Int64` | — | — | Numeric consensus feature ID (PK) |
| `consensus_uid` | `String` | — | — | Globally unique consensus UUID |
| `rt`, `rt_min`, `rt_max`, `rt_start_mean`, `rt_end_mean`, `rt_delta_mean` | `Float64` | s | — | Consensus apex RT and spread across samples |
| `mz`, `mz_min`, `mz_max`, `mz_start_mean`, `mz_end_mean` | `Float64` | Da | — | Consensus m/z and spread across samples |
| `stars` | `Int64` | — | — | User/curation star rating |
| `number_samples` | `Int64` | — | — | Number of samples containing this consensus feature |
| `number_ms2` | `Int64` | — | — | Number of linked MS2 spectra |
| `ms2_prec_purity` | `Float64` | 0–1 | — | Median MS2 precursor purity across member features |
| `ms2_num_fused` | `Int64` | — | — | Number of spectra fused into representative MS2 |
| `ms2_source`, `ms2_analyzer` | `String` | — | — | Provenance and mass analyzer of consensus MS2 |
| `inty_mean` | `Float64` | counts | — | Mean abundance across samples |
| `qc_oddity`, `qc_oddity_reason` | `Float64` / `String` | 0–1 | — | Consensus peak-shape oddity score and reason |
| `qc_sanity`, `qc_coherence`, `qc_gaussianity`, `qc_prominence_sc` | `Float64` | — | — | Aggregated peak quality metrics |
| `qc_area_diff_*_mean` | `Float64` | fraction | — | Mean symmetric and one-sided area-diff QC metrics |
| `qc_cv` | `Float64` | fraction | — | Coefficient of variation across QC samples |
| `qc_dratio` | `Float64` | ratio | — | Dispersion ratio (`SD_QC / SD_bio`) |
| `qc_drift` | `Float64` | fraction | — | Linear relative signal drift across QC injection sequence |
| `qc_to_blank` | `Float64` | ratio | — | Biological-to-blank intensity ratio |
| `iso`, `iso_mean`, `charge_mean` | `list`/`json`, `Float64` | — | `list`/`json` | Isotopologue annotations and mean charge |
| `adducts`, `adduct_top`, `adduct_type`, `adduct_iso`, `adduct_charge_top`, `adduct_mass_neutral_top`, `adduct_mass_shift_top`, `adduct_of`, `adduct_group` | mixed | Da | `list`/`json` | Consensus adduct summary |
| `id_top_name`, `id_top_formula`, `id_top_class`, `id_top_adduct`, `id_top_score`, `id_source` | `String` / `Float64` | — | — | Top identification summary |

---

### 3.4 `consensus_mapping`

Join table linking each per-sample feature to its consensus feature.

| Column | Dtype | Description |
|---|---|---|
| `consensus_id` | `Int64` | Foreign key to `consensus.consensus_id` |
| `feature_id` | `Int64` | Per-sample feature ID (foreign key with `sample_id` to `features`) |
| `sample_id` | `Int64` | Foreign key to `samples.sample_id` |

---

### 3.5 `consensus_ms2`

Representative or fused MS2 spectra linked to consensus features.

| Column | Dtype | Unit | Object Kind | Description |
|---|---|---|---|---|
| `consensus_id` | `Int64` | — | — | Foreign key to `consensus.consensus_id` |
| `feature_id` | `Int64` | — | — | Source `feature_id` |
| `sample_id` | `Int64` | — | — | Source `sample_id` |
| `scan_id` | `Int64` | — | — | Source MS2 `scan_id` |
| `energy` | `Float64` | eV | — | Collision energy |
| `number_frags` | `Int64` | — | — | Fragment peak count |
| `prec_inty`, `prec_coherence`, `prec_prominence_scaled` | `Float64` | — | — | Precursor signal quality metrics |
| `ms2_analyzer`, `ms2_analyzer_class` | `String` | — | — | MS2 mass analyzer and class |
| `ms2_quality_score` | `Float64` | — | — | Composite MS2 quality score |
| `prec_mz_delta_ms2` | `Float64` | Da | — | Precursor m/z offset |
| `spec` | `Object` (`Spectrum`) | — | **`spec`** | MS2 spectrum (stored in `consensus_ms2.spec`, `consensus_ms2.spec#v`, optional `#g`) |

---

### 3.6 `lib`, `lib_ms2`, `id`, `diff`

- **`lib`**: Same columns as `.sample5` `lib` plus optional `stars` (`Int64`).
- **`lib_ms2`**: Reference MS2 fragment peaks (`lib_id` `Int64`, `mz` `Float64`, `inty` `Float64`).
- **`id`**: Identification hits (`consensus_id` `Int64`, `consensus_uid` `String`, `lib_id` `Int64`, `iso` `Int64`, `matcher` `String`, `id_source` `String`, `mz_delta` `Float64` [Da], `rt_delta` `Float64` [s], `score` `Float64`).
- **`diff`**: Registered differential analysis comparison definitions:
  - `diff_id` (`String`): unique comparison name
  - `pairing` (`String`, nullable): optional pairing metadata column name in `samples`
  - `samples` (`List<String>`): list of test sample names/IDs
  - `refs` (`List<String>`): list of reference sample names/IDs
