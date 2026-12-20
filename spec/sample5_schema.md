# `.sample5` Schema Specification (Format v4.0 / SQLite3)

A `.sample5` file stores a single processed LC-MS or LC-MS/MS sample inside the [SQLite3 v4.0 container](./sqlite5_format.md).

All retention times (`rt`, `rt_start`, `rt_end`, `rt_delta`, `rt_original`, `Chromatogram.rt`, `Spectrum.rt`) are in **seconds**. All mass-to-charge ratios (`mz`, `prec_mz`, `frag_mz`, `Spectrum.mz`) are in **Da (Th)**.

---

## 1. File-Level `meta` Keys

Each value in `meta` is stored as JSON text (`key NOT LIKE 'frame:%'`).

| Key | JSON Type | Required | Description |
|---|---|---|---|
| `format` | `string` | Yes | Always `"masster-sample"` |
| `format_version` | `string` | Yes | `"4.0"` |
| `file_path` | `string` | Yes | Original raw or `.sample5` path |
| `file_source` | `string` | Yes | Path to the originating vendor/mzML raw file |
| `timestamp` | `string` | No | Acquisition start timestamp (ISO-8601, e.g. `"2026-01-15T14:32:10"`) or `""` |
| `file_type` | `string` | No | Acquisition mode: `"dda"`, `"dia"`, `"ztscan"`, `"ms1"`, or `""` |
| `label` | `string` | No | Human-readable sample label (often filename stem) |
| `parameters` | `object` | No | Processing parameters & history: `sample` (`polarity`, `type`, `filename`, `sample_idx`), `find_features`, `find_adducts`, `find_iso`, `find_ms2`, `environment`, etc. |

---

## 2. Stored Frames Overview

| Frame (`blob.name`) | Optional? | Partitioning (`lo` / `hi`) | Delta Columns | Object Columns | Description |
|---|---|---|---|---|---|
| `scans` | No | 1 part (`NULL` / `NULL`) | — | — | Per-scan acquisition metadata, TIC/BPC, precursor isolation, cycle timing |
| `ms1` | Optional (`include_ms1=False`) | ~262,144 peaks/part cut at scan boundaries (`lo`/`hi` = RT min/max in s) | `mz` (`float64`) | — | Centroided MS1 peak list across all MS1 scans |
| `features` | Optional (MS1-only sample) | 1 part (`masster`) or multi-part at ~4M MS2 peaks (`mzforge`) | — | `chrom` (`chrom`), `ms1_spec` (`array`), `ms2_scans` (`list`), `ms2_specs` (`specs`), optional `ms2_feature_ids` (`list`) | Detected LC-MS1 (`level=1`) or DIA MS2 (`level=2`) features |
| `ms2_features` | Optional (DIA `level=2` only) | 1 part (`NULL` / `NULL`) | — | — | Stage-1 DIA MS2 fragment traces linked to `features.ms2_feature_ids` |
| `lib` | Optional (when identified) | 1 part (`NULL` / `NULL`) | — | — | Spectral / compound library entries matched against the sample |
| `lib_ms2` | Optional (when identified) | 1 part (`NULL` / `NULL`) | — | — | Reference MS2 fragment peaks for `lib` entries (`lib_id`) |
| `id` | Optional (when identified) | 1 part (`NULL` / `NULL`) | — | — | Feature-to-library identification hits |
| `ms2_all` | Optional (appended in place) | 1 part (`NULL` / `NULL`) | — | `spec` (`spec`) | Complete MS2 scan catalogue (`scan_id -> Spectrum | None`) |

---

## 3. Frame Schemas

### 3.1 `scans`

One row per acquired scan (MS1 and MS2) in scan order.

| Column | Parquet / Polars Dtype | Unit | Nullable | Description |
|---|---|---|---|---|
| `scan_id` | `Int64` | — | No | 0-based scan index in the run (PK) |
| `cycle` | `Int64` | — | No | 1-based MS1 acquisition cycle index |
| `ms_level` | `Int64` | — | No | MS level (`1` = MS1, `2` = MS2) |
| `rt` | `Float64` | s | No | Scan retention time in seconds |
| `inty_tot` | `Float64` | counts | Yes | Total ion current (TIC) |
| `inty_min` | `Float64` | counts | Yes | Minimum peak intensity in scan |
| `inty_max` | `Float64` | counts | Yes | Base peak intensity (BPC) |
| `bl` | `Float64` | counts | Yes | Estimated per-scan baseline (may be null) |
| `mz_min` | `Float64` | Da | Yes | Lowest peak m/z in scan |
| `mz_max` | `Float64` | Da | Yes | Highest peak m/z in scan |
| `comment` | `String` | — | Yes | Optional scan comment |
| `name` | `String` | — | Yes | Optional scan/experiment name |
| `id` | `String` | — | Yes | Native vendor/mzML spectrum ID string |
| `prec_mz` | `Float64` | Da | Yes | Selected precursor or isolation target m/z (MS2 only) |
| `prec_mz_min` | `Float64` | Da | Yes | Isolation window lower bound m/z (MS2 only) |
| `prec_mz_max` | `Float64` | Da | Yes | Isolation window upper bound m/z (MS2 only) |
| `prec_mz_mono` | `Float64` | Da | Yes | Optional instrument-reported monoisotopic precursor m/z (e.g. Thermo) |
| `prec_inty` | `Float64` | counts | Yes | Precursor intensity at trigger time (MS2 only) |
| `energy` | `Float64` | eV | Yes | Collision energy (MS2 only) |
| `feature_id` | `Int64` | — | Yes | `-1` for MS1 scans; linked `features.feature_id` (or null) for MS2 scans |
| `ms2_n` | `Int64` | — | Yes | Number of MS2 scans in this cycle (populated on MS1 scans) |
| `time_fill` | `Float64` | s | Yes | Ion injection/fill time (`-1.0` if unavailable) |
| `time_cycle` | `Float64` | s | Yes | Full cycle duration (`-1.0` if N/A) |
| `time_ms1_to_ms1` | `Float64` | s | Yes | Inter-MS1 interval when `ms2_n == 0` (`-1.0` otherwise) |
| `time_ms1_to_ms2` | `Float64` | s | Yes | Delay from MS1 to first MS2 in cycle (`-1.0` if N/A) |
| `time_ms2_to_ms2` | `Float64` | s | Yes | Mean inter-MS2 interval within cycle (`-1.0` if N/A) |
| `time_ms2_to_ms1` | `Float64` | s | Yes | Delay from last MS2 to next MS1 (`-1.0` if N/A) |
| `ms_analyzer` | `String` | — | Yes | Mass analyzer string parsed from filter/metadata (e.g. `"FTMS"`, `"TOF"`) |
| `ms_analyzer_class` | `String` | — | Yes | Normalized analyzer class (e.g. `"hrms"`, `"itms"`, `"unknown"`) |

*(Legacy files may include `scan_uid` (`Int64`) or `scan_id_vendor` (`Int64`).)*

---

### 3.2 `ms1`

Flat centroided MS1 peak table partitioned into ~262,144-peak blobs cut on scan boundaries (`blob.lo` = min `rt`, `blob.hi` = max `rt`).

| Column | Logical Dtype | Stored Parquet Dtype | Unit | Encoding | Description |
|---|---|---|---|---|---|
| `cycle` | `Int32` | `Int32` | — | Plain | MS1 cycle index |
| `scan_id` | `Int64` | `Int64` | — | Plain | Foreign key to `scans.scan_id` *(older files may name this `scan_uid`)* |
| `rt` | `Float64` | `Float64` | s | Plain | Scan retention time in seconds |
| `mz` | `Float64` | `Int64` | Da | **Bit-pattern delta** (`frame:ms1.delta = {"mz": "float64"}`) | Peak m/z (sorted ascending within each scan) |
| `inty` | `Float64` | `Float64` | counts | Plain | Peak intensity |

---

### 3.3 `features`

One row per detected chromatographic feature. Core MS1 columns are always present; DIA Level-2 (`level=2`) columns and identification summary columns appear when those stages have been run.

#### Core Feature, Isotope, Adduct & QC Columns

| Column | Dtype | Unit | Object Kind | Description |
|---|---|---|---|---|
| `feature_id` | `Int64` | — | — | 0-based numeric feature ID within the sample |
| `feature_uid` | `String` | — | — | Globally unique UUIDv7 string identifier (PK across studies) |
| `mz` | `Float64` | Da | — | Feature apex / intensity-weighted m/z |
| `rt` | `Float64` | s | — | Feature apex retention time (aligned when modified) |
| `rt_original` | `Float64` | s | — | Unaligned apex retention time |
| `rt_start` | `Float64` | s | — | Feature chromatographic start RT |
| `rt_end` | `Float64` | s | — | Feature chromatographic end RT |
| `rt_delta` | `Float64` | s | — | Feature width (`rt_end - rt_start`) |
| `mz_start` | `Float64` | Da | — | Feature m/z lower bound |
| `mz_end` | `Float64` | Da | — | Feature m/z upper bound |
| `inty` | `Float64` | counts | — | Feature abundance (peak area or height) |
| `charge` | `Int32` / `Int64` | — | — | Inferred ion charge state |
| `iso` | `Int64` | — | — | Isotopologue index (`0` = monoisotopic, `1` = M+1, ...) |
| `iso_of` | `Int64` | — | — | `feature_id` of the monoisotopic parent feature |
| `adduct` | `String` | — | — | Annotated adduct string (e.g. `"[M+H]+"`, `"[M-H]-"`) |
| `adduct_charge` | `Int64` / `Float64` | — | — | Signed adduct charge |
| `adduct_mass_shift` | `Float64` | Da | — | Mass offset relative to neutral mass |
| `adduct_mass_neutral` | `Float64` | Da | — | Inferred neutral monoisotopic mass |
| `adduct_group` | `Int64` | — | — | Adduct group identifier |
| `chrom` | `Object` (`Chromatogram`) | — | **`chrom`** | Extracted ion chromatogram (stored in `features.chrom`, `#v`, `#g`) |
| `ms1_spec` | `Object` (`ndarray[k, 2]`) | — | **`array`** | Optional MS1 isotope envelope `[mz, inty]` (stored in `features.ms1_spec`, `#v`) |
| `chrom_area` | `Float64` | counts·s | — | Integrated EIC peak area (optional) |
| `chrom_bl_local` | `Float64` | counts | — | Local chromatographic baseline |
| `chrom_bl_contour` | `Float64` | counts | — | Contour baseline estimate |
| `chrom_bl_flank` | `Float64` | counts | — | Flank baseline estimate |
| `chrom_bl_ms1_background` | `Float64` | counts | — | Global MS1 background baseline |
| `qc_coherence` | `Float64` | 0–1 | — | Chromatographic signal coherence score |
| `qc_prominence_sc` | `Float64` | — | — | Scaled peak prominence |
| `qc_sanity` | `Float64` | — | — | Composite sanity QC score |
| `qc_gaussianity` | `Float64` | 0–1 | — | Bi-Gaussian shape correlation |
| `qc_area_diff_10` / `_20` | `Float64` | fraction | — | Relative area change on symmetric ±10% / ±20% window widening |
| `qc_area_diff_left_10` / `_20` | `Float64` | fraction | — | Baseline-subtracted left-side area change (+10% / +20%) |
| `qc_area_diff_right_10` / `_20` | `Float64` | fraction | — | Baseline-subtracted right-side area change (+10% / +20%) |
| `ms2_scans` | `List<Int64>` | — | **`list`** | Linked MS2 `scan_id` list (inline Parquet list column) |
| `ms2_specs` | `Object` (`list[Spectrum]`) | — | **`specs`** | Linked/deconvolved MS2 spectra (stored in `features.ms2_specs`, `#v`, optional `#g`) |
| `ms2_frags` | `Int64` | — | — | Fragment peak count in primary linked MS2 spectrum |
| `ms2_prec_mz_delta` | `Float64` | Da | — | Precursor m/z offset (`ms2_prec_mz - feature_mz`) |
| `ms2_prec_inty_ratio` | `Float64` | ratio | — | Precursor intensity ratio |
| `ms2_prec_inty_uniqueness` | `Float64` | 0–1 | — | Precursor intensity uniqueness within isolation window |
| `ms2_prec_purity` | `Float64` | 0–1 | — | Share of MS1 isolation-window intensity belonging to precursor (+ isotopes) |
| `ms2_analyzer` | `String` | — | — | Mass analyzer of the best linked MS2 scan |
| `ms2_analyzer_class` | `String` | — | — | Analyzer class of the best linked MS2 scan |
| `filled` | `Boolean` | — | — | Whether feature was gap-filled (optional) |
| `id_source`, `id_top_name`, `id_top_formula`, `id_top_class`, `id_top_adduct`, `id_top_score` | `String` / `Float64` | — | — | Top identification summary columns (present after `identify()`) |

#### Optional DIA Level-2 (`level=2`) Feature Columns

Present when features are detected directly from DIA MS2 fragment traces (e.g. `find_features(level=2)` / `mzforge --level 2`):

| Column | Dtype | Unit | Object Kind | Description |
|---|---|---|---|---|
| `area` | `Float64` | counts·s | — | Integrated peak area |
| `fwhm` | `Float64` | s | — | Full width at half maximum |
| `window_id` | `Int64` | — | — | DIA isolation window index |
| `iso_center`, `iso_lower`, `iso_upper` | `Float64` | Da | — | DIA isolation window center, lower, and upper m/z bounds |
| `ce` | `Float64` | eV | — | Collision energy (nullable) |
| `n_fragments` | `Int64` | — | — | Number of co-eluting fragment traces grouped into this feature |
| `frag_inty_sum` | `Float64` | counts | — | Sum of grouped fragment peak intensities |
| `frag_inty_max` | `Float64` | counts | — | Maximum grouped fragment peak intensity |
| `frag_corr_mean` | `Float64` | -1..1 | — | Mean pairwise EIC correlation among grouped fragments |
| `mz_source` | `String` | — | — | Source of assigned precursor m/z (e.g. `"ms1"`, `"ms1_recovered"`, `"window"`) |
| `ms1_matched` | `Boolean` | — | — | True if anchored to an MS1 precursor ion |
| `ms1_recovered` | `Boolean` | — | — | True if MS1 precursor was recovered via targeted extraction |
| `ms1_corr` | `Float64` | -1..1 | — | EIC correlation between MS1 precursor trace and MS2 consensus trace |
| `ms1_inty` | `Float64` | counts | — | Matched MS1 precursor intensity |
| `ms1_n_candidates` | `Int64` | — | — | Number of MS1 precursor candidates evaluated in the window |
| `prec_conf` | `Float64` | 0–1 | — | Precursor assignment confidence score |
| `repro_score` | `Float64` | 0–1 | — | Reproducibility / consistency score |
| `prec_rank` | `Int64` | — | — | 1-based rank among precursor hypotheses for the same fragment cluster |
| `ms2_feature_ids` | `List<Int64>` | — | **`list`** | Foreign keys into `ms2_features.ms2_feature_id` |

---

### 3.4 `ms2_features` (Optional, DIA `level=2`)

One row per Stage-1 deconvolved DIA MS2 fragment trace.

| Column | Dtype | Unit | Description |
|---|---|---|---|
| `ms2_feature_id` | `Int64` | — | 0-based fragment trace identifier (PK) |
| `feature_id` | `Int64` | — | Nullable FK to `features.feature_id` (`NULL` if ungrouped) |
| `window_id` | `Int64` | — | DIA isolation window index |
| `iso_center`, `iso_lower`, `iso_upper` | `Float64` | Da | Isolation window center, lower, upper m/z |
| `ce` | `Float64` | eV | Collision energy (nullable) |
| `frag_mz` | `Float64` | Da | Fragment m/z |
| `mz_sd_ppm` | `Float64` | ppm | Mass standard deviation across the trace |
| `rt`, `rt_start`, `rt_end`, `rt_delta`, `fwhm` | `Float64` | s | Apex RT, bounds, span, and FWHM |
| `inty`, `area` | `Float64` | counts / counts·s | Apex intensity and integrated area |
| `n_points` | `Int64` | — | Number of MS2 scans supporting the trace |
| `local_baseline`, `snr`, `prominence_sc` | `Float64` | — | Baseline, signal-to-noise ratio, scaled prominence |
| `qc_coherence`, `qc_gaussianity` | `Float64` | 0–1 | Shape QC metrics |
| `is_unfragmented_prec` | `Boolean` | — | True if fragment m/z lies inside the isolation window (unfragmented precursor) |
| `cluster_corr` | `Float64` | -1..1 | Correlation with assigned compound cluster consensus trace |

---

### 3.5 `lib`, `lib_ms2`, `id` (Optional, Identification Tables)

- **`lib`**: Matched library entries (`lib_id` PK, `cmpd_id`, `lib_source`, `name`, `shortname`, `class`, `smiles`, `inchi`, `inchikey`, `formula`, `neutral_mass`, `iso`, `adduct`, `probability`, `m`, `z`, `mz`, `rt`, `quant_group`, `db_id`, `db`).
- **`lib_ms2`**: Reference MS2 peaks (`lib_id` FK -> `lib.lib_id`, `mz` `Float64`, `inty` `Float64`).
- **`id`**: Feature-to-library matches (`feature_id` FK -> `features.feature_id`, `lib_id` FK -> `lib.lib_id`, `adduct`, `mz_delta` [Da], `rt_delta` [s], `matcher`, `id_source`, `score`, `iso`).

---

### 3.6 `ms2_all` (Optional, MS2 Scan Catalogue)

| Column | Dtype | Object Kind | Description |
|---|---|---|---|
| `scan_id` | `Int64` | — | Foreign key to `scans.scan_id` |
| `spec` | `Object` (`Spectrum`) | **`spec`** | Full MS2 spectrum (stored in `ms2_all.spec`, `ms2_all.spec#v`, optional `ms2_all.spec#g`) |

---

## 4. Object Payloads (`Chromatogram` & `Spectrum`)

### 4.1 `Chromatogram` (`features.chrom`)

- **Per-point arrays** (`features.chrom#v` + `#g`):
  - `rt` (`rt@grid` + `features.chrom#g.g`, or `rt@delta`, or `rt`) — retention times in **seconds** (`float64`)
  - `inty` — intensities (`float64`)
- **Common scalar header columns** (`features.chrom`):
  `label`, `rt_unit` (`"sec"`), `file`, `baseline_policy`, `bl`, `feature_start`, `feature_end`, `feature_apex`, `feature_area`, `feature_sanity`, `feature_gaussianity`, `feature_coherence`, `chrom_bl_local`, `chrom_bl_contour`, `chrom_bl_flank`, `chrom_bl_ms1_background`, `chrom_fwhm`, `eic_background_baseline`, `lib_rt`, `mz`, `mz_tol`, `baseline_flank_quantile`, `baseline_contour_floor_factor`.

### 4.2 `Spectrum` (`features.ms2_specs`, `ms2_all.spec`)

- **Per-point arrays** (`#v`, optional `#g`):
  - `mz` (`mz@delta`, `mz@grid` + `#g`, or `mz`) — fragment m/z in **Da** (`float64` or `float32`)
  - `inty` — fragment intensities (`float64` or `float32`)
  - Optional per-point arrays (with `_has_<attr>` mask in header when partial):
    - `weight` (`float64`/`float32`): DIA/ZTScan deconvolution peak probability weight
    - `eic_corr` (`float64`/`float32`): MS1-to-MS2 EIC correlation per fragment
    - `q1_ratio` (`float64`/`float32`): Q1 quadrupole triangle transmission ratio
    - `width`, `prominence`: peak-picking diagnostics
- **Common scalar header columns**:
  `label`, `ms_level` (`2`), `centroided` (`bool`), `precursor_mz` (`float64`), `energy` (`float64`, nullable), `rt` (`float64`, seconds), `bl` (`float64`, nullable), `size` (`int64`), plus any custom scalar or `_json_<attr>` attributes.
