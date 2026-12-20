-- =============================================================================
-- masster `.lib3` Spectral Library SQLite3 Schema (Format v1, MSn v1)
-- =============================================================================
--
-- File header requirements:
--   * Bytes 0..15 : "SQLite format 3\0" (distinguishes .lib3 from legacy HDF5 .lib5)
--   * Bytes 18..19: 0x01, 0x01 (rollback journal mode, NOT WAL 0x02, 0x02)
--                   so readers can open read-only with `?mode=ro&nolock=1`
--                   on CIFS/NFS network filesystems without file locks.
--
-- Writer PRAGMAs (applied when creating the temporary database before fsync + os.replace):
--   PRAGMA journal_mode = OFF;   -- atomic via write-to-.tmp + fsync + os.replace
--   PRAGMA synchronous  = OFF;
--
-- IMPORTANT difference vs `.sample5`/`.study5` v4.0:
--   `meta.value` stores PLAIN UNQUOTED TEXT (e.g. 'lib3', '1'), NOT JSON strings.
-- =============================================================================

CREATE TABLE meta (
    key   TEXT PRIMARY KEY,  -- 'format' ('lib3'), 'version' ('1'), optional 'msn_version' ('1')
    value TEXT               -- plain UTF-8 text (NOT JSON-encoded)
);

-- Standard `lib` schema (mirrors masster.lib.Lib.lib_df minus derived
-- `ms2_start_idx` and `ms2_end_idx`; writers may append extra columns).
CREATE TABLE lib (
    lib_id       INTEGER PRIMARY KEY,  -- unique library entry ID (1-based in MSP imports)
    cmpd_id      INTEGER,              -- compound ID grouping adducts/spectra of one compound
    lib_source   TEXT,                 -- source file / library identifier
    name         TEXT,                 -- compound name
    shortname    TEXT,                 -- short display name
    "class"      TEXT,                 -- chemical class
    smiles       TEXT,                 -- SMILES structure string
    inchi        TEXT,                 -- InChI structure string
    inchikey     TEXT,                 -- InChIKey (indexed)
    formula      TEXT,                 -- neutral molecular formula
    neutral_mass REAL,                 -- neutral monoisotopic mass [Da]
    iso          INTEGER,              -- isotopologue index (0 = monoisotopic)
    adduct       TEXT,                 -- adduct notation (e.g. '[M+H]+', '[M-H]-')
    probability  REAL,                 -- adduct prior probability [0..1]
    stars        INTEGER,              -- curation / quality star rating
    m            REAL,                 -- ion mass with adduct [Da]
    z            INTEGER,              -- signed precursor charge (>0 pos, <0 neg)
    mz           REAL,                 -- precursor m/z [Da]
    rt           REAL,                 -- retention time [seconds]
    quant_group  INTEGER,              -- quantification group or MSn tree_id
    db           TEXT,                 -- external database name
    db_id        TEXT,                 -- external database accession
    activation   TEXT,                 -- fragmentation activation method (e.g. 'CID', 'HCD')
    energy       REAL                  -- collision energy [eV]
);

-- Compact per-entry MS2 fragment peaks (omitted for `lib` rows without fragments).
CREATE TABLE ms2 (
    lib_id INTEGER PRIMARY KEY,  -- FK -> lib.lib_id
    mz     BLOB,                 -- zlib(level=6) of little-endian int32 deltas of round(mz * 1e5)
    inty   BLOB,                 -- uncompressed little-endian int16 of round(inty / base * 32767)
    base   REAL                  -- largest abs(inty) rounded to IEEE-754 float32 precision
);

-- Lookup indexes on `lib` (created when referenced columns exist).
CREATE INDEX IF NOT EXISTS idx_lib_pol_mz
    ON lib((CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END), mz);
CREATE INDEX IF NOT EXISTS idx_lib_z_mz
    ON lib(z, mz);
CREATE INDEX IF NOT EXISTS idx_lib_inchikey
    ON lib(inchikey);

-- =============================================================================
-- Optional Multi-Stage MS^n Table (`msn`, accompanied by meta 'msn_version'='1')
-- Omitted in standard MS2-only `.lib3` files.
-- =============================================================================

CREATE TABLE msn (
    msn_id       INTEGER PRIMARY KEY,  -- unique 1-based MS^n (n >= 2) spectrum ID
    root_lib_id  INTEGER,              -- FK -> lib.lib_id (flattened tree entry in lib/ms2)
    parent_id    INTEGER,              -- FK -> msn.msn_id of parent MS^{n-1} spectrum (NULL for root)
    cmpd_id      INTEGER,              -- compound ID matching lib.cmpd_id
    tree_id      INTEGER,              -- acquisition tree ID matching lib.quant_group
    ms_level     INTEGER,              -- MS stage n >= 2 (2=MS2, 3=MS3, 4=MS4, ...)
    z            INTEGER,              -- signed precursor charge matching lib.z
    precursor_mz REAL,                 -- intact MS1 precursor m/z [Da]
    stage_mz     REAL,                 -- immediate isolated ion m/z at stage n-1 [Da]
    activation   TEXT,                 -- activation method at stage n (e.g. 'HCD', 'CID')
    energy       REAL,                 -- collision energy at stage n [eV]
    msn_mzs      TEXT,                 -- JSON array of precursor m/z path [mz_1, ..., mz_{n-1}]
    msn_energies TEXT,                 -- JSON array of collision energy path [e_2, ..., e_n]
    msn_methods  TEXT,                 -- JSON array of activation method path ["HCD", ...]
    mz           BLOB,                 -- identical peak encoding as ms2.mz
    inty         BLOB,                 -- identical peak encoding as ms2.inty
    base         REAL                  -- identical base intensity as ms2.base
);

CREATE INDEX idx_msn_root   ON msn(root_lib_id);
CREATE INDEX idx_msn_parent ON msn(parent_id);
CREATE INDEX idx_msn_cmpd   ON msn(cmpd_id);

-- =============================================================================
-- Canonical Read Queries
-- =============================================================================

-- 1. Validate format and version:
-- SELECT key, value FROM meta ORDER BY key;

-- 2. Load positive-mode library entries and their MS2 blobs:
-- SELECT * FROM lib WHERE z > 0 ORDER BY lib_id;
-- SELECT lib_id, mz, inty, base
-- FROM ms2
-- WHERE lib_id IN (SELECT lib_id FROM lib WHERE z > 0)
-- ORDER BY lib_id;

-- 3. Indexed precursor m/z range search for one polarity (:pol_sign = 1 pos, -1 neg)
--    (uses `idx_lib_pol_mz`):
-- SELECT *
-- FROM lib
-- WHERE (CASE WHEN z > 0 THEN 1 WHEN z < 0 THEN -1 ELSE 0 END) = :pol_sign
--   AND mz >= :mz_min
--   AND mz <= :mz_max
-- ORDER BY lib_id;

-- 4. Indexed exact-charge + precursor m/z range search (uses `idx_lib_z_mz`):
-- SELECT *
-- FROM lib
-- WHERE z = :z AND mz >= :mz_min AND mz <= :mz_max
-- ORDER BY lib_id;

-- 5. Indexed InChIKey lookup (uses `idx_lib_inchikey`):
-- SELECT * FROM lib WHERE inchikey = :inchikey ORDER BY lib_id;

-- 6. Check whether optional MS^n table is present:
-- SELECT 1 FROM sqlite_master WHERE type = 'table' AND name = 'msn';

-- 7. Fetch all MS^n stages belonging to a flattened library entry (uses `idx_msn_root`):
-- SELECT * FROM msn WHERE root_lib_id = :lib_id ORDER BY ms_level, msn_id;

-- 8. Fetch direct child MS^{n+1} stages of a given MS^n spectrum (uses `idx_msn_parent`):
-- SELECT * FROM msn WHERE parent_id = :msn_id ORDER BY msn_id;
