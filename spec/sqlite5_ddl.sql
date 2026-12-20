-- =============================================================================
-- masster SQLite3 Container Schema (Format v4.0)
-- Applies to both `.sample5` (`format = "masster-sample"`)
-- and `.study5` (`format = "masster-study"`).
-- =============================================================================
--
-- File header requirements:
--   * Bytes 0..15 : "SQLite format 3\0" (distinguishes v4.0 from legacy HDF5)
--   * Bytes 18..19: 0x01, 0x01 (rollback journal mode, NOT WAL 0x02, 0x02)
--                   so readers can open read-only with `?mode=ro&nolock=1`
--                   on CIFS/NFS network filesystems without file locks.
--
-- Writer PRAGMAs (applied when creating the temporary database before atomic rename):
--   PRAGMA page_size = 65536;    -- 64 KiB pages reduce overflow pages for Parquet blobs
--   PRAGMA journal_mode = OFF;   -- atomic via write-to-.tmp + rename
--   PRAGMA synchronous = OFF;
-- =============================================================================

CREATE TABLE meta (
    key   TEXT PRIMARY KEY,  -- e.g. 'format', 'format_version', 'label', 'parameters', 'frame:features'
    value TEXT               -- UTF-8 JSON-encoded value
);

CREATE TABLE blob (
    name  TEXT,              -- frame name ('ms1', 'features', ...) or side-blob ('features.chrom', 'features.chrom#v', 'features.chrom#g')
    part  INTEGER,           -- 0-based partition index within the frame
    lo    REAL,              -- inclusive lower bound of partition key (RT in sec for ms1; sample_id for study features; NULL otherwise)
    hi    REAL,              -- inclusive upper bound of partition key (RT in sec for ms1; sample_id for study features; NULL otherwise)
    nrows INTEGER,           -- row count stored in this Parquet blob
    data  BLOB,              -- zstd-compressed Apache Parquet file payload
    PRIMARY KEY (name, part)
);

-- =============================================================================
-- Canonical Read Queries
-- =============================================================================

-- 1. Read file-level metadata (excluding per-frame descriptors):
-- SELECT key, value
-- FROM meta
-- WHERE key NOT LIKE 'frame:%'
-- ORDER BY key;

-- 2. List all stored frames and their metadata descriptors:
-- SELECT substr(key, 7) AS frame_name, value AS descriptor_json
-- FROM meta
-- WHERE key LIKE 'frame:%'
-- ORDER BY frame_name;

-- 3. Summarize all blobs (part counts, row counts, total payload bytes):
-- SELECT
--     name,
--     COUNT(*)            AS n_parts,
--     SUM(nrows)          AS total_rows,
--     MIN(lo)             AS min_lo,
--     MAX(hi)             AS max_hi,
--     SUM(length(data))   AS total_bytes
-- FROM blob
-- GROUP BY name
-- ORDER BY name;

-- 4. Partial read of `.sample5` MS1 peaks overlapping retention-time window [rt_min, rt_max] (seconds):
-- SELECT part, nrows, data
-- FROM blob
-- WHERE name = 'ms1'
--   AND hi >= :rt_min
--   AND lo <= :rt_max
-- ORDER BY part;

-- 5. Partial read of `.study5` features for a subset of `sample_id` values:
-- SELECT part, nrows, data
-- FROM blob
-- WHERE name = 'features'
--   AND lo IN (:sample_id_1, :sample_id_2)
-- ORDER BY part;

-- 6. Fetch ragged side-blobs for an Object column `<col>` of `<frame>` across selected parts:
-- SELECT name, part, data
-- FROM blob
-- WHERE name IN ('<frame>.<col>', '<frame>.<col>#v', '<frame>.<col>#g')
--   AND part IN (:part_0, :part_1)
-- ORDER BY part, name;
