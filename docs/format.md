# Binary Format

A `.gpk` archive is a **single file**: `FileHeader`, then appended sections, a MetaBundle directory, the TOC and a 128-byte `TailLocator` at end of file. Sections can be appended without rewriting existing data; the TOC is rewritten with each generation and the TailLocator points to the current one. Multipart sets (used for very large or distributed builds) are directories containing one or more `part_*.gpk` files. `ArchiveSetReader` opens them as one archive. `build -o mydb` writes `mydb.gpk`.

> **On-disk form.** Builders write one `.gpk` file (`src/builder.cpp`, since 440fea5) and `ArchiveReader` memory-maps that file. The 1.0.0 changelog described a directory of section files plus `toc.bin`; current code does not produce that layout.

---

## File layout

<div class="fmt-box">
  <div class="fmt-row">
    <span class="fmt-name">FileHeader<span class="fmt-sub">magic · version · UUID · created_ts · flags · endian_abi_tag · build_params_hash · generation · shard-set identity · dir back-anchor</span></span>
    <span class="fmt-size">256 B</span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">SHRD × N<span class="fmt-sub">compressed genome shards; each generation appended, old shards untouched</span></span>
    <span class="fmt-size">variable</span>
  </div>
  <div class="fmt-row divider">
    <span class="fmt-name">CATL<span class="fmt-sub">columnar genome metadata (SoA, sorted by oph_fingerprint)</span></span>
    <span class="fmt-desc"></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">GIDX<span class="fmt-sub">genome_id → (section_id, dir_index, catl_row)</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">ACCX<span class="fmt-sub">FNV-1a hash table: accession → genome_id</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">CIDX<span class="fmt-sub">sorted (FNV-1a-64(contig), genome_id) array</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">TAXN<span class="fmt-sub">FNV-1a hash table: accession → lineage string</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">TXDB<span class="fmt-sub">full taxonomy tree (taxid/parent/rank/name + acc→taxid)</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">SKCH<span class="fmt-sub">OPH (one-permutation hash) sketches: V4 seekable, dual-seed, multi-k</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name" style="font-style:italic;font-weight:400">KMRX<span class="fmt-sub">optional float[n × 136] L2-normalised k=4 tetranucleotide profiles (library-only)</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">TOMB<span class="fmt-sub">tombstone records for soft-deleted genomes</span></span>
  </div>
  <div class="fmt-row divider">
    <span class="fmt-name">TOC<span class="fmt-sub">SectionDesc[] (raw, uncompressed), one record per section</span></span>
  </div>
  <div class="fmt-row">
    <span class="fmt-name">TailLocator<span class="fmt-sub">fixed footer at EOF, points to TOC offset and MetaBundle</span></span>
    <span class="fmt-size">128 B</span>
  </div>
</div>

---

## Section types

| Magic | Name | Description |
|-------|------|-------------|
| `SHRD` | Shard | Compressed genome blobs and directory |
| `CATL` | Catalog | Columnar genome metadata (SoA, sorted by oph) |
| `GIDX` | Genome index | genome_id to (section_id, dir_index, catl_row) |
| `ACCX` | Accession index | FNV-1a hash table: accession string to genome_id |
| `CIDX` | Contig index | Sorted (FNV-1a-64(contig_acc), genome_id) array |
| `TAXN` | Taxonomy strings | FNV-1a hash table: accession to lineage string |
| `TXDB` | Taxonomy tree | Parsed taxid/parent/rank/name nodes + acc-to-taxid table |
| `SKCH` | OPH sketches | One-permutation hash signatures (V4 seekable; dual-seed; multi-k) |
| `KMRX` | K-mer profiles | *Library-only.* float[n × 136] L2-normalised k=4 tetranucleotide frequencies |
| `TOMB` | Tombstone | Soft-deleted genome_id records |
| `TOCB` | TOC block | `TocHeader` + `SectionDesc[]` directory |
| `BPRM` | Build parameters | Self-describing build parameters, one per archive; its `params_hash` is mirrored in `FileHeader.build_params_hash` |
| `GSTX` | Genus sketch stats | Per-genus consensus sketch, p90 distance and TNF centroid |
| `GCOV` | Genus covariance | Per-genus biological covariance (whitening basis + calibrated quantiles) |
| `FCOV` | Family covariance | Same layout as GCOV, keyed by family hash |
| `FMHR` | FracMinHash reference | Per-genus FracMinHash reference sketches (k=21, c=125) |
| `CORE` | Prevalence cores | Per-genus conserved aamer cores (content-hashed models) |
| `PCOR` | Dense aamer reference | `SEC_PCORE`: every aamer per genus with u8 prevalence; supersedes CORE for small-contig detection |
| `GAMI` | Aamer multiplicity | Global aamer multiplicity index (blocked Bloom of rare aamers), precomputed at build time |
| `QCOL` | Intrinsic quality | Columnar genopack-computed quality |
| `XQAL` | External quality | Columnar external quality (CheckM2, anvi'o, …) ingested with `genopack ingest` |
| `CQAL` | Calibrated quality | Columnar calibrated quality (excluded from derivation) |
| `PROF` | Profiles | Named, content-hashed reporting/fusion profiles (`genopack profile`) |
| `QCTG` | Per-contig quality | `SEC_QCONTIG`: which contigs drive a genome's score (`genopack qcontig`) |
| `QUAL` | Legacy quality | Flat per-genome quality records; superseded by the QCOL/XQAL/CQAL columnar store |

---

## `FileHeader`: 256 bytes

Offsets 0..39 are byte-identical to the older GPK2 header (magic/version/uuid/created_at/flags). The former GPK2 `reserved[88]` region now holds named GPK3 fields followed by a smaller reserved tail. A `static_assert(sizeof(FileHeader) == 256)` enforces the size.

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 4 B | `magic` | `GPK3` (`0x334B5047`) |
| 4 | 2 B | `version_major` | Breaking format change (`FORMAT_MAJOR` = `3`) |
| 6 | 2 B | `version_minor` | Backward-compatible extension (current: `0`) |
| 8 | 8 B | `file_uuid_lo` | Archive UUID low 64 bits (stable across generations) |
| 16 | 8 B | `file_uuid_hi` | Archive UUID high 64 bits |
| 24 | 8 B | `created_at_unix` | Unix timestamp of initial build |
| 32 | 8 B | `flags` | Header flags; bit 0 = `FH_FLAG_STATS_STALE` (derived genus/quality sections dropped by merge) |
| 40 | 8 B | `endian_abi_tag` | `== ENDIAN_ABI_TAG` byte-order / ABI canary |
| 48 | 8 B | `build_params_hash` | BPRM `params_hash` (cross-section param link) |
| 56 | 8 B | `generation` | Durable generation, bumped on each seal |
| 64 | 8 B | `shard_set_uuid_lo` | Shard-set identity low 64 bits |
| 72 | 8 B | `shard_set_uuid_hi` | Shard-set identity high 64 bits |
| 80 | 4 B | `shard_id` | Durable shard id, assigned at first seal |
| 84 | 4 B | `_pad0` | |
| 88 | 8 B | `dir_back_offset` | Header-side anchor → directory (torn-tail recovery) |
| 96 | 8 B | `dir_back_size` | Directory byte size |
| 104 | 16 B | `dir_back_xxh128` | Directory content hash |
| 120 | 8 B | `dir_back_generation` | Front/back agreement check |
| 128 | 128 B | _reserved_ | Zero-padded to 256 |

> **Note:** `generation` is present in **both** `FileHeader` (offset 56, durable) and `TocHeader`.

---

## Shard section (`SHRD`)

<div class="fmt-box">
  <div class="fmt-row parent">
    <div class="fmt-header">
      <span class="fmt-name">SHRD</span>
      <span class="fmt-size">variable</span>
    </div>
    <div class="fmt-box">
      <div class="fmt-row">
        <span class="fmt-name">ShardHeader<span class="fmt-sub">magic · shard_id · n_genomes · codec · dict_size<br>dir_offset · dict_offset · blob_area_offset · checkpoint_offset</span></span>
        <span class="fmt-size">128 B</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name">GenomeDirEntry[n_genomes]<span class="fmt-sub">genome_id · oph_fingerprint · blob_offset · blob_len_cmp · blob_len_raw<br>checkpoint_idx · n_checkpoints; sorted by oph_fingerprint</span></span>
        <span class="fmt-size">64 B × n</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name" style="font-style:italic;font-weight:400">zstd dictionary<span class="fmt-sub">optional; ZSTD_DICT and REF_DICT codecs only</span></span>
        <span class="fmt-size">dict_size B</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name">Blob area<span class="fmt-sub">blob[0] · blob[1] · ...; each independently decompressible</span></span>
        <span class="fmt-size">variable</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name" style="font-style:italic;font-weight:400">CheckpointEntry[]<span class="fmt-sub">optional; symbol_offset · block_offset · enables sub-genome slice</span></span>
        <span class="fmt-size">16 B × n</span>
      </div>
    </div>
  </div>
</div>

Genomes are sorted by `oph_fingerprint` within each shard. Nearby OPH values indicate similar k-mer content, maximising zstd LDM reuse and shared dictionary effectiveness.

### `ShardHeader`: 128 bytes

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 4 B | `magic` | `SHRD` |
| 4 | 2 B | `version` | |
| 6 | 2 B | `flags` | |
| 8 | 4 B | `shard_id` | Unique shard identifier |
| 12 | 4 B | `cluster_id` | Cluster this shard belongs to |
| 16 | 4 B | `n_genomes` | Total genomes (including deleted) |
| 20 | 4 B | `n_deleted` | Soft-deleted genome count |
| 24 | 4 B | `codec` | Compression codec (see table below) |
| 28 | 4 B | `dict_size` | Dictionary size in bytes (0 if none) |
| 32 | 8 B | `genome_dir_offset` | Byte offset of `GenomeDirEntry[]` from section start |
| 40 | 8 B | `dict_offset` | Byte offset of zstd dictionary from section start |
| 48 | 8 B | `blob_area_offset` | Byte offset of blob area from section start |
| 56 | 8 B | `checkpoint_area_offset` | Byte offset of `CheckpointEntry[]` from section start (0 if none) |
| 64 | 8 B | `checkpoint_count` | Total `CheckpointEntry` records in shard |
| 72 | 8 B | `shard_raw_bp` | Total uncompressed genome bytes |
| 80 | 8 B | `shard_compressed_bytes` | Total compressed bytes |
| 88 | 16 B | `checksum` | |
| 104 | 24 B | _reserved_ | Zero-padded |

### `GenomeDirEntry`: 64 bytes each

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 8 B | `genome_id` | |
| 8 | 8 B | `oph_fingerprint` | Order-preserving hash; entries sorted by this value |
| 16 | 8 B | `blob_offset` | Byte offset of compressed blob from blob area start |
| 24 | 4 B | `blob_len_cmp` | Compressed size in bytes |
| 28 | 4 B | `blob_len_raw` | Uncompressed size in bytes |
| 32 | 4 B | `checkpoint_idx` | Index into `CheckpointEntry[]` for first checkpoint |
| 36 | 4 B | `n_checkpoints` | Number of checkpoints (0 if slice not needed) |
| 40 | 4 B | `flags` | |
| 44 | 4 B | `meta_row_id` | Row index in logical catalog |
| 48 | 16 B | _reserved_ | |

### `CheckpointEntry`: 16 bytes each (optional)

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 8 B | `symbol_offset` | Base position (0-indexed) within the decompressed genome |
| 8 | 4 B | `block_offset` | Byte offset within the **decompressed** blob where this checkpoint's content starts |
| 12 | 4 B | _pad_ | |

### Codec values

| Value | Name | Description |
|-------|------|-------------|
| 0 | `PLAIN` | Each blob is independent zstd |
| 1 | `ZSTD_DICT` | Shared dictionary trained on first N genomes |
| 2 | `REF_DICT` | First genome used as reference content dictionary |
| 3 | `DELTA` | Non-reference blobs zstd-compressed with `refPrefix` from genome 0 |
| 4 | `MEM_DELTA` | Seed with k=31 k-mers; store MEM list + zstd verbatim residue |

---

## Catalog section (`CATL`)

<div class="fmt-box">
  <div class="fmt-row parent">
    <div class="fmt-header">
      <span class="fmt-name">CATL</span>
      <span class="fmt-size">variable</span>
    </div>
    <div class="fmt-box">
      <div class="fmt-row">
        <span class="fmt-name">CatlHeader<span class="fmt-sub">magic · n_rows · n_groups · stats_offset · rows_offset</span></span>
        <span class="fmt-size">32 B</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name">RowGroupStatsV2[n_groups]<span class="fmt-sub">min/max oph · min/max completeness · min/max genome_length<br>enables predicate pushdown to skip entire groups without row scan</span></span>
        <span class="fmt-size">72 B × n</span>
      </div>
      <div class="fmt-row">
        <span class="fmt-name">GenomeMeta[n_rows]<span class="fmt-sub">sorted by oph_fingerprint</span></span>
        <span class="fmt-size">72 B × n</span>
      </div>
    </div>
  </div>
</div>

Multiple CATL fragments (one per generation) are merged by `MergedCatalogReader` at read time; newer fragments take precedence on duplicate `genome_id`.

### `CatlHeader`: 32 bytes

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 4 B | `magic` | `CATL` |
| 4 | 4 B | `n_rows` | Total number of `GenomeMeta` rows |
| 8 | 4 B | `n_groups` | Number of row groups |
| 12 | 4 B | `row_group_size` | Rows per group (default 32768) |
| 16 | 8 B | `stats_offset` | Byte offset of `RowGroupStatsV2[]` from section start |
| 24 | 8 B | `rows_offset` | Byte offset of `GenomeMeta[]` from section start |

### `RowGroupStatsV2`: 72 bytes each

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 4 B | `first_row` | First row index in this group |
| 4 | 4 B | `last_row` | Last row index (inclusive) |
| 8 | 4 B | `live_count` | Non-deleted rows in this group |
| 12 | 4 B | _pad_ | |
| 16 | 8 B | `oph_min` | |
| 24 | 8 B | `oph_max` | |
| 32 | 8 B | `genome_length_min` | |
| 40 | 8 B | `genome_length_max` | |
| 48 | 2 B | `completeness_min` | Fixed-point × 10 (e.g. 987 = 98.7%) |
| 50 | 2 B | `completeness_max` | |
| 52 | 2 B | `contamination_min` | Fixed-point × 10 |
| 54 | 2 B | `contamination_max` | |
| 56 | 4 B | `flags_any` | OR of all `GenomeMeta.flags` in group |
| 60 | 12 B | _reserved_ | |

### `GenomeMeta`: 72 bytes each

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 8 B | `genome_id` | |
| 8 | 4 B | `genome_type` | `GenomeType` enum (0 in legacy archives) |
| 12 | 4 B | `shard_id` | Which shard holds this genome |
| 16 | 8 B | `genome_length` | Total assembly length in bp |
| 24 | 4 B | `n_contigs` | |
| 28 | 2 B | `gc_pct_x100` | GC% × 100 (e.g. 5234 = 52.34%) |
| 30 | 2 B | `completeness_x10` | CheckM completeness × 10 (e.g. 987 = 98.7%) |
| 32 | 2 B | `contamination_x10` | CheckM contamination × 10 |
| 34 | 6 B | _pad_ | Compiler-inserted alignment padding |
| 40 | 8 B | `oph_fingerprint` | MinHash minimum (k=21); locality-sensitive sort key |
| 48 | 8 B | `blob_offset` | |
| 56 | 4 B | `blob_len_cmp` | |
| 60 | 4 B | `blob_len_raw` | |
| 64 | 4 B | `date_added` | Days since 2024-01-01 |
| 68 | 4 B | `flags` | Bit 0: deleted; bit 1: delta-encoded blob |

---

## Genome index (`GIDX`)

A flat array of fixed-size records sorted by `genome_id`, enabling O(log n) binary search. Each record maps:

```
genome_id  ->  (section_id, dir_index, catl_row_index)
```

`section_id` is resolved via the TOC to find the shard's file offset. `dir_index` is the entry's position in `GenomeDirEntry[]`. `catl_row_index` is the row in the merged catalog.

---

## TOC and TailLocator

The TOC is an uncompressed array of `SectionDesc` records written directly after a `TocHeader`.

### `SectionDesc`: 112 bytes

Offsets 0..79 are byte-identical to the older GPK2 descriptor; the three GPK3 fields (`derivation_hash`, `semantic_schema_hash`, `header_size`) are appended. A `static_assert(sizeof(SectionDesc) == 112)` enforces the size.

```cpp
struct SectionDesc {
    uint32_t type;                  // section magic (e.g. SEC_SHRD)
    uint16_t version;               // per-section schema version (enforced)
    uint16_t flags;
    uint64_t section_id;            // unique, monotonically increasing
    uint64_t file_offset;           // bounds-checked at directory load
    uint64_t compressed_size;
    uint64_t uncompressed_size;
    uint64_t item_count;            // genomes in a shard, rows in a catalog, etc.
    uint64_t aux0;                  // type-specific (shard_id for SHRD)
    uint64_t aux1;
    uint8_t  checksum[16];          // content_xxh128
    // ── GPK3 fields ──
    uint64_t derivation_hash;       // content-addressed reuse key; 0 = SOURCE/unset
    uint64_t semantic_schema_hash;  // ordering/hash/collation identity; 0 = unset
    uint16_t header_size;           // section preamble size (tolerate growth); 0 = legacy
    uint8_t  reserved2[14];         // pad to 112
};
```

### `TailLocator`: 128 bytes

Offsets 0..63 are byte-identical to GPK2; GPK3 appends the file UUID and a directory hash. A `static_assert(sizeof(TailLocator) == 128)` enforces the size.

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 4 B | `magic` | `GPKT` (`0x544B5047`) |
| 4 | 2 B | `version` | |
| 6 | 2 B | `flags` | |
| 8 | 8 B | `toc_offset` | Byte offset of the TOC |
| 16 | 8 B | `toc_size` | TOC byte size |
| 24 | 8 B | `generation` | |
| 32 | 16 B | `toc_checksum` | |
| 48 | 8 B | `meta_bundle_offset` | Stored in `reserved[0..7]`; 0 = no MetaBundle |
| 56 | 8 B | `meta_bundle_size` | Stored in `reserved[8..15]`; 0 = no MetaBundle |
| 64 | 16 B | `file_uuid_lo/hi` | Cross-check against `FileHeader` UUID |
| 80 | 16 B | `directory_xxh128` | Aggregate hash of the directory |
| 96 | 32 B | _reserved_ | Zero-padded to 128 |

### MetaBundle: embedded section directory

Written just before the TOC and pointed to by the TailLocator. One read of `[meta_bundle_offset, +meta_bundle_size)` returns the full section directory, so readers never page-fault near the end of a multi-TB mmap to find sections.

- **`MetaHeader` (128 B):** magic `GMET` (`0x54454D47`), version 1, `n_sections`, `generation`, archive UUID, live/total genome counts, catalog/accession/tombstone root section ids, XXH128 of the bundle.
- **`MetaTrailer` (32 B):** magic `0x6C617274` (`"tral"`), `n_sections`, `generation`; a mirror anchor.

### Open sequence

1. `pread` the final 128 bytes: the `TailLocator`; reject if magic is not `GPKT`.
2. If `meta_bundle_offset` and `meta_bundle_size` are non-zero, `pread` the MetaBundle and take the directory from it (fast path).
3. Otherwise (legacy archive), `pread` the raw TOC at `toc_offset`; `genopack reindex` adds a MetaBundle.
4. Bounds-check every `SectionDesc` against the file size.
5. `pread` every CATL, ACCX, GIDX, QCOL and TAXN section in 8 MB chunks, so the page cache holds them before the readers walk them. The mmap is `MADV_RANDOM`, so faulting these in costs one read per page, which took 10-35 s per pack open over NFS.
6. Open sections from the mmap; other sections stay lazy.

---

## Versioning

| Field | Description |
|-------|-------------|
| `FileHeader.version_major` | Breaking format change |
| `FileHeader.version_minor` | Backward-compatible extension |
| `TocHeader.generation` | Monotonically incremented on each `add`/`rm`/`repack` |
| `SectionDesc.version` | Per-section format version (e.g. shard v4 added checkpoints) |

---

## KMRX section

Stores L2-normalised k=4 canonical tetranucleotide frequency vectors (136 dimensions; reverse-complement collapsing reduces unique k-mers from 256 to 136).

| Offset | Size | Field | Description |
|--------|------|-------|-------------|
| 0 | 32 B | `KmrxHeader` | magic, n_genomes, k (=4), n_features (=136), index_offset, data_offset |
| 32 | n × 8 B | `genome_ids[n]` | Sorted ascending; binary search for O(log n) lookup |
| 32 + n×8 | n × 544 B | `profiles[n][136]` | Parallel to `genome_ids`; stored uncompressed |

---

## SKCH section (V4 seekable)

Stores one-permutation-hash (OPH) MinHash signatures used for Jaccard estimation. V4 is dual-seed (two parallel sketches per genome at independent seeds) and supports multiple k-mer sizes in a single section. Its zstd-compressed seekable frames let a reader stream one frame without decompressing the whole section.

> Backward compatibility: V1/V2/V3 archives are **rejected** by current readers. Use `genopack reindex --skch --force` to rebuild SKCH on legacy archives.

### Header constants

| Constant | Value | Meaning |
|---|---|---|
| `SKCH_V4_MAGIC` | `'SKC4'` (`0x34434B53`) | Section magic |
| `SKCH_V4_FRAME_SIZE` | `16384` | Genomes per frame (last frame may be shorter) |
| `seed1` (default) | `42` | Primary OPH seed |
| `seed2` (default) | `43` | Dual seed (independent second sketch, **not** a densification seed) |

### `SkchSeekHdr`: 96 bytes

| Offset | Size | Field | Description |
|---|---|---|---|
| 0   | 4 B  | `magic`         | `SKCH_V4_MAGIC` |
| 4   | 4 B  | `n_frames`      | Number of zstd frames |
| 8   | 4 B  | `frame_size`    | Genomes per frame (16 384 by default) |
| 12  | 4 B  | `n_genomes`     | Total genomes covered |
| 16  | 4 B  | `sketch_size`   | OPH bins per signature |
| 20  | 4 B  | `n_kmer_sizes`  | Number of k values stored (≤ 8) |
| 24  | 32 B | `kmer_sizes[8]` | Sorted ascending; tail zero-padded |
| 56  | 4 B  | `syncmer_s`     | Open-syncmer prefilter `s` (0 = disabled) |
| 60  | 4 B  | `mask_words`    | `ceil(sketch_size / 64)` |
| 64  | 8 B  | `seed1`         | Primary seed |
| 72  | 8 B  | `seed2`         | Dual seed |
| 80  | 16 B | _reserved_      | Zero-padded |

### `SkchFrameDesc`: 16 bytes (× `n_frames`)

| Offset | Size | Field | Description |
|---|---|---|---|
| 0 | 8 B | `data_offset`     | Byte offset to compressed frame from section payload start |
| 8 | 4 B | `compressed_size` | On-disk size of the zstd-compressed frame |
| 12| 4 B | `n_genomes`       | Genomes covered by this frame (≤ `frame_size`) |

### Section payload layout

```
[SkchSeekHdr                                     (96 B)]
[SkchFrameDesc       × n_frames                  (16 B each)]
[uint64_t genome_ids[n_genomes]                          ] ← binary search w/o decompression
[uint64_t genome_lengths[n_genomes]                      ] ← parallel to genome_ids
[Frame 0 .. Frame n_frames-1, independent zstd frames ]
```

Each decompressed frame is **planar by k-mer size**:

```
[uint32_t n_real_bins[n_kmer_sizes × frame_n]]
[uint16_t sigs1      [n_kmer_sizes × frame_n × sketch_size]]   seed = seed1
[uint16_t sigs2      [n_kmer_sizes × frame_n × sketch_size]]   seed = seed2
[uint64_t masks      [n_kmer_sizes × frame_n × mask_words]]
```

`genome_ids[]` is uncompressed, so a reader can binary-search a target genome, compute the frame index, then decompress that frame only.

---

# `.gpd`: Geodesic Derep Archive Format v1

A `.gpd` file is the on-disk artefact produced by [geodesic](https://github.com/genomewalker/geodesic) when it dereplicates a genopack archive set. It is a **single file** (not a directory) and is consumed read-only by genopack via the `DerepView` API. The format can be mmaped, reuses genopack's accession universe verbatim, and detects staleness against the source pack without re-running derep.

## File layout

```
[GpdFileHeader                64 B]
[Section blobs ...] (HDR · ASTR · ASOF · ARMP · RTBL · G2RM · EMBD · [CSTAT])
[TOC                                ]
[GpdTailLocator              16 B   ]
```

All multi-byte integers are little-endian; section payloads are 8-byte aligned (zero padding).

### `GpdFileHeader`: 64 bytes (offset 0)

| Offset | Size | Field | Description |
|---|---|---|---|
| 0  | 4 B  | `magic`        | `'GPDF'` (`0x46445047`) |
| 4  | 2 B  | `format_major` | 1 |
| 6  | 2 B  | `format_minor` | 0 |
| 8  | 8 B  | `toc_offset`   | Byte offset of TOC section |
| 16 | 8 B  | `toc_size`     | TOC byte size |
| 24 | 40 B | _reserved_     | Zero-padded |

### `GpdTailLocator`: 16 bytes (last bytes of file)

| Offset | Size | Field | Description |
|---|---|---|---|
| 0  | 8 B | `toc_offset` | Duplicate of header `toc_offset` (corruption check) |
| 8  | 4 B | `magic`      | `'GPDT'` (`0x54445047`) |
| 12 | 4 B | `crc32`      | crc32 of TOC bytes |

### Section magics

| Magic | Name | Description |
|---|---|---|
| `GHDR` | HDR  | Identity, params, source-part fingerprints (always uncompressed) |
| `GAST` | ASTR | Concatenated accession string pool, ASCIIbetically sorted |
| `GASO` | ASOF | `uint32_t offsets[n_genomes+1]` boundaries into ASTR |
| `GARM` | ARMP | Optional open-addressed accession→ordinal hash map |
| `GRTB` | RTBL | Rep table (one entry per representative) |
| `G2RM` | G2RM | `uint32_t rep_id[n_genomes]` (sentinels: `0xFFFFFFFE` unclustered, `0xFFFFFFFF` tombstoned) |
| `GEMB` | EMBD | Rep-only embedding matrix (default f16 × dim, typically 256) |
| `GCST` | CSTAT| **Reserved / not implemented.** Magic and `has_cstats`/`cstat_offset` slots exist, but the geodesic writer hardcodes `has_cstats = 0` (and `cstat_offset = 0xFFFFFFFF`) and no reader parses it. |
| `GTOC` | TOC  | Section descriptor table |

Sections may be zstd-compressed (`flags & 1`). The reader decompresses them, and the TOC carries both compressed and uncompressed sizes.

### `GpdHeader` (HDR section)

```c
struct GpdHeader {
    uint32_t magic;            // 'GPDH'
    uint16_t format_major;     // 1
    uint16_t format_minor;     // 0
    uint64_t created_at_unix;
    uint8_t  run_id[16];       // UUID v4, unique per derep run
    uint16_t n_parts;          // source pack parts at derep time
    uint16_t embedding_dim;    // typically 256
    uint8_t  embedding_dtype;  // 0=f32, 1=f16
    uint8_t  has_cstats;       // 1 if CSTAT present
    uint8_t  pad0[2];
    uint64_t n_genomes;        // total genomes covered
    uint64_t n_reps;
    uint64_t n_unclustered;
    // followed by:
    //   GpdSourcePart parts[n_parts];
    //   GpdDerepParams params;
};

struct GpdSourcePart {           // 48 bytes
    uint8_t  archive_uuid[16];   // from genopack header
    uint64_t generation;
    uint64_t n_genomes_total;
    uint64_t n_genomes_live;
    uint64_t accession_set_hash; // xxh3-64 of '\n'-joined sorted live accessions
};

struct GpdDerepParams {
    uint8_t  n_kmer_sizes;
    uint8_t  kmer_sizes[7];      // up to 7; tail zero-padded
    uint32_t sketch_size;
    uint64_t sig1_seed;
    uint64_t sig2_seed;
    float    jaccard_thresh;
    uint16_t geodesic_ver_len;
    uint8_t  pad1[2];
    char     geodesic_ver[];     // not null-terminated; padded to 8
};
```

### `accession_set_hash`

The operational identity of a source part: take all **live** (non-tombstoned) accessions, sort ASCIIbetically, join with `\n` (no trailing newline), hash with xxh3-64. Both the writer (geodesic, at derep time) and the reader (genopack `DerepView::check`) compute it the same way.

### Staleness levels

Returned by `DerepView::check(pack)`:

| Level | Trigger |
|---|---|
| `Valid`                      | All parts: same `accession_set_hash`, `archive_uuid`, `generation` |
| `LayoutChangedSameLiveSet`   | Same live accession set, but UUID/generation differs (e.g. repacked) |
| `StaleNewGenomes`            | Pack contains accessions absent from the .gpd |
| `StaleTombstones`            | .gpd contains accessions no longer live in the pack |
| `Mismatch`                   | Structural difference (missing part, etc.) |

### Versioning

`format_major` bumps for incompatible changes; `format_minor` bumps for additive ones (new optional sections). Readers must reject unknown `format_major` and accept higher `format_minor` (ignoring unknown sections).

### SSIG and SCAL version 1

SSIG records are 56 bytes each. They contain a 64-bit native genome ID, a 64-bit total bp count including ambiguous bases, a 64-bit contig count, and the 32-byte whole-contig multiset SHA-256. Numeric fields use the GPK ABI. Each worker can contribute a section. Merging genome ID namespaces rebases SSIG together with the catalog. Native exports resolve the stored IDs through ACCX and omit tombstoned genomes. They fail on incomplete live coverage.

SCAL binds the per-part global canonical mapping to its source directory and provided TSV evidence. Its 112-byte header contains a 32-bit source part, a reserved 32-bit zero, three 32-byte SHA-256 digests (parent directory, identities TSV, canonical TSV) and a 64-bit total source genome count. Identity mappings within this part are implicit. Each explicit override contains a 64-bit native genome ID, 32-bit canonical part, 32-bit accession byte length and the accession bytes. Section item count records the number of overrides. The reader expands self-maps and joins SSIG to provide a complete live-source projection. New sources require a fresh global mapping. Merging independently canonicalized parts into a new part namespace also requires a new global mapping.

The `repack` and `subset` commands reconstruct archives and currently omit SSIG and SCAL. Regenerate or import identity evidence against the resulting archive before consuming it as a source catalogue.
