# BioMart Transcript Dataset Builder

Builds JSON transcript datasets from Ensembl BioMart, combining MANE Select/Plus
Clinical transcripts with clinical gene data from PanelApp and ClinGen.

Three datasets are produced, in dependency order:

| Dataset | Prefix | Content |
|---|---|---|
| `mane` | `mane_` | MANE Select + MANE Plus Clinical transcripts |
| `clinical` | `clinical_` | Genes from PanelApp + ClinGen |
| `transcripts` | *(none)* | **Full dataset**: MANE as base, plus clinical transcripts not already in MANE |

`get_transcripts.py` builds all three. `get_mane.py` and `get_clinical.py` build
their own dataset only.

## Project Structure

```
biomart/
├── get_mane.py           # MANE Select/Plus Clinical transcript datasets
├── get_clinical.py       # Clinical gene datasets (PanelApp + ClinGen)
├── get_transcripts.py    # Full dataset (MANE + clinical, MANE preferred)
├── helper.py             # Shared utilities + robustness layer
├── apybiomart/           # Minimal fork of apybiomart
├── cache/                # Stage cache, one dir per branch
│   ├── mane/
│   ├── clinical/
│   ├── transcripts/
│   └── debug/            # Debug intermediates (never read as cache)
├── data/                 # Published dated datasets + manifest
└── logs/                 # Log files, one per run
```

## Pipeline steps

Cache filenames mirror the pipeline order, and every stage name appears in
`manifest.json`, so a file on disk maps directly to a step.

### MANE — `cache/mane/`

| Step | Cache file | Produces |
|---|---|---|
| 01 | `01_refseq_select.tsv` | RefSeq IDs for MANE Select |
| 02 | `02_mane_select.tsv` | MANE Select exon data |
| 03 | `03_refseq_pc.tsv` | RefSeq IDs for MANE Plus Clinical |
| 04 | `04_mane_plus_clinical.tsv` | MANE Plus Clinical exon data |
| 05 | `05_hg19_refseq.tsv` | HG19 RefSeq mapping |
| 06 | `06_hg19_exons.tsv` | HG19 exon data |
| 07–12 | *(debug only)* | merges, HG38 final, HG19 filter, HG19 final |

### Clinical — `cache/clinical/`

| Step | Cache file | Produces |
|---|---|---|
| 01 | `01_hg38_genes.tsv` | HG38 gene metadata |
| 02 | `02_hg38_exons.tsv` | HG38 exon data |
| 03 | `03_hg19_genes.tsv` | HG19 gene metadata |
| 04 | `04_hg19_exons.tsv` | HG19 exon data |

### Full / merged — `cache/transcripts/`

| Step | Produces |
|---|---|
| 01 | `01_merged_hg38` *(debug)* |
| 02 | `02_merged_hg19` *(debug)* |

## Output format

Every dataset is written as `{prefix}{genome}_{YYYY-MM-DD}.json`. Writes are atomic.
Alongside them, `data/manifest.json` records the run.

```json
{
  "GENE_SYMBOL": {
    "chromosome": "1",
    "strand": 1,
    "5' UTR start": 12345,
    "5' UTR end": 12400,
    "3' UTR start": 67890,
    "3' UTR end": 67950,
    "NM_XXXXX": [
      {
        "exons": [
          {"exon_number": 1, "start": 12345, "end": 12400},
          {"exon_number": 2, "start": 12500, "end": 12600}
        ]
      }
    ]
  }
}
```

`data/manifest.json` records the run: per-stage resolution, genomes requested,
failures and overall status.

### Retention

Retention is purely a **count**, never an age. After a new dataset has been
built and published:

- the newest `MAX_DATASETS` (5) files of each dataset family are kept —
  `mane_hg38` and `clinical_hg38` are separate families, so each keeps its own 5;
- the newest `MAX_LOGS` (5) log files of each family are kept:
  `logs/full_hg38_*.log`, `logs/live_dataset_*.log`, etc.

Older files of the same family are deleted. Retention only runs once a publish
has happened, so a failed run never prunes anything.

### Cached stage data

Cached BioMart stages have **no age limit**: if the live query cannot supply
usable data, the newest cached stage is used regardless of how old it is, and
the stage is reported as `stale` in the manifest. There is no expiry that
discards usable cached data.

## Modules

| Module | Role | Entry point |
|---|---|---|
| `get_mane.py` | MANE Select + Plus Clinical datasets | `build_mane(genome, path, debug, cache_dir, chromosomes, min_gene_gate)` |
| `get_clinical.py` | PanelApp + ClinGen clinical datasets | `build_clinical(genome, path, panel_files, clingen_file, debug, cache_dir)` |
| `get_transcripts.py` | Full dataset: MANE + clinical merged | `build_transcripts(genome, path, debug, cache_dir, mane_cache_dir, clinical_cache_dir)` |
| `helper.py` | Shared utilities + robustness layer | see below |

Key `helper.py` functions:

- `load_or_query()` — atomic cache read/write with stage accounting
- `domain_is_healthy()` / `query_domain()` — BioMart domain probe and retry
- `query_with_timeout()` — wall-clock timeout wrapper around the fork
- `stages_available()` — required-stage check before publishing
- `validate_hgnc()` — fill/validate HGNC IDs and symbols from RefSeq
- `sort()` / `exon_number()` — ordering and 5'→3' exon numbering (strand-aware)
- `df_to_json()` / `generate_json()` — JSON build plus atomic dated publish,
  sanity gates, retention and manifest
- `prune_datasets()` / `prune_logs()` — count-based retention, newest N per family
- `run_lock()` — exclusive run lock

## Failure behaviour

The design goal is **rebuild the dataset, or leave the existing one untouched**.

- **Atomic writes everywhere.** Cache files, dated datasets and the manifest are
  written to a temp file then `os.replace`d. A crash mid-write can never leave a
  truncated file that a later run trusts.
- **Dated-only output.** Nothing is ever written to an undated name, so a new
  dataset can never clobber an existing one; superseded files are removed only by
  count-based retention, and only after a successful publish.
- **Per-genome isolation.** A failing genome is recorded and neither blocks the
  other genome nor overwrites its own previous output.
- **No cache expiry.** A cached stage is reused whenever the live query cannot
  supply usable data, however old it is, and is reported as `stale`.
- **Sanity gates.** Gene counts must meet `MIN_GENES_MANE` / `MIN_GENES_CLINICAL`
  before a dataset is published.
- **Only requested genomes count.** A genome that was not asked for is neither
  published nor recorded as a failure.
- **Run lock.** An exclusive `flock` on `<path>/.biomart.lock` makes an
  overlapping run abort immediately instead of racing on the cache.
- **Non-zero exit on failure.** `main()` exits `0` only when every requested
  dataset published cleanly.
- **Delimited runs in the log.** Several runs can share one log file on the same
  day (`logs/<name>_<date>.log`). Each run writes a `log_header` block
  (stage, genome, data dir, cache dirs, pid) and a `log_footer` block (duration,
  end time, success), so an aborted run can always be told apart from the one that
  published.

## BioMart transport

Queries are wrapped in `helper.py`.

- **Domain health probe.** Each configured HG38 domain is checked against the mart
  registry before use. MANE HG38 queries now use
  `jun2026.archive.ensembl.org`, the final legacy Ensembl 116 archive (June 2026).
  The former `www`, `useast`, and `asia` sites are retired and intentionally not
  queried. GRCh37/HG19 still uses the `grch37` domain independently.
- **Legacy archive scope.** Ensembl discontinued BioMart in 2026 and moved no
  replacement data-mining API to the new `ensembl.org` platform. The June 2026
  archive is therefore pinned for MANE HG38 builds and remains available for
  approximately three years.
- **Timeout + retries.** Every attempt runs with a wall-clock timeout
  (`QUERY_TIMEOUT`, default 900 s) and is retried with backoff. The timeout is a
  hang guard: the clinical HG38 exon query returns ~0.5 M rows per chromosome, so
  a chunk legitimately takes minutes.
- **Payload validation.** A response is rejected unless it has data, contains no
  HTML artifacts and exposes the columns the query asked for. This catches
  truncated responses that would otherwise parse into a plausible-looking but
  wrong DataFrame.
- **Request pacing.** `QUERY_PAUSE` (8 s) spaces requests out. GRCh37 *rate-limits*:
  rapid back-to-back queries are answered with an HTTP 200 stub of ~2.5 KB carrying
  no data, or an HTTP 504. Pacing is what keeps responses real.
- **Chunking + per-chromosome retries.** Exon queries are split; HG19 (GRCh37) is
  queried one chromosome at a time, and each chromosome is retried up to
  `HG19_FETCH_ATTEMPTS` (6) times with backoff, because the throttled stub is a
  valid-looking response rather than an exception.
- **Completeness gate.** A whole-genome fetch is only accepted when every requested
  chromosome is present. `missing_chromosomes()` is checked on the live result *and*
  on any cached fallback, so a partial dataset can never be published — this is what
  catches chromosomes silently dropped by throttling.

## Cache system

- One cache root per branch (`cache/mane`, `cache/clinical`,
  `cache/transcripts`), so MANE and clinical stages are fetched once and reused by
  `get_transcripts.py` rather than downloaded twice.
- Debug output lives in `cache/debug/<branch>/<step>/`, deliberately **outside**
  the directories `load_or_query` reads, so an intermediate can never be mistaken
  for a stage result. Enable with `--debug`.
- Stage resolution is recorded per stage as `fresh` (live), `stale` (served
  from cache) or `missing` (nothing usable), and written into the manifest.

## Dependencies

### External packages
- **pandas** — DataFrame operations, merging, grouping, filtering
- **numpy** — numeric operations, NaN handling
- **requests** — ClinGen GCEP download and BioMart domain health probe

### Internal components (production library)
- **apybiomart** — local minimal fork; BioMart queries via `query()`
- **log** — shared logging (`shared_log.Logging`)
- **hgnc** — HGNC ID ↔ symbol mapping via `hgnc_mapper.HGNCMapper()`
- **panelapp** — PanelApp panel downloads (optional; a failure only warns)

`hgnc.hgnc_mapper` self-manages its reference data (network check + mtime-stamped
local cache) and its lifecycle is owned by that component. Point `HGNC_DATA_DIR`
at a writable, pre-seeded directory when the network is unavailable.

## apybiomart fork

Kept intentionally minimal and **not to be refactored**:

- multi-domain query support (which is what makes the HG19/GRCh37 search possible)
- the connectivity-check URL fix for
  [issue #131](https://github.com/robertopreste/apybiomart/issues/131)

All robustness work (timeouts, retries, validation, atomic cache writes,
publishing) lives in `helper.py` and wraps this fork.

### About apybiomart

apybiomart provides both asynchronous and synchronous interfaces to BioMart:

- **`aquery()`** - Asynchronous query function for scheduling multiple queries
- **`query()`** - Synchronous query function for exploratory queries (used in this project)
- **Discovery functions**:
  - `find_marts()` - List available marts
  - `find_datasets()` - List datasets for a specific mart
  - `find_attributes()` - List available attributes
  - `find_filters()` - List available filters

**External Links:**

- Documentation: https://apybiomart.readthedocs.io
- GitHub repo: https://github.com/robertopreste/apybiomart

## CLI reference

```
python _biomart_run.py <script> [options]

  --genome {hg19,hg38,both}   Which genome(s) to build (default: both)
  --path DIR                  Dataset output directory (default: data)
  --log_name NAME             Also write logs/NAME_<date>.log
  --debug                     Write intermediate TSVs to cache/debug/
```

| Script | Builds |
|---|---|
| `get_mane.py` | `mane_hg38` / `mane_hg19` |
| `get_clinical.py` | `clinical_hg38` / `clinical_hg19` |
| `get_transcripts.py` | all of the above, plus `hg38` / `hg19` (full dataset) |

### Examples

```bash
# Full HG38 dataset (mane + clinical + transcripts)
python _biomart_run.py get_transcripts.py --genome hg38 --log_name full_hg38

# Full dataset for both genomes, with debug intermediates
python _biomart_run.py get_transcripts.py --genome both --debug

# MANE only
python _biomart_run.py get_mane.py --genome hg38

# Clinical only
python _biomart_run.py get_clinical.py --genome hg38
```

## Configuration

Per-module constants:

- **DATASET** — BioMart dataset (`hsapiens_gene_ensembl`)
- **DOMAINS_HG38** — HG38 domain list (`["jun2026.archive"]`), pinned to final
  legacy Ensembl 116 archive; former public domains are retired
- **DOMAIN_HG19** — HG19 domain (`"grch37"`)
- **CHROMOSOMES** — chromosomes to query (1–22, X, Y, MT)
- **CACHE_DIR** — per-branch cache directory

Robustness constants in `helper.py`:

| Constant | Meaning |
|---|---|
| `PROJECT_ROOT` / `DATA_DIR` / `CACHE_ROOT` / `DEBUG_DIR` / `LOG_DIR` | absolute paths (cwd-independent) |
| `MAX_DATASETS` | newest dated datasets retained per family (5) |
| `MAX_LOGS` | newest log files retained per family (5) |
| `QUERY_TIMEOUT` / `QUERY_RETRIES` / `QUERY_BACKOFF` | hang guard (s), attempts, backoff base (s) |
| `QUERY_PAUSE` | minimum spacing between BioMart requests, in seconds (8) |
| `HG19_FETCH_ATTEMPTS` | per-chromosome retries for the throttled GRCh37 endpoint (6) |
| `MIN_GENES_MANE` / `MIN_GENES_CLINICAL` | pre-publish sanity gate thresholds |
| `MANIFEST_NAME` / `LOCK_NAME` | `manifest.json` / `.biomart.lock` |

## Data sources

- **MANE Select / Plus Clinical** — NCBI/Ensembl collaborative reference transcripts
- **PanelApp** — gene panels for clinical interpretation (UK Genomics England)
- **ClinGen** — gene-disease validity (GCEP)

## License

MIT
