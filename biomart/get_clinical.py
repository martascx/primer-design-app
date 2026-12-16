# Copyright (c) 2026 Alberto Pessoa
# MIT License - see LICENSE in this directory.

"""Clinical gene dataset builder.
~~~
Fetch clinical genes from PanelApp + ClinGen. Query BioMart for HG38/HG19
gene + exon data. Filter biomart by clinical gene set. Output JSON transcripts.

Pipeline steps (each has a matching cache file under cache/clinical/ and a
debug output under cache/debug/clinical/, so filenames mirror the pipeline
order):

    01_hg38_genes           HG38 gene metadata
    02_hg38_exons           HG38 exon data
    03_hg19_genes           HG19 gene metadata
    04_hg19_exons           HG19 exon data
    (merge + filter steps are in-memory; debug output only when --debug)
    05_merged_genes_exons   genes joined with exons (debug)
    06_hg38_clinical        final HG38 clinical dataset (debug)
    06_hg19_clinical        final HG19 clinical dataset (debug)

Clinical gene sources: PanelApp (optional) + ClinGen GCEP (required).
"""

import argparse
import io
import json
import sys
import time
import traceback
from datetime import datetime
from pathlib import Path

import pandas as pd
import requests

from log import shared_log

# Import apybiomart functions with domain support
from biomart.apybiomart import query

# Import common utilities from helper
from biomart.helper import (
    CACHE_ROOT,
    LOG_DIR,
    DATA_DIR,
    dataset_record,
    LOCK_NAME,
    STAGE_STATE,
    is_valid_biomart_result,
    load_or_query,
    missing_chromosomes,
    query_with_retries,
    QUERY_PAUSE,
    stages_available,
    sort,
    exon_number,
    generate_json,
    validate_hgnc,
    validate_chromosome,
    atomic_write_bytes,
    record_failure,
    REQUESTED_GENOMES,
    reset_run_state,
    set_requested_genomes,
    run_lock,
    run_manifest,
    write_debug_tsv,
)

# Setup & globals
DATASET = "hsapiens_gene_ensembl"
DOMAINS_HG38 = ["www", "useast", "asia"]
DOMAIN_HG19 = "grch37"
CHROMOSOMES = list(map(str, range(1, 23))) + ['X', 'Y', 'MT']
CHROMOSOMES_STRING = ",".join(CHROMOSOMES)

# Cache directory for the clinical branch, one subdirectory per pipeline step.
CACHE_DIR = CACHE_ROOT / "clinical"

# Cache filenames mirror the pipeline steps (see the module docstring).
STEP_HG38_GENES = "01_hg38_genes"
STEP_HG38_EXONS = "02_hg38_exons"
STEP_HG19_GENES = "03_hg19_genes"
STEP_HG19_EXONS = "04_hg19_exons"

# Attempts per HG19 chromosome. The GRCh37 endpoint throttles bursts, so a
# chromosome may need several tries before it returns real data.
HG19_FETCH_ATTEMPTS = 6

# Display names BioMart uses for the columns returned by the exon queries.
EXON_COLUMNS = [
    'Transcript stable ID',
    'Chromosome/scaffold name',
    'Exon region start (bp)',
    'Exon region end (bp)',
    'Strand',
]

# Stage labels grouped by the dataset they feed.
HG38_STAGES = {f"clinical/{STEP_HG38_GENES}", f"clinical/{STEP_HG38_EXONS}"}
HG19_STAGES = {f"clinical/{STEP_HG19_GENES}", f"clinical/{STEP_HG19_EXONS}"}


# ===== GENE SOURCES =====

def get_panelapp_genes(pa_panel_files={}):
    """Fetch HGNC IDs from PanelApp JSON files.

    Args:
        pa_panel_files: Dict mapping country codes to PanelApp JSON file paths.
                       If empty, loads default PanelApp downloader output files.

    Returns:
        set: HGNC IDs extracted from all panels. Empty set if panelapp unavailable.
    """
    if not pa_panel_files:
        try:
            from panelapp import pa_panels
            pa_panel_files = pa_panels.PanelAppDownloader().output_files
        except Exception as exc:  # noqa: BLE001 - PanelApp is optional
            shared_log.logger.warning(f"panelapp unavailable ({exc}); skipping PanelApp genes")
            return set()

    pa_panel_data = {}
    for country, file_path in pa_panel_files.items():
        try:
            with open(file_path, 'r') as f:
                pa_panel_data[country] = json.load(f)
        except Exception as exc:  # noqa: BLE001 - one bad file must not kill the run
            shared_log.logger.warning(f"Could not read PanelApp file {file_path}: {exc}")

    pa_genes = set()
    for country in pa_panel_data:
        for pa_panel in pa_panel_data[country].get('panels', {}):
            panel_data = pa_panel_data[country]['panels'][pa_panel]
            for gene in panel_data.get('genes', []):
                hgnc_id = gene.get('gene_data', {}).get('hgnc_id')
                if hgnc_id:
                    pa_genes.add(hgnc_id)

    shared_log.logger.info(f"Extracted {len(pa_genes)} genes from PanelApp")
    return pa_genes


def _latest_clingen_file():
    """Return the newest cached ClinGen summary CSV, or None.

    Returns:
        pathlib.Path | None: Path of the most recent ClinGen-Gene-Disease-Summary CSV.
    """
    candidates = sorted(DATA_DIR.glob("Clingen-Gene-Disease-Summary-*.csv"))
    if not candidates:
        return None
    return max(candidates, key=lambda item: item.name)


def _read_clingen_csv(source):
    """Parse a ClinGen summary (text or file path) into its HGNC ID set.

    Args:
        source: CSV text, or a path to a cached ClinGen CSV.

    Returns:
        set: HGNC IDs of ClinGen GCEP genes.

    Raises:
        ValueError: If the payload is not a valid ClinGen CSV.
    """
    text = source if isinstance(source, str) and "\n" in source else None
    buffer = io.StringIO(text) if text is not None else source
    processed_data = pd.read_csv(buffer, skiprows=9)
    if processed_data.shape[1] < 10:
        raise ValueError("ClinGen payload has unexpected shape")
    processed_data = processed_data.iloc[:, [0, 1, 6, 9]].copy()
    processed_data.columns = ['gene_symbol', 'hgnc_id', 'classification', 'gcep']
    shared_log.logger.info(f"Extracted {len(processed_data)} ClinGen GCEP genes")
    return set(processed_data['hgnc_id'])


def download_clingen(clingen_file=None):
    """Download/cache ClinGen GCEP genes, with timeout and dated fallback.

    Order: explicit local file -> today's cached file -> live download (validated)
    -> newest earlier dated CSV on disk. HTML/garbage payloads are rejected so
    the clinical build never proceeds on a corrupt source.

    Args:
        clingen_file: Path to ClinGen CSV file. If None, uses a dated filename.

    Returns:
        set: HGNC IDs of ClinGen GCEP genes.

    Raises:
        RuntimeError: If no valid ClinGen source is available.
    """
    if clingen_file is None:
        today = datetime.today().strftime('%Y-%m-%d')
        clingen_file = DATA_DIR / f"Clingen-Gene-Disease-Summary-{today}.csv"
    clingen_file = Path(clingen_file)

    if clingen_file.exists():
        try:
            genes = _read_clingen_csv(clingen_file)
            shared_log.logger.info(f"Loaded ClinGen GCEP data from {clingen_file}")
            return genes
        except Exception as exc:  # noqa: BLE001 - fall through to fallback
            shared_log.logger.warning(f"Cached ClinGen file {clingen_file} unusable: {exc}")

    csv_url = 'https://search.clinicalgenome.org/kb/gene-validity/download'
    try:
        response = requests.get(csv_url, timeout=120)
        response.raise_for_status()
        genes = _read_clingen_csv(response.text)
        atomic_write_bytes(clingen_file, response.text.encode("utf-8"))
        shared_log.logger.info(f"Downloaded ClinGen GCEP data to {clingen_file}")
        return genes
    except Exception as exc:  # noqa: BLE001 - fall back to newest dated file
        shared_log.logger.warning(f"ClinGen download failed: {exc}")

    fallback = _latest_clingen_file()
    if fallback and fallback.resolve() != clingen_file.resolve():
        try:
            genes = _read_clingen_csv(fallback)
            shared_log.logger.warning(f"Using fallback ClinGen source {fallback}")
            return genes
        except Exception as exc:  # noqa: BLE001 - no valid source remains
            shared_log.logger.error(f"Fallback ClinGen file {fallback} unusable: {exc}")

    raise RuntimeError("No valid ClinGen source available")


# ===== BIOMART DATA =====


def biomart_hg38_genes(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch HG38 gene metadata (transcript ID, symbol, HGNC ID).

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Gene metadata with transcript ID, HGNC symbol, HGNC ID, RefSeq mRNA.
                     HGNC IDs formatted as HGNC:[int]. None if all domain queries fail.
    """
    def _query():
        shared_log.logger.info("Retrieving HG38 gene metadata.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
        attributes = [
            "ensembl_transcript_id",
            "hgnc_symbol",
            "hgnc_id",
            "refseq_mrna"
        ]
        
        filters = {"chromosome_name": chroms}

        for domain in DOMAINS_HG38:
            try:
                shared_log.logger.debug(f"Trying HG38 genes with domain: {domain}")
                genes_df = query(attributes, filters, dataset=DATASET, domain=domain)
                shared_log.logger.info(f"Successfully retrieved HG38 genes from domain: {domain}")
                genes_df = validate_hgnc(genes_df, 'RefSeq mRNA ID', validate_refseq_ids=True)
                return genes_df
            except Exception as e:
                shared_log.logger.warning(f"Domain {domain} failed for HG38 genes: {str(e)}")
                continue
        
        raise Exception("Failed to retrieve HG38 genes from all domains")
    
    genes_df = load_or_query(f"{STEP_HG38_GENES}.tsv", _query, cache_dir=cache_dir,
                            stage=f"clinical/{STEP_HG38_GENES}",
                            expected_columns=['HGNC symbol', 'Transcript stable ID', 'RefSeq mRNA ID'])
    return genes_df


def biomart_hg38_exons(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch HG38 exon data - chunked.

    Queries BioMart in chunks of 5 chromosomes to avoid timeouts. Valid chunks
    remain in memory across load_or_query attempts, so retries resume at the
    first missing chunk without treating old per-chunk files as fresh data.
    Returns exon coordinates, UTR bounds, and strand info for all transcripts.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Exon data with transcript ID, chromosome, coordinates, UTRs, strand.
                     Returns None if all chunks fail.
    """
    completed_chunks = {}

    def _query():
        shared_log.logger.info("Retrieving HG38 exon data.")
        attributes = [
            "ensembl_transcript_id",
            "chromosome_name",
            "exon_chrom_start",
            "exon_chrom_end",
            "5_utr_start",
            "5_utr_end",
            "3_utr_start",
            "3_utr_end",
            "strand"
        ]
        
        chunk_size = 5
        dfs = []
        chroms = None
        if chromosome_name:
            chroms = [c.strip() for c in chromosome_name.split(",") if c.strip()]
        else:
            chroms = CHROMOSOMES

        for i in range(0, len(chroms), chunk_size):
            chunk = chroms[i:i + chunk_size]
            chromosome_filter = ",".join(chunk)
            chunk_key = tuple(chunk)

            def _normalize_chunk(frame):
                if frame is not None and 'Chromosome/scaffold name' in frame.columns:
                    frame = frame.copy()
                    frame['Chromosome/scaffold name'] = frame['Chromosome/scaffold name'].apply(validate_chromosome)
                return frame

            def _usable_chunk(frame):
                frame = _normalize_chunk(frame)
                return (
                    is_valid_biomart_result(frame, expected_columns=EXON_COLUMNS)
                    and not missing_chromosomes(frame['Chromosome/scaffold name'], chunk)
                )

            completed_chunk = completed_chunks.get(chunk_key)
            if completed_chunk is not None and _usable_chunk(completed_chunk):
                shared_log.logger.info(f"Reusing completed HG38 exons chunk: {chromosome_filter}")
                dfs.append(completed_chunk.copy())
                continue

            filters = {"chromosome_name": chromosome_filter}

            for domain in DOMAINS_HG38:
                try:
                    shared_log.logger.info(f"Retrieving HG38 exons chunk: {chromosome_filter}")
                    chunk_df = query(attributes, filters, dataset=DATASET, domain=domain)
                    chunk_df = _normalize_chunk(chunk_df)
                    if not _usable_chunk(chunk_df):
                        shared_log.logger.warning(
                            f"Domain {domain} returned an incomplete HG38 exons chunk {chromosome_filter}"
                        )
                        continue
                    completed_chunks[chunk_key] = chunk_df.copy()
                    dfs.append(chunk_df)
                    break
                except Exception as e:
                    shared_log.logger.warning(f"Domain {domain} failed for HG38 exons chunk {chromosome_filter}: {str(e)}")
                    continue
            else:
                shared_log.logger.error(f"Failed to retrieve HG38 exons chunk {chromosome_filter} from all domains")
                return None

        if dfs:
            exons_df = pd.concat(dfs, ignore_index=True)
            cols_to_drop = [col for col in exons_df.columns if '<html>' in col or col.strip() == '']
            if cols_to_drop:
                exons_df = exons_df.drop(columns=cols_to_drop)
            return exons_df
        else:
            shared_log.logger.error("Failed to retrieve any HG38 exon data")
            return None
    
    exons_df = load_or_query(f"{STEP_HG38_EXONS}.tsv", _query, cache_dir=cache_dir,
                             stage=f"clinical/{STEP_HG38_EXONS}",
                             expected_columns=['Transcript stable ID', 'Chromosome/scaffold name', 'Exon region start (bp)'])
    return exons_df


def biomart_hg19_genes(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch HG19 gene metadata (transcript ID, symbol, HGNC ID).

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Gene metadata with transcript ID, HGNC symbol, HGNC ID, RefSeq mRNA.
                     HGNC IDs formatted as HGNC:[int]. None if query fails.
    """
    def _query():
        shared_log.logger.info("Retrieving HG19 gene metadata.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
        attributes = [
            "ensembl_transcript_id",
            "hgnc_symbol",
            "hgnc_id",
            "refseq_mrna"
        ]
        
        filters = {"chromosome_name": chroms}

        genes_df = query(attributes, filters, dataset=DATASET, domain=DOMAIN_HG19)
        genes_df = validate_hgnc(genes_df, 'RefSeq mRNA ID', validate_refseq_ids=True)
        return genes_df
    
    genes_df = load_or_query(f"{STEP_HG19_GENES}.tsv", _query, cache_dir=cache_dir,
                            stage=f"clinical/{STEP_HG19_GENES}",
                            expected_columns=['HGNC symbol', 'Transcript stable ID', 'RefSeq mRNA ID'])
    return genes_df


def biomart_hg19_exons(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch HG19 exon data, one chromosome at a time.

    The GRCh37 endpoint truncates or errors on multi-chromosome requests without
    raising, so single-chromosome queries are the reliable granularity. Each
    chromosome response is validated before being accepted, so a truncated
    payload is never concatenated into the result.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Exon data with transcript ID, chromosome, coordinates, UTRs, strand.
                     Returns None if all chunks fail.
    """
    def _query():
        shared_log.logger.info("Retrieving HG19 exon data from Biomart.")
        attributes = [
            "ensembl_transcript_id",
            "chromosome_name",
            "exon_chrom_start",
            "exon_chrom_end",
            "5_utr_start",
            "5_utr_end",
            "3_utr_start",
            "3_utr_end",
            "strand"
        ]

        if chromosome_name:
            chromosomes = [c.strip() for c in chromosome_name.split(",") if c.strip()]
        else:
            chromosomes = CHROMOSOMES

        dfs = []
        failed = []

        for chromosome in chromosomes:
            filters = {"chromosome_name": chromosome}

            shared_log.logger.info(f"Retrieving HG19 exons chromosome: {chromosome}")
            chunk_df = None
            for attempt in range(1, HG19_FETCH_ATTEMPTS + 1):
                try:
                    candidate = query_with_retries(
                        lambda: query(attributes, filters, dataset=DATASET, domain=DOMAIN_HG19),
                        attempts=1,
                    )
                except Exception as e:
                    shared_log.logger.warning(
                        f"HG19 exons chromosome {chromosome} attempt {attempt}/{HG19_FETCH_ATTEMPTS} "
                        f"failed: {e}"
                    )
                    candidate = None
                if is_valid_biomart_result(candidate, expected_columns=EXON_COLUMNS):
                    chunk_df = candidate
                    break
                shared_log.logger.warning(
                    f"HG19 exons chromosome {chromosome} attempt {attempt}/{HG19_FETCH_ATTEMPTS} "
                    "returned an unusable payload; retrying."
                )
                time.sleep(QUERY_PAUSE * attempt)

            if chunk_df is None:
                shared_log.logger.error(f"HG19 exons chromosome {chromosome} could not be retrieved.")
                failed.append(chromosome)
                continue

            if 'Chromosome/scaffold name' in chunk_df.columns:
                chunk_df['Chromosome/scaffold name'] = chunk_df['Chromosome/scaffold name'].apply(validate_chromosome)
            dfs.append(chunk_df)

        if not dfs:
            shared_log.logger.error("Failed to retrieve any HG19 exon data")
            return None

        hg19_df = pd.concat(dfs, ignore_index=True)
        cols_to_drop = [col for col in hg19_df.columns if '<html>' in col or col.strip() == '']
        if cols_to_drop:
            hg19_df = hg19_df.drop(columns=cols_to_drop)

        # Completeness gate: never return a whole-genome slice with holes in it.
        absent = missing_chromosomes(hg19_df['Chromosome/scaffold name'], chromosomes)
        if absent:
            shared_log.logger.error(
                f"HG19 exon data is incomplete for chromosome(s) {', '.join(absent)}; "
                "refusing to return a partial dataset."
            )
            return None

        return hg19_df

    chromosomes = [c.strip() for c in (chromosome_name or CHROMOSOMES_STRING).split(",") if c.strip()]

    def _complete(frame):
        absent = missing_chromosomes(frame['Chromosome/scaffold name'], chromosomes)
        if absent:
            shared_log.logger.error(
                f"Cached HG19 exon data is missing chromosome(s) {', '.join(absent)}."
            )
            return False
        return True

    exons_df = load_or_query(f"{STEP_HG19_EXONS}.tsv", _query, cache_dir=cache_dir,
                             stage=f"clinical/{STEP_HG19_EXONS}",
                             expected_columns=EXON_COLUMNS,
                             validator=_complete)
    return exons_df


# ===== PROCESSING =====


def filter_biomart_by_genes(biomart_df, gene_hgnc_ids):
    """Filter biomart data to genes in HGNC set.

    Args:
        biomart_df: DataFrame with exon/gene data containing 'HGNC ID' column.
        gene_hgnc_ids: Iterable of HGNC IDs to keep (e.g., from PanelApp/ClinGen).

    Returns:
        pd.DataFrame: Filtered DataFrame with only rows matching target HGNC IDs.
                     Returns None if input DataFrame empty.
    """
    if biomart_df is None or biomart_df.empty:
        shared_log.logger.error("Biomart dataframe empty")
        return None
    
    gene_hgnc_ids = set(gene_hgnc_ids)
    filtered_df = biomart_df[biomart_df['HGNC ID'].isin(gene_hgnc_ids)].copy()
    
    shared_log.logger.info(
        f"Filtered biomart: {len(biomart_df)} → {len(filtered_df)} rows "
        f"({len(gene_hgnc_ids)} target genes)"
    )
    
    return filtered_df


def merge_genes_exons(genes_df, exons_df, debug=False, genome_version=None, cache_dir=CACHE_DIR):
    """Merge gene metadata with exon data on transcript ID.

    Joins gene info (symbol, HGNC ID, RefSeq) with exon coordinates.
    Adds NC_012920.1 RefSeq reference for MT chromosome genes if missing.
    Drops rows with empty transcript ID or RefSeq mRNA ID.

    Args:
        genes_df: Gene metadata DataFrame (from biomart_hg38_genes or similar).
        exons_df: Exon data DataFrame (from biomart_hg38_exons or similar).
        debug: Write merged data to TSV file in cache directory. Default False.
        genome_version: Genome label for debug filenames (e.g., 'hg38').
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Merged data with gene + exon info. None if input DataFrames missing.
    """
    if genes_df is None or exons_df is None:
        shared_log.logger.error("Missing genes or exons dataframe")
        return None
    
    merged_df = pd.merge(exons_df, genes_df, on='Transcript stable ID', how='inner')
    shared_log.logger.info(f"Merged genes + exons: {len(merged_df)} rows")
    
    # Add mitochondrial RefSeq reference for MT chromosome genes
    if 'Chromosome/scaffold name' in merged_df.columns and 'RefSeq mRNA ID' in merged_df.columns:
        mt_missing_refseq = (merged_df['Chromosome/scaffold name'] == 'MT') & (
            (merged_df['RefSeq mRNA ID'].isna()) | (merged_df['RefSeq mRNA ID'].str.strip() == '')
        )
        if mt_missing_refseq.any():
            merged_df.loc[mt_missing_refseq, 'RefSeq mRNA ID'] = 'NC_012920.1'
            shared_log.logger.info(f"Added NC_012920.1 RefSeq reference to {mt_missing_refseq.sum()} MT chromosome genes")
    
    # Drop rows with empty Transcript stable ID or RefSeq mRNA ID
    initial_rows = len(merged_df)
    merged_df = merged_df.dropna(subset=['Transcript stable ID', 'RefSeq mRNA ID'], how='any')
    #merged_df = merged_df[(merged_df['Transcript stable ID'].str.strip() != '') & (merged_df['RefSeq mRNA ID'].str.strip() != '')]
    merged_df = merged_df[(merged_df['RefSeq mRNA ID'].str.strip() != '')]
    
    dropped = initial_rows - len(merged_df)
    if dropped > 0:
        shared_log.logger.info(f"Dropped {dropped} rows with empty Transcript stable ID or RefSeq mRNA ID")
    
    if debug and merged_df is not None and not merged_df.empty:
        write_debug_tsv(merged_df, f"05_merged_genes_exons_{genome_version}.tsv", cache_dir)

    return merged_df


# ===== JSON =====


# ===== BUILD PIPELINE =====

def build_clinical(genome='both', path='data', pa_panel_files=None, clingen_file=None, debug=False,
                   cache_dir=CACHE_DIR, chromosomes=None, min_gene_gate=None):
    """
    Build clinical gene datasets from PanelApp + ClinGen.
    Filter biomart data, process exons, generate JSON.

    Each genome is isolated: a failure in one (stale-only cache, sanity-gate
    violation or missing source) is recorded and leaves that genome's previously
    published files untouched, without blocking the other genome. PanelApp and
    ClinGen failures are surfaced loudly rather than silently shrinking the set.

    Args:
        genome: 'hg19', 'hg38', or 'both'
        path: Output JSON directory
        pa_panel_files: Dict of PanelApp JSON files
        clingen_file: ClinGen CSV file path
        debug: Write debug TSV files
        cache_dir: Cache directory path for intermediate files (default: CACHE_DIR)
        chromosomes: Restrict queries to these chromosomes (e.g. ['21','22']).
            Defaults to the full genome.
        min_gene_gate: Override the pre-publish minimum gene count. Pass 0 to
            disable the gate (useful for small test scopes).

    Returns:
        tuple: (hg38_df, hg19_df)
    """

    set_requested_genomes(genome)
    chromosome_filter = chromosomes
    if isinstance(chromosomes, (list, tuple)):
        chromosome_filter = ",".join(chromosomes)

    # Get clinical gene sets. PanelApp is optional; ClinGen is required.
    shared_log.logger.info("Fetching clinical gene sources.")
    pa_genes = get_panelapp_genes(pa_panel_files or {})
    try:
        clingen_genes = download_clingen(clingen_file)
    except Exception as exc:  # noqa: BLE001 - no clinical source -> fail loudly
        shared_log.logger.error(f"ClinGen source unavailable: {exc}; cannot build the clinical dataset.")
        record_failure('clinical', genome, f"ClinGen source unavailable: {exc}")
        run_manifest('clinical', path, genomes=('hg38', 'hg19'))
        return None, None

    if not pa_genes:
        shared_log.logger.warning(
            "PanelApp returned 0 genes; the clinical dataset will be ClinGen-only. "
            "Verify the PanelApp source before trusting this build."
        )

    clinical_genes = pa_genes | clingen_genes
    shared_log.logger.info(f"Total clinical genes: {len(clinical_genes)}")

    hg38_df = None
    hg19_df = None

    # HG38 path
    if genome in ('hg38', 'both'):
        shared_log.logger.info("Building HG38 clinical dataset.")
        genes_hg38 = biomart_hg38_genes(chromosome_name=chromosome_filter, cache_dir=cache_dir)
        exons_hg38 = biomart_hg38_exons(chromosome_name=chromosome_filter, cache_dir=cache_dir)

        if not stages_available(HG38_STAGES):
            shared_log.logger.error("HG38 clinical stages unusable; skipping the HG38 dataset for this run.")
            record_failure('clinical', 'hg38', 'required stages unavailable')
        else:
            biomart_hg38 = merge_genes_exons(genes_hg38, exons_hg38, debug=debug, genome_version='hg38', cache_dir=cache_dir)
            hg38_df = filter_biomart_by_genes(biomart_hg38, clinical_genes)

            if hg38_df is not None and not hg38_df.empty:
                hg38_df = sort(hg38_df)
                hg38_df = exon_number(hg38_df)

                if debug:
                    write_debug_tsv(hg38_df, "06_hg38_clinical.tsv", cache_dir)

                shared_log.logger.info(f"HG38 clinical ready: {len(hg38_df)} exons")

    # HG19 path
    if genome in ('hg19', 'both'):
        shared_log.logger.info("Building HG19 clinical dataset.")
        genes_hg19 = biomart_hg19_genes(chromosome_name=chromosome_filter, cache_dir=cache_dir)
        exons_hg19 = biomart_hg19_exons(chromosome_name=chromosome_filter, cache_dir=cache_dir)

        if not stages_available(HG19_STAGES):
            shared_log.logger.error("HG19 clinical stages unusable; skipping the HG19 dataset for this run.")
            record_failure('clinical', 'hg19', 'required stages unavailable')
        else:
            biomart_hg19 = merge_genes_exons(genes_hg19, exons_hg19, debug=debug, genome_version='hg19', cache_dir=cache_dir)
            hg19_df = filter_biomart_by_genes(biomart_hg19, clinical_genes)

            if hg19_df is not None and not hg19_df.empty:
                hg19_df = sort(hg19_df)
                hg19_df = exon_number(hg19_df)

                if debug:
                    write_debug_tsv(hg19_df, "06_hg19_clinical.tsv", cache_dir)

                shared_log.logger.info(f"HG19 clinical ready: {len(hg19_df)} exons")

    publish_clinical(hg38_df, hg19_df, path, min_gene_gate=min_gene_gate)

    return hg38_df, hg19_df


def publish_clinical(hg38_df, hg19_df, path, min_gene_gate=None):
    """Validate and atomically publish clinical datasets.

    Args:
        hg38_df: HG38 clinical DataFrame (or None).
        hg19_df: HG19 clinical DataFrame (or None).
        path: Output JSON directory.

    Returns:
        list[dict]: Dataset records (paths, gene counts, status).
    """
    empty = pd.DataFrame()
    records = [dataset_record("clinical_", "hg38"), dataset_record("clinical_", "hg19")]
    generate_json(
        hg38_df if hg38_df is not None else empty,
        hg19_df if hg19_df is not None else empty,
        path,
        prefix="clinical",
        stage_state=STAGE_STATE,
        artifacts=records,
        manifest_stage="clinical",
        required_stages={"hg38": HG38_STAGES, "hg19": HG19_STAGES},
        min_gene_gate=min_gene_gate,
        publish_genomes=REQUESTED_GENOMES,
    )
    return records


def main():
    """Entry point. Parse CLI args and build clinical datasets.

    CLI Arguments:
        --genome: 'hg19', 'hg38', or 'both' (default: 'both')
        --path: Output JSON directory (default: 'data')
        --debug: Write debug TSV files to cache directory

    Returns:
        None. Exits non-zero when any requested dataset failed.
    """

    parser = argparse.ArgumentParser(description='Build clinical gene datasets from PanelApp & ClinGen.')
    parser.add_argument('--genome', type=str, choices=['hg19', 'hg38', 'both'], default='both',
                        help='Which genome(s) to build: hg19, hg38, or both (default).')
    parser.add_argument('--path', type=str, default='data', help='Output JSON directory')
    parser.add_argument('--log_name', type=str, help="Base name of the log file (default: log to stdout).")
    parser.add_argument('--debug', action='store_true', help='Write debug TSV files')
    args = parser.parse_args()

    log_level = "DEBUG" if args.debug else "INFO"
    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername=LOG_DIR, log_level=log_level).get_logger()
    shared_log.logger.setLevel(getattr(shared_log.logging, log_level))

    reset_run_state()
    lock_path = Path(args.path) / LOCK_NAME
    try:
        with run_lock(lock_path):
            try:
                build_clinical(genome=args.genome, path=args.path, debug=args.debug)
            except Exception as exc:  # noqa: BLE001 - recorded, then reported via manifest
                shared_log.logger.error(f"Clinical build failed: {exc}")
                traceback.print_exc()
                record_failure("clinical", args.genome, exc)
            exit_code = run_manifest("clinical", args.path)
    except RuntimeError as exc:
        # Lock contention: another run owns data/; do not touch it or its manifest.
        shared_log.logger.error(str(exc))
        exit_code = 1

    sys.exit(exit_code)


if __name__ == "__main__":
    main()
