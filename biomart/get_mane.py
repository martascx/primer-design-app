# Copyright (c) 2026 Alberto Pessoa
# MIT License - see LICENSE in this directory.

"""MANE transcript dataset builder.
~~~
Fetch MANE Select + MANE Plus Clinical transcripts from BioMart for HG38.
Fetch HG19 data and filter by HG38 MANE transcripts. Generate JSON outputs.

Pipeline steps (each has a matching cache file under cache/mane/ and a debug
output under cache/debug/mane/, so filenames mirror the pipeline order):

    01_refseq_select        RefSeq IDs for MANE Select
    02_mane_select          MANE Select exon data
    03_refseq_pc            RefSeq IDs for MANE Plus Clinical
    04_mane_plus_clinical   MANE Plus Clinical exon data
    05_hg19_refseq          HG19 RefSeq mapping
    06_hg19_exons           HG19 exon data
    07_merge_refseq         merged MANE Select + Plus Clinical RefSeq (debug)
    08_merge_mane           merged MANE exon data (debug)
    09_hg38                 final HG38 MANE dataset (debug)
    10_hg19_filter          HG19 RefSeq filtered by HG38 (debug)
    11_hg19_filter          HG19 exons filtered by HG38 transcripts (debug)
    12_hg19                 final HG19 MANE dataset (debug)
"""

import pandas as pd
import numpy as np
import sys
import time
import traceback
from pathlib import Path
from log import shared_log
import argparse

# Import apybiomart functions with domain support
from biomart.apybiomart import query

# Import shared utilities from helper
from biomart.helper import (
    CACHE_ROOT,
    LOG_DIR,
    dataset_record,
    LOCK_NAME,
    STAGE_STATE,
    load_or_query,
    is_valid_biomart_result,
    missing_chromosomes,
    query_domain,
    query_with_retries,
    QUERY_PAUSE,
    stages_available,
    validate_hgnc,
    sort,
    exon_number,
    generate_json,
    validate_chromosome,
    record_failure,
    REQUESTED_GENOMES,
    reset_run_state,
    set_requested_genomes,
    run_lock,
    run_manifest,
    write_debug_tsv,
)

# Dataset and domain constants
DATASET = "hsapiens_gene_ensembl"
# Ensembl 116 (released in June 2026) is the final versions of the legacy Ensembl site and services.
# Ensembl has quitely discontinued BioMart and is not moving over to the new ensembl.org platform
# As of 2026 no replacement data mining tool exists.
# The legacy Ensembl site is still available at https://jun2026.archive.ensembl.org/ and will be available for 3 years
# All other Ensembl sites (useast, asia, www) have been retired and will not work for BioMart queries.
# DOMAINS_HG38 = ["www", "useast", "asia"]
DOMAINS_HG38 = ["jun2026.archive"]

DOMAIN_HG19 = "grch37"

# Chromosome range for queries
CHROMOSOMES = list(map(str, range(1, 23))) + ['X', 'Y', 'MT']
CHROMOSOMES_STRING = ",".join(CHROMOSOMES)

# Cache directory for the MANE branch, one subdirectory per pipeline step.
CACHE_DIR = CACHE_ROOT / "mane"

# Cache filenames mirror the pipeline steps (see the module docstring).
STEP_REFSEQ_SELECT = "01_refseq_select"
STEP_MANE_SELECT = "02_mane_select"
STEP_REFSEQ_PC = "03_refseq_pc"
STEP_MANE_PLUS_CLINICAL = "04_mane_plus_clinical"
STEP_HG19_REFSEQ = "05_hg19_refseq"
STEP_HG19_EXONS = "06_hg19_exons"

# Stage labels grouped by the dataset they feed.
HG38_STAGES = {
    f"mane/{STEP_REFSEQ_SELECT}",
    f"mane/{STEP_MANE_SELECT}",
    f"mane/{STEP_REFSEQ_PC}",
    f"mane/{STEP_MANE_PLUS_CLINICAL}",
}
HG19_STAGES = {f"mane/{STEP_HG19_REFSEQ}", f"mane/{STEP_HG19_EXONS}"}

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
HG19_EXON_COLUMNS = EXON_COLUMNS


# Data Retrieving

def refseq_select(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch RefSeq IDs for MANE Select transcripts from BioMart.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Transcript IDs, HGNC symbols, HGNC IDs, RefSeq MANE Select IDs.
                     Returns None if all domain queries fail.
    """
    
    def _query():
        shared_log.logger.info("Retrieving RefSeq ID - Mane Select data.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
        attributes = [
            "ensembl_transcript_id",
            "hgnc_symbol",
            "hgnc_id",
            "transcript_mane_select"
        ]

        filters = {}

        filters["chromosome_name"] = chroms
        filters["mane_select"] = True

        for domain in DOMAINS_HG38:
            shared_log.logger.debug(f"Trying RefSeq Select with domain: {domain}")
            refseq_select_df, domain_error = query_domain(
                domain, lambda: query(attributes, filters, dataset=DATASET, domain=domain)
            )
            if refseq_select_df is None:
                shared_log.logger.warning(f"RefSeq Select skipped: {domain_error}")
                continue
            shared_log.logger.info(f"Successfully retrieved RefSeq Select from domain: {domain}")
            refseq_select_df.rename(columns={'RefSeq match transcript (MANE Select)': 'mane_select'}, inplace=True)
            refseq_select_df.rename(columns={'RefSeq match transcript (MANE Plus Clinical)': 'plus_clinical'}, inplace=True)
            refseq_select_df = validate_hgnc(refseq_select_df, 'mane_select')
            return refseq_select_df

        raise Exception("Failed to retrieve RefSeq Select from all HG38 domains")
    
    refseq_select_df = load_or_query(f"{STEP_REFSEQ_SELECT}.tsv", _query, cache_dir=cache_dir,
                                     stage=f"mane/{STEP_REFSEQ_SELECT}",
                                     expected_columns=['HGNC symbol', 'Transcript stable ID'])
    return refseq_select_df


def mane_select(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch MANE Select exon data from BioMart.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Chromosome, exon coordinates, UTRs, strand, and transcript ID.
                     Returns None if all domain queries fail.
    """
    def _query():
        shared_log.logger.info("Retrieving MANE Select Data from Biomart.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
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
        
        filters = {}
        filters["chromosome_name"] = chroms
        filters["mane_select"] = True

        for domain in DOMAINS_HG38:
            shared_log.logger.debug(f"Trying MANE Select with domain: {domain}")
            mane_df, domain_error = query_domain(
                domain, lambda: query(attributes, filters, dataset=DATASET, domain=domain)
            )
            if mane_df is None:
                shared_log.logger.warning(f"MANE Select skipped: {domain_error}")
                continue
            shared_log.logger.info(f"Successfully retrieved MANE Select from domain: {domain}")
            if 'Chromosome/scaffold name' in mane_df.columns:
                mane_df['Chromosome/scaffold name'] = mane_df['Chromosome/scaffold name'].apply(validate_chromosome)
            return mane_df

        raise Exception("Failed to retrieve MANE Select from all HG38 domains")

    mane_select_df = load_or_query(f"{STEP_MANE_SELECT}.tsv", _query, cache_dir=cache_dir,
                                   stage=f"mane/{STEP_MANE_SELECT}",
                                   expected_columns=EXON_COLUMNS)
    return mane_select_df


def refseq_pc(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch RefSeq IDs for MANE Plus Clinical transcripts from BioMart.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Transcript IDs, HGNC symbols, HGNC IDs, RefSeq MANE Plus Clinical IDs.
                     Returns None if all domain queries fail.
    """

    def _query():
        shared_log.logger.info("Retrieving RefSeq ID - Mane Plus Clinical data.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
        attributes = [
            "ensembl_transcript_id",
            "hgnc_symbol",
            "hgnc_id",
            "transcript_mane_plus_clinical"
        ]

        filters = {}

        filters["chromosome_name"] = chroms
        filters["mane_plus_clinical"] = True

        for domain in DOMAINS_HG38:
            shared_log.logger.debug(f"Trying RefSeq Plus Clinical with domain: {domain}")
            refseq_pc_df, domain_error = query_domain(
                domain, lambda: query(attributes, filters, dataset=DATASET, domain=domain)
            )
            if refseq_pc_df is None:
                shared_log.logger.warning(f"RefSeq Plus Clinical skipped: {domain_error}")
                continue
            shared_log.logger.info(f"Successfully retrieved RefSeq Plus Clinical from domain: {domain}")
            refseq_pc_df.rename(columns={'RefSeq match transcript (MANE Select)': 'mane_select'}, inplace=True)
            refseq_pc_df.rename(columns={'RefSeq match transcript (MANE Plus Clinical)': 'plus_clinical'}, inplace=True)
            refseq_pc_df = validate_hgnc(refseq_pc_df, 'plus_clinical')
            return refseq_pc_df

        raise Exception("Failed to retrieve RefSeq Plus Clinical from all HG38 domains")

    refseq_pc_df = load_or_query(f"{STEP_REFSEQ_PC}.tsv", _query, cache_dir=cache_dir,
                                 stage=f"mane/{STEP_REFSEQ_PC}",
                                 expected_columns=['HGNC symbol', 'Transcript stable ID'])
    return refseq_pc_df


def mane_plus_clinical(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch MANE Plus Clinical exon data from BioMart.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Chromosome, exon coordinates, UTRs, strand, and transcript ID.
                     Returns None if all domain queries fail.
    """
    
    def _query():
        shared_log.logger.info("Retrieving MANE Plus Clinical Data from Biomart.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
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
        
        filters = {}

        filters["chromosome_name"] = chroms
        filters["mane_plus_clinical"] = True

        for domain in DOMAINS_HG38:
            shared_log.logger.debug(f"Trying MANE Plus Clinical with domain: {domain}")
            mane_df, domain_error = query_domain(
                domain, lambda: query(attributes, filters, dataset=DATASET, domain=domain)
            )
            if mane_df is None:
                shared_log.logger.warning(f"MANE Plus Clinical skipped: {domain_error}")
                continue
            shared_log.logger.info(f"Successfully retrieved MANE Plus Clinical from domain: {domain}")
            if 'Chromosome/scaffold name' in mane_df.columns:
                mane_df['Chromosome/scaffold name'] = mane_df['Chromosome/scaffold name'].apply(validate_chromosome)
            return mane_df

        raise Exception("Failed to retrieve MANE Plus Clinical from all HG38 domains")

    mane_pc_df = load_or_query(f"{STEP_MANE_PLUS_CLINICAL}.tsv", _query, cache_dir=cache_dir,
                               stage=f"mane/{STEP_MANE_PLUS_CLINICAL}",
                               expected_columns=EXON_COLUMNS)
    return mane_pc_df


def hg19_refseq(chromosome_name=None, cache_dir=CACHE_DIR):
    """Fetch RefSeq IDs for HG19 transcripts from BioMart.

    Args:
        chromosome_name: Comma-separated chromosome list (default: all chromosomes).
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Transcript IDs, HGNC symbols, HGNC IDs, RefSeq mRNA IDs.
                     Only rows with both transcript ID and RefSeq ID. None if query fails.
    """
    
    def _query():
        shared_log.logger.info("Retrieving RefSeq ID - hg19 data.")
        chroms = chromosome_name if chromosome_name else CHROMOSOMES_STRING
        attributes = [
            "ensembl_transcript_id",
            "hgnc_symbol",
            "hgnc_id",
            "refseq_mrna"
        ]
        
        filters = {"chromosome_name": chroms}

        refseq_hg19_df = query(attributes, filters, dataset=DATASET, domain=DOMAIN_HG19)

        # Filter: keep only rows with both Transcript stable ID and RefSeq mRNA ID
        refseq_hg19_df = refseq_hg19_df.dropna(subset=['Transcript stable ID', 'RefSeq mRNA ID'])
        refseq_hg19_df = validate_hgnc(refseq_hg19_df, 'RefSeq mRNA ID')
        refseq_hg19_df = refseq_hg19_df[(refseq_hg19_df['Transcript stable ID'].str.strip() != '') & (refseq_hg19_df['RefSeq mRNA ID'].str.strip() != '')]

        return refseq_hg19_df

    refseq_hg19_df = load_or_query(f"{STEP_HG19_REFSEQ}.tsv", _query, cache_dir=cache_dir,
                                   stage=f"mane/{STEP_HG19_REFSEQ}",
                                   expected_columns=['Transcript stable ID', 'RefSeq mRNA ID'])
    return refseq_hg19_df


def hg19(chromosomes=None, cache_dir=CACHE_DIR):
    """Fetch HG19 exon data from BioMart in chunks.

    Queries BioMart one chromosome at a time: the GRCh37 endpoint truncates or
    errors on larger multi-chromosome requests without raising, so single-
    chromosome queries are the reliable granularity. Returns exon coordinates,
    UTR bounds, strand, and gene name.

    Args:
        chromosomes: Chromosomes to fetch. Defaults to the full genome.
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Chromosome, exon coordinates, UTRs, strand, gene name, transcript ID.
                     Returns None if all chunks fail.
    """
    def _query():
        shared_log.logger.info("Retrieving hg19 data from Biomart.")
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

        dfs = []

        for chromosome in chromosomes:
            filters = {
                "chromosome_name": chromosome
            }

            shared_log.logger.info(f"Retrieving hg19 chromosome: {chromosome}")
            chunk_df = None
            for attempt in range(1, HG19_FETCH_ATTEMPTS + 1):
                try:
                    candidate = query_with_retries(
                        lambda: query(attributes, filters, dataset=DATASET, domain=DOMAIN_HG19),
                        attempts=1,
                    )
                except Exception as e:
                    shared_log.logger.warning(
                        f"hg19 chromosome {chromosome} attempt {attempt}/{HG19_FETCH_ATTEMPTS} "
                        f"failed: {e}"
                    )
                    candidate = None
                if is_valid_biomart_result(candidate, expected_columns=HG19_EXON_COLUMNS):
                    chunk_df = candidate
                    break
                shared_log.logger.warning(
                    f"hg19 chromosome {chromosome} attempt {attempt}/{HG19_FETCH_ATTEMPTS} "
                    "returned an unusable payload; retrying."
                )
                time.sleep(QUERY_PAUSE * attempt)

            if chunk_df is None:
                # Reported by the completeness gate below, which names every
                # chromosome that ended up absent from the result.
                shared_log.logger.error(f"hg19 chromosome {chromosome} could not be retrieved.")
                continue

            if 'Chromosome/scaffold name' in chunk_df.columns:
                chunk_df['Chromosome/scaffold name'] = chunk_df['Chromosome/scaffold name'].apply(validate_chromosome)
            dfs.append(chunk_df)

        if not dfs:
            shared_log.logger.error("Failed to retrieve any hg19 data")
            return None

        hg19_df = pd.concat(dfs, ignore_index=True)
        # Clean up artifact columns and empty strings
        cols_to_drop = [col for col in hg19_df.columns if '<html>' in col or col.strip() == '']
        if cols_to_drop:
            hg19_df = hg19_df.drop(columns=cols_to_drop)

        # Completeness gate: never return a whole-genome slice with holes in it.
        absent = missing_chromosomes(hg19_df['Chromosome/scaffold name'], chromosomes)
        if absent:
            shared_log.logger.error(
                f"hg19 exon data is incomplete for chromosome(s) {', '.join(absent)}; "
                "refusing to return a partial dataset."
            )
            return None

        return hg19_df

    def _complete(frame):
        absent = missing_chromosomes(frame['Chromosome/scaffold name'], chromosomes)
        if absent:
            shared_log.logger.error(
                f"Cached hg19 exon data is missing chromosome(s) {', '.join(absent)}."
            )
            return False
        return True

    hg19_df = load_or_query(f"{STEP_HG19_EXONS}.tsv", _query, cache_dir=cache_dir,
                            stage=f"mane/{STEP_HG19_EXONS}",
                            expected_columns=HG19_EXON_COLUMNS,
                            validator=_complete)
    return hg19_df


# Data Processing
def choose_mane(row):
    """Select MANE Plus Clinical transcript if available, else MANE Select.

    Args:
        row: DataFrame row with 'plus_clinical' and 'mane_select' columns.

    Returns:
        str or None: RefSeq transcript ID from MANE Plus Clinical (preferred) or MANE Select.
    """
    
    if pd.notna(row['plus_clinical']):
        return row['plus_clinical']
    else:
        return row['mane_select']


# Merge RefSeq data from Mane Select and Mane Plus Clinical
def merge_refseq(refseq_select_df, refseq_pc_df, debug=False, cache_dir=CACHE_DIR):
    """Merge RefSeq data from MANE Select and MANE Plus Clinical.

    Outer joins on HGNC symbol + transcript ID. Uses choose_mane to select preferred RefSeq.
    Removes version suffix from RefSeq IDs. Deduplicates by transcript ID, keeping first.

    Args:
        refseq_select_df: RefSeq DataFrame from MANE Select.
        refseq_pc_df: RefSeq DataFrame from MANE Plus Clinical.
        debug: Write merged data to TSV file in cache directory. Default False.
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Merged data with transcript ID, HGNC symbol, RefSeq mRNA ID.
                      None if either input DataFrame is missing.
    """
    if refseq_select_df is None or refseq_pc_df is None:
        shared_log.logger.error("Input DataFrames for merge_refseq are None")
        return None

    refseq_df = pd.merge(
        refseq_select_df[['HGNC symbol', 'Transcript stable ID', 'mane_select']],
        refseq_pc_df[['HGNC symbol', 'Transcript stable ID', 'plus_clinical']],
        on=['HGNC symbol', 'Transcript stable ID'],
        how='outer'
    )

    refseq_df['RefSeq mRNA ID'] = refseq_df.apply(lambda row: choose_mane(row), axis=1)
    refseq_df['RefSeq mRNA ID'] = [t.rsplit('.', 1)[0] if pd.notna(t) else t for t in refseq_df['RefSeq mRNA ID']]

    refseq_df = refseq_df.groupby('Transcript stable ID', as_index=False).first()

    refseq_df = refseq_df.drop(columns={'mane_select', 'plus_clinical'})

    # Debug output
    if debug:
        write_debug_tsv(refseq_df, "07_merge_refseq.tsv", cache_dir)

    return refseq_df


# Merge MANE data by chromosome, start and end position
def merge_mane(mane_select_df, mane_pc_df, debug=False, cache_dir=CACHE_DIR):
    """Merge MANE Select and MANE Plus Clinical exon data.

    Combines datasets: keeps all MANE Select + exclusive MANE Plus Clinical exons.
    Removes empty strings (replaces with NaN). Sorts by chromosome + exon position.
    Numbers exons per transcript in 5' to 3' order.

    Args:
        mane_select_df: Exon DataFrame from MANE Select.
        mane_pc_df: Exon DataFrame from MANE Plus Clinical.
        debug: Write merged data to TSV file in cache directory. Default False.
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Merged exon data sorted and exon-numbered. None if input DataFrames missing.
    """
    
    if mane_select_df is None or mane_pc_df is None:
        shared_log.logger.error("Input DataFrames for merge_mane are None")
        return None

    # Convert empty strings to NaN
    mane_select_df = mane_select_df.replace('', np.nan)
    mane_pc_df = mane_pc_df.replace('', np.nan)

    # Define keys for identifying unique exons
    merge_keys = ['Transcript stable ID', 'Chromosome/scaffold name',
                  'Exon region start (bp)', 'Exon region end (bp)']

    # Which MANE Plus Clinical rows that are NOT in MANE Select
    pc_df = mane_pc_df.merge(
        mane_select_df[merge_keys],
        on=merge_keys,
        how='left',
        indicator=True
    ).query('_merge == "left_only"').drop(columns=['_merge'])

    # Combine MANE Select with exclusive MANE Plus
    mane_df = pd.concat([mane_select_df, pc_df], ignore_index=True)
    mane_df = mane_df.drop_duplicates(subset=['Transcript stable ID', 'Chromosome/scaffold name',
                                              'Exon region start (bp)', 'Exon region end (bp)'])

    shared_log.logger.info("Sorting positions and chromossomes in MANE dataframe.")
    mane_df = sort(mane_df)

    shared_log.logger.info("Numbering exons in MANE dataframe")
    mane_df = exon_number(mane_df)

    # Debug output
    if debug:
        write_debug_tsv(mane_df, "08_merge_mane.tsv", cache_dir)

    return mane_df

def hg38(refseq_select_df, refseq_pc_df, mane_select_df, mane_pc_df, debug=False, cache_dir=CACHE_DIR):
    """Process and merge all HG38 MANE datasets.

    Merges RefSeq data (select + plus clinical). Merges exon data (select + plus clinical).
    Inner joins RefSeq + exons by transcript ID to get complete HG38 data.

    Args:
        refseq_select_df: RefSeq DataFrame from MANE Select.
        refseq_pc_df: RefSeq DataFrame from MANE Plus Clinical.
        mane_select_df: Exon DataFrame from MANE Select.
        mane_pc_df: Exon DataFrame from MANE Plus Clinical.
        debug: Write debug data to TSV file in cache directory. Default False.
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        pd.DataFrame: Complete HG38 dataset with gene + exon + RefSeq info.
                     None if any input DataFrame is missing.
    """
    if any(frame is None for frame in (refseq_select_df, refseq_pc_df,
                                       mane_select_df, mane_pc_df)):
        shared_log.logger.error("Missing input DataFrame(s) for the HG38 merge")
        return None

    shared_log.logger.info("Processing HG38 data")
    
    # Merge RefSeq data
    refseq_df = merge_refseq(refseq_select_df, refseq_pc_df, debug=debug, cache_dir=cache_dir)

    # Merge MANE exon data
    mane_df = merge_mane(mane_select_df, mane_pc_df, debug=debug, cache_dir=cache_dir)

    if refseq_df is None or mane_df is None:
        shared_log.logger.error("HG38 merge inputs produced no data; cannot build the HG38 dataset")
        return None

    # Final DataFrame with all info about hg38 data from MANE
    hg38_df = pd.merge(mane_df, refseq_df, on='Transcript stable ID', how='inner')

    # Debug output
    if debug:
        write_debug_tsv(hg38_df, "09_hg38_final.tsv", cache_dir)

    return hg38_df

# HG19 filtering by MANE data
def hg19_filter(refseq_hg19_df, hg19_df, hg38_df, debug=False, cache_dir=CACHE_DIR):
    """Filter HG19 data based on transcripts in HG38 MANE data.

    Keeps only HG19 transcripts that exist in HG38 MANE dataset.
    For both RefSeq mapping and exon data.

    Args:
        refseq_hg19_df: HG19 RefSeq mapping DataFrame.
        hg19_df: HG19 exon data DataFrame.
        hg38_df: HG38 MANE dataset (reference for filtering).
        debug: Write filtered data to TSV files in cache directory. Default False.
        cache_dir: Cache directory path. Default CACHE_DIR.

    Returns:
        tuple: (filtered RefSeq DataFrame, filtered exon DataFrame). None if input missing.
    """
   
    if hg19_df is None or hg38_df is None:
        shared_log.logger.error("Missing data for filtering.")
        return None

    shared_log.logger.info("Filtering HG19 data based on HG38 MANE transcripts")
    
    mane_refseq_ids = hg38_df['RefSeq mRNA ID'].unique()
    
    filtered_refseq_hg19_df = refseq_hg19_df[
        refseq_hg19_df['RefSeq mRNA ID'].isin(mane_refseq_ids)
    ]

    mane_transcripts = filtered_refseq_hg19_df['Transcript stable ID'].unique()

    filtered_hg19_df = hg19_df[
        hg19_df['Transcript stable ID'].isin(mane_transcripts)
    ]

    # Debug output
    if debug:
        write_debug_tsv(filtered_refseq_hg19_df, "10_hg19_refseq_filtered.tsv", cache_dir)
        write_debug_tsv(filtered_hg19_df, "11_hg19_filtered.tsv", cache_dir)

    return filtered_refseq_hg19_df, filtered_hg19_df

# Convert DataFrame to JSON


def build_mane(genome: str = 'both', path: str = 'data', debug: bool = False, cache_dir: str = CACHE_DIR,
               chromosomes=None, min_gene_gate=None):
    """Build MANE transcript datasets: HG38 + HG19 filtered by HG38.

    Fetches MANE Select + Plus Clinical from BioMart for HG38.
    Fetches HG19 data and filters by HG38 transcripts.
    Generates JSON output files atomically and writes a run manifest.

    Each genome is isolated: a failure in one (including a stale-only cache or a
    sanity-gate violation) is recorded and leaves that genome's previously
    published files untouched, without blocking the other genome.

    Args:
        genome: 'hg19', 'hg38', or 'both' (default: 'both').
        path: Output directory for JSON files (default: 'data').
        debug: Write debug TSV files to cache directory (default: False).
        cache_dir: Cache directory path for intermediate files (default: CACHE_DIR).
        chromosomes: Restrict queries to these chromosomes (e.g. ['21','22']).
            Defaults to the full genome.
        min_gene_gate: Override the pre-publish minimum gene count. Pass 0 to
            disable the gate (useful for small test scopes).

    Returns:
        tuple: (HG38 dataset, HG19 filtered dataset). None for missing genomes.
    """

    # Prepare outputs
    set_requested_genomes(genome)
    hg38_df = None
    hg19_df = None
    chromosome_filter = chromosomes
    if isinstance(chromosomes, (list, tuple)):
        chromosome_filter = ",".join(chromosomes)

    # If we need hg38 data (either explicitly or as part of both)
    if genome in ('hg38', 'both'):
        # Mane Select DataFrame
        shared_log.logger.info("Creating Mane Select DataFrame.")
        refseq_select_df = refseq_select(chromosome_name=chromosome_filter, cache_dir=cache_dir)
        mane_select_df = mane_select(chromosome_name=chromosome_filter, cache_dir=cache_dir)

        # Mane Plus Clinical DataFrame
        shared_log.logger.info("Creating Mane Plus Clinical DataFrame.")
        refseq_pc_df = refseq_pc(chromosome_name=chromosome_filter, cache_dir=cache_dir)
        mane_pc_df = mane_plus_clinical(chromosome_name=chromosome_filter, cache_dir=cache_dir)

        if not stages_available(HG38_STAGES):
            shared_log.logger.error("HG38 MANE stages unusable; skipping the HG38 dataset for this run.")
            record_failure('mane', 'hg38', 'required stages unavailable')
        else:
            # hg38 DataFrame
            shared_log.logger.info("Creating hg38 DataFrame.")
            hg38_df = hg38(refseq_select_df, refseq_pc_df, mane_select_df, mane_pc_df,
                           debug=debug, cache_dir=cache_dir)

    # If we need hg19 data (either explicitly or as part of both)
    if genome in ('hg19', 'both'):
        shared_log.logger.info("Creating hg19 DataFrame.")
        refseq_hg19_df = hg19_refseq(chromosome_name=chromosome_filter, cache_dir=cache_dir)
        raw_hg19_df = hg19(chromosomes=chromosomes or CHROMOSOMES, cache_dir=cache_dir)

        if not stages_available(HG19_STAGES):
            shared_log.logger.error("HG19 MANE stages unusable; skipping the HG19 dataset for this run.")
            record_failure('mane', 'hg19', 'required stages unavailable')
            hg19_df = None
        else:
            # HG19 is filtered against HG38 transcripts. Reuse this run's HG38
            # build when present; otherwise resolve it from disk/cache so a
            # standalone --genome hg19 run is filtered identically to a combined
            # one. A combined run whose HG38 stages failed cannot be filtered.
            #
            # The debug TSV written by the merge step is only reusable when HG38
            # was actually built in this run, because otherwise it could be a
            # stale artifact left by an earlier run.
            hg38_debug = debug and genome == 'both'
            reference_df = hg38_df
            if reference_df is None and genome == 'both':
                shared_log.logger.error(
                    "HG38 stages unavailable in a combined run; skipping the HG19 dataset "
                    "rather than publishing an unfiltered one."
                )
                record_failure('mane', 'hg19', 'HG38 stages unavailable in combined run')
                hg19_df = None
            else:
                if reference_df is None:
                    reference_df = load_hg38_reference(mane_cache_dir=cache_dir, debug=hg38_debug)

                if reference_df is None:
                    # Filtering is what makes the HG19 dataset equivalent to HG38,
                    # so publishing an unfiltered one would be wrong data.
                    shared_log.logger.error(
                        "No HG38 reference available to filter HG19; skipping the HG19 dataset "
                        "rather than publishing an unfiltered one."
                    )
                    record_failure('mane', 'hg19', 'no HG38 reference for filtering')
                    hg19_df = None
                else:
                    refseq_hg19_df, hg19_df = hg19_filter(refseq_hg19_df, raw_hg19_df, reference_df,
                                                          debug=debug, cache_dir=cache_dir)

                    hg19_df = sort(hg19_df)
                    hg19_df = exon_number(hg19_df)

                    # Merge RefSeq information with exon data
                    if not refseq_hg19_df.empty:
                        refseq_clean = refseq_hg19_df[['Transcript stable ID', 'HGNC symbol', 'RefSeq mRNA ID']].drop_duplicates()
                        hg19_df = pd.merge(hg19_df, refseq_clean, on='Transcript stable ID', how='left')

                    # Debug output
                    if debug:
                        write_debug_tsv(hg19_df, "12_hg19_final.tsv", cache_dir)

                    shared_log.logger.info(f"HG19 data built with {len(hg19_df)} exons")

    publish_mane(hg38_df, hg19_df, path, min_gene_gate=min_gene_gate)

    return hg38_df, hg19_df


def load_hg38_reference(mane_cache_dir=CACHE_DIR, debug=False):
    """Return the HG38 MANE dataset to use as the HG19 filter reference.

    Reuses the HG38 MANE result already on disk. Stages are not re-queried: the
    HG38 dataset is loaded from the merge step's debug output when `debug` is set,
    and otherwise recomputed from this branch's cached stages.

    The `debug` flag must only be set when HG38 was built by the caller in this
    same run. The debug TSV persists on disk, so a standalone HG19 run passing
    `debug=True` would otherwise pick up a stale HG38 reference left by an earlier
    run. Callers guard this, e.g. `debug and genome == 'both'`.

    Args:
        mane_cache_dir: MANE stage cache directory.
        debug: If True, load the merge step's debug TSV output when present. Only
            valid when HG38 was built in this run.

    Returns:
        pd.DataFrame | None: HG38 reference DataFrame, or None when none can be
            resolved. A None result means HG19 filtering is impossible, which is
            an error for the caller, not a reason to publish unfiltered data.
    """
    if debug:
        mane_cache_dir = Path(mane_cache_dir)
        hg38_debug = mane_cache_dir.parent / "debug" / mane_cache_dir.name / "09_hg38_final.tsv"
        if hg38_debug.exists():
            shared_log.logger.info(f"Loading the HG38 reference for HG19 filtering from {hg38_debug}")
            return pd.read_csv(hg38_debug, sep="\t")

    if not stages_available(HG38_STAGES):
        # Nothing to recompute from; return None so the caller skips HG19 instead
        # of crashing inside the merge helpers.
        shared_log.logger.warning(
            "No HG38 stages resolved and no debug HG38 result available; "
            "cannot rebuild the HG38 reference for HG19 filtering."
        )
        return None

    shared_log.logger.info("Rebuilding the HG38 reference from resolved stages for HG19 filtering.")
    refseq_select_df = refseq_select(cache_dir=mane_cache_dir)
    mane_select_df = mane_select(cache_dir=mane_cache_dir)
    refseq_pc_df = refseq_pc(cache_dir=mane_cache_dir)
    mane_pc_df = mane_plus_clinical(cache_dir=mane_cache_dir)

    inputs = (refseq_select_df, refseq_pc_df, mane_select_df, mane_pc_df)
    if any(frame is None or frame.empty for frame in inputs):
        shared_log.logger.warning(
            "An HG38 stage returned no usable data; cannot rebuild the HG38 reference."
        )
        return None

    return hg38(refseq_select_df, refseq_pc_df, mane_select_df, mane_pc_df,
                debug=False, cache_dir=mane_cache_dir)


def publish_mane(hg38_df, hg19_df, path, min_gene_gate=None):
    """Validate and atomically publish MANE datasets.

    Args:
        hg38_df: HG38 MANE DataFrame (or None).
        hg19_df: HG19 filtered DataFrame (or None).
        path: Output directory for JSON files.
        min_gene_gate: Override the pre-publish minimum gene count.

    Returns:
        list[dict]: Dataset records (paths, gene counts, status).
    """
    empty = pd.DataFrame()
    records = [dataset_record("mane_", "hg38"), dataset_record("mane_", "hg19")]
    generate_json(
        hg38_df if hg38_df is not None else empty,
        hg19_df if hg19_df is not None else empty,
        path,
        prefix="mane",
        stage_state=STAGE_STATE,
        artifacts=records,
        manifest_stage="mane",
        required_stages={"hg38": HG38_STAGES, "hg19": HG19_STAGES},
        min_gene_gate=min_gene_gate,
        publish_genomes=REQUESTED_GENOMES,
    )
    return records


def main():
    """Entry point. Parse CLI args and build MANE datasets.

    CLI Arguments:
        --genome: 'hg19', 'hg38', or 'both' (default: 'both').
        --path: Directory for JSON files (default: 'data').
        --debug: Write debug TSV files to cache directory.

    Returns:
        None. Exits non-zero when any requested dataset failed.
    """

    parser = argparse.ArgumentParser(description='Build genome data files.')
    parser.add_argument('--genome', type=str, choices=['hg19', 'hg38', 'both'], default='both',
                        help='Which genome(s) to build JSON for: hg19, hg38, or both (default).')
    parser.add_argument('--path', type=str, default='data', help='Directory path to store generated JSON files')
    parser.add_argument('--log_name', type=str, help="Base name of the log file (default: log to stdout).")
    parser.add_argument('--debug', action='store_true', help='Write debug TSV files to debug_output directory')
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
                build_mane(genome=args.genome, path=args.path, debug=args.debug)
            except Exception as exc:  # noqa: BLE001 - recorded, then reported via manifest
                shared_log.logger.error(f"MANE build failed: {exc}")
                traceback.print_exc()
                record_failure("mane", args.genome, exc)
            exit_code = run_manifest("mane", args.path)
    except RuntimeError as exc:
        # Lock contention: another run owns data/; do not touch it or its manifest.
        shared_log.logger.error(str(exc))
        exit_code = 1

    sys.exit(exit_code)

# Calling main function
if __name__ == "__main__":
    main()
