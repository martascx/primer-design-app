# Copyright (c) 2026 Alberto Pessoa
# MIT License - see LICENSE in this directory.

"""General transcript dataset builder.
~~~
Merge MANE + clinical transcripts. MANE data = base. Add clinical transcripts
for genes that MANE does not cover. Within MANE, a gene that has both a MANE
Select and a MANE Plus Clinical transcript is represented by the Plus Clinical
one, since that is the transcript the clinical workflow targets. Generate JSON
outputs.

Pipeline steps (debug output under cache/debug/transcripts/, filenames mirror
the pipeline order):

    01_merged_hg38          HG38 MANE + clinical merge (debug)
    02_merged_hg19          HG19 MANE + clinical merge (debug)

This module composes the MANE and clinical builders, so it also depends on
their stages (see get_mane.py and get_clinical.py).
"""

import argparse
import os
import sys
import traceback
from pathlib import Path

import pandas as pd

from log import shared_log

from biomart.get_mane import build_mane, CACHE_DIR as MANE_CACHE_DIR
from biomart.get_mane import HG38_STAGES as MANE_HG38_STAGES, HG19_STAGES as MANE_HG19_STAGES
from biomart.get_clinical import build_clinical, CACHE_DIR as CLINICAL_CACHE_DIR
from biomart.get_clinical import HG38_STAGES as CLINICAL_HG38_STAGES, HG19_STAGES as CLINICAL_HG19_STAGES
from biomart.helper import (
    CACHE_ROOT,
    LOG_DIR,
    dataset_record,
    LOCK_NAME,
    STAGE_STATE,
    sort,
    exon_number,
    generate_json,
    record_failure,
    REQUESTED_GENOMES,
    reset_run_state,
    set_requested_genomes,
    run_lock,
    run_manifest,
    write_debug_tsv,
)

# Cache directory for the merge branch, one subdirectory per pipeline step.
CACHE_DIR = CACHE_ROOT / "transcripts"

# Cache filenames mirror the pipeline steps (see the module docstring).
MERGED_HG38 = "01_merged_hg38"
MERGED_HG19 = "02_merged_hg19"

def merge_mane_clinical(hg38_mane, hg19_mane, hg38_clinical, hg19_clinical, debug=False, cache_dir=CACHE_DIR):
    """
    Merge MANE & clinical datasets. MANE = base, add clinical genes not in MANE.
    
    Args:
        hg38_mane: MANE HG38 DataFrame
        hg19_mane: MANE HG19 DataFrame
        hg38_clinical: Clinical HG38 DataFrame
        hg19_clinical: Clinical HG19 DataFrame
        debug: Write debug TSV files
        cache_dir: Cache directory path. Default CACHE_DIR.
    
    Returns:
        tuple: (hg38_merged, hg19_merged)
    """
    
    def _merge_genome(mane_df, clinical_df, genome_version, step_label):
        if mane_df is None or mane_df.empty:
            return clinical_df
        if clinical_df is None or clinical_df.empty:
            return mane_df
        
        # Get genes already in MANE
        mane_genes = set(mane_df['HGNC symbol'].unique())
        
        # Filter clinical to genes NOT in MANE
        clinical_new = clinical_df[~clinical_df['HGNC symbol'].isin(mane_genes)].copy()
        
        if clinical_new.empty:
            shared_log.logger.info(f"{genome_version}: All clinical genes already in MANE")
            return mane_df
        
        # Merge: MANE + new clinical genes
        merged = pd.concat([mane_df, clinical_new], ignore_index=True)
        merged = sort(merged)
        merged = exon_number(merged)
        
        shared_log.logger.info(
            f"{genome_version}: MANE {len(mane_df)} exons + "
            f"{len(clinical_new)} clinical exons = {len(merged)} total"
        )
        
        if debug:
            write_debug_tsv(merged, f"{step_label}.tsv", cache_dir)

        return merged
    
    hg38_merged = _merge_genome(hg38_mane, hg38_clinical, "HG38", MERGED_HG38)
    hg19_merged = _merge_genome(hg19_mane, hg19_clinical, "HG19", MERGED_HG19)
    
    return hg38_merged, hg19_merged


def build_transcripts(genome='both', path='data', debug=False, cache_dir=CACHE_DIR,
                      mane_cache_dir=None, clinical_cache_dir=None):
    """Build the datasets: MANE, clinical, then the merged transcripts.
    Preference to MANE for each gene.

    Each branch keeps its own stage cache, so stages fetched for MANE or clinical
    are reused here instead of being downloaded twice. `cache_dir` is used only
    for this module's own merge output.

    Args:
        genome: 'hg19', 'hg38', or 'both'
        path: Output JSON directory
        debug: Write debug TSV files
        cache_dir: Cache directory for the transcripts merge step (default: CACHE_DIR)
        mane_cache_dir: Override for the MANE stage cache (default: get_mane.CACHE_DIR)
        clinical_cache_dir: Override for the clinical stage cache (default: get_clinical.CACHE_DIR)

    Returns:
        tuple: (hg38_df, hg19_df)
    """
    set_requested_genomes(genome)
    shared_log.logger.info("Building transcripts dataset: MANE + clinical")

    mane_cache_dir = mane_cache_dir or MANE_CACHE_DIR
    clinical_cache_dir = clinical_cache_dir or CLINICAL_CACHE_DIR

    # Get MANE data (reuses the MANE stage cache)
    hg38_mane, hg19_mane = build_mane(genome=genome, path=path, debug=debug,
                                      cache_dir=mane_cache_dir)

    # Get clinical data (reuses the clinical stage cache)
    hg38_clinical, hg19_clinical = build_clinical(genome=genome, path=path, debug=debug,
                                                  cache_dir=clinical_cache_dir)
    
    # Merge with MANE preference
    hg38_transcripts, hg19_transcripts = merge_mane_clinical(
        hg38_mane, hg19_mane, hg38_clinical, hg19_clinical, debug=debug, cache_dir=cache_dir
    )
    
    # Generate JSON (atomic dated write; retention runs after publish)
    empty = pd.DataFrame()
    records = [dataset_record("", "hg38"), dataset_record("", "hg19")]
    generate_json(
        hg38_transcripts if hg38_transcripts is not None else empty,
        hg19_transcripts if hg19_transcripts is not None else empty,
        path,
        prefix="",
        stage_state=STAGE_STATE,
        artifacts=records,
        manifest_stage="transcripts",
        required_stages={"hg38": MANE_HG38_STAGES | CLINICAL_HG38_STAGES,
                         "hg19": MANE_HG19_STAGES | CLINICAL_HG19_STAGES},
        publish_genomes=REQUESTED_GENOMES,
    )

    return hg38_transcripts, hg19_transcripts


def main():
    """Entry point. Parse CLI args and build transcript datasets.

    CLI Arguments:
        --genome: 'hg19', 'hg38', or 'both' (default: 'both').
        --path: Output directory for JSON files (default: 'data').
        --debug: Write debug TSV files to cache directory.
        --log_name: Base name of the log file (default: log to stdout).

    Returns:
        None. Exits non-zero when any requested dataset failed.
    """
    parser = argparse.ArgumentParser(description='Build general genome transcript dataset (MANE + clinical).')
    parser.add_argument('--genome', type=str, choices=['hg19', 'hg38', 'both'], default='both',
                        help='Which genome(s) to build: hg19, hg38, or both (default).')
    parser.add_argument('--path', type=str, default='data', help='Output directory for JSON files')
    parser.add_argument('--log_name', type=str, help="Base name of the log file (default: log to stdout).")
    parser.add_argument('--debug', action='store_true', help='Write debug TSV files')
    args = parser.parse_args()

    log_level = "DEBUG" if args.debug else "INFO"
    if args.log_name:
        shared_log.logger = shared_log.Logging(basename=args.log_name, foldername=LOG_DIR, log_level=log_level).get_logger()
    shared_log.logger.setLevel(getattr(shared_log.logging, log_level))

    reset_run_state()
    lock_path = Path(args.path) / LOCK_NAME
    start_time = None
    exit_code = 0
    try:
        with run_lock(lock_path):
            # Delimit this run in the log. Several runs can share one log file on
            # the same day, so without a header an aborted run cannot be told apart
            # from the run that succeeded.
            start_time = shared_log.log_header({
                "stage": "transcripts",
                "genome": args.genome,
                "data_dir": str(Path(args.path).resolve()),
                "mane_cache": str(Path(MANE_CACHE_DIR).resolve()),
                "clinical_cache": str(Path(CLINICAL_CACHE_DIR).resolve()),
                "pid": os.getpid(),
            })
            try:
                build_transcripts(genome=args.genome, path=args.path, debug=args.debug)
                success = True
            except Exception as exc:  # noqa: BLE001 - recorded, then reported via manifest
                shared_log.logger.error(f"Transcripts build failed: {exc}")
                traceback.print_exc()
                record_failure("transcripts", args.genome, exc)
                success = False
            exit_code = run_manifest("transcripts", args.path)
            shared_log.log_footer(start_time, success=exit_code == 0,
                                  error_message=None if exit_code == 0 else "dataset build failed")
    except RuntimeError as exc:
        # Lock contention: another run owns data/; do not touch it or its manifest.
        shared_log.logger.error(str(exc))
        exit_code = 1

    sys.exit(exit_code)

# Calling main function
if __name__ == "__main__":
    main()
