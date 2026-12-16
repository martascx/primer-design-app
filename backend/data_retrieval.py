# Copyright (C) 2026 Alberto Pessoa <pessoa.am@gmail.com>
# Copyright (C) 2026 Marta Carvalho <martasc@ua.pt>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Affero General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Affero General Public License for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# See LICENSE for the full AGPLv3 license.

"""Data Retrieval Script
~~~~~~~~~~~~~~~~~~~~~

- Retrieves necessary MANE genomic data from Biomart and outputs JSON file with genomic information.
  If file is older than 7 days, file is updated and retrieved.
- Allows for obtention of FASTA sequences of gene and exon of a given gene, via requests with the NCBI Entrez
  interface.

Uses biomart.get_transcripts for data retrieval and transformation.
"""

import requests
import os
import json
import argparse
import re
from datetime import datetime
from log import shared_log
from pathlib import Path
from Bio import SeqIO
import io
import math
import time
# The genome cache builder is imported lazily (see build_genome) because
# importing biomart pulls in its reference-data downloaders.

# Repo root = parent of backend/
REPO_ROOT = Path(__file__).resolve().parent.parent

# Data directory: env var wins, else repo-local data/
DATA_DIR = Path(os.environ.get("PRIMER_DATA_DIR", REPO_ROOT / "data"))

# Genome JSON staleness (days) before rebuild
GENOME_MAX_AGE_DAYS = 7

# Offset to region of interest to ensure successful sequencing.
OFFSET = 50

# Per-gene keys in the genome JSON that hold metadata, not a RefSeq transcript.
# The transcript is the first other key carrying exons; that rule is used by
# get_transcript / get_exons / obtain_gene_fasta and by the app's gene list.
GENE_META_KEYS = frozenset({
    "chromosome", "strand",
    "5' UTR start", "5' UTR end", "3' UTR start", "3' UTR end",
})

# Default data retrieval args
DATA_RETRIEVAL_ARGS = {
    'trim_utr': True,
    'padding': 500,
    'data_dir': DATA_DIR,
    'extra_padding': 90,
}

# Default DMSO ladder (% DMSO tried by the recommendation loop)
DMSO_LADDER = [0, 10, 15, 20, 25]

# Corrected-Tm threshold above which more DMSO is recommended.
TM_CORR_MAX = 91

# Rung 1 (0% DMSO) gets its own cutoff: lab MIX1 pairs extend slightly above
# TM_CORR_MAX. Calibrated on 2154 pairs: 75.9% -> 76.8% exact, CV-stable.
MIX1_TM_CORR_MAX = 92.5

# von Ahsen et al. (2001): Tm drops ~0.75 °C per 1% DMSO. NOT fitted to data.
DEFAULT_DMSO_FACTOR = 0.75

NCBI_RETRIES = 3

NCBI_TIMEOUT = 30

_GENOME_CACHE = {}

def mutalyzer_normalize(description):
    """Normalize an HGVS description with the public ``mutalyzer.nl`` API.

    Shared by variant_search / convert_coordinates / input_coordinates;
    a single implementation of the normalization + error handling.

    The return value keeps the API's JSON shape (``corrected_description``,
    ``equivalent_descriptions``, ...) because every caller parses those keys.

    Args:
        description (str): e.g. 'NC_000019.10:g.58353193_58353597' or
            'NM_130786.4:c.6400_7201del'.

    Returns:
        tuple: ``(data, unreachable)``.
            - data (dict or None): the normalized description mapping, or None
              when Mutalyzer could not process the input.
            - unreachable (bool): True when the request could not be completed
              at all (timeout, connection error, non-2xx status) as opposed to
              the service answering with something unusable. Callers that loop
              over many descriptions use it to stop asking a service that is
              down; a service that answers keeps returning unreachable=False.
    """
    url=f"https://mutalyzer.nl/api/normalize/{description}"

    try:
        r = requests.get(url, timeout=10)
        r.raise_for_status()
        coordinates = r.json()
        return coordinates, False
    except requests.exceptions.RequestException as e:
        shared_log.logger.error(f"HTTP request failed for {description}: {e}. URL: {url}")
        return None, True
    except ValueError as e:
        shared_log.logger.error(f"Failed to parse JSON response for {description}: {e}")
        return None, False

def find_latest_dated_file(data_dir, prefix):
    """Find the newest date-suffixed file in data_dir matching '{prefix}_*.json'.

    Shared by update_file and load_json (audit 5.8).

    Args:
        data_dir (Path): directory to search.
        prefix (str): filename prefix, e.g. 'hg38'.

    Returns:
        tuple: (Path, datetime.date) of the newest file, or None.
    """
    files = list(Path(data_dir).glob(f"{prefix}_*.json"))
    if not files:
        return None

    files_with_dates = []
    for f in files:
        match = re.search(r'(\d{4})-(\d{2})-(\d{2})', f.stem)
        if match:
            try:
                file_date = datetime.strptime(match.group(0), "%Y-%m-%d").date()
                files_with_dates.append((f, file_date))
            except ValueError:
                continue

    if not files_with_dates:
        return None

    files_with_dates.sort(key=lambda x: x[1])
    return files_with_dates[-1]

def ncbi_params(chrom, strand, seq_start, seq_stop):
    """Build the Entrez efetch params dict for a chromosome/strand/window.

    Maps X->23, Y->24 and zero-pads 1-digit chromosome numbers, matching the
    NCBI accession scheme NC_0000NN.

    Args:
        chrom (str): chromosome symbol from the genome JSON ('1'..'22','X','Y').
        strand (int): 1 forward, -1 reverse.
        seq_start (int): 1-based start of the window.
        seq_stop (int): 1-based stop of the window.

    Returns:
        dict: efetch params (with strand=2 for reverse strand).
    """
    if chrom == 'X':
        chrom = '23'
    elif chrom == 'Y':
        chrom = '24'

    accession = ("NC_00000" if int(chrom) < 10 else "NC_0000") + str(chrom)

    params = {
        "db": "nuccore",
        "id": accession,
        "rettype": "fasta",
        "retmode": "text",
        "seq_start": seq_start,
        "seq_stop": seq_stop,
    }
    if int(strand) == -1:
        params["strand"] = 2
    return params

def parse_sequence_description(description):
    """Parse a FASTA/sequence description into chromosome/strand/coordinates.

    Single home for the description format 'NC_0000NN.N:c?START-END' (the
    RefSeq-style descriptions produced by obtain_fasta and the app's FASTA
    task). Previously parsed twice with the same regexes: by the app
    (helper.py, for the external-links table) and inline in
    backend.primers.downstream_files (for the per-platform files).

    Args:
        description (str): Sequence description, e.g.
            'NC_000013.11:c.32817794-32816738' or the chr-form
            'chr1:32817794-32816738'.

    Returns:
        dict or None: {'chromosome_ref' (full accession), 'chromosome_number'
        (int), 'chromosome_number_str' (string form, for file writers that
        embed the number in filenames/URLs), 'strand' (1/-1), 'coords_start'
        (int), 'coords_end' (int)} — or None when the description doesn't
        carry a parseable accession and coordinate pair.
    """
    if not description:
        return None

    result = {}

    # Parse chromosome info
    chrom_match = re.search(r'NC_0*([0-9]+)\.([0-9]+)', description)
    if chrom_match:
        result['chromosome_ref'] = chrom_match.group(0)
        result['chromosome_number'] = int(chrom_match.group(1))
        result['chromosome_number_str'] = chrom_match.group(1)
    else:
        chrom_match = re.search(r'chr([1-9]+)', description)
        if chrom_match:
            result['chromosome_number'] = int(chrom_match.group(1))
            if int(chrom_match.group(1)) < 10:
                result['chromosome_ref'] = "NC_00000" + str(chrom_match.group(1))
            else:
                result['chromosome_ref'] = "NC_0000" + str(chrom_match.group(1))
            result['chromosome_number_str'] = str(chrom_match.group(1))
        if not chrom_match:
            return None

    # Parse strand and start coord
    result['strand'] = None
    start_match = re.search(r':c?([0-9]+)', description)
    if not start_match:
        return None
    result['strand'] = -1 if 'c' in start_match.group(0) else 1
    result['coords_start'] = int(start_match.group(1))

    # Parse end coord
    end_match = re.search(r'-([0-9]+)', description)
    if not end_match:
        return None

    result['coords_end'] = int(end_match.group(1))

    return result

def fetch_with_retry(url, params=None, timeout=NCBI_TIMEOUT, retries=NCBI_RETRIES, backoff_base=2):
    """GET with exponential-backoff retries. Returns the Response or None.

    Shared by obtain_fasta / obtain_gene_fasta (audit 5.7); centralises the
    sleep/retry/logging that was duplicated in both functions.
    """
    r = None
    for attempt in range(retries):
        try:
            time.sleep(backoff_base)
            r = requests.get(url, params=params, timeout=timeout)
            if r.status_code != 200:
                raise requests.RequestException(f"HTTP {r.status_code}")
            return r
        except requests.RequestException as e:
            if attempt == retries - 1:
                shared_log.logger.exception(e)
                return None
            wait_time = backoff_base ** attempt
            shared_log.logger.warning(f"Retry {attempt + 1}/{retries} in {wait_time}s")
            time.sleep(wait_time)
    return r

def exon_length(gene, exon, trim_utr=True, padding=0, data_dir=DATA_DIR):
    """
    Obtains exon length and extracts transcriptomic coordinates.

    Splits one exon into coding-coordinate (start, end) chunks of up to ~500
    bp (larger exons tile into int(size/500)+1 contiguous parts). The
    coordinates are cumulative across the transcript: each exon's chunks
    continue where the previous exon's coding sequence ended.

    Args:
        gene (str): Gene name.
        exon (str|int): Exon number to tile.
        trim_utr (bool, optional): Whether to trim UTRs (default = True,
            matching the historical callers obtain_fasta/variant_search/CLI).
        padding (int, optional): Padding for splice site regions
            (default = 0). The Shiny app passes the user's padding so the
            exon-portion choices match what get_exons shows in the exon
            dropdown.
        data_dir (Path, optional): Directory containing the genome JSON
            files (default = DATA_DIR).

    Returns:
        list[tuple[int, int]]: (start, end) coding-coordinate chunks of the
            requested exon; empty list when the gene is unknown or the exon
            is not part of it.
    """
    choices=[]
    exon_list_ncbi = get_exons(gene, trim_utr=trim_utr, padding=padding,
                               data_dir=data_dir)
    exon_start = 1
    exon_end = 0

    for exon_number in exon_list_ncbi:
        size=exon_number['size']
        if int(exon_number['number']) == int(exon):
            # Actual exon coordinates (without padding/offset) for calculating primer regions
            if size/500<=1:
                exon_end+=size
                choices.append((exon_start, exon_end))
                exon_start=exon_end+1
            else:
                trims=int(size/500)
                for i in range(0, trims+1):
                    seq_end=math.floor(exon_start+(size/(trims+1)-1))
                    choices.append((exon_start, seq_end))
                    exon_start=math.floor(seq_end+1)
        else:
            exon_end += size
            exon_start = exon_end + 1

    return choices

def generate_json(genes_dict, data_dir=DATA_DIR):
    """
    Converts nested genes dict into JSON and writes it to disk.

    Args:
        genes_dict (dict): Nested dict of gene records from biomart.get_transcripts.
        data_dir (Path, optional): BASE data directory where JSON files will be saved (default = DATA_DIR).
    """

    os.makedirs(data_dir, exist_ok=True)

    if genes_dict:
        with open(os.path.join(data_dir, f"hg38_{datetime.today().strftime('%Y-%m-%d')}.json"), "w") as f:
            json.dump(genes_dict, f, indent=4)    
        
        shared_log.logger.info(f"Exported JSON with {len(genes_dict)} genes.")
    else:
        shared_log.logger.warning("No data to export.")

def build_genome(data_dir=DATA_DIR):
    """
    Builds the genome cache (hg38) through the bundled biomart package.

    Retrieves MANE (Select + Plus Clinical) and clinical transcripts from
    Ensembl BioMart, merges them and writes ``hg38_<date>.json`` into
    ``data_dir``.

    Needs network access on first use: the BioMart queries are slow (minutes)
    and the HGNC reference file is downloaded once into ``hgnc/``.
    """
    from biomart.get_transcripts import build_transcripts
    from biomart.helper import df_to_json

    shared_log.logger.info("Building genome dataset using biomart.get_transcripts")

    hg38_df, _ = build_transcripts(genome='hg38', path=str(data_dir), debug=False)

    if hg38_df is not None and not hg38_df.empty:
        hg38_nested = df_to_json(hg38_df)
        generate_json(hg38_nested, data_dir=data_dir)
    else:
        shared_log.logger.warning("No hg38 data generated from biomart.get_transcripts")

    return

# Update JSON files
def update_file(genome='hg38', data_dir=DATA_DIR, max_age_days=GENOME_MAX_AGE_DAYS):
    """
    Builds genome files via build_transcripts(). If successful, deletes old {genome}*.json files.

    Args:
        genome (str): Genome version (e.g., 'hg38', 'hg19').
        data_dir (Path, optional): Directory where JSON files will be searched (default = DATA_DIR).
        max_age_days (int, optional): Maximum age of existing JSON file in days before it is considered outdated (default = 7).
    """

    shared_log.logger.info(f"Checking for existing {genome} JSON files in {data_dir}...")

    def _find_latest_file():
        return find_latest_dated_file(data_dir, genome)

    result = _find_latest_file()

    needs_build = False

    if result is None:
        shared_log.logger.info(f"No {genome} JSON found. Building new file.")
        needs_build = True
    else:
        _, file_date = result
        days_old = (datetime.today().date() - file_date).days
        if days_old >= max_age_days:
            shared_log.logger.info(
                f"{genome} file is {days_old} days old. Rebuilding."
            )
            needs_build = True

    if needs_build:
        old_files = list(data_dir.glob(f"{genome}_*.json"))
        if genome == 'hg38':
            build_genome(data_dir)
        else:
            from biomart.get_transcripts import build_transcripts
            build_transcripts(genome, path=data_dir)

        today_file = data_dir / f"{genome}_{datetime.today().strftime('%Y-%m-%d')}.json"

        if not today_file.exists():
            raise FileNotFoundError(f"Failed to create {genome} JSON file.")

        for file in old_files:
            if file.exists() and file != today_file:
                shared_log.logger.info(f"Deleting old file: {file.name}")
                file.unlink()

        return today_file
    
    shared_log.logger.info(f"Latest {genome} file is {result[0]}, created on {result[1]}. No update needed.")

    return result

def choose_directory(gene, data_dir=DATA_DIR):
    """
    Chooses a directory to write files to. If a directory with the name of the gene already exists, it will be used. 
    Otherwise, a new directory will be created.

    Args:
        gene (str): Gene name.
        data_dir (Path, optional): BASE data directory (default = DATA_DIR).

    Returns:
        Path: Per-gene directory (gene_dir = data_dir/gene) to write files to.
    """

    try:
        gene_dir=Path(f'{data_dir}/{gene}')
        gene_dir.mkdir(parents=True, exist_ok=True)
    except Exception as e:
        shared_log.logger.error(f"Error creating directory for gene {gene}: {e}")
        return None
    return (gene_dir)

def load_json(data_dir=DATA_DIR): 
    """
    Load genome data from most recent hg38 JSON file by date.
    If no valid file found or file is older than 7 days, triggers update_file() to regenerate.

    Args:
        data_dir (Path, optional): Directory where JSON files will be searched (default = DATA_DIR).

    Returns:
        dict: Parsed JSON data containing genome annotation.
    """
    
    def _find_latest_file():
        return find_latest_dated_file(data_dir, "hg38")
    
    # Initial file discovery
    result = _find_latest_file()
    
    if result is None:
        shared_log.logger.warning("No hg38 JSON file found. Generating new file.")
        update_file(data_dir=data_dir)
        result = _find_latest_file()
    
    if result is None:
        raise FileNotFoundError("Failed to generate hg38 JSON file.")
    
    filename, most_recent_date = result
    
    # Check if most recent file is older than the staleness limit
    days_old = (datetime.today().date() - most_recent_date).days
    if days_old >= GENOME_MAX_AGE_DAYS:
        shared_log.logger.info(f"Most recent file is {days_old} days old. Regenerating.")
        try:
            update_file(data_dir=data_dir)
        except Exception as exc:
            shared_log.logger.warning(
                f"Genome rebuild failed ({type(exc).__name__}: {exc}); "
                f"using the {days_old}-day-old {filename.name} as-is.")
        result = _find_latest_file()
        if result:
            filename = result[0]

    mtime = os.path.getmtime(filename)
    cached = _GENOME_CACHE.get(str(filename))
    if cached is not None and cached[0] == mtime:
        return cached[1]

    with open(filename) as file:
        data = json.load(file)
    _GENOME_CACHE[str(filename)] = (mtime, data)
    return data

def get_exons(input_gene, trim_utr, padding, offset=OFFSET, data_dir=DATA_DIR):
    """
    Retrieve exon information for a given gene.

    Args:
        input_gene (str): Gene name.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        offset (int): Offset for the exon of interest.
        data_dir (Path): Directory containing data files.

    Returns:
        exon_list (list[dict]): List of exons for the gene, where each exon dict contains:
            - gene (str): Gene symbol
            - reference (str): NCBI accession code for gene
            - strand (int): Strand orientation (1 for forward, -1 for reverse)
            - chrom (str): Chromosome
            - start_ncbi (int): Start position for NCBI retrieval (WITH padding/offset)
            - end_ncbi (int): End position for NCBI retrieval (WITH padding/offset)
            - start_actual (int): Actual exon start (WITHOUT padding/offset)
            - end_actual (int): Actual exon end (WITHOUT padding/offset)
            - number (str): Exon number
            - size (int): Actual exon length in base pairs (no padding)
    """

    genes_data = load_json(data_dir=data_dir)

    if input_gene not in genes_data:
        shared_log.logger.error(f"Gene {input_gene} not found in data.")
        return []

    gene = genes_data[input_gene]
    chrom = gene['chromosome']
    strand = int(gene['strand'])

    # Find refseq_id (first key that isn't a metadata field)
    reference = None
    for key in gene.keys():
        if key not in GENE_META_KEYS:
            # This is a refseq_id; get exons from its transcript list
            transcript_list = gene[key]
            if isinstance(transcript_list, list) and len(transcript_list) > 0:
                exons = transcript_list[0].get("exons", [])
                reference = key
                break

    if not exons or not reference:
        shared_log.logger.error(f"No exon data found for gene {input_gene}.")
        return []

    start = 1
    exon_list = []

    for exon in exons:
        trimmed_exon_start = exon['start']
        trimmed_exon_end = exon['end']
    
        if strand == 1:
            if trim_utr:
                # Trim 5' UTR (a None boundary means the UTR is not annotated —
                # skip that side's trim instead of crashing the whole lookup.
                utr5_end = gene.get("5' UTR end")
                utr3_start = gene.get("3' UTR start")
                if utr5_end is not None and utr5_end >= exon['end']: 
                    shared_log.logger.info('Exon ' + str(exon['exon_number']) + ' is fully composed of an UTR region.')
                    continue

                # Trim 3' UTR
                if utr3_start is not None and utr3_start <= exon['start']: 
                    shared_log.logger.info('Exon ' + str(exon['exon_number']) + ' is fully composed of an UTR region.')
                    continue
                
                trimmed_exon_start = max(exon['start'], (utr5_end + 1)) if utr5_end is not None else trimmed_exon_start
                trimmed_exon_end = min(exon['end'], utr3_start - 1) if utr3_start is not None else trimmed_exon_end

            exon_size = trimmed_exon_end - trimmed_exon_start + 1

        else:
            if trim_utr:
                # Trim 5' UTR / 3' UTR with None guards (see + strand branch)
                utr5_start = gene.get("5' UTR start")
                utr3_end = gene.get("3' UTR end")
                if utr5_start is not None and utr5_start <= exon['start']: 
                    shared_log.logger.info('Exon ' + str(exon['exon_number']) + ' is fully composed of an UTR region.')
                    continue

                # Trim 3' UTR
                if utr3_end is not None and utr3_end >= exon['end']: 
                    shared_log.logger.info('Exon ' + str(exon['exon_number']) + ' is fully composed of an UTR region.')
                    continue

                trimmed_exon_start = max(exon['start'], utr3_end + 1) if utr3_end is not None else trimmed_exon_start
                trimmed_exon_end = min(exon['end'], (utr5_start - 1)) if utr5_start is not None else trimmed_exon_end
            
            exon_size = trimmed_exon_start - trimmed_exon_end - 1 #reverse stranded, so calculations are simetric.
            exon_size = -exon_size
        
        
        # Padded coordinates
        seq_start_padded = max(1, trimmed_exon_start - padding - offset)
        seq_end_padded = trimmed_exon_end + padding + offset

        exon_list.append({
            'gene': input_gene,
            'reference': reference,
            'strand': strand,
            'chrom': chrom,
            'start_padded': seq_start_padded,
            'end_padded': seq_end_padded,
            'start_exon': trimmed_exon_start,
            'end_exon': trimmed_exon_end,
            'number': exon['exon_number'],
            'size': exon_size})
        start += exon_size
                    
    return sorted(exon_list, key=lambda x:x['number']) #automatically sort by exon number (ascending)

def obtain_gene(refseq, data_dir=DATA_DIR):
    """
    Obtains a gene when only a RefSeq is given.

    Args:
        refseq (str): RefSeq accession, with or without version.
        data_dir (Path, optional): BASE data directory with the genome JSON
            (default = DATA_DIR).

    Returns:
        tuple: (gene_symbol, strand); (None, None) when the RefSeq is unknown.
    """
    gene = None
    strand = None
    genes=load_json(data_dir)
    for entry in genes:  
        for key in genes[entry]:
            if refseq in key:
                gene=entry
                strand=genes[gene]['strand']     

    return (gene, strand)

def get_transcript(input_gene, data_dir=DATA_DIR):
    """
    Return the RefSeq transcript the app would design primers on for a gene.

    get_exons picks the first RefSeq key of the gene record in the genome
    JSON (MANE Select from biomart.df_to_json); this helper exposes the same
    choice so the UI can show the transcript BEFORE any primers are
    designed (meeting §3.1 — exon numbering differs between transcripts).

    Args:
        input_gene (str): Gene symbol.
        data_dir (Path): Directory containing the genome JSON files.

    Returns:
        str or None: RefSeq transcript ID (e.g. 'NM_000937'), or None when
            the gene is unknown or carries no usable transcript entry.
    """
    genes_data = load_json(data_dir=data_dir)

    gene = genes_data.get(input_gene)
    if not gene:
        return None

    for key in gene.keys():
        if key not in GENE_META_KEYS:
            transcript_list = gene[key]
            if isinstance(transcript_list, list) and len(transcript_list) > 0:
                exons = transcript_list[0].get("exons", [])
                if exons:
                    return key
    return None

def obtain_fasta(gene, exon, trim_utr, padding, data_dir=DATA_DIR, coordinates=None):
    """
    Retrieve FASTA sequence for a given exon of a chosen gene via Entrez. Note: an exponential backoff delay 
    of 2 seconds is added before requests to avoid server overload.

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): Directory containing data files.

    Returns:
        dict: Dictionary containing:
            - 'fasta': SeqIO object with FASTA sequence
            - 'target': [position, length] of actual exon coords for primer3 TARGET
            - 'excluded_region': [[start, length], ...] of offset regions for primer3 EXCLUDED_REGION
        None: If FASTA sequence is not found or request fails.
    """
    exon_choices=exon_length(gene, exon, data_dir=data_dir)
    if coordinates != None:
        coordinates_start=re.search(r'c\.([0-9]+)', coordinates)
        coordinates_end=re.search(r'\_([0-9]+)', coordinates)

        if coordinates_start:
            coordinates_start=int(coordinates_start.group(1))
        if coordinates_end:
            coordinates_end=int(coordinates_end.group(1))
    else:
        coordinates_start=exon_choices[0][0]
    
    length=0
    
    for tmp in exon_choices:
        if int(tmp[0])==coordinates_start: 
            start= length + 1
            end=int(tmp[1])-int(tmp[0]) + 1 + length
            break
        else:
            start=int(tmp[0])
            end=int(tmp[1]) + 1
            length=length+(end-start)

    #Reset positions according to exon and not coding coordinates so target stays in coding portion of the exon.
    coordinates_start=start
    coordinates_end=end

    exon_list_ncbi = get_exons(gene, trim_utr, padding, data_dir=data_dir)

    if not exon_list_ncbi:
        shared_log.logger.error(f"No exon data found for gene {gene}. Cannot obtain FASTA sequence.")
        return None

    gene_dir = choose_directory(gene, data_dir=data_dir)

    shared_log.logger.info(f'Obtaining FASTA sequence for gene {gene}, exon {exon}.')
    
    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    fasta = None

    for exon_number in exon_list_ncbi:
        if exon_number['number'] == int(exon):
            strand = exon_number['strand']
            refseq = exon_number['reference']
            
            chrom = exon_number['chrom']

            # Use coordinates with padding/offset for sequence retrieval
            seq_start = exon_number['start_padded']
            seq_stop = exon_number['end_padded']
               
            # Actual exon coordinates (without padding/offset) for calculating primer regions
            actual_start = int(exon_number['start_exon'])
            actual_end = int(exon_number['end_exon'])

            shared_log.logger.info(f"Padded exon coordinates: {seq_start}-{seq_stop} (strand {strand})")
            shared_log.logger.info(f"Actual exon coordinates: {actual_start}-{actual_end} (strand {strand})")

            params = ncbi_params(chrom, strand, seq_start, seq_stop)

            r = fetch_with_retry(url, params=params, backoff_base=3)

            if r is None:
                return None
                
            try:
                seq_record = SeqIO.read(io.StringIO(r.text), format="fasta")
                seq_record.description = f"{seq_record.id} Gene {gene}, Exon {exon}"
                fasta = seq_record
            except Exception as e:
                shared_log.logger.exception(e)
                return None
            break

    if fasta is not None:
        with open(os.path.join(gene_dir, f"{gene}_Exon_{exon}_{datetime.today().strftime('%Y-%m-%d')}.fasta"), "w") as f:
            SeqIO.write(fasta, f, format="fasta-2line")
            shared_log.logger.info("FASTA sequence written to file: " + f"{gene}_Exon_{exon}_{datetime.today().strftime('%Y-%m-%d')}.fasta")
        
        shared_log.logger.info('FASTA sequence obtained for gene and exon.')
        
        # Calculate coordinates for primer3
        # TARGET: position and length of actual exon within retrieved sequence
        # For NCBI coordinate mapping, use min/max to handle both sense and antisense
        seq_min = min(seq_start, seq_stop)
        actual_min = min(actual_start, actual_end)
        actual_max = max(actual_start, actual_end)

        shared_log.logger.info(f"Seq min: {seq_min}, Actual min: {actual_min}, Actual max: {actual_max}")
        
        # Position of actual exon within retrieved sequence (1-based)
        target_start = actual_min - seq_min + coordinates_start

        target_length = coordinates_end-coordinates_start + 1 #actual_max-actual_min implies that some primers cannot be found due to amplicon size being too large
        
        target = [target_start, target_length]
        
        # Excluded regions: offset regions on both sides to prevent primers near exon boundaries
        # Left offset region: from start of sequence to OFFSET
        # Right offset region: from (sequence_length - OFFSET) to end
        excluded_region = [
            [target_start - OFFSET, OFFSET],                    # Left offset region (1-based)
            [target_start + target_length, OFFSET]  # Right offset region (1-based)
        ]

        shared_log.logger.info(f"Calculated TARGET for primer3: {target}")
        shared_log.logger.info(f"Calculated EXCLUDED_REGION for primer3: {excluded_region}")

        return {
            'fasta': fasta,
            'refseq': refseq,
            'chrom': chrom,
            'genomic_coords': (seq_start, seq_stop),
            'target': target,
            'excluded_region': excluded_region
        }
    else:
        return None

def obtain_gene_fasta(input_gene, padding, offset=OFFSET, data_dir=DATA_DIR):
    """
    Retrieve FASTA sequence and exon start/end positions for a given gene via Entrez. The sequence is limited by the 
    UTR regions (i.e., sequence is not trimmed according to UTR regions). Note: a delay of 1 second is added before requests
    to avoid server overload.

    Args:
        input_gene (str): Gene name.
        padding (int): Padding for splice site regions.
        offset (int): Offset for the gene of interest.
        data_dir (Path): Directory containing data files.

    Returns:
        fasta (seqRecord object): SeqIO object containing a header line followed by the sequence lines.
        exon_dict (dict): Dictionary containing exon numbers as keys and lists of start and end positions of exons as values.
        None: If FASTA sequence is not found or request fails.
    """
    genes_data = load_json(data_dir=data_dir)

    if input_gene not in genes_data:
        shared_log.logger.error(f"Gene {input_gene} not found in data.")
        return (None, {})

    gene = genes_data[input_gene]
    chrom = gene['chromosome']
    strand = int(gene['strand'])

    # Find exons from first refseq_id
    exons = []
    for key in gene.keys():
        if key not in GENE_META_KEYS:
            transcript_list = gene[key]
            if isinstance(transcript_list, list) and len(transcript_list) > 0:
                exons = transcript_list[0].get("exons", [])
                break

    if not exons:
        shared_log.logger.error(f"No exon data found for gene {input_gene}. Cannot obtain FASTA sequence.")
        return (None, {})

    if strand == 1:
        if exons[0]['exon_number'] == 1:
            start = gene.get("5' UTR start") or exons[0]['start']
            start -= padding - offset
            end = gene.get("3' UTR end") or exons[-1]['end']
            end += padding + offset
        else:
            shared_log.logger.error(f"Unexpected exon numbering for gene {input_gene} on forward strand: first exon number is {exons[0]['exon_number']}. Cannot determine gene boundaries.")
            return (None, {})
    else:
        if exons[-1]['exon_number'] == 1:
            start = gene.get("5' UTR end") or exons[-1]['end']
            start += padding + offset
            end = gene.get("3' UTR start") or exons[0]['start']
            end -= padding - offset
        else:
            shared_log.logger.error(f"Unexpected exon numbering for gene {input_gene} on reverse strand: last exon number is {exons[-1]['exon_number']}. Cannot determine gene boundaries.")
            return (None, {})
    
    gene_dir =  choose_directory(input_gene, data_dir=data_dir)

    exon_dict={}
    
    for exon in exons:    
        if strand==-1:
            key=int(exon['exon_number'])
            exon_dict[key]=[start - exon['end'], start - exon['start']+1]
        else:
            key=int(exon['exon_number'])
            exon_dict[key]=[exon['start']-start, exon['end']+1-start]

    url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

    fasta = None

    # Reuse the sequence already on disk for this gene, and for the same genomic
    # window: the window depends on the padding, so a different padding must be
    # fetched again. A batch over thousands of pairs would otherwise make one
    # NCBI round trip per pair.
    cached = sorted(gene_dir.glob(f"{input_gene}_????-??-??.fasta"))
    if cached:
        try:
            record = SeqIO.read(cached[-1], format="fasta")
        except Exception:
            record = None
        # start > end on the reverse strand, so compare spans, not differences
        if record is not None and len(record.seq) == abs(end - start) + 1:
            shared_log.logger.info(f'Using cached FASTA for gene {input_gene}.')
            return (record, exon_dict)

    shared_log.logger.info(f'Obtaining FASTA sequence for gene {input_gene}.')
    
    params = ncbi_params(chrom, strand, start, end)

    r = fetch_with_retry(url, params=params, backoff_base=2)

    if r is None:
        return (None, exon_dict)
    
    try:
        seq_record = SeqIO.read(io.StringIO(r.text), format="fasta")
    except Exception as e:
        shared_log.logger.exception(e)
        return (None, exon_dict)
    seq_record.description = f"{seq_record.id} Gene {input_gene}"
    fasta = seq_record

    if fasta is not None:
        shared_log.logger.info('FASTA sequence obtained.')
        with open(os.path.join(gene_dir, f"{input_gene}_{datetime.today().strftime('%Y-%m-%d')}.fasta"), "w") as f:
            SeqIO.write(fasta, f, format="fasta-2line")
            shared_log.logger.info("FASTA sequence written to file: " + f"{input_gene}_{datetime.today().strftime('%Y-%m-%d')}.fasta")
        return (fasta, exon_dict)
    else:
        return (None, exon_dict)

def load_fasta(gene, exon, data_dir=DATA_DIR):
    """
    Allows for manual loading of a .fasta file corresponding to the gene and exon of interest, in order to avoid high volume/too many 
    requests. The function then selects the file, and parses it using BioPython's SeqIO. It then returns the SeqRecord object for each record 
    in the file.

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        data_dir (Path): BASE data directory; the per-gene folder is derived from it.

    Returns:
        sequence (seqRecord.Seq object): Nucleotide sequence and ID of the FASTA file parsed.
    """
    gene_dir = choose_directory(gene, data_dir)

    files = sorted(gene_dir.glob(f"{gene}_Exon_{exon}_*.fasta"))

    if len(files) == 0:
        obtain_fasta(gene, exon, False, 500, data_dir)
        files = sorted(gene_dir.glob(f"{gene}_Exon_{exon}_*.fasta"))

    if len(files) == 0:
        shared_log.logger.error(f"No FASTA file found for {gene} exon {exon} and fetch failed.")
        return None, None

    filename = files[-1]
    
   
    record = SeqIO.read(filename, format="fasta")
    
    return record.description, record.seq

def load_gene_fasta(gene, data_dir=DATA_DIR):
    """
    Allows for manual loading of a .fasta file corresponding to the gene of interest, in order to avoid high volume/too many requests. 
    The function then selects the file, and parses it using BioPython's SeqIO. It then returns the SeqRecord object for each record 
    in the file.

    Args:
        gene (str): Gene name.
        data_dir (Path): BASE data directory; the per-gene folder is derived from it.

    Returns:
        sequence (seqRecord.Seq object): Nucleotide sequence and ID of the FASTA file parsed.
    """
    gene_dir = choose_directory(gene, data_dir)

    # Pattern excludes exon FASTAs (gene_Exon_N_date) by requiring a date suffix right after gene.
    files = sorted(gene_dir.glob(f"{gene}_????-??-??.fasta"))
    
    if len(files) == 0:
        obtain_gene_fasta(gene, 500, data_dir=data_dir)
        files = sorted(gene_dir.glob(f"{gene}_????-??-??.fasta"))

    if len(files) == 0:
        shared_log.logger.error(f"No FASTA file found for gene {gene} and fetch failed.")
        return None, None

    filename = files[-1]
    
    record = SeqIO.read(filename, format="fasta")
    
    return record.description, record.seq

def main():
    """
    Checks for JSON file on directory. If not present or outdated (+7 days old), creates a new JSON file with genomic features.
    Then, parse command-line arguments and obtain the FASTA sequence for a specified gene and exon. 
    """

    parser = argparse.ArgumentParser(description='Obtain FASTA sequences for genes and exons.')
    subparsers = parser.add_subparsers(dest='command', help='Available commands')
    
    # Subparser for obtain_fasta
    fasta_parser = subparsers.add_parser('obtain-fasta', help='Obtain FASTA sequence for specific exon.')
    fasta_parser.add_argument('--gene', required=True, help="Gene of interest.")
    fasta_parser.add_argument('--exon', type=int, required=True, help="Exon of interest.")
    fasta_parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=DATA_RETRIEVAL_ARGS['trim_utr'], help="Trim 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    fasta_parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'], help="Padding to enclose the exon of interest")
    fasta_parser.add_argument('--data_dir', default=DATA_RETRIEVAL_ARGS["data_dir"], help="Data folder to write files to.")
    
    # Subparser for obtain_gene_fasta
    gene_fasta_parser = subparsers.add_parser('obtain-gene-fasta', help='Obtain FASTA sequence for entire gene.')
    gene_fasta_parser.add_argument('--gene', required=True, help="Gene of interest.")
    gene_fasta_parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'], help="Padding to enclose the gene of interest")
    gene_fasta_parser.add_argument('--data_dir', default=DATA_RETRIEVAL_ARGS["data_dir"], help="Data folder to write files to.")

    # Subparser for building the genome cache
    build_parser = subparsers.add_parser(
        'build-genome',
        help='Download MANE + clinical transcripts from BioMart and write the '
             'genome cache (slow, needs network).')
    build_parser.add_argument('--data_dir', default=DATA_RETRIEVAL_ARGS["data_dir"],
                              help="Data folder to write the genome JSON to.")
    build_parser.add_argument('--force', action='store_true',
                              help="Rebuild even when a fresh JSON already exists.")

    args = parser.parse_args()
    
    #load_json(data_dir=args.data_dir)
    #get_exons(args.gene, args.trim_utr, args.padding)

    if args.command == 'obtain-fasta':
        try: 
            obtain_fasta(args.gene, args.exon, args.trim_utr, args.padding, data_dir=args.data_dir)
        except Exception as e:
            shared_log.logger.exception(e)
    
    elif args.command == 'build-genome':
        try:
            if args.force:
                build_genome(Path(args.data_dir))
            else:
                update_file(data_dir=Path(args.data_dir))
        except Exception as e:
            shared_log.logger.exception(e)

    elif args.command == 'obtain-gene-fasta':
        try:
            obtain_gene_fasta(args.gene, args.padding, data_dir=args.data_dir)
        except Exception as e:
            shared_log.logger.exception(e)
    
    else:
        parser.print_help()

# Calling main function
if __name__ == "__main__":
    main()
