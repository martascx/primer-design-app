# Copyright (C) 2023-2026 Alberto Pessoa <pessoa.am@gmail.com>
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

"""Primer Retrieval and Data Processing Script
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- Prepares data for primer pair retrieval process using Primer3.
- Retrieves primers according to necessity (general primer sequencing of exon, sequencing of left/right primer, obtention of statistics 
for primer validation) and exports data to a JSON file.
- Removes outdated primer files in directory, extracts relevant information from Primer3 output, and outputs files for validation of primer pairs.
- Creates Pandas DataFrame with primer data for easier access in scripts downstream.

"""

from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import os
import re
import argparse
from log import shared_log
import json
from datetime import datetime
import primer3
import pandas as pd
from backend.data_retrieval import (
    DATA_DIR, DATA_RETRIEVAL_ARGS,
    choose_directory, update_file, load_fasta, obtain_fasta, obtain_gene_fasta,
    get_exons, exon_length, mutalyzer_normalize, parse_sequence_description,
    obtain_gene,
)
from backend.misprime_libs import HUMAN, RODENT_AND_SIMPLE, RODENT, DROSOPHILA

# ---------------------------------------------------------------------------
# M13 tails are Primer3 SEQUENCE_OVERHANG_* args: the engine prepends them.
M13_TAILS_DEFAULT = True  # app checkbox default; CLI exposes --no-m13_tails

M13_OVERHANG_ARGS = {
    'SEQUENCE_OVERHANG_LEFT': 'TGTAAAACGACGGCCAGT',
    'SEQUENCE_OVERHANG_RIGHT': 'CAGGAAACAGCTATGACC',
}


# Mispriming library by UI/CLI name ('NONE' disables the check).
MISPRIME_LIBS = {
    'NONE': None,
    'HUMAN': HUMAN,
    'RODENT_AND_SIMPLE': RODENT_AND_SIMPLE,
    'RODENT': RODENT,
    'DROSOPHILA': DROSOPHILA,
}

# 'Load Example' / --example inputs. EXAMPLE_VALUES_FASTA is keyed by app input
# ids, so the CLI needs EXAMPLE_FASTA_CLI_KEYS to map them to its own flags.
EXAMPLE_VALUES_PRIMERS = {
    "gene": "YARS1",
    "exon": 1,
    "trim_utr": True
}

EXAMPLE_VALUES_VARIANTS = {
    "variant_refseq": "NM_003038.5",
    "variant": 'c.1450_1453del',

}

# app input id -> CLI argument dest for design-fasta
EXAMPLE_FASTA_CLI_KEYS = {
    'SEQUENCE_TEMPLATE': 'fasta',
    'SCRIPT_TARGET': 'target',
    'SCRIPT_INCLUDED_REGION': 'included',
    'SCRIPT_EXCLUDED_REGION': 'excluded',
    'refseq': 'refseq',
    'coordinates': 'coordinates',
    'REVERSE_STRAND': 'reverse_strand',
}

EXAMPLE_VALUES_FASTA = {
    "seq_id": "YARS1_Ex1",
    "SEQUENCE_TEMPLATE":
    "CTCCAAGGGGCGGACGGCGTGCGCAACCCCCTGGAGAAGCAACAGGCGCCCCCATCCCCC"
    "TCCAAGCCGGGTAACGCCGACCCCCTCGTCCCTCCCGCTCTTCACCTCCGGAAGCCGGGC"
    "CAAAGCCTGGGCGAACGACTGCGCCTCACTCCGCCCCCTGCGCCATTTTATCGCCCCCTC"
    "CCCGACCTCCCCTACCCCGAGTCAGCCGGGCCAACACCAGGGGGAGGGCAAACCAGCAGT"
    "GATTGGCAGGAAACCGTCCCGCCTCTAGGAGGGTTGTGCCCCGCTCAGGCGCCTCAGCCC"
    "CGCCCTCCGCACCGCCCACCGTGCCCACTGGCTCCACCTTTTCCCGTCTCATCGACCTGC"
    "TCGACTCTCTGCTGCTCCTCACTTTTTCCGGCCGCTGCCGGAGGGGTCCAGGCCGAGTAA"
    "GCGGAGCGCCGAGCCCAGCTGATGCAACCTGGCTGGACTCGCGTGACAGTTCCCGGCACG"
    "CGGCGGCGACGGTGACCCAGGAAGGGGCTCTGGTGCCGGGCTGAGCGGGGGAAGCAGGGG"
    "TAGCGGAGCCATGGGGGACGCTCCCAGCCCTGAAGAGAAACTGCACCTTATCACCCGGAA"
    "CCTGCAGGTCAGGCCTGGGGGTTGGAAATGCGCCGTTGGGGATTAGGAGCCCGAGGTTCA"
    "GTGATTTTGAGCCCCATTACGGGGTTCTAAGTATGTGGGGCCGGGGACTCGGCGCTGGCG"
    "CAGCTCTGAGAGAGCCTGTAGATCTCACTGCTGGTCGGTCAGTCAATCAAGCAGCCCTTC"
    "CCTGGGTTCCCCAGAAATCACAGTGGGCTCACCTCTTGCGTCCAGTTGTCTTGTGTTGGA"
    "GCCAAACTTTGAATCCAGGACTCCCATTCCACCCCCCTATTAAGTGCCAGACGTGGTGCT"
    "TAGTCGCTGGGGATACGTCAAGGGCCTGCCAGAGCTTGTCTGAAGGGGATCAGACGTTAA"
    "AAATGACCCATTACGGTTCAAGTAAGTACTGGAAGATGCTATACTGGGAGCTTTAAAGGG"
    "AAAGAGAGAAGGGAAGGCTTCCCTGAGGAAGTGACCTCCAAACTGCGCCTTGAAGGAAAT"
    "GGATCCCCCCCCCTCACTCCACAAATGTTCCGTTTGTTACCAAGAACTACAGGAGTAGAA"
    "GTGAACCAGAGGAAGAA",
    "SCRIPT_EXCLUDED_REGION": "501,50 608,50",
    "SCRIPT_TARGET": "551,57",
    "refseq": "NM_003680",
    "coordinates": "chr1:32816638-32817794",
    "REVERSE_STRAND": True,  # YARS1 is minus strand; the template above is its revcomp
}

# Default mispriming library. Not a libprimer3 global: it selects the
# misprime_lib dict passed to design_primers().
MISPRIME_LIB_DEFAULT = 'HUMAN'

# primer3 SEQUENCE args: belong in seq_args, never global_args (libprimer3
# aborts). M13 overhangs union in only when set, so --no-m13_tails works.
SEQUENCE_ARGS = {
    'SEQUENCE_PRIMER': '',
    'SEQUENCE_PRIMER_REVCOMP': '',
    'SEQUENCE_TEMPLATE': '',
}

# Non-libprimer3 ids: app form ids (gene/exon/padding/...) and the Primer3Plus
# "script" keys. Kept OUT of PRIMER_ARGS so they never reach primer3 as globals.
SCRIPT_ARGS = {
    'gene': '',
    'exon': '',
    'exon_part': '',
    'gene_fasta': '',
    'seq_id': '',
    # Custom-FASTA only: its coordinates carry no strand marker.
    'REVERSE_STRAND': False,
    'padding': DATA_RETRIEVAL_ARGS['padding'],
    'trim_utr': DATA_RETRIEVAL_ARGS['trim_utr'],
    'M13_TAILS': M13_TAILS_DEFAULT,
    'SCRIPT_PRIMER_TM_FORMULA': 0,
    'SCRIPT_PRIMER_SALT_CORRECTIONS': 0,
    'SCRIPT_PRIMER_LIBERAL_BASE': True,
    'SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS': True,
    'SCRIPT_PRIMER_LOWERCASE_MASKING': False,
    'SCRIPT_PRIMER_NAME_ACRONYM_LEFT': 'L',
    'SCRIPT_PRIMER_NAME_ACRONYM_RIGHT': 'R',
    'SCRIPT_PRIMER_NAME_ACRONYM_INTERNAL': 'IN',
    'SCRIPT_PRIMER_NAME_ACRONYM_SPACER': '_',
    'SCRIPT_TARGET': '',
    'SCRIPT_INCLUDED_REGION': '',
    'SCRIPT_EXCLUDED_REGION': '',
}

PRIMER_ARGS = {
    'PRIMER_ANNEALING_TEMP': 52.0,
    'PRIMER_DMSO_CONC': 0.0,
    'PRIMER_DMSO_FACTOR': 0.0,
    'PRIMER_DNA_CONC': 50.0,
    'PRIMER_DNTP_CONC': 0.0,
    'PRIMER_EXPLAIN_FLAG': 1,
    'PRIMER_FIRST_BASE_INDEX': 1,
    'PRIMER_FORMAMIDE_CONC': 0.0,
    'PRIMER_GC_CLAMP': 1,
    'PRIMER_INSIDE_PENALTY': -1.0,
    'PRIMER_LIBERAL_BASE': 1,
    'PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS': 1,
    'PRIMER_LOWERCASE_MASKING': 0,
    'PRIMER_MAX_BOUND': 110.0,
    'PRIMER_MAX_END_GC': 5,
    'PRIMER_MAX_END_STABILITY': 9.0,
    'PRIMER_MAX_GC': 60.0,
    'PRIMER_MAX_HAIRPIN_TH': 47.00,
    'PRIMER_MAX_LIBRARY_MISPRIMING': 12.00,
    'PRIMER_MAX_NS_ACCEPTED': 0,
    'PRIMER_MAX_POLY_X': 4,
    'PRIMER_MAX_SELF_ANY': 8.00,
    'PRIMER_MAX_SELF_ANY_TH': 47.00,
    'PRIMER_MAX_SELF_END': 3.00,
    'PRIMER_MAX_SELF_END_TH': 47.00,
    'PRIMER_MAX_SIZE': 24,
    'PRIMER_MAX_TEMPLATE_MISPRIMING': 12.00,
    #'PRIMER_MAX_TEMPLATE_MISPRIMING_TH': 47.00,
    'PRIMER_MAX_TM': 62.0,
    'PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION': 4,
    'PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION': 7,
    'PRIMER_MIN_BOUND': -10.0,
    'PRIMER_MIN_END_QUALITY': 0,
    'PRIMER_MIN_GC': 40.0,
    'PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE': 3,
    'PRIMER_MIN_QUALITY': 0,
    'PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE': 3,
    'PRIMER_MIN_SIZE': 18,
    'PRIMER_MIN_TM': 58.0,
    'PRIMER_NUM_RETURN': 10,
    'PRIMER_OPT_BOUND': 97.0,
    'PRIMER_OPT_GC_PERCENT': 50.0,
    'PRIMER_OPT_SIZE': 20,
    'PRIMER_OPT_TM': 60.0,
    'PRIMER_OUTSIDE_PENALTY': 0.0,
    'PRIMER_PAIR_MAX_COMPL_ANY': 8.00,
    'PRIMER_PAIR_MAX_COMPL_ANY_TH': 47.00,
    'PRIMER_PAIR_MAX_COMPL_END': 3.00,
    'PRIMER_PAIR_MAX_COMPL_END_TH': 47.00,
    'PRIMER_PAIR_MAX_DIFF_TM': 2.0,
    'PRIMER_PAIR_MAX_LIBRARY_MISPRIMING': 24.00,
    'PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING': 24.00,
    'PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING_TH': 47.00,
    'PRIMER_PICK_ANYWAY': 1,
    'PRIMER_PRODUCT_MAX_TM': 1000000.0,
    'PRIMER_PRODUCT_MIN_TM': -1000000.0,
    'PRIMER_PRODUCT_OPT_SIZE': 0,
    'PRIMER_PRODUCT_OPT_TM': 0.0,
    # Space-separated: what libprimer3 emits and what the app's text input wants.
    'PRIMER_PRODUCT_SIZE_RANGE':
        '401-500 501-600 601-700 701-800 301-400 201-300 101-200 50-100',
    "PRIMER_PRODUCT_SIZE_OPT": 0,
    'PRIMER_QUALITY_RANGE_MAX': 100,
    'PRIMER_QUALITY_RANGE_MIN': 0,
    'PRIMER_SALT_CORRECTIONS': 0,
    'PRIMER_SALT_DIVALENT': 0.0,
    'PRIMER_SALT_MONOVALENT': 50.0,
    'PRIMER_SECONDARY_STRUCTURE_ALIGNMENT': 1,
    'PRIMER_SEQUENCING_ACCURACY': 20,
    'PRIMER_SEQUENCING_INTERVAL': 250,
    'PRIMER_SEQUENCING_LEAD': 50,
    'PRIMER_SEQUENCING_SPACING': 500,
    'PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT': 1,
    'PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT': 0,
    'PRIMER_TM_FORMULA': 0
}


def strip_overhangs(sequence):
    """Remove a leading M13 overhang from a designed primer sequence.

    libprimer3 prepends SEQUENCE_OVERHANG_LEFT/RIGHT to PRIMER_*_n_SEQUENCE, so
    the value contains the tail whenever M13 tails are enabled. Anything that
    sends a primer to an external tool (Primer-BLAST, UCSC InSilico PCR,
    BiSearch, ...) must use the bare primer.

    Args:
        sequence (str or None): A designed primer sequence.

    Returns:
        str or None: The sequence without a known overhang prefix; unchanged
            when no overhang is present (or on None).
    """
    if not isinstance(sequence, str):
        return sequence
    for tail in M13_OVERHANG_ARGS.values():
        if sequence.startswith(tail):
            return sequence[len(tail):]
    return sequence


def parse_region_spec(spec, allow_dash=False):
    """Parse a primer3 region specification into [start, length] pairs.

    Malformed pairs are SKIPPED (the app behaviour); a spec with no valid
    pair yields None so callers can treat 'no region' uniformly.

    Args:
        spec (str): Region string — whitespace-separated 'start,length' (or
            'start-length' when allow_dash) pairs. Empty/None -> None.
        allow_dash (bool, optional): Accept 'start-length' in addition to
            'start,length' (used by the FASTA display path). Default False.

    Returns:
        list[list[int]] or None: [[start, length], ...] or None.
    """
    if not spec:
        return None
    spec = str(spec).strip()
    if not spec:
        return None

    regions = []
    for region_str in spec.split():
        if ',' in region_str:
            parts = region_str.split(',')
        elif allow_dash and '-' in region_str:
            parts = region_str.split('-')
        else:
            continue
        if len(parts) != 2:
            continue
        try:
            regions.append([int(parts[0].strip()), int(parts[1].strip())])
        except ValueError:
            continue

    return regions if regions else None

def primer_genomic_windows(i, primers, strand, coords_start, coords_end, padding):
    """Strand-aware genomic windows for one primer pair of a Primer3 result.

    Single home for the window math duplicated between downstream_files and the
    app's external-links table. Works on the save_primers subprimer dict.

    primer_fw_*/primer_rv_* are the genomic binding sites (fwd/rev per GENOMIC
    orientation, so they swap on the minus strand); primer5_*/primer3_* are the
    padded flanking windows for Primer-BLAST, always genomic-LOW and
    genomic-HIGH respectively because INPUT_SEQUENCE is a plus-orientation
    accession.

    Args:
        i (int): Primer pair index.
        primers (dict): save_primers-format dict ({'primer 0': {...}, ...}).
        strand (int): 1 forward strand, -1 reverse strand.
        coords_start (int): Genomic start of the FASTA window (LARGER number
            on ':c<start>-<end>' descriptions).
        coords_end (int): Genomic end of the FASTA window.
        padding (int): Padding used for the design (flank window size).

    Returns:
        dict: {'fwd': str|None, 'rev': str|None (sequences, genomic
        orientation), 'primer5_start'.. 'primer3_end',
        'primer_fw_start'.. 'primer_rv_end'} — None values whenever the
        pair's patterns/coordinates are missing.
    """
    result = {
        'fwd': None, 'rev': None,
        'primer5_start': None, 'primer5_end': None,
        'primer3_start': None, 'primer3_end': None,
        'mut_description': None,
        'primer_fw_start': None, 'primer_rv_start': None,
        'primer_fw_end': None, 'primer_rv_end': None,
    }

    primer_left_pattern = primer_right_pattern = None
    for _, b in primers.items():
        for key, value in b.items():
            if key == f'PRIMER_LEFT_{i}':
                primer_left_pattern = value
            elif key == f'PRIMER_RIGHT_{i}':
                primer_right_pattern = value
            elif key == f'PRIMER_LEFT_{i}_SEQUENCE':
                # Tailed by libprimer3; external tools need the bare primer.
                value = strip_overhangs(value)
                if strand == 1:
                    result['fwd'] = value
                else:
                    result['rev'] = value
            elif key == f'PRIMER_RIGHT_{i}_SEQUENCE':
                value = strip_overhangs(value)
                if strand == 1:
                    result['rev'] = value
                else:
                    result['fwd'] = value

    if primer_left_pattern is None or primer_right_pattern is None:
        return result

    # 1-based template offsets: PRIMER_LEFT_i is the left primer's first base,
    # PRIMER_RIGHT_i the right primer's RIGHTMOST base.
    left_start = int(primer_left_pattern[0])
    left_len = int(primer_left_pattern[1])
    right_end = int(primer_right_pattern[0])
    right_len = int(primer_right_pattern[1])

    if strand == 1:
        left_span = (coords_start + left_start - 1,
                     coords_start + left_start + left_len - 2)
        right_span = (coords_start + right_end - right_len,
                      coords_start + right_end - 1)
        fwd_span, rev_span = left_span, right_span
    else:
        # Minus strand: template base k maps to base1 - k + 1, where base1 is the
        # window's HIGH coordinate (works for ':cHIGH-LOW' and 'low-high' input).
        base1 = max(coords_start, coords_end)
        left_span = (base1 - left_start - left_len + 2,
                     base1 - left_start + 1)
        right_span = (base1 - right_end + 1,
                      base1 - right_end + right_len)
        fwd_span, rev_span = right_span, left_span

    result['primer_fw_start'], result['primer_fw_end'] = fwd_span
    result['primer_rv_start'], result['primer_rv_end'] = rev_span

    # Primer-BLAST flanks: always genomic-LOW and genomic-HIGH, because
    # INPUT_SEQUENCE is a plus-orientation accession.
    genomic_low = min(coords_start, coords_end)
    genomic_high = max(coords_start, coords_end)
    result['primer5_start'] = genomic_low
    result['primer5_end'] = genomic_low + padding
    result['primer3_start'] = genomic_high - padding
    result['primer3_end'] = genomic_high

    return result

def input_coordinates(coords, refseq, primers, progress=None, strand=None):
    """
    Annotates a Primer3 results dict with genomic coordinates per primer pair and
    transcript coordinates obtained from the Mutalyzer normalization API.

    Each pair needs one Mutalyzer round-trip, so this is the slowest part of a
    design run. Callers that render a UI can pass `progress` to report it.

    Example genomic coordinate inputs:
        chr1:32816377-32817590
        chr1:g.32817092_32817341

    Args:
        coords (str): Genomic region string of the fetched sequence.
        refseq (str): RefSeq transcript accession the primers relate to.
        primers (dict): Primer3 results dictionary (modified in place).
        progress (callable, optional): Called as progress(done, total) after
            each annotated pair. Exceptions it raises propagate.
        strand (int, optional): Genomic strand of the supplied sequence (1 or
            -1), used for the coordinate string itself. It is ignored when
            `coords` already states the orientation with a ':c' marker, because
            then the string is authoritative. Needed for user-supplied
            coordinates (the app's Custom-FASTA task), where the text carries no
            strand and the sequence may be a reverse-complement fetch.

    Returns:
        primers (dict): The annotated Primer3 results dictionary.
    """
    chromosome = re.search(r'chr([0-9]+)', coords)
    if chromosome:
        chromosome_ref = chromosome.group(1)
    else:
        shared_log.logger.error(f"Could not parse chromosome from coordinates: {coords}")
        return primers

    coords_start = re.search(r':(?:c\.|g\.|c)?([0-9]+)', coords)
    if coords_start:
        if 'c' in coords_start.group(0):
            strand = -1
        elif strand is None:
            strand = 1
        coords_start = coords_start.group(1)
    else:
        shared_log.logger.error(f"Could not parse start coordinate from: {coords}")
        return primers

    coords_end = re.search(r'[-_]([0-9]+)', coords)
    if not coords_end:
        shared_log.logger.error(f"Could not parse end coordinate from: {coords}")
        return primers

    coords_end = coords_end.group(1)

    # Tolerate the {'0': flat_dict} wrapper returned by fasta_primers: it has no
    # top-level pair count, so annotate the inner dict.
    target = primers
    if 'PRIMER_PAIR_NUM_RETURNED' not in primers:
        inner = next((v for v in primers.values() if isinstance(v, dict)), None)
        if inner is not None and 'PRIMER_PAIR_NUM_RETURNED' in inner:
            target = inner

    num_primers = target.get("PRIMER_PAIR_NUM_RETURNED", 0)

    if not num_primers:
        shared_log.logger.warning("No primer pairs returned; nothing to annotate.")
        return primers

    # Needed by primers_dataframe for the 'Genomic coordinates' row, so it must
    # not depend on the Mutalyzer branch below.
    target['PRIMER_CHROMOSOME'] = chromosome_ref

    # Set after the first transport failure so a down service costs one timeout,
    # not one per pair. Remaining pairs still keep their genomic coordinates.
    mutalyzer_status = None

    for i in range(0, num_primers):
        primer_left_pattern = f'PRIMER_LEFT_{i}'
        primer_right_pattern = f'PRIMER_RIGHT_{i}'

        coordinates_left = coordinates_right = None
        for key, value in target.items():
            if key == primer_left_pattern:
                coordinates_left = int(value[0])

            if key == primer_right_pattern:
                coordinates_right = int(value[0])

        if coordinates_left is None or coordinates_right is None:
            shared_log.logger.warning(f"Primer pair {i} positions not found; skipping.")
            continue

        # 1-based template offsets (see primer_genomic_windows).
        if strand == -1:
            base1 = max(int(coords_start), int(coords_end))
            coords_start_g = base1 - coordinates_right + 1
            coords_end_g = base1 - coordinates_left + 1
        else:
            coords_start_g = int(coords_start) + coordinates_left - 1
            coords_end_g = int(coords_start) + coordinates_right - 1

        if progress is not None:
            progress(i, num_primers)

        target[f'PRIMER_{i}_GENOMIC_COORDINATES_START'] = coords_start_g
        target[f'PRIMER_{i}_GENOMIC_COORDINATES_END'] = coords_end_g

        description = (f'GRCh38(chr{chromosome_ref})' + ':g.' + str(coords_start_g) + '_' + str(int(coords_end_g)))

        if mutalyzer_status is not None:
            # Already known down: skip the remaining round-trips.
            target[f'PRIMER_{i}_TRANSCRIPT_COORDINATES'] = mutalyzer_status
            shared_log.logger.info(
                f"Primer pair {i} genomic coordinates: {coords_start_g}-{coords_end_g}, "
                f"transcript coordinates skipped ({mutalyzer_status}).")
            continue

        coordinates, unreachable = mutalyzer_normalize(description)
        if unreachable:
            mutalyzer_status = 'Mutalyzer timed out'
            target[f'PRIMER_{i}_TRANSCRIPT_COORDINATES'] = mutalyzer_status
            shared_log.logger.warning(
                "Mutalyzer unreachable; skipping transcript coordinates for the "
                "remaining pairs. Genomic coordinates are still reported.")
            continue

        if coordinates is None:
            continue

        refseq_list = []
        alt_list = []
        for key, value in coordinates.items():
            try:
                if key == 'equivalent_descriptions':
                    for j in range(0, len(value['c'])):
                        id_refseq = value['c'][j]['reference']['selector']['id']
                        if refseq in id_refseq:
                            refseq_list.append((id_refseq, (value['c'][j]['description'])))
                            break
                        else:
                            if id_refseq.startswith('NM_'):
                                selector = id_refseq
                                coordinates_mut = re.search('c.*', (value['c'][j]['description']))
                                coordinates_mut = re.sub(r"^c\.", "", coordinates_mut.group())
                                coordinates_mut = re.sub(r"\+", "%2B", coordinates_mut)
                                alt_list.append((selector, coordinates_mut))
            except KeyError as e:
                shared_log.logger.debug(f"Missing expected key in coordinates response: {e}")
                continue

        refseq_list = sorted(refseq_list)
        if len(refseq_list) > 0:
            try:
                coordinates_c = re.search(r'c.*', refseq_list[-1][1])
                transcript = (refseq_list[-1][0])

                if coordinates_c:
                    coordinates_c = coordinates_c.group(0)
                else:
                    shared_log.logger.warning(f"Could not extract coordinate pattern from description: {refseq_list[-1][1]}")
                    continue
            except (TypeError, AttributeError) as e:
                shared_log.logger.error(f"Error processing refseq data for primer pair {i}: {e}")
                continue

            target['PRIMER_TRANSCRIPT'] = transcript

            target[f'PRIMER_{i}_TRANSCRIPT_COORDINATES'] = str(transcript) + ':' + str(coordinates_c)
        shared_log.logger.info(
            f"Primer pair {i} genomic coordinates: {coords_start_g}-{coords_end_g}, "
            f"Transcript coordinates: {target.get(f'PRIMER_{i}_TRANSCRIPT_COORDINATES', 'N/A')}"
        )
    return primers

def sequence_primers(gene, exon, trim_utr, padding, data_dir, primer_args,
                     fasta=None, target=None, excluded_region=None,
                     overhangs=None, misprime_lib=None):
    """
    Automatically fetches primers given a gene and an exon and calculates them according to arguments 
    supplied by the user. Primer3 parameters are tuned according to internal standards, but also formatted to adapt to
    Primer3Plus parameters (server settings: P3 v.1.1.4 Def). The sequence must be presented 5'-> 3'.
    Note: Primer picking is forced, which may return primers with low quality if settings are too strict. 

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions (used for sequence splitting and retries).
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        primer_args (dict): the primer3 GLOBAL arg set, forwarded verbatim
            (build it as dict(PRIMER_ARGS) plus overrides).
        overhangs (dict, optional): SEQUENCE_OVERHANG_* args to add to the
            sequence args built here (e.g. M13_OVERHANG_ARGS). None = no
            overhang, which is the neutral default.
        fasta (SeqRecord, optional): Pre-fetched FASTA sequence. If None, will fetch from data_directory.
        target (list, optional): [position, length] for SEQUENCE_TARGET. If None, calculated from padding.
        excluded_region (list, optional): [[start, length], ...] for SEQUENCE_EXCLUDED_REGION. If None, not set.
        misprime_lib (dict, optional): Mispriming library for primer3.

    Returns:
        dict: {'0': Primer3 results for the designed pair(s)}.
        None: If the primer design process fails.
    """
    if fasta is None:
        fasta_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
        if fasta_dict is None:
            return None
        fasta = fasta_dict['fasta'] if isinstance(fasta_dict, dict) else fasta_dict
        # If target/excluded_region not provided, use values from fasta_dict
        if target is None and isinstance(fasta_dict, dict):
            target = fasta_dict.get('target')
        if excluded_region is None and isinstance(fasta_dict, dict):
            excluded_region = fasta_dict.get('excluded_region')
    elif isinstance(fasta, dict):
        fasta = fasta['fasta']
    
    id=(re.sub(r"[.:]", "_", fasta.id))

    try:
        sequence=fasta.seq
    except AttributeError:
        shared_log.logger.exception("Error retrieving sequence for primer design. Check if the FASTA file is correctly formatted and contains the expected sequence.")
        return None
    
    # Use provided target, or fall back to padding-based calculation
    seq_target = target if target is not None else [padding+1, len(sequence)-2*padding]
    
    seq_args = {
        'SEQUENCE_ID': id,
        'SEQUENCE_TEMPLATE': sequence
    }
    
    # Set TARGET
    if seq_target is not None:
        seq_args['SEQUENCE_TARGET'] = seq_target
    
    # Set EXCLUDED_REGION if provided
    if excluded_region is not None:
        seq_args['SEQUENCE_EXCLUDED_REGION'] = excluded_region

    # M13 overhangs are the only caller-supplied seq args.
    seq_args.update(overhangs or {})

    # dict(): primer3 mutates the global_args it is handed.
    primers=primer3.bindings.design_primers(
        seq_args=seq_args,
        global_args=dict(primer_args),
        misprime_lib=misprime_lib)
                  
    return primers

def pick_other_primers(gene, exon, trim_utr, padding, data_dir, left_primer,
                       right_primer, primer_args, exon_fasta=None,
                       overhangs=None, misprime_lib=None):
    """
    Designs alternative left or right PCR primers using Primer3 based on provided parameters and sequence context.
    If both primers are given, allows for obtention of primer thermodynamic features and genomic coordinates for the pair. 
    Note: Primer picking is forced, which may return primers with low quality if settings are too strict. No target sequence 
    is set when a primer pair is given.

    Parameters:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): the primer3 GLOBAL arg set, forwarded verbatim
            (build it as dict(PRIMER_ARGS) plus overrides).
        overhangs (dict, optional): SEQUENCE_OVERHANG_* args to add to the
            sequence args built here (e.g. M13_OVERHANG_ARGS). None = no
            overhang, which is the neutral default.
        exon_fasta (SeqRecord, optional): Pre-fetched exon FASTA sequence. If None, will fetch from data_directory.
    Returns:
        dict: Primer3 results (flat; see custom_primer_search for
            the wrapped '0' convention).
        None: If the primer design process fails.
    """
    # Use provided exon_fasta when available to avoid extra network calls
    saved_exon_fasta = exon_fasta.get('fasta') if isinstance(exon_fasta, dict) else exon_fasta

    fasta, _ = obtain_gene_fasta(gene, padding, data_dir=data_dir)
    if fasta is None:
        shared_log.logger.error(f"Could not retrieve gene FASTA for {gene}. Aborting alternative primer design.")
        return None
    id=fasta.id
    seq=fasta.seq

    if left_primer is not None:
        forward=((left_primer).strip()).upper()
    else: forward=' ' #NoneType variables cannot be looked up in sequence.

    if right_primer is not None:
        reverse=(primer3.p3helpers.reverse_complement(right_primer)).strip().upper()
    else: reverse=' ' #NoneType variables cannot be looked up in sequence.

    if (forward in seq and reverse in seq):
        match_fw=(re.search(forward, str(seq)))
        match_rv=(re.search(reverse, str(seq)))

        fw_start=(match_fw.start())
        rv_end=(match_rv.end())

        if fw_start-padding < 0: #primers may be too close to the beginning of the sequence, so beginning or target sequence
            #will be fixed.
            seq=(seq[0:rv_end+padding])
        else: 
            seq=(seq[fw_start-padding:rv_end+padding]) #sequence that surrounds the previously designed primers

    elif (forward in seq and reverse not in seq): #if left primer is given
        #focus on one exon only or else sequence length will be too big, since we're considering the whole gene sequence.
        if saved_exon_fasta is None:
            fasta_exon_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
            if fasta_exon_dict is None:
                shared_log.logger.error(f"Could not retrieve exon FASTA for {gene} exon {exon}. Aborting alternative primer design.")
                return None
            fasta_exon = fasta_exon_dict['fasta'] if isinstance(fasta_exon_dict, dict) else fasta_exon_dict
        else:
            fasta_exon = saved_exon_fasta['fasta'] if isinstance(saved_exon_fasta, dict) else saved_exon_fasta
        seq = fasta_exon.seq

        match_fw=(re.search(forward, str(seq)))

        fw_start=(match_fw.start())

        if fw_start-padding >= 0:
            # trim the sequence to the region that surrounds the fixed primer
            seq=(seq[fw_start-padding:])
        
        reverse=None

    elif (forward not in seq and reverse in seq): #i.e., if first exon is sequenced or right primer is given.
        if saved_exon_fasta is None:
            fasta_exon_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
            if fasta_exon_dict is None:
                shared_log.logger.error(f"Could not retrieve exon FASTA for {gene} exon {exon}. Aborting alternative primer design.")
                return None
            fasta_exon = fasta_exon_dict['fasta'] if isinstance(fasta_exon_dict, dict) else fasta_exon_dict
        else:
            fasta_exon = saved_exon_fasta['fasta'] if isinstance(saved_exon_fasta, dict) else saved_exon_fasta
        seq = fasta_exon.seq
        
        match_rv=(re.search(reverse, str(seq)))
       
        rv_end=(match_rv.end())

        if rv_end+padding <= len(seq):
            # trim the sequence to the region that surrounds the fixed primer
            seq=(seq[0:rv_end+padding])

        forward=None
    
    id=(re.sub(r"[.:]", "_", id))

    if isinstance(exon_fasta, dict):
        exon_target = exon_fasta.get('target')
        exon_excluded_region = exon_fasta.get('excluded_region')
    else:
        exon_target = None
        exon_excluded_region = None

    if forward is not None and reverse is None:        
        seq_args={
            'SEQUENCE_ID': id,
            'SEQUENCE_TEMPLATE': (
                seq
            ),
            'SEQUENCE_PRIMER': (
                forward
            ),
        }
        if exon_target is not None:
            seq_args['SEQUENCE_TARGET'] = exon_target
    elif forward is None and reverse is not None:
        seq_args={
            'SEQUENCE_ID': id,
            'SEQUENCE_TEMPLATE': (
                seq
            ),
            'SEQUENCE_PRIMER_REVCOMP': (
                right_primer #not reverse variable, since that is the reverse complimentary!
            ),
        }
        if exon_target is not None:
            seq_args['SEQUENCE_TARGET'] = exon_target
    else:
        seq_args={
            'SEQUENCE_ID': id,
            'SEQUENCE_TEMPLATE': (
                seq
            ),
            'SEQUENCE_PRIMER': (
                forward
            ),
            'SEQUENCE_PRIMER_REVCOMP': (
                right_primer
            ),
        }

    if exon_excluded_region is not None:
        seq_args['SEQUENCE_EXCLUDED_REGION'] = exon_excluded_region

    # M13 overhangs are the only caller-supplied seq args.
    seq_args.update(overhangs or {})

    primers=primer3.bindings.design_primers(
    seq_args=seq_args,
        global_args=dict(primer_args),
    misprime_lib=misprime_lib)

    return primers

def custom_primer_search(gene, exon, trim_utr, padding, data_dir, left_primer,
                         right_primer, primer_args, overhangs=None,
                         misprime_lib=None):
    """
    Allows for primer searching according to supplied primer pairs.
    Note: Primer picking is forced, which may return primers with low quality if settings are too strict. 
    
    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): the primer3 GLOBAL arg set, forwarded verbatim
            (build it as dict(PRIMER_ARGS) plus overrides).
        overhangs (dict, optional): SEQUENCE_OVERHANG_* args to add to the
            sequence args built here (e.g. M13_OVERHANG_ARGS). None = no
            overhang, which is the neutral default.
        
    Returns:
        dict: {'0': Primer3 results for the designed pair(s)}.
        
    """
    fasta, _ = obtain_gene_fasta(gene, padding, data_dir=data_dir)
    seq=fasta.seq
    id=fasta.id

    forward=((left_primer).strip()).upper()
    reverse=(primer3.p3helpers.reverse_complement(right_primer)).strip().upper()
    
    if (forward in seq and reverse in seq):
        match_fw=(re.search(forward, str(seq)))
        match_rv=(re.search(reverse, str(seq)))
        fw_start=(match_fw.start())
        fw_end=(match_fw.end())
        rv_end=(match_rv.end())

        seq=(seq[fw_start-padding:rv_end+padding]) #sequence that surrounds the previously designed primers
        target=[padding+1, len(seq)-2*padding]

        if fw_start-padding < 0: #primers may be too close to the beginning of the sequence, so we will obtain a FASTA sequence that goes beyond 5'UTR.
            fasta_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
            fasta = fasta_dict['fasta'] if isinstance(fasta_dict, dict) else fasta_dict
            seq = fasta.seq

            match_fw=(re.search(forward, str(seq)))
            match_rv=(re.search(reverse, str(seq)))
            fw_start=(match_fw.start())
            fw_end=(match_fw.end())
            rv_end=(match_rv.end())

            if fw_start-padding < 0: 
                start=0
            else: start= fw_start-padding 

            seq=(seq[start:rv_end+padding]) #sequence that surrounds the previously designed primers
            
            target=[fw_start+1, rv_end-fw_start]

    elif (forward not in seq and reverse in seq):
        padding_temp = 700
        fasta_dict = obtain_fasta(gene, exon, trim_utr, padding_temp, data_dir)
        fasta = fasta_dict['fasta'] if isinstance(fasta_dict, dict) else fasta_dict
        seq = fasta.seq
       

        if (forward in seq and reverse in seq):
            match_fw=(re.search(forward, str(seq)))
            match_rv=(re.search(reverse, str(seq)))
            fw_start=(match_fw.start())
            fw_end=(match_fw.end())
            rv_end=(match_rv.end())
            

            if fw_start-padding < 0: #primers may be too close to the beginning of the sequence, so beginning or target sequence
                #will be fixed.
                seq=(seq[0:rv_end+padding])

                match_rv=(re.search(reverse, str(seq)))

                rv_end=(match_rv.end())

                target=[fw_end+1, len(seq)-rv_end]
            else: 
                seq=(seq[fw_start-padding:rv_end+padding]) #sequence that surrounds the previously designed primers
                
                match_fw=(re.search(forward, str(seq)))
                match_rv=(re.search(reverse, str(seq)))

                fw_start=(match_fw.start())
                fw_end=(match_fw.end())
                rv_end=(match_rv.end())

                target=[padding+1, len(seq)-2*padding]

    id=(re.sub(r"[.:]", "_", id))
    seq_args = {
            'SEQUENCE_ID': id,
            'SEQUENCE_TEMPLATE': (
                seq
            ),
            'SEQUENCE_TARGET': target
        }
    # M13 overhangs are the only caller-supplied seq args.
    seq_args.update(overhangs or {})

    primers=primer3.bindings.design_primers(
    seq_args=seq_args,
        global_args=dict(primer_args),
    misprime_lib=misprime_lib)
    return {'0': primers}

def fasta_primers(seq, gene, id, excluded, target, included, left_primer,
                  right_primer, primer_args, overhangs=None,
                  misprime_lib=None):
    """
    Allows for primer picking according to supplied FASTA sequence.
    """    
    seq = Seq(seq)
    seq_record= SeqRecord(seq, id)
    seq_record.description = f"{seq_record.id} Gene {gene}, {id}"

    if left_primer is not None:
        forward=((left_primer).strip()).upper()
    else: forward=' ' #NoneType variables cannot be looked up in sequence.

    if right_primer is not None:
        reverse=(primer3.p3helpers.reverse_complement(right_primer)).strip().upper()
    else: reverse=' ' #NoneType variables cannot be looked up in sequence.

    seq_args = {
        'SEQUENCE_ID': id,
        'SEQUENCE_TEMPLATE': (
            seq
        )
    }

    if target:
        seq_args['SEQUENCE_TARGET'] = target
    if included:
        seq_args['SEQUENCE_INCLUDED_REGION'] = included
    if excluded:
        seq_args['SEQUENCE_EXCLUDED_REGION'] = [excluded]
    if left_primer:
        seq_args['SEQUENCE_PRIMER'] = forward
    if right_primer:
        seq_args['SEQUENCE_PRIMER_REVCOMP'] = reverse

    # M13 overhangs are the only caller-supplied seq args.
    seq_args.update(overhangs or {})

    primers=primer3.bindings.design_primers(
        seq_args=seq_args,
        global_args=dict(primer_args),
        misprime_lib=misprime_lib)

    return {'0': primers}

def variant_search(variant, refseq, data_dir=DATA_DIR):
    """
    Allows to retrieve gene and exon of a given variant using the Mutalyzer API.

    Args:
        variant (str): Genomic variant to lookup.
        refseq (str): RefSeq where variant is inserted.
        data_dir (Path, optional): BASE data directory holding the genome JSON
            (default = DATA_DIR).

    Returns:
        gene (str): Gene where variant is inserted.
        exon (str): Exon of respective gene where variant is located.
        coordinates (str): Coordinates of exon where variant is inserted.
        variant_coordinate (str): Coordinates of variant relative to exon portion.
    """
    variant=variant.strip()
    refseq=refseq.strip()
    data_dir = Path(data_dir)
    description = (refseq + ':' + variant)
    #g - genomic reference sequence
    #c - coding DNA reference sequence

    coordinate=re.match(r'c\.([0-9]+)', variant)
    coordinate_end=re.search(r'\_([0-9]+)', variant)

    response, _unreachable = mutalyzer_normalize(description)

    if response is None:
        shared_log.logger.error(f"Variant lookup failed for {description}; returning None.")
        return None

    gene = None
    for key, value in response.items():
        if key == 'gene_id':
            gene=value

    if gene is None:
        # Mutalyzer may omit gene_id: resolve it from the RefSeq via the genome JSON,
        # which stores unversioned accessions (retry without the version suffix).
        for candidate in (refseq, refseq.split('.')[0]):
            try:
                gene, _strand = obtain_gene(candidate, data_dir=Path(data_dir))
            except Exception as e:
                shared_log.logger.debug(f"Gene lookup by RefSeq failed: {e}")
                gene = None
            if gene is not None:
                break

    if gene is None:
        shared_log.logger.error(f"Could not determine gene for {description}; returning None.")
        return None

    exons=get_exons(gene, trim_utr=False, padding=500, data_dir=data_dir)
    exon_list = []
    for exon in exons:
        exon_list.append(exon['number'])
    exon=0
    coordinates_start = coordinates_end = None
    coordinates = None
    variant_coordinate = None
    for key, value in response.items():
        if key == 'selector_short': 
            for entry in (value['exon']['c']):
                try:
                    if int(entry[0])<int(coordinate.group(1)):
                        coordinates_start=entry[0]
                        coordinates_end=entry[1] 
                        if int(exon)+1 == exon_list[-1]: #last exon of all
                            exon+=1
                            coordinates='c.' + str(coordinates_start) + '_' + str(coordinates_end)
                            variant_coordinate = [int(coordinate.group(1))- int(coordinates_start) +1, int(coordinate_end.group(1))-int(coordinates_start) +1 if coordinate_end else None]
                            break

                        elif (int(exon)+1) in exon_list:
                            exon+=1
                    else:
                        coordinates='c.' + str(coordinates_start) + '_' + str(coordinates_end)
                        variant_coordinate = [int(coordinate.group(1))- int(coordinates_start) +1, int(coordinate_end.group(1))-int(coordinates_start) +1 if coordinate_end else None]   
                except ValueError: continue # last exon is comprised of UTR regions and begins with *.
    if coordinates is None or variant_coordinate is None:
        shared_log.logger.error(f"Could not locate variant {variant} in exons of {gene}; returning None.")
        return None
    total_length=0
    exon_portions=(exon_length(gene, exon))
    for i in range(0, len(exon_portions)):
        item=exon_portions[i]
        length=item[1]-item[0]+1
        
        if int(coordinate.group(1)) > item[0] and int(coordinate.group(1) )< item[1]:
            coordinates='c.' + str(item[0]) + '_' + str(item[1])
            variant_coordinate[0]=variant_coordinate[0]-total_length
            if variant_coordinate[1] is not None: variant_coordinate[1]=variant_coordinate[1]-total_length  
        total_length+=length          

    return(gene, exon, coordinates, variant_coordinate)

def convert_coordinates(primers, gene, exon, trim_utr, padding, data_dir, fasta=None, coordinates=None):
    """
    Converts genomic coordinates to coding DNA coordinates by using the Mutalyzer API. All coordinates and respective information, 
    such as gene name, RefSeq transcription code, and chromosome are inserted onto the primers dictionary.
    
    Args:
        primers (dict): Primer3 output.
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        fasta (SeqRecord, optional): Pre-fetched FASTA sequence. If None, will fetch from data_directory.
        input_coordinates (str, optional): Coordinates of FASTA sequence, if pre-fetched.

    Returns:
        primers (dict): Updated Primer3 object.
    """
    if fasta is None:
        fasta = obtain_fasta(gene, exon, trim_utr, padding, data_dir)

    if isinstance(fasta, dict):
        fasta = fasta.get('fasta')

    if fasta is None:
        shared_log.logger.error(f"Could not retrieve FASTA for {gene} exon {exon}; skipping coordinate conversion.")
        return primers

    for primer in primers:
        if int(primers[primer]['PRIMER_PAIR_NUM_RETURNED'])!=0:
            # Use the fasta parameter passed in; already fetched above to avoid redundant calls
            description=fasta.id
                        
            chromosome = re.search(r'NC_0*([0-9]+)\.([0-9]+)', description)
            
            if chromosome:
                chromosome_number = chromosome.group(1)
                chromosome = chromosome.group(0) #group returns the string matched by the regular expression. if 0, returns entire string.
            
            coords_start = re.search(r':c?([0-9]+)', description)
            
            if coords_start:
                if 'c' in coords_start.group(0):
                    strand=-1
                else: strand=1
                coords_start = coords_start.group(1) 
                
            coords_end = re.search(r'-([0-9]+)', description)
            
            if coords_end:
                coords_end = coords_end.group(1) 

            gene_code = re.search(r'(Gene ([A-Z0-9_]+))', fasta.description)
            if gene_code:
                gene_code=(gene_code.group(0))
                gene_code=gene_code.split()
                gene_code=(gene_code[1])

            exon_code = exon

            for key in primers[primer].keys():
                if key == "PRIMER_PAIR_NUM_RETURNED": num_primers = primers[primer][key]
            
            primer_list=[]
            exon_list=get_exons(gene, trim_utr, padding, data_dir=data_dir)

            shared_log.logger.info("Retrieving genomic coordinates for primer pairs.")

            for i in range(0,num_primers): 
                primer_dict={}
                primer_left_pattern=f'PRIMER_LEFT_{i}'
                primer_right_pattern=f'PRIMER_RIGHT_{i}'
                for key, value in primers[primer].items():
                    if key == primer_left_pattern:
                        primer_dict[key] = value
                        
                    if key == primer_right_pattern:
                        primer_dict[key] = value
                        
                primer_list.append(primer_dict)

                # 1-based template offsets (see primer_genomic_windows).
                left_pos = int(primer_list[i][primer_left_pattern][0])
                right_pos = int(primer_list[i][primer_right_pattern][0])
                if strand == -1:
                    base1 = max(int(coords_start), int(coords_end))
                    coords_start_g = base1 - right_pos + 1
                    coords_end_g = base1 - left_pos + 1
                else:
                    coords_start_g = int(coords_start) + left_pos - 1
                    coords_end_g = int(coords_start) + right_pos - 1
                primers[primer][f'PRIMER_{i}_GENOMIC_COORDINATES_START']=coords_start_g
                primers[primer][f'PRIMER_{i}_GENOMIC_COORDINATES_END']=coords_end_g

                description = (chromosome + ': g.' + str(coords_start_g) + '_' + str(coords_end_g))
                #g - genomic reference sequence
                #c - coding DNA reference sequence

                coordinates, _unreachable = mutalyzer_normalize(description)
                if coordinates is None:
                    continue
                
                refseq=(exon_list[0]['reference'])
                refseq_list=[]
                alt_list=[]
                for key, value in coordinates.items():
                    try:
                        if key == 'equivalent_descriptions': 
                            
                            for j in range(0, len(value['c'])):
                                id_refseq = value['c'][j]['reference']['selector']['id']
                                if refseq in id_refseq: 
                                    refseq_list.append((id_refseq, (value['c'][j]['description'])))
                                    break
                                else:
                                    if id_refseq.startswith('NM_'):
                                        selector = id_refseq
                                        coordinates_mut = re.search('c.*', (value['c'][j]['description']))
                                        coordinates_mut=re.sub(r"^c\.", "", coordinates_mut.group())
                                        coordinates_mut=re.sub(r"\+", "%2B", coordinates_mut)
                                        alt_list.append((selector, coordinates_mut))
                    except KeyError as e:
                        shared_log.logger.debug(f"Missing expected key in coordinates response: {e}")
                        continue
                
                refseq_list=sorted(refseq_list)
                if len(refseq_list)>0:
                    try:
                        coordinates_c= re.search(r'c.*', refseq_list[-1][1])
                        transcript=(refseq_list[-1][0])
                    
                        if coordinates_c:
                            coordinates_c = coordinates_c.group(0)
                        else:
                            shared_log.logger.warning(f"Could not extract coordinate pattern from description: {refseq_list[-1][1]}")
                            continue
                    except (TypeError, AttributeError) as e:
                        shared_log.logger.error(f"Error processing refseq data for primer pair {i}: {e}")
                        continue
                else:
                    # No matching transcript found; skip annotation for this pair
                    shared_log.logger.warning(f"No matching transcript found for pair {i}; skipping transcript coordinate annotation.")
                    continue

                primers[primer]['PRIMER_GENE']=gene_code
                primers[primer]['PRIMER_EXON']=exon_code
                primers[primer]['PRIMER_CHROMOSOME']=chromosome_number
                primers[primer]['PRIMER_TRANSCRIPT']=transcript
                primers[primer][f'PRIMER_{i}_TRANSCRIPT_COORDINATES']= str(transcript) + ':' + str(coordinates_c)

            shared_log.logger.info("Coding DNA genomic coordinates for primer pairs obtained successfully.")
        else:
            shared_log.logger.warning("No primers were found. Try less strict settings.")
    return primers

def generate_json(gene, exon, trim_utr, padding, data_dir, left_primer,
                  right_primer, primer_args, fasta=None, target=None,
                  excluded_region=None, overhangs=None, misprime_lib=None,
                  coordinates=None, progress=None):
    """
    Writes primer sequences and respective features to disk.

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions (used for retries).
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): the primer3 GLOBAL arg set, forwarded verbatim
            (build it as dict(PRIMER_ARGS) plus overrides).
        overhangs (dict, optional): SEQUENCE_OVERHANG_* args forwarded to each
            design call (e.g. M13_OVERHANG_ARGS). None = no overhang.
        fasta (SeqRecord or dict, optional): Pre-fetched FASTA sequence or dict with 'fasta', 'target', 'excluded_region'.
        target (list, optional): [position, length] for SEQUENCE_TARGET. If None, extracted from fasta dict if available.
        excluded_region (list, optional): [[start, length], ...] for SEQUENCE_EXCLUDED_REGION. If None, extracted from fasta dict if available.
        misprime_lib (dict, optional): Mispriming library for primer3.
    
    Returns:
        primers (dict): A dictionary of Primer3 results with genomic and transcript coordinates.
    """
    padding_flag = False 

    # Fetch FASTA once to avoid redundant network calls
    if fasta is None:
        fasta_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir, coordinates=coordinates)
        if fasta_dict is None:
            return {}
        fasta = fasta_dict if isinstance(fasta_dict, dict) else {'fasta': fasta_dict}
    elif not isinstance(fasta, dict):
        fasta = {'fasta': fasta}
    
    # Extract target and excluded_region from fasta dict if not explicitly provided
    if target is None and isinstance(fasta, dict):
        target = fasta.get('target')
    if excluded_region is None and isinstance(fasta, dict):
        excluded_region = fasta.get('excluded_region')
    
    if (left_primer is None and right_primer is None):
        # Use target and excluded_region for initial primer design
        primers=sequence_primers(gene, exon, trim_utr, padding, data_dir, primer_args,
                                 overhangs=overhangs, fasta=fasta['fasta'],
                                 target=target, excluded_region=excluded_region,
                                 misprime_lib=misprime_lib)
        if primers['PRIMER_PAIR_NUM_RETURNED']==0:
            shared_log.logger.warning('No primers found. Increasing padding and retrying.')
            padding_flag = True
            padding=padding+padding
            # Re-fetch FASTA for the increased padding and retry without target/excluded_region (use padding-based retry)
            fasta_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir, coordinates)
            fasta = fasta_dict if isinstance(fasta_dict, dict) else {'fasta': fasta_dict}
            primers=sequence_primers(gene, exon, trim_utr, padding, data_dir, primer_args,
                                     overhangs=overhangs, fasta=fasta['fasta'],
                                     target=target, excluded_region=excluded_region,
                                     misprime_lib=misprime_lib)

    else:
        primers=pick_other_primers(gene, exon, trim_utr, padding, data_dir,
                                   left_primer, right_primer, primer_args,
                                   overhangs=overhangs, exon_fasta=fasta,
                                   misprime_lib=misprime_lib)
        if primers['PRIMER_PAIR_NUM_RETURNED']==0:
            shared_log.logger.warning('No primers found. Increasing padding and retrying.')
            padding_flag = True
            padding=padding+padding
            # Re-fetch FASTA for the increased padding and retry
            fasta_dict = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
            fasta = fasta_dict if isinstance(fasta_dict, dict) else {'fasta': fasta_dict}
            primers=pick_other_primers(gene, exon, trim_utr, padding, data_dir,
                                   left_primer, right_primer, primer_args,
                                   overhangs=overhangs, exon_fasta=fasta,
                                   misprime_lib=misprime_lib)
    # Keep the strand: genomic_coords is a sorted (low, high) pair, so rebuilding
    # 'chrN:low-high' from it would turn a minus-strand window into a forward one.
    parsed = parse_sequence_description(fasta['fasta'].id)
    if parsed is not None and parsed['strand'] == -1:
        coords = (f"chr{fasta['chrom']}:c{parsed['coords_start']}"
                  f"-{parsed['coords_end']}")
    else:
        seq_start, seq_stop = fasta['genomic_coords']
        coords = f"chr{fasta['chrom']}:{seq_start}-{seq_stop}"
    primers = input_coordinates(coords, fasta['refseq'], primers,
                                  progress=progress)

    gene_dir = choose_directory(gene, data_dir)
    gene_dir.mkdir(parents=True, exist_ok=True)

    if left_primer is not None and right_primer is None:
        if 'EXON_COORDINATES' not in primers.keys():
                primers["EXON_COORDINATES"] = coordinates
        for key in primers.keys():
            if key.endswith("PROBLEMS"): 
                value=primers[key]
                if isinstance(value, bytes):
                    value = value.decode('utf-8')
                primers[key]=(re.sub(r"\A[b]", " ", str(value)))
            if key == 'PRIMER_LEFT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in left primer element")
                        continue
            if key == 'PRIMER_RIGHT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in right primer element")
                        continue
        if primers and (primers['PRIMER_PAIR_NUM_RETURNED'] > 0):
            try:
                with open(gene_dir / f"primers_{gene}_Exon_{exon}_AltRightPrimer_{datetime.today().strftime('%Y-%m-%d')}.json", "w") as f:
                    json.dump(primers, f, indent=4)      
                shared_log.logger.info("Exported JSON file for primers: " + f"primers_{gene}_Exon_{exon}_AltRightPrimer_{datetime.today().strftime('%Y-%m-%d')}.json")
            except (IOError, OSError) as e:
                shared_log.logger.error(f"Failed to write JSON file: {e}")
        else:
            shared_log.logger.warning("Exon not found or error calculating primers. No data to export.")
    
    elif right_primer is not None and left_primer is None: 
        if 'EXON_COORDINATES' not in primers.keys():
                primers["EXON_COORDINATES"] = coordinates
        for key in primers.keys():
            if key.endswith("PROBLEMS"): 
                value=primers[key]
                if isinstance(value, bytes):
                    value = value.decode('utf-8')
                primers[key]=(re.sub(r"\A[b]", " ", str(value)))
            if key == 'PRIMER_LEFT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in left primer element")
                        continue
            if key == 'PRIMER_RIGHT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in right primer element")
                        continue
        if primers and (primers['PRIMER_PAIR_NUM_RETURNED'] > 0):
            try:
                with open(gene_dir / f"primers_{gene}_Exon_{exon}_AltLeftPrimer_{datetime.today().strftime('%Y-%m-%d')}.json", "w") as f:
                    json.dump(primers, f, indent=4)      
                shared_log.logger.info("Exported JSON file for primers: " + f"primers_{gene}_Exon_{exon}_AltLeftPrimer_{datetime.today().strftime('%Y-%m-%d')}.json")
            except (IOError, OSError) as e:
                shared_log.logger.error(f"Failed to write JSON file: {e}")
        else:
            shared_log.logger.warning("Exon not found or error calculating primers. No data to export.")
    
    else:
        if 'EXON_COORDINATES' not in primers.keys():
                primers["EXON_COORDINATES"] = coordinates
        for key in primers.keys():
            if key.endswith("PROBLEMS"): 
                value=primers[key]
                if isinstance(value, bytes):
                    value = value.decode('utf-8')
                primers[key]=(re.sub(r"\A[b]", "", str(value)))
            if key == 'PRIMER_LEFT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in left primer element")
                        continue
            if key == 'PRIMER_RIGHT':
                for element in (primers[key]):
                    try:
                        (element['PROBLEMS'])= (re.sub(r"\A[b]", "", str(element['PROBLEMS'])))
                    except KeyError:
                        shared_log.logger.debug("PROBLEMS key not found in right primer element")
                        continue
        if primers and (primers['PRIMER_PAIR_NUM_RETURNED'] > 0):
            try:
                if right_primer is None and left_primer is None:
                    with open(gene_dir / f"primers_{gene}_Exon_{exon}_{coordinates}_{datetime.today().strftime('%Y-%m-%d')}.json", "w") as f:
                        json.dump(primers, f, indent=4)      
                    shared_log.logger.info("Exported JSON file for primers: " + f"primers_{gene}_Exon_{exon}_{coordinates}_{datetime.today().strftime('%Y-%m-%d')}.json")
                else:
                    with open(gene_dir / f"primers_{gene}_Exon_{exon}_db_{datetime.today().strftime('%Y-%m-%d')}.json", "w") as f:
                        json.dump(primers, f, indent=4)      
                    shared_log.logger.info("Exported JSON file for primers: " + f"primers_{gene}_Exon_{exon}_db_{datetime.today().strftime('%Y-%m-%d')}.json")
            except (IOError, OSError) as e:
                shared_log.logger.error(f"Failed to write JSON file: {e}")
        else:
            shared_log.logger.warning("Exon not found or error calculating primers. No data to export.")

    return (primers, padding_flag, padding)

def update_primer_files(gene, exon, trim_utr, padding, data_dir, left_primer,
                        right_primer, primer_args, overhangs=None):
    """
    Checks for all files produced inside the correspondent directory.
    If none exist or they are older than 3 days (7 days for hg38 file), removes outdated files and regenerates new downstream files using the adequate 
    functions.
    
    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): the primer3 GLOBAL arg set, forwarded verbatim
            (build it as dict(PRIMER_ARGS) plus overrides).
        overhangs (dict, optional): SEQUENCE_OVERHANG_* args (e.g.
            M13_OVERHANG_ARGS). None = no overhang.

    Returns:
        primers_df (Pandas DataFrame): Data Frame containing all primer features.
    """
    # data root, not the gene dir: the latter triggers a full Biomart rebuild.
    update_file(data_dir=data_dir)

    gene_dir = choose_directory(gene, data_dir)

    date = datetime.today().strftime('%Y-%m-%d')

    if left_primer == None and right_primer == None:
        # The exon portion is part of the filename, so glob the date suffix and drop
        # the other variants.
        files = [
            file for file in gene_dir.glob(f"primers_{gene}_Exon_{exon}_*{date}.json")
            if '_db_' not in file.name
            and '_AltRightPrimer_' not in file.name
            and '_AltLeftPrimer_' not in file.name
        ]
    else:
        files = list(gene_dir.glob(f"primers_{gene}_Exon_{exon}_db_{date}.json"))

    if not files:
        shared_log.logger.warning(f"No primer files found for gene {gene}, exon {exon}. Generating new file.")
        
        primers, _, __=generate_json(gene, exon, trim_utr, padding, data_dir,
                                     left_primer, right_primer, primer_args,
                                     overhangs=overhangs)
        primer_list=save_primers(primers)
        primers_df=primers_dataframe(primer_list)
        if primers_df is not None and not primers_df.empty:
            # downstream_files expects the save_primers subprimer dict ('primer 0' keys)
            downstream_files(primer_list, gene, exon, trim_utr, padding, data_dir, left_primer, right_primer)
        return primers_df
       
    else:
        loaded = load_primers_json(gene, exon, data_dir, left_primer, right_primer)
        if loaded is None:
            shared_log.logger.warning(f"Existing primer file for {gene} exon {exon} unreadable; regenerating.")
            primers, _, __ = generate_json(gene, exon, trim_utr, padding, data_dir,
                                           left_primer, right_primer, primer_args,
                                           overhangs=overhangs)
            primer_list = save_primers(primers)
            primers_df = primers_dataframe(primer_list)
            if primers_df is not None and not primers_df.empty:
                downstream_files(primer_list, gene, exon, trim_utr, padding, data_dir, left_primer, right_primer)
            return primers_df
        primer_list = save_primers(loaded)
        primers_df = primers_dataframe(primer_list)
        return primers_df

def remove_outdated_files(gene, data_dir=DATA_DIR):
    """
    Checks for all files produced inside the correspondent directory.
    If files are older than 3 days (7 days for hg38 file), removes outdated files and regenerates new downstream files using the adequate 
    functions.
    
    Args:
        gene (str): Gene name.

    Returns:
        primers_df (Pandas DataFrame): Data Frame containing all primer features.
    """
    gene_dir=choose_directory(gene, data_dir)

    files = list(gene_dir.glob(f"primers_{gene}_*.json"))
    
    files_db = list(gene_dir.glob(f"primers_{gene}_db_*.json"))
    
    files_csv=list(gene_dir.glob(f"primers_df_{gene}_*.csv"))
    
    files_bisearch=list(gene_dir.glob("bisearch*"))
    
    files_snpcheck=list(gene_dir.glob("snpcheck*"))
    
    files_fasta=list(gene_dir.glob("*.fasta"))

    files_blast=list(gene_dir.glob("blast*"))

    files_insilico=list(gene_dir.glob("insilico*"))

    files_gnomad=list(gene_dir.glob("gnomad*"))

    file_groups = [files_db, files_csv, files_bisearch, files_snpcheck,
                   files, files_blast, files_insilico, files_gnomad]
        
    today_date = datetime.today().date()
    outdated_files = []
    needs_update = False

    def _dated_companions(paths, file_date):
        """Return paths whose stem ends with the given date."""
        matched = []
        for p in paths:
            try:
                _, p_date = p.stem.rsplit('_', 1)
                if datetime.strptime(p_date, "%Y-%m-%d").date() == file_date:
                    matched.append(p)
            except ValueError:
                continue
        return matched
    
    for fasta in files_fasta:
        fname = fasta.stem

        try:
            name, date = fname.rsplit('_', 1)
            file_date = datetime.strptime(date, "%Y-%m-%d").date()

        except ValueError:
            shared_log.logger.warning(f'Invalid filename format: {fname}. Removing malformed file.')
            outdated_files.append(fasta)
            needs_update = True
            continue
        
        days_old = (today_date - file_date).days
        
        if days_old >= 3:
            shared_log.logger.info(f'{fname} is {days_old} days old. Updating files.')
            outdated_files.append(fasta)

            for group in file_groups:
                outdated_files.extend(_dated_companions(group, file_date))
            
            needs_update = True

    if needs_update:
        for file in outdated_files:
            # same file may be matched by several old FASTAs; delete only if still present
            if file.exists():
                shared_log.logger.info(f"Deleting old file: {file.name}.")
                file.unlink()

    else:
        shared_log.logger.info("All files are updated.")

def load_primers_json(gene, exon, data_dir, left_primer, right_primer):
    """
    Load primer data from a JSON file.

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.

    Returns:
        dict: A dictionary containing the primer data loaded from the JSON file.
    """

    try:
        gene_dir = choose_directory(gene, data_dir)

        date = datetime.today().strftime('%Y-%m-%d')

        if left_primer == None and right_primer == None:
            # Same naming rule as generate_json: the exon portion sits between
            # the exon number and the date.
            files = [
                file for file in gene_dir.glob(f"primers_{gene}_Exon_{exon}_*{date}.json")
                if '_db_' not in file.name
                and '_AltRightPrimer_' not in file.name
                and '_AltLeftPrimer_' not in file.name
            ]
        
        else:
            files = list(gene_dir.glob(f"primers_{gene}_Exon_{exon}_db_{date}.json"))
        
        if not files:
            shared_log.logger.error(f"No primer JSON files found for gene {gene}, exon {exon}")
            return None
        
        files=sorted(files)
        filename = files[-1]

        with open(filename) as file:
            return json.load(file)
    except (IOError, OSError) as e:
        shared_log.logger.error(f"Failed to read JSON file: {e}")
        return None
    except json.JSONDecodeError as e:
        shared_log.logger.error(f"Failed to parse JSON from file: {e}")
        return None

def save_primers(primers):
    """
    Extracts relevant information from the dictionary containing the Primer3 output.

    Args:
        primers (dict): Output dictionary containing information from Primer3.
        
    Returns:
        primer_dict (dict): Parsed JSON data containing Primer3 output.
    """
    primer_dict={}

    num_primers = primers.get('PRIMER_PAIR_NUM_RETURNED', 0) if isinstance(primers, dict) else 0

    for key in primers.keys():
        if key == "PRIMER_PAIR_NUM_RETURNED": 
            num_primers = primers[key]

    # Unwrap fasta_primers' {'0': flat_dict} shape: the count lives on the inner
    # dict and the caller may already have added keys to the wrapper.
    if isinstance(primers, dict) and 'PRIMER_PAIR_NUM_RETURNED' not in primers:
        inner = next((v for v in primers.values()
                       if isinstance(v, dict)
                       and 'PRIMER_PAIR_NUM_RETURNED' in v), None)
        if inner is not None:
            primers = inner
            num_primers = primers['PRIMER_PAIR_NUM_RETURNED']

    #PRIMER STATISTICS

    explain_pattern=re.compile('PRIMER_.*_EXPLAIN')
    
    primer_explain={}

    for key, value in primers.items():
        if explain_pattern.match(key):
            primer_explain[key]=value

    #PRIMER FEATURES

    subprimer_dict={}
    
    for i in range(0,num_primers): 
        primer_info={}
        primer_left_pattern=re.compile(f'PRIMER_LEFT_{i}.*')
        primer_right_pattern=re.compile(f'PRIMER_RIGHT_{i}.*')
        primer_pair_pattern=re.compile(f'PRIMER_PAIR_{i}.*')
        for key, value in primers.items():
            if primer_left_pattern.match(key):
                primer_info[key] = value
            if primer_right_pattern.match(key):
                primer_info[key] = value
            if primer_pair_pattern.match(key):
                primer_info[key] = value
            if key == (f'PRIMER_{i}_GENOMIC_COORDINATES_START'):
                primer_info[key] = value
            if key == (f'PRIMER_{i}_GENOMIC_COORDINATES_END'):
                primer_info[key] = value
            if key == (f'PRIMER_{i}_TRANSCRIPT_COORDINATES'):
                primer_info[key] = value
            if key in ["PRIMER_TRANSCRIPT", "PRIMER_GENE", "PRIMER_CHROMOSOME", "PRIMER_EXON", "EXON_COORDINATES"]:
                primer_info[key] = value
        
        dict_key=f'primer {i}'
            
        subprimer_dict[dict_key]=(primer_info)
    primer_dict=subprimer_dict
    
    return(primer_dict)

def downstream_files(primers, gene, exon, trim_utr, padding, data_dir, left_primer, right_primer):
    """
    Creates files for downstream input of primers into various primer validation platforms.

    audit 5.1: the previous three copy-pasted branches (AltRight / AltLeft /
    default) differed only in the filename suffix. One implementation now
    writes all file kinds (csv, bisearch, snpcheck, insilico, blast, gnomad)
    for any of the three modes, keeping the BUG 4.10 per-pair reset guards.

    Args:
        primers (dict): Dictionary with primer informations ('primer 0' keys).
            gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.

    """
    coordinates=primers['primer 0']["EXON_COORDINATES"] #coordinates won't change between primers of the same exon portion.
    description, sequence = load_fasta(gene, exon, data_dir)
    # R4: description parsing unified in data_retrieval.parse_sequence_description
    parsed = parse_sequence_description(description)
    if parsed is None:
        shared_log.logger.error(f"Could not parse chromosome from FASTA description: {description}")
        return
    chromosome_ref = parsed['chromosome_ref']
    chromosome_number = parsed['chromosome_number_str']
    strand = parsed['strand']
    coords_start = parsed['coords_start']
    coords_end = parsed['coords_end']

    today = datetime.today().strftime('%Y-%m-%d')

    # BASE dir in, per-gene output folder for every file written below.
    gene_dir = choose_directory(gene, data_dir)

    if (left_primer is not None and right_primer is None):
        suffix = "AltRightPrimer"
    elif (right_primer is not None and left_primer is None):
        suffix = "AltLeftPrimer"
    else:
        suffix = coordinates

    primers_df=primers_dataframe(primers)

    def _write_csv():
        filepath = gene_dir / f"primers_df_{gene}_Exon_{exon}_{suffix}_{today}.csv"
        primers_df.to_csv(filepath, index=False)
        shared_log.logger.info("CSV file created: " + filepath.name + ".")

    def _primer_pair_sequences(i):
        """Extract left/right primer sequences for pair i (BUG 4.10: per-pair reset)."""
        sequence_left = sequence_right = None
        for a, b in primers.items():
            for key, value in b.items():
                if key == f'PRIMER_LEFT_{i}_SEQUENCE':
                    # tailed in the Primer3 output when M13 tails are on;
                    # these files feed external tools, which need bare primers
                    sequence_left = strip_overhangs(value)
                if key == f'PRIMER_RIGHT_{i}_SEQUENCE':
                    sequence_right = strip_overhangs(value)
        return sequence_left, sequence_right

    def _primer_pair_blast_params(i):
        """BLAST window + swapped sequences for pair i (strand-aware).

        R2: the math is delegated to the shared primer_genomic_windows;
        this wrapper unpacks the tuple shape downstream_files historically
        consumed (fwd, rev, primer5/3 windows)."""
        windows = primer_genomic_windows(i, primers, strand, coords_start,
                                         coords_end, padding)
        return (windows['fwd'], windows['rev'],
                windows['primer5_start'], windows['primer5_end'],
                windows['primer3_start'], windows['primer3_end'])

    def _primer_pair_gnomad_params(i):
        """Extract genomic window coordinates for pair i (BUG 4.10: per-pair reset)."""
        primer_fw_start = primer_rv_end = None
        primer_left_pattern = primer_right_pattern = None
        for a, b in primers.items():
            for key, value in b.items():
                if key == f'PRIMER_{i}_GENOMIC_COORDINATES_START':
                    primer_fw_start = value
                elif key == f'PRIMER_{i}_GENOMIC_COORDINATES_END':
                    primer_rv_end = value
                elif key == f'PRIMER_LEFT_{i}':
                    primer_left_pattern = value
                elif key == f'PRIMER_RIGHT_{i}':
                    primer_right_pattern = value
        return primer_fw_start, primer_rv_end, primer_left_pattern, primer_right_pattern

    _write_csv()

    #BiSearch
    with open(gene_dir / f"bisearch_{gene}_Exon_{exon}_{suffix}_{today}.txt", "w") as f:       
        num_primers = len(primers)
        for i in range(num_primers):
            sequence_left, sequence_right = _primer_pair_sequences(i)
            if sequence_left is None or sequence_right is None:
                shared_log.logger.warning(f"Primer pair {i} sequences missing; skipping bisearch entry.")
                continue
            f.write((f'Pair_{i}' + ' ' + sequence_left + ' ' + sequence_right+ '\n'))
    shared_log.logger.info("BiSearch file created: " + f"bisearch_{gene}_Exon_{exon}_{suffix}_{today}.txt.")
    
    #snpcheck
    with open(gene_dir / f"snpcheck_{gene}_Exon_{exon}_{suffix}_{today}.txt", "w") as f:
        num_primers = len(primers)
        for i in range(num_primers):
            sequence_left, sequence_right = _primer_pair_sequences(i)
            if sequence_left is None or sequence_right is None:
                shared_log.logger.warning(f"Primer pair {i} sequences missing; skipping snpcheck entry.")
                continue
            f.write(f'Pair{i}' + ' ' + sequence_left + ' ' + sequence_right + ' ' + f'{chromosome_number}' + '\n')
    shared_log.logger.info("SNPCheck file created: " + f"snpcheck_{gene}_Exon_{exon}_{suffix}_{today}.txt.")
    
    #UCSC InSilico PCR
    with open(gene_dir / f"insilico_{gene}_Exon_{exon}_{suffix}_{today}.txt", "w") as f:
        num_primers = len(primers)
        for i in range(num_primers):
            fwd = rev = None
            for a, b in primers.items():
                for key, value in b.items():
                    if key == f'PRIMER_LEFT_{i}_SEQUENCE':
                        fwd = strip_overhangs(value)
                    if key == f'PRIMER_RIGHT_{i}_SEQUENCE':
                        rev= strip_overhangs(value) 
            if fwd is None or rev is None:
                shared_log.logger.warning(f"Primer pair {i} sequences missing; skipping insilico entry.")
                continue
            url= f"https://genome.ucsc.edu/cgi-bin/hgPcr?org=Human&db=hg38&wp_target=genome&wp_f={fwd}&wp_r={rev}&Submit=Submit&wp_size=4000&wp_perfect=15&wp_good=15&boolshad.wp_flipReverse=0&wp_append=on&boolshad.wp_append=0"
            f.write(f'Pair {i}: ' + url + '\n')  
    shared_log.logger.info("InSilico file created: " + f"insilico_{gene}_Exon_{exon}_{suffix}_{today}.txt.")
    
    #Primer-BLAST
    # chromosome_ref is already the versioned accession, e.g. 'NC_000013.11'.
    blast_chromosome_ref = chromosome_ref
    with open(gene_dir / f"blast_{gene}_Exon_{exon}_{suffix}_{today}.txt", "w") as f:
        num_primers = len(primers)
        for i in range(num_primers):
            fwd, rev, primer5_start, primer5_end, primer3_start, primer3_end = _primer_pair_blast_params(i)
            if fwd is None or rev is None:
                shared_log.logger.warning(f"Primer pair {i} sequences missing; skipping blast entry.")
                continue
            url= f"https://www.ncbi.nlm.nih.gov/tools/primer-blast/?INPUT_SEQUENCE={blast_chromosome_ref}&PRIMER5_START={primer5_start}&PRIMER5_END={primer5_end}&PRIMER3_START={primer3_start}&PRIMER3_END={primer3_end}&PRIMER_LEFT_INPUT={fwd}&PRIMER_RIGHT_INPUT={rev}&PRIMER_SPECIFICITY_DATABASE=refseq_representative_genomes"
            f.write(f'Pair {i}: ' + url + '\n')
                
    shared_log.logger.info("Primer-BLAST file created: " + f"blast_{gene}_Exon_{exon}_{suffix}_{today}.txt.")

    #GnomAD
    with open(gene_dir / f"gnomad_{gene}_Exon_{exon}_{suffix}_{today}.txt", "w") as f:
        num_primers = len(primers)
        for i in range(num_primers):
            primer_fw_start, primer_rv_end, primer_left_pattern, primer_right_pattern = _primer_pair_gnomad_params(i)
            if primer_fw_start is None or primer_rv_end is None or primer_left_pattern is None or primer_right_pattern is None:
                shared_log.logger.warning(f"Primer pair {i} coordinates missing; skipping gnomad entry.")
                continue
            if strand == 1:
                url_fw= f"https://gnomad.broadinstitute.org/region/{chromosome_number}-{primer_fw_start}-{(primer_fw_start+primer_left_pattern[1])}?dataset=gnomad_r4"
                url_rv= f"https://gnomad.broadinstitute.org/region/{chromosome_number}-{primer_rv_end-primer_right_pattern[1]}-{(primer_rv_end)}?dataset=gnomad_r4"
            else:
                url_rv= f"https://gnomad.broadinstitute.org/region/{chromosome_number}-{primer_fw_start}-{(primer_fw_start+primer_left_pattern[1])}?dataset=gnomad_r4"
                url_fw= f"https://gnomad.broadinstitute.org/region/{chromosome_number}-{primer_rv_end-primer_right_pattern[1]}-{(primer_rv_end)}?dataset=gnomad_r4"

            f.write(f'Pair {i}, forward primer: ' + url_fw + '\n')
            f.write(f'Pair {i}, reverse primer: ' + url_rv + '\n')
                
    shared_log.logger.info("GnomAD file created: " + f"gnomad_{gene}_Exon_{exon}_{suffix}_{today}.txt.")

def primers_dataframe(primers):
    """
    Creates Pandas DataFrame with primer features.

    Args:
        primers (dict): Dictionary with output features from Primer3
            (save_primers format: {'primer 0': {...}, 'primer 1': {...}, ...}).

    Returns:
        primers_df (Pandas DataFrame): Data Frame containing all primer features.
    """
   
    all_primers = []
    
    _pair_index = {}
    for a, b in primers.items():
        if isinstance(b, dict):
            _pair_index[a] = b

    num_primers = len(_pair_index)
    
    if num_primers>0:
        for i in range(num_primers):
            b = _pair_index.get(f'primer {i}')
            if b is None:
                continue
            primers_dict = {}
            primers_dict['Pair'] = i
            chromosome = None
            genomic_coodinates_start = genomic_coodinates_end = None
            sequence_left = sequence_right = None
            hairpin_stuct_left = hairpin_stuct_right = None
            self_any_stuct_left = self_any_stuct_right = None
            for key, value in b.items():
                    if key == 'PRIMER_GENE':
                        primers_dict['Gene'] = value
                    elif key == 'PRIMER_EXON':
                        primers_dict['Exon'] = value
                    elif key == 'EXON_COORDINATES':
                        primers_dict['Exon Coordinates'] = value
                    elif key == 'PRIMER_CHROMOSOME':
                        primers_dict['Chromosome'] = value
                        chromosome = value
                    elif key == 'PRIMER_TRANSCRIPT':
                        primers_dict['Transcript'] = value
                    elif key == f'PRIMER_{i}_GENOMIC_COORDINATES_START':
                        genomic_coodinates_start = value
                    elif key == f'PRIMER_{i}_GENOMIC_COORDINATES_END':
                        genomic_coodinates_end = value
                    elif key == f'PRIMER_{i}_TRANSCRIPT_COORDINATES':
                        primers_dict['Transcript Coordinates'] = value
                    elif key == f'PRIMER_LEFT_{i}_SEQUENCE':
                        # Publish both forms: tailed for display, bare for
                        # thermodynamics and external tools.
                        sequence_left = strip_overhangs(value)
                        primers_dict['Left Primer Sequence'] = sequence_left
                        if sequence_left != value:
                            primers_dict['Left Primer with M13 Tail'] = value
                    elif key == f'PRIMER_LEFT_{i}':
                        primers_dict['Left Primer Sequence Coordinates (start)'] = value[0]
                        primers_dict['Left Primer Sequence Length'] = value[1]
                    elif key == f'PRIMER_LEFT_{i}_TM':
                        primers_dict['Left Primer TM'] = round(float(value), 2)
                    elif key == f'PRIMER_LEFT_{i}_BOUND':
                        primers_dict['Fraction bound (left primer)'] = round(float(value), 3)
                    elif key == f'PRIMER_LEFT_{i}_GC_PERCENT':
                        primers_dict['Left Primer GC%'] = round(float(value), 2)
                    elif key == f'PRIMER_LEFT_{i}_SELF_ANY_TH':
                        primers_dict['Tendency to bind itself (left)'] = round(float(value), 1)
                    elif key == f'PRIMER_LEFT_{i}_SELF_END_TH':
                        primers_dict["Tendency for 3'end to bind (left)"] = round(float(value), 1)
                    elif key == f'PRIMER_LEFT_{i}_TEMPLATE_MISPRIMING':
                        primers_dict["Mispriming score for left primer"] = value
                    elif key == f'PRIMER_LEFT_{i}_LIBRARY_MISPRIMING':
                        primers_dict["Left primer library mispriming"] = value
                    elif key == f'PRIMER_LEFT_{i}_HAIRPIN_TH':
                        primers_dict["Melting temp of hairpin structure (left primer)"] = round(float(value), 1)
                    elif key == f'PRIMER_LEFT_{i}_END_STABILITY':
                        primers_dict["dG disruption of five 3' bases of left primer"] = value
                    elif key == f'PRIMER_LEFT_{i}_PENALTY':
                        primers_dict["Left primer penalty value"] = round(float(value), 3)
                    elif key == f'PRIMER_LEFT_{i}_HAIRPIN_STUCT':
                        hairpin_stuct_left = value
                    elif key == f'PRIMER_LEFT_{i}_SELF_ANY_STUCT':
                        self_any_stuct_left = value
                    elif key == f'PRIMER_RIGHT_{i}_SEQUENCE':
                        sequence_right = strip_overhangs(value)
                        primers_dict['Right Primer Sequence'] = sequence_right
                        if sequence_right != value:
                            primers_dict['Right Primer with M13 Tail'] = value
                    elif key == f'PRIMER_RIGHT_{i}':
                        primers_dict['Right Primer Sequence Coordinates (start)'] = value[0]
                        primers_dict['Right Primer Sequence Length'] = value[1]
                    elif key == f'PRIMER_RIGHT_{i}_TM':
                        primers_dict['Right Primer TM'] = round(float(value), 2)
                    elif key == f'PRIMER_RIGHT_{i}_BOUND':
                        primers_dict['Fraction bound (right primer)'] = round(float(value), 3)
                    elif key == f'PRIMER_RIGHT_{i}_GC_PERCENT':
                        primers_dict['Right Primer GC%'] = round(float(value), 2)
                    elif key == f'PRIMER_RIGHT_{i}_SELF_ANY_TH':
                        primers_dict['Tendency to bind itself (right)'] = round(float(value), 1)
                    elif key == f'PRIMER_RIGHT_{i}_SELF_END_TH':
                        primers_dict["Tendency for 3'end to bind (right)"] = round(float(value), 1)
                    elif key == f'PRIMER_RIGHT_{i}_TEMPLATE_MISPRIMING':
                        primers_dict["Mispriming score for right primer"] = value
                    elif key == f'PRIMER_RIGHT_{i}_LIBRARY_MISPRIMING':
                        primers_dict["Right primer library mispriming"] = value
                    elif key == f'PRIMER_RIGHT_{i}_HAIRPIN_TH':
                        primers_dict["Melting temp of hairpin structure (right primer)"] = round(float(value), 1)
                    elif key == f'PRIMER_RIGHT_{i}_END_STABILITY':
                        primers_dict["dG disruption of five 3' bases of right primer"] = value
                    elif key == f'PRIMER_RIGHT_{i}_PENALTY':
                        primers_dict["Right primer penalty value"] = round(float(value), 3)
                    elif key == f'PRIMER_RIGHT_{i}_HAIRPIN_STUCT':
                        hairpin_stuct_right = value
                    elif key == f'PRIMER_RIGHT_{i}_SELF_ANY_STUCT':
                        self_any_stuct_right = value
                    elif key == f'PRIMER_PAIR_{i}_PRODUCT_SIZE':
                        primers_dict['Product Size'] = value
                    elif key == f'PRIMER_PAIR_{i}_PRODUCT_TM':
                        primers_dict['Product TM'] = round(float(value), 2)
                    elif key == f'PRIMER_PAIR_{i}_COMPL_ANY_TH':
                        primers_dict['Tm of any binding occurring within the entire primer sequence'] = round(float(value), 2)
                    elif key == f'PRIMER_PAIR_{i}_COMPL_END_TH':
                        primers_dict["Tendency for 3'ends to bind to each other"] = round(float(value), 2)
                    elif key == f'PRIMER_PAIR_{i}_TEMPLATE_MISPRIMING':
                        primers_dict["Mispriming score for primer pair"] = value
                    elif key == f'PRIMER_PAIR_{i}_PENALTY':
                        primers_dict["Sum of penalty values of each pair"] = round(float(value), 3)
                
            try:
                if chromosome is not None and genomic_coodinates_start is not None and genomic_coodinates_end is not None:
                        genomic_coordinates = (
                            'chr' + str(chromosome) + ':' + str(genomic_coodinates_start) + '-' + str(genomic_coodinates_end)
                        )
                        primers_dict['Genomic coordinates'] = genomic_coordinates
                    
                        #explicit chromosome as X/Y in dataframe but as 23/24 in genomic coordinates
                        if chromosome == '23': chromosome='X'
                        if chromosome == '24': chromosome='Y'
                        primers_dict['Chromosome']=chromosome

            except Exception:
                    shared_log.logger.exception("Failed to compute genomic coordinates row in primers_dataframe.")
            try:
                if sequence_left is not None:
                        thermoResult_hairpin_left = primer3.calc_hairpin(sequence_left)
                        primers_dict["Hairpin structure flag (left)"] = thermoResult_hairpin_left.structure_found
                        if thermoResult_hairpin_left.structure_found:
                            primers_dict["Hairpin structure (left)"] = hairpin_stuct_left
                        else:
                            primers_dict["Hairpin structure (left)"] = None
                        primers_dict["Left primer hairpin Tm"] = round(float(thermoResult_hairpin_left.tm), 1)
                        primers_dict["Left primer hairpin Gibbs free energy (cal/mol)"] = round(float(thermoResult_hairpin_left.dg), 2)
                        primers_dict["Left primer hairpin entropy (cal/mol)"] = round(float(thermoResult_hairpin_left.dh), 2)
                        primers_dict["Left primer hairpin enthalpy (cal/K*mol)"] = round(float(thermoResult_hairpin_left.ds), 2)
                        thermoResult_homodimer_left = primer3.calc_homodimer(sequence_left, output_structure=True)
                        if thermoResult_homodimer_left.structure_found and thermoResult_homodimer_left.tm > 0:
                            primers_dict["Homodimer structure flag (left)"] = True
                            primers_dict["Homodimer structure (left)"] = self_any_stuct_left
                            primers_dict["Left primer homodimer Tm"] = round(float(thermoResult_homodimer_left.tm), 1)
                            primers_dict["Left primer homodimer Gibbs free energy (cal/mol)"] = round(float(thermoResult_homodimer_left.dg), 2)
                            primers_dict["Left primer homodimer entropy (cal/mol)"] = round(float(thermoResult_homodimer_left.dh), 2)
                            primers_dict["Left primer homodimer enthalpy (cal/K*mol)"] = round(float(thermoResult_homodimer_left.ds), 2)
                        else:
                            primers_dict["Homodimer structure (left)"] = None
                            primers_dict["Homodimer structure flag (left)"] = False
                            primers_dict["Left primer homodimer Tm"] = float(0)
                            primers_dict["Left primer homodimer Gibbs free energy (cal/mol)"] = float(0)
                            primers_dict["Left primer homodimer entropy (cal/mol)"] = float(0)
                            primers_dict["Left primer homodimer enthalpy (cal/K*mol)"] = float(0)
            except Exception:
                    shared_log.logger.exception("Failed to compute left-primer thermodynamics in primers_dataframe.")
            try:
                if sequence_right is not None:
                        thermoResult_hairpin_right = primer3.calc_hairpin(sequence_right)
                        primers_dict["Hairpin structure flag (right)"] = thermoResult_hairpin_right.structure_found
                        if thermoResult_hairpin_right.structure_found:
                            primers_dict["Hairpin structure (right)"] = hairpin_stuct_right
                        else:
                            primers_dict["Hairpin structure (right)"] = None
                        primers_dict["Right primer hairpin Tm"] = round(float(thermoResult_hairpin_right.tm), 1)
                        primers_dict["Right primer hairpin Gibbs free energy (cal/mol)"] = round(float(thermoResult_hairpin_right.dg), 2)
                        primers_dict["Right primer hairpin entropy (cal/mol)"] = round(float(thermoResult_hairpin_right.dh), 2)
                        primers_dict["Right primer hairpin enthalpy (cal/K*mol)"] = round(float(thermoResult_hairpin_right.ds), 2)
                        thermoResult_homodimer_right = primer3.calc_homodimer(sequence_right)
                        if thermoResult_homodimer_right.structure_found and thermoResult_homodimer_right.tm > 0:
                            primers_dict["Homodimer structure flag (right)"] = True
                            primers_dict["Homodimer structure (right)"] = self_any_stuct_right
                            primers_dict["Right primer homodimer Tm"] = round(float(thermoResult_homodimer_right.tm), 1)
                            primers_dict["Right primer homodimer Gibbs free energy (cal/mol)"] = round(float(thermoResult_homodimer_right.dg), 2)
                            primers_dict["Right primer homodimer entropy (cal/mol)"] = round(float(thermoResult_homodimer_right.dh), 2)
                            primers_dict["Right primer homodimer enthalpy (cal/K*mol)"] = round(float(thermoResult_homodimer_right.ds), 2)
                        else:
                            primers_dict["Homodimer structure (right)"] = None
                            primers_dict["Homodimer structure flag (right)"] = False
                            primers_dict["Right primer homodimer Tm"] = float(0)
                            primers_dict["Right primer homodimer Gibbs free energy (cal/mol)"] = float(0)
                            primers_dict["Right primer homodimer entropy (cal/mol)"] = float(0)
                            primers_dict["Right primer homodimer enthalpy (cal/K*mol)"] = float(0)
            except Exception:
                    shared_log.logger.exception("Failed to compute right-primer thermodynamics in primers_dataframe.")

            # primer3 counts tails in PRODUCT_SIZE, so report the amplicon alongside it.
            tailed_length = 0
            if 'Left Primer with M13 Tail' in primers_dict:
                tailed_length = (len(primers_dict['Left Primer with M13 Tail'])
                                 - len(primers_dict['Left Primer Sequence']))
            if 'Right Primer with M13 Tail' in primers_dict:
                tailed_length += (len(primers_dict['Right Primer with M13 Tail'])
                                  - len(primers_dict['Right Primer Sequence']))
            if tailed_length and 'Product Size' in primers_dict:
                primers_dict['Product Size with M13'] = primers_dict['Product Size']
                primers_dict['Product Size'] = (primers_dict['Product Size']
                                                - tailed_length)

            all_primers.append(primers_dict)
            
    if all_primers:
        primers_df = pd.DataFrame(all_primers)
        
    else: 
        primers_df=pd.DataFrame()
        
    return primers_df


def _log_primer_sequences(primers_df, label='Primers designed'):
    """Log every pair, showing M13+primer and primer side by side.

    With M13 tails enabled the design engine returns the TAILED sequence in
    PRIMER_*_n_SEQUENCE. primers_dataframe publishes both forms per pair
    ('Left/Right Primer Sequence' bare, and 'Left/Right Primer with M13 Tail',
    present only when a tail was applied), which is what this reads.

    Args:
        primers_df (pandas.DataFrame): Output of primers_dataframe.
        label (str, optional): Prefix for the log line.
    """
    if primers_df is None or primers_df.empty:
        return
    shared_log.logger.info(f"{label} ({len(primers_df)} pair(s)):")
    for pair_index in range(len(primers_df)):
        row = primers_df.iloc[pair_index]
        pair = int(row['Pair']) if 'Pair' in primers_df.columns else pair_index
        for side in ('Left', 'Right'):
            primer = row.get(f'{side} Primer Sequence')
            tailed = row.get(f'{side} Primer with M13 Tail')
            text = (f"M13+primer {tailed} | primer {primer}" if tailed
                    else f"primer {primer}")
            shared_log.logger.info(f"  Pair {pair} {side.lower():5s}: {text}")


def main():
    primer_args = dict(PRIMER_ARGS)

    parser = argparse.ArgumentParser(description='Primer design tool (backend CLI). Supports general gene/exon design, variant-driven design and custom FASTA design.')
    subparsers = parser.add_subparsers(dest='command', help='Available commands')

    # ---------- subcommand: design (general gene/exon design; default flow) ----------
    design_parser = subparsers.add_parser('design', help='General primer design for a gene/exon.')
    design_parser.add_argument('--example', action='store_true',
        help="Fill gene/exon/trim_utr from EXAMPLE_VALUES_PRIMERS "
             "(explicit flags still win).")
    design_parser.add_argument('--gene', help="Selects gene of interest (required unless --example).")
    design_parser.add_argument('--exon', type=int, help="Selects exon of interest (required unless --example).")
    design_parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=SCRIPT_ARGS['trim_utr'], help="Adds trimming for 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    design_parser.add_argument('--padding', type=int, default=SCRIPT_ARGS['padding'], help="Applies padding to include splice site regions")
    design_parser.add_argument('--data_dir', default=DATA_DIR, help="Selects data folder to write files to.")
    design_parser.add_argument('--extra_padding', default=DATA_RETRIEVAL_ARGS['extra_padding'], help="Applies further padding to increase chances of finding an adequate primer.")

    design_parser.add_argument('--primer_min_size', default=PRIMER_ARGS['PRIMER_MIN_SIZE'], help="Minimum acceptable length of a primer. Must be greater than 0 and less than or equal to the maximum primer size.")
    design_parser.add_argument('--primer_opt_size', default=PRIMER_ARGS['PRIMER_OPT_SIZE'], help="Optimum length (in bases) of a primer.")
    design_parser.add_argument('--primer_max_size', default=PRIMER_ARGS['PRIMER_MAX_SIZE'], help="Maximum acceptable length (in bases) of a primer. Currently, this parameter cannot be larger than 35.")

    design_parser.add_argument('--primer_min_tm', default=PRIMER_ARGS['PRIMER_MIN_TM'], help="Minimum acceptable melting temperature (Celsius) for a primer oligo.")
    design_parser.add_argument('--primer_opt_tm', default=PRIMER_ARGS['PRIMER_OPT_TM'], help="Optimum melting temperature (Celsius) for a primer.")
    design_parser.add_argument('--primer_max_tm', default=PRIMER_ARGS['PRIMER_MAX_TM'], help="Maximum acceptable melting temperature (Celsius) for a primer oligo.")

    design_parser.add_argument('--primer_min_gc', default=PRIMER_ARGS['PRIMER_MIN_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    design_parser.add_argument('--primer_opt_gc', default=PRIMER_ARGS['PRIMER_OPT_GC_PERCENT'], help="Optimum GC percent.")
    design_parser.add_argument('--primer_max_gc', default=PRIMER_ARGS['PRIMER_MAX_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")

    design_parser.add_argument('--primer_num_return', default=PRIMER_ARGS['PRIMER_NUM_RETURN'], help="Maximum number of primer pairs to return. Primer pairs returned are sorted by their 'quality'.")

    design_parser.add_argument('--left_primer', default=None, help="Sequence of a left primer to check and around which to design right primers.")
    design_parser.add_argument('--right_primer', default=None, help="Sequence of a right primer to check and around which to design left primers.")
    design_parser.add_argument('--mispriming_library', default=MISPRIME_LIB_DEFAULT, choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3 (matches the app's PRIMER_MISPRIMING_LIBRARY).")

    # Tails on by default (mirrors the app checkbox); only the opt-out is exposed.
    design_parser.add_argument(
        '--no-m13_tails', dest='m13_tails', action='store_false',
        default=SCRIPT_ARGS['M13_TAILS'],
        help="Disable the M13 sequencing tails (applied by default).")

    # ---------- subcommand: design-variant (app 'Primer Design with Variant') ----------
    variant_parser = subparsers.add_parser('design-variant', help='Design primers around a variant resolved via Mutalyzer.')
    variant_parser.add_argument('--variant', required=True, help="HGVS variant, e.g. 'c.2656C>T'.")
    variant_parser.add_argument('--refseq', required=True, help="RefSeq transcript the variant is described on, e.g. 'NM_004036.5'.")
    variant_parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=SCRIPT_ARGS['trim_utr'], help="Adds trimming for 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    variant_parser.add_argument('--padding', type=int, default=SCRIPT_ARGS['padding'], help="Applies padding to include splice site regions")
    variant_parser.add_argument('--data_dir', default=DATA_DIR, help="Selects data folder to write files to.")

    variant_parser.add_argument('--primer_min_size', default=PRIMER_ARGS['PRIMER_MIN_SIZE'], help="Minimum acceptable length of a primer.")
    variant_parser.add_argument('--primer_opt_size', default=PRIMER_ARGS['PRIMER_OPT_SIZE'], help="Optimum length (in bases) of a primer.")
    variant_parser.add_argument('--primer_max_size', default=PRIMER_ARGS['PRIMER_MAX_SIZE'], help="Maximum acceptable length (in bases) of a primer.")
    variant_parser.add_argument('--primer_min_tm', default=PRIMER_ARGS['PRIMER_MIN_TM'], help="Minimum acceptable melting temperature (Celsius) for a primer oligo.")
    variant_parser.add_argument('--primer_opt_tm', default=PRIMER_ARGS['PRIMER_OPT_TM'], help="Optimum melting temperature (Celsius) for a primer.")
    variant_parser.add_argument('--primer_max_tm', default=PRIMER_ARGS['PRIMER_MAX_TM'], help="Maximum acceptable melting temperature (Celsius) for a primer oligo.")
    variant_parser.add_argument('--primer_min_gc', default=PRIMER_ARGS['PRIMER_MIN_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    variant_parser.add_argument('--primer_opt_gc', default=PRIMER_ARGS['PRIMER_OPT_GC_PERCENT'], help="Optimum GC percent.")
    variant_parser.add_argument('--primer_max_gc', default=PRIMER_ARGS['PRIMER_MAX_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    variant_parser.add_argument('--primer_num_return', default=PRIMER_ARGS['PRIMER_NUM_RETURN'], help="Maximum number of primer pairs to return.")
    variant_parser.add_argument('--left_primer', default=None, help="Sequence of a left primer to check and around which to design right primers.")
    variant_parser.add_argument('--right_primer', default=None, help="Sequence of a right primer to check and around which to design left primers.")
    variant_parser.add_argument('--mispriming_library', default=MISPRIME_LIB_DEFAULT, choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3.")

    # Sequencing overhangs (M13 tails) — see the 'design' subcommand.
    variant_parser.add_argument(
        '--no-m13_tails', dest='m13_tails', action='store_false',
        default=SCRIPT_ARGS['M13_TAILS'],
        help="Disable the M13 sequencing tails (applied by default).")

    # ---------- subcommand: design-fasta (app 'Custom Primer Design with FASTA') ----------
    fasta_parser = subparsers.add_parser('design-fasta', help='Design primers on a user-supplied FASTA sequence.')
    fasta_parser.add_argument('--example', action='store_true',
        help="Use the built-in example FASTA (seq_id/sequence/regions/refseq/"
             "coordinates from EXAMPLE_VALUES_FASTA); --fasta becomes optional.")
    fasta_parser.add_argument('--fasta', help="Path to a FASTA file, or a raw nucleotide sequence string (required unless --example).")
    fasta_parser.add_argument('--gene', default='Custom', help="Gene symbol the sequence belongs to (annotation only).")
    fasta_parser.add_argument('--refseq', default='', help="RefSeq transcript, e.g. 'NM_003680' (enables transcript-coordinate annotation).")
    fasta_parser.add_argument('--coordinates', default='', help="Genomic coordinates of the sequence, e.g. 'chr1:g.32817794-32816738' (enables annotation).")
    # default=None so --example can supply the value (the loop above only fills
    # args still left at None).
    fasta_parser.add_argument('--reverse_strand', action=argparse.BooleanOptionalAction, default=None,
                              help="The supplied sequence is the reverse complement of the genomic region (minus strand). Required for correct annotation/links: the coordinates text carries no strand marker.")
    fasta_parser.add_argument('--target', default=None, help="SEQUENCE_TARGET, e.g. '60,50' (start,length) or space-separated pairs.")
    fasta_parser.add_argument('--included', default=None, help="SEQUENCE_INCLUDED_REGION, e.g. '20,100' or space-separated pairs.")
    fasta_parser.add_argument('--excluded', default=None, help="SEQUENCE_EXCLUDED_REGION, e.g. '1,50' or space-separated pairs.")
    fasta_parser.add_argument('--data_dir', default=DATA_DIR, help="Selects data folder to write files to.")

    fasta_parser.add_argument('--primer_min_size', default=PRIMER_ARGS['PRIMER_MIN_SIZE'], help="Minimum acceptable length of a primer.")
    fasta_parser.add_argument('--primer_opt_size', default=PRIMER_ARGS['PRIMER_OPT_SIZE'], help="Optimum length (in bases) of a primer.")
    fasta_parser.add_argument('--primer_max_size', default=PRIMER_ARGS['PRIMER_MAX_SIZE'], help="Maximum acceptable length (in bases) of a primer.")
    fasta_parser.add_argument('--primer_min_tm', default=PRIMER_ARGS['PRIMER_MIN_TM'], help="Minimum acceptable melting temperature (Celsius) for a primer oligo.")
    fasta_parser.add_argument('--primer_opt_tm', default=PRIMER_ARGS['PRIMER_OPT_TM'], help="Optimum melting temperature (Celsius) for a primer.")
    fasta_parser.add_argument('--primer_max_tm', default=PRIMER_ARGS['PRIMER_MAX_TM'], help="Maximum acceptable melting temperature (Celsius) for a primer oligo.")
    fasta_parser.add_argument('--primer_min_gc', default=PRIMER_ARGS['PRIMER_MIN_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    fasta_parser.add_argument('--primer_opt_gc', default=PRIMER_ARGS['PRIMER_OPT_GC_PERCENT'], help="Optimum GC percent.")
    fasta_parser.add_argument('--primer_max_gc', default=PRIMER_ARGS['PRIMER_MAX_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    fasta_parser.add_argument('--primer_num_return', default=PRIMER_ARGS['PRIMER_NUM_RETURN'], help="Maximum number of primer pairs to return.")
    fasta_parser.add_argument('--left_primer', default=None, help="Sequence of a left primer to check and around which to design right primers.")
    fasta_parser.add_argument('--right_primer', default=None, help="Sequence of a right primer to check and around which to design left primers.")
    fasta_parser.add_argument('--mispriming_library', default=MISPRIME_LIB_DEFAULT, choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3.")

    # Sequencing overhangs (M13 tails) — see the 'design' subcommand.
    fasta_parser.add_argument(
        '--no-m13_tails', dest='m13_tails', action='store_false',
        default=SCRIPT_ARGS['M13_TAILS'],
        help="Disable the M13 sequencing tails (applied by default).")

    args = parser.parse_args()

    if args.command is None:
        parser.print_help()
        return

    # --example only fills unset flags; explicit flags win.
    if getattr(args, 'example', False):
        if args.command == 'design-fasta':
            example = {EXAMPLE_FASTA_CLI_KEYS.get(k, k): v
                       for k, v in EXAMPLE_VALUES_FASTA.items()}
        else:
            example = EXAMPLE_VALUES_PRIMERS
        for key, value in example.items():
            if getattr(args, key, None) is None:
                setattr(args, key, value)

    if args.command == 'design' and (args.gene is None or args.exon is None):
        parser.error("design: --gene and --exon are required unless --example")
    if args.command == 'design-fasta' and args.fasta is None:
        parser.error("design-fasta: --fasta is required unless --example")

    # Start from the full backend set, then apply the CLI overrides. Building
    # only the ten exposed keys dropped PRIMER_PRODUCT_SIZE_RANGE and the rest,
    # so every candidate was rejected as "unacceptable product size" and the
    # CLI could not design anything that the UI could.
    primer_args = dict(PRIMER_ARGS)
    primer_args.update({
                'PRIMER_MIN_SIZE': args.primer_min_size,
                'PRIMER_OPT_SIZE': args.primer_opt_size,
                'PRIMER_MAX_SIZE': args.primer_max_size,

                'PRIMER_MIN_TM': args.primer_min_tm,
                'PRIMER_OPT_TM': args.primer_opt_tm,
                'PRIMER_MAX_TM': args.primer_max_tm,

                'PRIMER_MIN_GC': args.primer_min_gc,
                'PRIMER_OPT_GC_PERCENT': args.primer_opt_gc,
                'PRIMER_MAX_GC': args.primer_max_gc,

                'PRIMER_NUM_RETURN': args.primer_num_return,
                })

    # Sequencing overhangs are passed as `overhangs`; None is the neutral
    # "no tail" value. The tails are on unless --no-m13_tails.
    overhangs = (M13_OVERHANG_ARGS
                 if getattr(args, 'm13_tails', SCRIPT_ARGS['M13_TAILS'])
                 else None)

    mispriming_library = MISPRIME_LIBS.get(args.mispriming_library)

    if args.command == 'design':
        data_dir = args.data_dir

        remove_outdated_files(args.gene, data_dir)

        exon_parts = exon_length(args.gene, args.exon, data_dir=data_dir)
        for portion in exon_parts:
            coordinates = str(f'c.{portion[0]}_{portion[1]}')
            primers, _, __ = generate_json(
                args.gene, args.exon, args.trim_utr, args.padding, data_dir,
                args.left_primer, args.right_primer, primer_args,
                overhangs=overhangs, misprime_lib=mispriming_library,
                coordinates=coordinates)
            primer_list = save_primers(primers)
            primers_df = primers_dataframe(primer_list)
            if primers_df is not None and not primers_df.empty:
                _log_primer_sequences(primers_df)
                downstream_files(primer_list, args.gene, args.exon, args.trim_utr, args.padding, data_dir, args.left_primer, args.right_primer)

    elif args.command == 'design-variant':
        # Mirror of the app's 'Primer Design with Variant' task: resolve the
        # variant to gene/exon/coordinates, fetch its FASTA and design around it.
        data_dir = args.data_dir
        try:
            variant_gene, variant_exon, coordinates, _ = variant_search(
                args.variant, args.refseq, data_dir=data_dir)
            if variant_gene is None:
                shared_log.logger.error(
                    f"Could not resolve variant {args.refseq}:{args.variant}; "
                    "aborting design.")
                return
            fasta_dict = obtain_fasta(variant_gene, variant_exon, args.trim_utr,
                                      args.padding, data_dir, coordinates)
            if fasta_dict is None:
                shared_log.logger.error(
                    f"Could not fetch FASTA for {variant_gene} exon "
                    f"{variant_exon}; aborting design.")
                return
            primers, flag, extra_padding = generate_json(
                variant_gene, variant_exon, args.trim_utr, args.padding,
                data_dir, args.left_primer, args.right_primer, primer_args,
                overhangs=overhangs, fasta=fasta_dict,
                target=fasta_dict.get('target'),
                excluded_region=fasta_dict.get('excluded_region'),
                misprime_lib=mispriming_library, coordinates=coordinates)
        except Exception as e:
            shared_log.logger.exception(e)
            return
        if flag:
            shared_log.logger.warning(f"No primers found on the first run. Padding increased to {extra_padding}.")
        primer_list = save_primers(primers)
        primers_df = primers_dataframe(primer_list)
        if primers_df is not None and not primers_df.empty:
            _log_primer_sequences(primers_df)
            downstream_files(primer_list, variant_gene, variant_exon, args.trim_utr, args.padding, data_dir, args.left_primer, args.right_primer)
            shared_log.logger.info('All primer files created successfully.')
        else:
            shared_log.logger.warning("No primers were found for the variant.")

    elif args.command == 'design-fasta':
        # Mirror of the app's 'Custom Primer Design with FASTA Sequence' task
        # --fasta may be a file path or a raw sequence string
        fasta_arg = str(args.fasta).strip()
        if os.path.exists(fasta_arg):
            record = SeqIO.read(fasta_arg, format="fasta")
            seq = str(record.seq)
            gene = args.gene if args.gene != 'Custom' else (record.description or record.id)
        else:
            seq = fasta_arg.upper()
            gene = args.gene

        primers_tmp = fasta_primers(
            seq, gene, str(args.coordinates) + str(args.refseq),
            parse_region_spec(args.excluded), parse_region_spec(args.target),
            parse_region_spec(args.included), args.left_primer,
            args.right_primer, primer_args, overhangs=overhangs,
            misprime_lib=mispriming_library)
        if args.coordinates:
            # input_coordinates works on the flat Primer3 dict (unwrapped keys)
            flat = primers_tmp.get('0', primers_tmp)
            primers_tmp = {'0': input_coordinates(
                args.coordinates, args.refseq, flat,
                strand=-1 if args.reverse_strand else 1)}
        primer_list = save_primers(primers_tmp.get('0', primers_tmp))
        primers_df = primers_dataframe(primer_list)
        if primers_df is not None and not primers_df.empty:
            _log_primer_sequences(primers_df,
                                  label="Designed on custom FASTA sequence")
        else:
            shared_log.logger.warning("No primers were found on the supplied FASTA sequence. Try less strict settings.")

# Calling main function
if __name__ == "__main__":
    main()
