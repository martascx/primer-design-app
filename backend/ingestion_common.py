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

"""Shared constants and helpers for the dataset ingestors.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The ingestion module (backend.ingestion_qprimer) produces the canonical schema
understood by the shared validation logic
(`backend.validation.validate_primer_set`):

    Gene | RefSeq | Exons | Exons covered by primers |
    Primer Forward | Primer Reverse | PCR Condition Sanger

backend.validation is dataset-agnostic: it never imports these modules —
the choice of ingestor belongs to the caller (app or tools script).
"""

import re
import numpy as np
import pandas as pd
import primer3

# Canonical column names shared with backend.validation
COL_GENE = 'Gene'

COL_REFSEQ = 'RefSeq'

COL_EXON = 'Exons'

COL_EXONS_COVERED = 'Exons covered by primers'

COL_PRIMER_FW = 'Primer Forward'

COL_PRIMER_RV = 'Primer Reverse'

COL_PCR_CONDITION = 'PCR Condition Sanger'

# Penalty-comparison column names shared by the app's dataset tabs
# and any tooling that consumes validate_primer_set output.
PENALTY_DB_FW = 'Forward Primer Penalty (In Database)'

PENALTY_DB_RV = 'Reverse Primer Penalty (In Database)'

PENALTY_P3_FW = 'Penalty Values (Forward Primer)'

PENALTY_P3_RV = 'Penalty Values (Reverse Primer)'

def locate_exons(fasta_seq, exon_dict, forward, reverse):
    """Find which exon(s) a primer pair covers on the gene-level FASTA.

    Replaces the copy-pasted block that existed in load_excel,
    load_excel_batch and tools.qprimer_validation.load_db.

    Args:
        fasta_seq: gene-level FASTA sequence (Seq or str).
        exon_dict (dict): {exon_number: [start, end]} as returned by
            obtain_gene_fasta (coordinates relative to the retrieved sequence).
        forward (str): forward primer sequence (already uppercased/stripped).
        reverse (str): reverse primer sequence (5'->3', NOT revcomp'd).

    Returns:
        (first_exon, all_exons_tuple): first covered exon number and a tuple
        of all covered exon numbers; (NaN, NaN) when neither primer matches.
    """
    forward = str(forward).upper().strip()
    reverse_rc = primer3.p3helpers.reverse_complement(str(reverse).upper().strip())

    seq_str = str(fasta_seq)
    match_fw = re.search(forward, seq_str)
    match_rv = re.search(reverse_rc, seq_str)

    tmp_exons = []
    if match_rv is not None:
        rv_end = match_rv.end()
        fw_start = match_fw.start() if match_fw is not None else None
        for exon, coords in sorted(exon_dict.items()):
            exon_start, exon_end = coords
            # A pair covers an exon when the amplicon spans it; the legacy branch falls
            # back to the reverse-primer-only rule.
            if fw_start is not None:
                if fw_start <= exon_end and rv_end >= exon_start:
                    tmp_exons.append(exon)
            else:
                if rv_end >= exon_start:
                    tmp_exons.append(exon)

    if not tmp_exons:
        return (np.nan, np.nan)
    return (int(tmp_exons[0]), tuple(tmp_exons))

def add_pair_penalty_columns(df, drop_source=False, dataset='qPrimer'):
    """Append pair-level penalty sums and the redesign Gap to a frame.

    Works on any frame carrying the four per-primer penalty columns (the
    validate_primer_set output).

    Adds:
      - 'Pair Penalty Value (<dataset>)': DB fw + DB rv (lab-side pair sum)
      - 'Pair Penalty Value (Primer3)':   P3 fw + P3 rv (redesigned pair sum)
      - 'Gap': db - p3 (positive = Primer3 redesign better)

    Args:
        df (pd.DataFrame): frame with the four per-primer penalty columns
            (PENALTY_DB_FW/RV, PENALTY_P3_FW/RV).
        drop_source (bool, optional): Also drop the two DB per-primer columns
            after summation. Default False.
        dataset (str, optional): Name the lab/database side is labelled with,
            so the same table reads correctly whatever the source dataset.
            Default 'qPrimer'.

    Returns:
        pd.DataFrame: the annotated frame (copy; caller assigns).
    """
    out = df.copy()
    db = (out[PENALTY_DB_FW] + out[PENALTY_DB_RV]).rename(f'Pair Penalty Value ({dataset})')
    p3 = (out[PENALTY_P3_FW] + out[PENALTY_P3_RV]).rename('Pair Penalty Value (Primer3)')
    gap = (db - p3).rename('Gap')  # positive = Primer3 redesign better
    if drop_source:
        out = out.drop(columns=[PENALTY_DB_FW, PENALTY_DB_RV])
    return pd.concat([out, db, p3, gap], axis=1)
