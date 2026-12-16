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

"""Dataset ingestion for the qPrimer database.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Ingestor for the qPrimer database workbooks (`Homo_sapiens*.xlsx` from
qprimerdb.org): a flat table of RefSeq / forward / reverse primer sequences
with no lab PCR conditions. Produces the canonical schema (see
backend.ingestion_common) that backend.validation.validate_primer_set
consumes — the ingestor is chosen by the caller (app / tools), keeping
validation dataset-agnostic.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from log import shared_log

from backend.data_retrieval import DATA_DIR, obtain_gene_fasta, load_json
from backend.ingestion_common import (
    COL_EXON, COL_EXONS_COVERED, COL_GENE, COL_PRIMER_FW, COL_PRIMER_RV,
    COL_REFSEQ, locate_exons,
)


def ingest_qprimer_csv(csv_path, genome_json=None, padding=0, data_dir=None):
    """Ingest the qPrimer dataset export CSV (RefSeq|Genes|fw|rv).

    Same canonical-schema output as ingest_qprimer, but sourced from the
    qPrimer dataset CSV (e.g. tests/data/_qprimer/qprimer_db_0604.csv)
    instead of the Homo_sapiens*.xlsx workbook. Exon-location is skipped
    (padding/data_dir are accepted for interface parity; the CSV already
    carries the primer sequences and Exons are left NaN).

    Args:
        csv_path (str|Path): path to the qPrimer dataset CSV.
        genome_json (dict, optional): genome data; when None the runtime
            load_json is used.

    Returns:
        DataFrame with canonical columns (Exons NaN), or None when the file
        is missing/unreadable.
    """
    csv_path = Path(csv_path)
    if not csv_path.is_file():
        shared_log.logger.error(f"qPrimer dataset CSV not found: {csv_path}")
        return None
    try:
        raw = pd.read_csv(csv_path)
    except Exception as e:
        shared_log.logger.error(f"Could not read qPrimer CSV {csv_path}: {e}")
        return None

    if {'RefSeq', 'Genes', 'Forward_Primer_Seq', 'Reverse_Primer_Seq'}.issubset(raw.columns):
        refseq_series = raw['RefSeq'].astype(str)
        gene_series = raw['Genes']
    else:
        shared_log.logger.error(f"Unexpected qPrimer CSV schema in {csv_path}.")
        return None

    refseq_series = refseq_series.str.split('.').str[0]

    out = pd.DataFrame({
        COL_GENE: gene_series.values,
        COL_REFSEQ: refseq_series.values,
        COL_EXON: pd.array([np.nan] * len(raw), dtype='Int64'),
        COL_EXONS_COVERED: [np.nan] * len(raw),
        COL_PRIMER_FW: raw['Forward_Primer_Seq'].astype(str).values,
        COL_PRIMER_RV: raw['Reverse_Primer_Seq'].astype(str).values,
    })
    # qPrimer has no lab PCR-condition column; Exons are NaN by design here,
    # so only drop rows missing real values (gene/refseq/primers)
    out['PCR Condition Sanger'] = np.nan
    out = out.dropna(subset=[COL_GENE, COL_REFSEQ, COL_PRIMER_FW, COL_PRIMER_RV],
                     how='any').reset_index(drop=True)
    out = out[out[COL_PRIMER_FW].astype(str).str.strip() != '']
    return out


# ---------------------------------------------------------------------------
# Dataset-level access (View Primers / qPrimer tab functionality parity)
# ---------------------------------------------------------------------------

def list_dataset_genes(csv_path):
    """List gene symbols present in a qPrimer dataset CSV.

    Args:
        csv_path (str|Path): qPrimer dataset CSV (RefSeq|Genes|fw|rv).

    Returns:
        sorted list of gene symbols (empty when the file is missing).
    """
    p = Path(csv_path)
    if not p.is_file():
        return []
    try:
        raw = pd.read_csv(p, usecols=['Genes'])
    except Exception:
        return []
    return sorted(raw['Genes'].dropna().astype(str).unique())


def ingest_dataset_view(csv_path, gene=None):
    """Full-database view over the qPrimer dataset CSV.

    Same canonical output as ingest_qprimer_csv, optionally restricted to
    one gene.

    Args:
        csv_path (str|Path): qPrimer dataset CSV (RefSeq|Genes|fw|rv).
        gene (str, optional): restrict to one gene.

    Returns:
        DataFrame with canonical columns; empty when nothing matches.
    """
    df = ingest_qprimer_csv(csv_path)
    if df is None or df.empty:
        return pd.DataFrame()
    if gene is not None:
        df = df[df[COL_GENE] == str(gene).upper()].reset_index(drop=True)
    return df


def ingest_qprimer(padding, workbook_path, data_dir=DATA_DIR, genome_json=None):
    """Ingest the qPrimer database workbook (.xlsx).

    Maps RefSeq IDs to gene symbols via the genome JSON, locates exons for
    each primer pair and returns the canonical schema.

    Args:
        padding (int): padding for obtain_gene_fasta.
        workbook_path (str|Path): path to the qPrimer ``.xlsx`` export.
        data_dir (Path): BASE data directory holding the genome JSON + FASTA
            cache (default = DATA_DIR). Not used to locate the workbook.
        genome_json (dict, optional): genome data; when None the fixture-free
            runtime load_json is used.

    Returns:
        DataFrame with canonical columns, or None when the workbook is
        missing/unreadable.
    """
    workbook_path = Path(workbook_path)
    if not workbook_path.is_file():
        shared_log.logger.error(f"qPrimer workbook not found: {workbook_path}")
        return None

    shared_log.logger.info(f'Loading qPrimer database from {workbook_path}.')
    # The file published by qPrimerDB is named .xls but is tab-separated text,
    # so the spreadsheet reader fails on it. Try the real table reader first and
    # fall back to the text one, which is what the published archive needs.
    try:
        raw = pd.read_excel(workbook_path, header=0)
    except ValueError:
        shared_log.logger.info(
            f'{workbook_path.name} is not a spreadsheet; reading it as tab-separated text.')
        raw = pd.read_csv(workbook_path, sep='\t')
    raw = raw[raw['CDS_ID'].astype(str).str.contains('NM')]  # drop XM entries

    refseq = pd.Series(
        [line.split('.')[0] for line in raw['CDS_ID']],
        copy=False, name=COL_REFSEQ,
    )
    fw = raw['Forward_Primer_Seq'].reset_index(drop=True)
    rv = raw['Reverse_Primer_Seq'].reset_index(drop=True)
    raw = pd.concat(objs=(refseq, fw, rv), axis=1)

    hg38 = genome_json if genome_json is not None else load_json(data_dir=data_dir)
    hg38_dict = {}
    # runtime genome JSON: {gene: {...,'NM_x':[...]}} — build refseq->gene map
    for gene_symbol, entry in hg38.items():
        for key, value in entry.items():
            if isinstance(value, list) and key not in (
                "chromosome", "strand", "5' UTR start", "5' UTR end",
                "3' UTR start", "3' UTR end",
            ):
                hg38_dict[gene_symbol] = key
                break

    gene_list = []
    mane_list = []
    for line in raw[COL_REFSEQ]:
        for gene_symbol, refseq_id in hg38_dict.items():
            if line == refseq_id:
                gene_list.append(gene_symbol)
                mane_list.append(line)
    genes = pd.Series(gene_list, copy=False, name='Genes')
    mane = pd.Series(mane_list, copy=False, name=COL_REFSEQ)

    df = pd.concat(objs=(mane, genes), axis=1)
    df = df.merge(raw, how='outer', sort=True)
    df = df.sort_values(by=['Genes'], ignore_index=True)
    df = df.drop_duplicates(keep='first')
    df = df.dropna(how='any').reset_index(drop=True)

    rows = []
    for i in range(len(df)):
        gene = df['Genes'].iloc[i]
        forward = str(df['Forward_Primer_Seq'].iloc[i]).upper().strip()
        reverse = str(df['Reverse_Primer_Seq'].iloc[i])
        try:
            fasta, exon_dict = obtain_gene_fasta(gene, padding, data_dir=data_dir)
            first, covered = locate_exons(fasta.seq, exon_dict, forward, reverse)
            rows.append((first, covered))
        except Exception:
            rows.append((np.nan, np.nan))

    exons = pd.Series([r[0] for r in rows], name=COL_EXON, dtype='Int64')
    total = pd.Series([r[1] for r in rows], name=COL_EXONS_COVERED, dtype=object)

    out = pd.concat(objs=(
        df['Genes'].reset_index(drop=True),
        df[COL_REFSEQ].reset_index(drop=True),
        exons.reset_index(drop=True),
        total.reset_index(drop=True),
        df['Forward_Primer_Seq'].reset_index(drop=True),
        df['Reverse_Primer_Seq'].reset_index(drop=True),
    ), axis=1)
    out.columns = [COL_GENE, COL_REFSEQ, COL_EXON, COL_EXONS_COVERED,
                   COL_PRIMER_FW, COL_PRIMER_RV]
    # qPrimer has no lab PCR-condition column
    out['PCR Condition Sanger'] = np.nan
    return out


def export_dataset_csv(workbook_path, output_path, padding=0, data_dir=DATA_DIR):
    """Write the dataset CSV that the per-gene browser reads.

    Runs the ingestion of the published qPrimer export and writes the four
    columns the browser needs, one row per primer pair whose gene could be
    mapped to the genome cache: ``RefSeq, Genes, Forward_Primer_Seq,
    Reverse_Primer_Seq``. Locating the covered exon needs the gene FASTA, so the
    run uses the cached FASTA files and only fetches what is missing.

    Args:
        workbook_path (str|Path): the qPrimer export, as published.
        output_path (str|Path): destination CSV, normally
            ``data/_qprimer/qprimer_db_0604.csv``.
        padding (int): padding passed to obtain_gene_fasta.
        data_dir (Path): BASE data directory holding the genome cache.

    Returns:
        int: number of rows written, or 0 when the workbook could not be read.
    """
    dataset = ingest_qprimer(padding=padding, workbook_path=workbook_path,
                            data_dir=data_dir)
    if dataset is None or dataset.empty:
        shared_log.logger.error('qPrimer ingestion produced no rows; nothing written.')
        return 0

    out = dataset[[COL_REFSEQ, COL_GENE, COL_PRIMER_FW, COL_PRIMER_RV]].copy()
    out.columns = ['RefSeq', 'Genes', 'Forward_Primer_Seq', 'Reverse_Primer_Seq']

    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_path, index=False)
    shared_log.logger.info(f'qPrimer dataset CSV written to {output_path} '
                           f'({len(out)} rows, {out["Genes"].nunique()} genes).')
    return len(out)


def main():
    """Command line entry point for the dataset CSV export."""
    import argparse

    from backend.data_retrieval import DATA_RETRIEVAL_ARGS

    parser = argparse.ArgumentParser(
        description='Write the qPrimer dataset CSV from the published export.')
    parser.add_argument('workbook', help='Path to the qPrimer export (.xls/.xlsx or TSV).')
    parser.add_argument('--output', default='_qprimer/qprimer_db_0604.csv',
                        help='Output path relative to --data_dir.')
    parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'],
                        help='Padding for the FASTA window used to locate the exon.')
    parser.add_argument('--data_dir', default=str(DATA_DIR),
                        help='BASE data directory holding the genome cache.')

    args = parser.parse_args()
    data_dir = Path(args.data_dir)
    export_dataset_csv(args.workbook, data_dir / args.output,
                       padding=args.padding, data_dir=data_dir)


if __name__ == '__main__':
    main()
