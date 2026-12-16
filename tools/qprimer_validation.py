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

"""Primer Validation Script (qPCR Primer Database)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Validates the qPrimer database primers against the algorithm used in this
project. Data ingestion (parsing the qPrimer .xlsx workbook, supplied
explicitly, and locating exons) lives in
backend.ingestion_qprimer.ingest_qprimer; this tool only drives the shared
validation logic (backend.validation.validate_primer_set) and exports the
comparison table.
"""

from pathlib import Path
from backend.primers import PRIMER_ARGS, MISPRIME_LIBS
from backend.data_retrieval import DATA_DIR, DATA_RETRIEVAL_ARGS
from backend.ingestion_qprimer import ingest_qprimer
from backend.validation import validate_primer_set
from tools.melting import MELTING_ARGS
import argparse
from log import shared_log

def main():
    parser = argparse.ArgumentParser(description='Validate qPrimer database primers against the in-house algorithm.')
    parser.add_argument('workbook', help="Path to the qPrimer workbook (.xlsx).")
    parser.add_argument('--data_dir', default=str(DATA_DIR), help="BASE data directory (holds the genome JSON + FASTA cache).")
    parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'], help="Applies padding to include splice site regions")
    parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=DATA_RETRIEVAL_ARGS['trim_utr'], help="Adds trimming for 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    parser.add_argument('--dmso_factor', default=MELTING_ARGS['dmso_factor'], help="DMSO factor to consider for melting curve purposes.")
    parser.add_argument('--mispriming_library', default='HUMAN', choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3.")
    parser.add_argument('--primer_num_return', default=PRIMER_ARGS['PRIMER_NUM_RETURN'], help="Maximum number of primer pairs to return.")
    parser.add_argument('--output', default='_qprimer/qprimer_p3_df.csv', help="Output path relative to --data_dir.")

    args = parser.parse_args()

    workbook_path = Path(args.workbook)
    data_dir = Path(args.data_dir)

    primer_args = {
        'PRIMER_MIN_SIZE': PRIMER_ARGS['PRIMER_MIN_SIZE'],
        'PRIMER_OPT_SIZE': PRIMER_ARGS['PRIMER_OPT_SIZE'],
        'PRIMER_MAX_SIZE': PRIMER_ARGS['PRIMER_MAX_SIZE'],
        'PRIMER_MIN_TM': PRIMER_ARGS['PRIMER_MIN_TM'],
        'PRIMER_OPT_TM': PRIMER_ARGS['PRIMER_OPT_TM'],
        'PRIMER_MAX_TM': PRIMER_ARGS['PRIMER_MAX_TM'],
        'PRIMER_MIN_GC': PRIMER_ARGS['PRIMER_MIN_GC'],
        'PRIMER_OPT_GC_PERCENT': PRIMER_ARGS['PRIMER_OPT_GC_PERCENT'],
        'PRIMER_MAX_GC': PRIMER_ARGS['PRIMER_MAX_GC'],
        'PRIMER_NUM_RETURN': args.primer_num_return,
    }

    misprime_lib = MISPRIME_LIBS.get(args.mispriming_library)

    # ---- ingestion (dataset-specific, lives in backend.ingestion_qprimer) ----
    dataset = ingest_qprimer(padding=args.padding, workbook_path=workbook_path, data_dir=data_dir)
    if dataset is None or dataset.empty:
        shared_log.logger.error('qPrimer ingestion produced no data; aborting.')
        return

    # ---- validation ----
    result = validate_primer_set(
        dataset,
        primer_args=primer_args,
        padding=args.padding,
        trim_utr=args.trim_utr,
        data_dir=data_dir,
        dmso_factor=args.dmso_factor,
        misprime_lib=misprime_lib,
    )

    result = result.dropna(subset=['Primer3 Forward Primer'])
    result = result.drop_duplicates(keep='first')

    filepath = data_dir / args.output
    filepath.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(filepath, index=False)
    shared_log.logger.info(f"qPrimer validation table written to {filepath} ({len(result)} rows).")

# Calling main function
if __name__ == "__main__":
    main()
