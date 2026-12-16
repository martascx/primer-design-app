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

"""Primer Validation Script (batch)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Opens Excel files in the sequencing team's primers directory or data directory, and checks them individually, outputting comparison
 between primer penalties (manually searched primers vs. Primer3) and DMSO temperature mixes (manually searched primers vs. melting 
 temperature algorithms) in .csv files for comparison.

 NOTE: the DMSO defult is wrongly mentioned in the biopython documentation arguments as 0.65 (however, the value is correct
  on the Bio.SeqUtils.MeltingTemp.chem_correction formula).
  Values of DMSO factors were thus followed according to von Ahsen et al. (2001): "Our factor of 0.75°C decrease in
  Tm per 1% DMSO is similar to previous findings of 0.6°C (...), 0.675°C (...), and 0.5°C"
"""

from pathlib import Path
from backend.validation import (
    load_excel,
    load_excel_batch,
    dmso_validation,
)
from backend.data_retrieval import (
    DATA_DIR,
    DATA_RETRIEVAL_ARGS,
    DEFAULT_DMSO_FACTOR,
)
from backend.primers import PRIMER_ARGS, MISPRIME_LIBS
from backend.validation import workbook_files
import pandas as pd
import os
import argparse
from log import shared_log

def gene_list(data_dir=DATA_DIR):
    """
    Obtains gene list from the data directory. Note: this function looks inside directories to check for presence of 
    Excel files used in primer design. If the file's version is not the latest (2.00), validation for the gene will 
    be skipped.

    Args:
        data_dir (Path, optional): BASE data directory (default = DATA_DIR).

    Returns:
        genes (list): List containing all genes that are apt for validation, sorted by alphabetical order.
    """
    genes=list()
    for gene_dir in data_dir.glob('*'):
        if os.path.isdir(gene_dir):
            # only folders that ship a primer workbook can be validated
            if workbook_files(gene_dir):
                genes.append(Path(gene_dir).stem)
    
    genes=sorted(genes)

    return genes

def main():

    parser = argparse.ArgumentParser(description='Validate primers.')
    parser.add_argument('--input', help="Selects file with FASTA sequence of gene of interest.")
    parser.add_argument('--output', type=str, default='validation_batch', help ='Name of output file.')
    parser.add_argument('--gene', help="Selects gene of interest.")
    parser.add_argument('--exon', type=int, help="Selects exon of interest.")
    parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=DATA_RETRIEVAL_ARGS['trim_utr'], help="Adds trimming for 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'], help="Applies padding to include splice site regions")

    parser.add_argument('--primer_min_size', default=PRIMER_ARGS['PRIMER_MIN_SIZE'], help="Minimum acceptable length of a primer. Must be greater than 0 and less than or equal to the maximum primer size.")
    parser.add_argument('--primer_opt_size', default=PRIMER_ARGS['PRIMER_OPT_SIZE'], help="Optimum length (in bases) of a primer.")
    parser.add_argument('--primer_max_size', default=PRIMER_ARGS['PRIMER_MAX_SIZE'], help="Maximum acceptable length (in bases) of a primer. Currently, this parameter cannot be larger than 35.")

    parser.add_argument('--primer_min_tm', default=PRIMER_ARGS['PRIMER_MIN_TM'], help="Minimum acceptable melting temperature (Celsius) for a primer oligo.")
    parser.add_argument('--primer_opt_tm', default=PRIMER_ARGS['PRIMER_OPT_TM'], help="Optimum melting temperature (Celsius) for a primer.")
    parser.add_argument('--primer_max_tm', default=PRIMER_ARGS['PRIMER_MAX_TM'], help="Maximum acceptable melting temperature (Celsius) for a primer oligo.")

    parser.add_argument('--primer_min_gc', default=PRIMER_ARGS['PRIMER_MIN_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")
    parser.add_argument('--primer_opt_gc', default=PRIMER_ARGS['PRIMER_OPT_GC_PERCENT'], help="Optimum GC percent.")
    parser.add_argument('--primer_max_gc', default=PRIMER_ARGS['PRIMER_MAX_GC'], help="Minimum allowable percentage of Gs and Cs in any primer.")

    parser.add_argument('--primer_num_return', default=PRIMER_ARGS['PRIMER_NUM_RETURN'], help="Maximum number of primer pairs to return. Primer pairs returned are sorted by their 'quality'.")
    
    parser.add_argument('--subprimer', type=str, default='0', help="Selection of specific subprimer out of results.")
    parser.add_argument('--primer_pair', type=int, default=0, help="Selection of specific primer pair out of results.")

    parser.add_argument('--left_primer', default=None, help="Sequence of a left primer to check and around which to design right primers.")
    parser.add_argument('--right_primer', default=None, help="Sequence of a right primer to check and around which to design left primers.")    
    parser.add_argument('--extra_padding', default=DATA_RETRIEVAL_ARGS['extra_padding'], help="Applies further padding to increase chances of finding an adequate primer.")

    parser.add_argument('--dmso', type=int, default=0, help="DMSO percentage to use for melting curve purposes.")

    parser.add_argument('--mispriming_library', default='HUMAN', choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3 (matches the app's PRIMER_MISPRIMING_LIBRARY).")

    parser.add_argument('--batch', default=False, help="If set to True, extends batch to the sequencing team's primers directory, instead of the 'data' directory.")

    args = parser.parse_args()

    primer_args=dict((('gene', args.gene), 
                      ('exon', args.exon), 
                      ('trim_utr', args.trim_utr), 
                      ('padding', args.padding), 
                      ('output', args.output), 
                      

                      ('primer_min_size', args.primer_min_size),
                      ('primer_opt_size', args.primer_opt_size),
                      ('primer_max_size', args.primer_max_size),

                      ('primer_min_tm', args.primer_min_tm),
                      ('primer_opt_tm', args.primer_opt_tm),
                      ('primer_max_tm', args.primer_max_tm),

                      ('primer_min_gc', args.primer_min_gc),
                      ('primer_opt_gc', args.primer_opt_gc),
                      ('primer_max_gc', args.primer_max_gc),

                      ('primer_num_return', args.primer_num_return),

                      ('subprimer', args.subprimer),
                      ('primer_pair', args.primer_pair),

                      ('left_primer', args.left_primer),
                      ('right_primer', args.right_primer),
                      ('extra_padding', args.extra_padding),

                      ('dmso', args.dmso),

                      ('batch', args.batch)
                      ))
    
    parser.add_argument('--data_dir', default=DATA_DIR, help="Selects data folder to write files to.")
    args = parser.parse_args()
    primer_args['data_dir'] = args.data_dir

    dmso_df=pd.DataFrame()

    if primer_args['batch']==True:
        #primer_args['data_path'] = "output"
        with open(Path(args.data_dir) / 'primer_files.txt', 'r') as excel_files:
            for file in excel_files:
                file=file.strip()
                shared_log.logger.info(f'Opening file: {file}.')
                if file.lower().endswith('.xlsx'):
                    try:
                        pd.read_excel(file, nrows=3, header=None)
                        
                        # parity with the app: pass the selected mispriming library to primer design
                        misprime_lib = MISPRIME_LIBS.get(
                            getattr(args, 'mispriming_library', 'HUMAN'))

                        batch_kwargs = dict(
                            gene=None,
                            exon=None,
                            trim_utr=primer_args['trim_utr'],
                            padding=primer_args['padding'],
                            data_dir=primer_args['data_dir'],
                            left_primer=primer_args['left_primer'],
                            right_primer=primer_args['right_primer'],
                            primer_args={k: v for k, v in primer_args.items()
                                         if k in ('primer_min_size', 'primer_opt_size', 'primer_max_size',
                                                  'primer_min_tm', 'primer_opt_tm', 'primer_max_tm',
                                                  'primer_min_gc', 'primer_opt_gc', 'primer_max_gc',
                                                  'primer_num_return')},
                            dmso=primer_args['dmso'],
                            dmso_factor=DEFAULT_DMSO_FACTOR,
                            misprime_lib=misprime_lib,
                        )
                        table, primer3_table, geneName=(load_excel_batch(file, **batch_kwargs))
                        
                        if table is not None:
                            primer_args['gene']=geneName
                            if table is not None:
                                for dmso_factor in [0.5, 0.6, 0.65, 0.675]:
                                    shared_log.logger.debug('DMSO factor of', dmso_factor)
                                
                                    dmso_file=dmso_validation(table, dmso_factor, **primer_args)
                                    dmso_df=pd.concat(objs=(dmso_df, dmso_file), axis=0) 

                            """tm_file=tm_validation(table, primer3_table, **primer_args)
                            tm=pd.concat(objs=(tm, tm_file), axis=0)
                            
                            penalty_file=penalty_validation(table, primer3_table, **primer_args)
                            penalties=pd.concat(objs=(penalties,penalty_file), axis=0)"""

                    except Exception as e:
                        shared_log.logger.exception(f"Batch validation failed for file {file}: {e}")
                        continue
            excel_files.close()
        
        filepath = os.path.join(primer_args['data_dir'], "dmso_validation.csv")
        dmso_df.to_csv(filepath,index=False)

        """filepath = os.path.join(DATA_DIR, "validation_batch_tm.csv")
        tm=tm.round(decimals=3)
        tm.to_csv(filepath,index=False)

        filepath = os.path.join(DATA_DIR, "validation_batch_penalty.csv")
        penalties=penalties.round(decimals=3)
        penalties.to_csv(filepath,index=False)"""
    
    else:
        genes=gene_list(Path(primer_args['data_dir']))

        for gene in genes:
            primer_args['gene']=gene

            table, primer3_table = load_excel(**primer_args)

            shared_log.logger.debug('Table loaded for ', gene)

            if table is not None:
                for dmso_factor in [0.5, 0.6, 0.675, 0.75]:
                    shared_log.logger.debug('DMSO factor of', dmso_factor)
                
                    dmso_file=dmso_validation(table, dmso_factor, **primer_args)
                    dmso_df=pd.concat(objs=(dmso_df, dmso_file), axis=0) 


                """tm_file=tm_validation(table, primer3_table, **primer_args)
                tm=pd.concat(objs=(tm, tm_file), axis=0) 

                penalty_file=penalty_validation(table, primer3_table, **primer_args)
                penalties=pd.concat(objs=(penalties,penalty_file), axis=0)

                shared_log.logger.info('All files created successfully.')"""
            #else: shared_log.logger.error(f'No compatible file found for gene {gene}.')
        filepath = os.path.join(primer_args['data_dir'], f"dmso_{dmso_factor}_validation.csv")
        dmso_df.to_csv(filepath,index=False)

        """filepath = os.path.join(Path('data'), f"validation_penalty.csv")
        penalties.to_csv(filepath,index=False)

        filepath = os.path.join(Path('data'), f"tm_penalty.csv")
        tm.to_csv(filepath,index=False)"""

# Calling main function
if __name__ == "__main__":
    main()
