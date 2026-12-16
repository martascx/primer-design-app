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

"""Thermodynamic Calculations Script
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Auxiliary script for calculation of melting parameters, including melting temperature, corrected melting temperature, and melting curve.

 NOTE: the DMSO defult is wrongly mentioned in the biopython documentation arguments as 0.65 (however, the value is correct
  on the Bio.SeqUtils.MeltingTemp.chem_correction formula) - documentation available in https://biopython.org/docs/1.75/api/Bio.SeqUtils.MeltingTemp.html. 
  Values of DMSO factors were thus followed according to von Ahsen et al. (2001): "Our factor of 0.75°C decrease in
  Tm per 1% DMSO is similar to previous findings of 0.6°C (...), 0.675°C (...), and 0.5°C"
"""

from Bio.SeqUtils import MeltingTemp as mt
import Bio
import numpy as np
import oligo_melting as OligoMelting
from pathlib import Path
import argparse
from backend.data_retrieval import (
    choose_directory,
    load_fasta,
    DATA_RETRIEVAL_ARGS,
    DMSO_LADDER,
    TM_CORR_MAX,
    MIX1_TM_CORR_MAX,
)
from backend.primers import (
    PRIMER_ARGS,
    update_primer_files,
)
import pandas as pd
from log import shared_log

MELTING_ARGS = {
    'dmso': 0,
    'dmso_factor': 0.75,  # von Ahsen 2001: ~0.75 degC per 1% DMSO
}

# PCR buffer for the Tm_NN calculation, modelled on the lab's HotStarTaq MIX1-4
# mixes (physically documented, not fitted; small shifts move < 6/2154 pairs).
PCR_CONDITIONS = {
    'dnac1': 25,       # nM; Primer3Plus convention k=[total]/4 (see Tm_NN docs)
    'dnac2': 25,       # nM; symmetric two-state hybridization
    'Na': 49,          # mM
    'K': 15,           # mM
    'Tris': 25,        # mM
    'Mg': 3.0,         # mM
    'dNTPs': 0.8,      # mM
    'saltcorr': 7,     # Owczarzy 2008: Mg2+ + dNTP-aware decision-tree model
    'nn_table': 'DNA_NN4',  # SantaLucia & Hicks 2004 (best DNA NN parameter set)
    'selfcomp': False,      # primer/template duplex is not self-complementary
}

# Calibration overrides for recommend_dmso_mix / thermodynamics. The defaults
# reproduce production behaviour; None inherits the current setting.
DMSO_OPTIONS_DEFAULTS = {
    'tm_engine': 'nn',
    'tm_threshold': float(TM_CORR_MAX),
    'dmso_ladder': None,
    'dmso_factor': None,
    'dmso_fallback': 'Mix 6',
    'curve_tm_corr': False,
    'pcr_conditions': None,
    'mix1_tm_threshold': None,
}

def dmso_options(**overrides):
    """Merge overrides over DMSO_OPTIONS_DEFAULTS (validates unknown keys)."""
    opts = dict(DMSO_OPTIONS_DEFAULTS)
    for key, value in overrides.items():
        if key not in opts:
            raise KeyError(f"Unknown DMSO option: {key!r}. Valid: {sorted(opts)}")
        opts[key] = value
    return opts

def recommend_dmso_mix(seq, data_dir, dmso_factor, record_zero=False, opts=None):
    """Pick the smallest DMSO % whose corrected Tm falls under the threshold.

    Ladder/threshold come from backend.data_retrieval (DMSO_LADDER /
    TM_CORR_MAX) unless overridden via opts (see DMSO_OPTIONS_DEFAULTS).

    Args:
        seq (Seq): amplicon sequence.
        data_dir (Path): folder for curve temp files (passed to thermodynamics).
        dmso_factor (float): Tm decrease per % DMSO.
        record_zero (bool): also return the corrected Tm at 0% DMSO (used by
            dmso_validation which reports both values).
        opts (dict|None): DMSO_OPTIONS overrides (tm_threshold, dmso_ladder,
            dmso_factor, dmso_fallback, tm_engine, ...).

    Returns:
        str or None: 'Mix N' (N>=1) recommendation, None if none fits.
        float or None: corrected Tm at 0% DMSO when record_zero=True.
    """
    opts = opts or {}
    ladder = opts.get('dmso_ladder') or DMSO_LADDER
    threshold = opts.get('tm_threshold', TM_CORR_MAX)
    # None in the merged options dict means "inherit": the argument, else the
    # module default (opts.get would return the None VALUE, not the fallback)
    factor = opts.get('dmso_factor')
    if factor is None:
        factor = dmso_factor
    fallback = opts.get('dmso_fallback', 'Mix 6')
    # Rung 1 (0% DMSO) uses the raised MIX1_TM_CORR_MAX; rungs 2+ use the
    # regular threshold. None-aware lookup: the key exists but may be None.
    rung1_threshold = opts.get('mix1_tm_threshold')
    if rung1_threshold is None:
        rung1_threshold = MIX1_TM_CORR_MAX
    tm_at_zero = None
    mix_number = 1
    for dmso in ladder:
        (tm, tm_corr, curve) = thermodynamics(seq, data_dir, dmso, factor, opts=opts)
        if record_zero and dmso == 0:
            tm_at_zero = tm_corr
        rung_threshold = rung1_threshold if dmso == 0 else threshold
        if tm_corr < rung_threshold:
            return 'Mix ' + str(mix_number), tm_at_zero
        mix_number += 1
    if fallback:
        return fallback, tm_at_zero
    return None, tm_at_zero

def obtain_sequence(gene, exon, trim_utr, padding, data_dir, left_primer, right_primer, primer_args):
    """
    Obtains the FASTA sequence of the region between the left and right primers of a given primer pair. 
    This sequence is then used for melting curve analysis.

    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): Folder containing files.
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): A dictionary of primer design parameters.

    Returns:
        seq (seqRecord.Seq object): FASTA nucleotide sequence of respective gene and exon.

    """
    primers_df=update_primer_files(gene, exon, trim_utr, padding, data_dir, left_primer, right_primer, primer_args)

    files_fasta=list(choose_directory(gene, data_dir).glob(f"{gene}_Exon_{exon}_*.fasta"))

    if files_fasta != []:
        description, sequence = load_fasta(gene, exon, data_dir)
                
    if primers_df is None or primers_df.empty:
        raise ValueError(f"No primer data available for {gene} exon {exon}. Cannot obtain sequence.")
    if 'Subprimer' in primers_df.columns:
        filter_subprimer=(primers_df[primers_df['Subprimer'] == primer_args['subprimer']])
        primers_df_filtered=(filter_subprimer[filter_subprimer['Pair'] == primer_args['primer_pair']])
        if primers_df_filtered.empty:
            shared_log.logger.warning("Subprimer filter yielded no rows; falling back to Pair filter.")
            primers_df_filtered=(primers_df[primers_df['Pair'] == primer_args['primer_pair']])
    else:
        primers_df_filtered=(primers_df[primers_df['Pair'] == primer_args['primer_pair']])
    if primers_df_filtered.empty:
        raise ValueError(f"No primer pair {primer_args['primer_pair']} found for {gene} exon {exon}.")
    seq_start=int(primers_df_filtered['Left Primer Sequence Coordinates (start)'].iloc[0])
    seq_end=int(primers_df_filtered['Right Primer Sequence Coordinates (start)'].iloc[0])

    seq=(sequence[seq_start:seq_end])

    return seq

def melting_temp_pair(seq, dmso, dmso_factor, opts=None):
    """Compute Tm and DMSO-corrected Tm for a sequence.

    Tm comes from Tm_NN with the full PCR conditions (PCR_CONDITIONS). DMSO is
    not part of the salt/thermodynamic model, so it stays an explicit
    subtraction of dmso_factor * %DMSO (von Ahsen 2001).

    Args:
        seq (str): Amplicon sequence.
        dmso (int): DMSO concentration (%).
        dmso_factor (float): Tm decrease per % DMSO (None -> 0.75).
        opts (dict, optional): DMSO_OPTIONS overrides ('tm_engine',
            'pcr_conditions').

    Returns:
        tuple: (melting_temp, corr_melting_temp).
    """
    opts = opts or {}
    seq = str(seq)
    if opts.get('tm_engine') == 'oligo':
        tm = OligoMelting.duplex.calc_tm(
            seq, celsius=True, na_conc=0.020, mg_conc=0.003, fa_conc=0,
            is_verbose=False, tt_mode='DNA:DNA')
        melting_temp = tm[4] if isinstance(tm, (list, tuple)) else tm
    else:
        conditions = dict(PCR_CONDITIONS)
        conditions.update(opts.get('pcr_conditions') or {})
        melting_temp = Bio.SeqUtils.MeltingTemp.Tm_NN(
            seq,
            dnac1=conditions['dnac1'],
            dnac2=conditions['dnac2'],
            Na=conditions['Na'],
            K=conditions['K'],
            Tris=conditions['Tris'],
            Mg=conditions['Mg'],
            dNTPs=conditions['dNTPs'],
            saltcorr=conditions['saltcorr'],
            nn_table=getattr(mt, conditions['nn_table']),
            selfcomp=conditions['selfcomp'],
        )
    # DMSO is the only post-correction: Tm_NN models salt, not cosolvents.
    if dmso_factor is None:
        dmso_factor = 0.75
    corr_melting_temp = melting_temp - dmso_factor * dmso
    return melting_temp, corr_melting_temp

def extract_sequence_tm(left_primer, right_primer, fasta, dmso):
    """
    Obtains the FASTA sequence of the region between the left and right primers of a given primer pair. 
    This sequence is then used for melting curve analysis.
    NOTE: DMSO factor is defined as 0.75.

    Args:
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        fasta (str): FASTA sequence.
        dmso (int): DMSO concentration (%).

    Returns:
        melting_temp (int): Melting temperature.
        corr_melting_temp (int): Corrected melting temperature.
    """

    seq=(fasta[left_primer:right_primer])

    melting_temp, corr_melting_temp = melting_temp_pair(seq, dmso, 0.75)

    return (melting_temp, corr_melting_temp)

def thermodynamics(seq, gene_dir, dmso, dmso_factor, opts=None):
    ##DEBUG: Melting curves will not be produced during validation.
    """
    Performs thermodynamic analysis of the sequence between the left and right primers of a given primer pair, including padding. This 
    includes calculating the melting and corrected melting temperatures using the Biopython module, and generating a melting curve 
    with the OligoMelting module.

    Args:
        seq (seqRecord.Seq object): FASTA nucleotide sequence of respective gene and exon.
        gene_dir (Path): Per-gene directory (gene_dir = data_dir/gene) where
            the melting curve file (curve.tsv) is written and read.
        dmso (int): DMSO percentage for melting temperature correction.
        dmso_factor (int): How much should Tm decrease per percent DMSO.
        
    Returns:
        melting_temp (int): Melting temperature.
        corr_melting_temp (int): Corrected melting temperature.
        df (Pandas DataFrame): DataFrame containing melting temperature and helicity data for a given temperature frame.
    """

    melting_temp, corr_melting_temp = melting_temp_pair(seq, dmso, dmso_factor, opts=opts)

    # oligo_melting writes the curve straight to curve_outpath and does not
    # create the folder. The custom-FASTA task has no pre-existing per-gene
    # folder, so create it here (idempotent for the gene/exon tasks).
    gene_dir = Path(gene_dir)
    gene_dir.mkdir(parents=True, exist_ok=True)

    #for output of melting curve
    try:
        tm=OligoMelting.duplex.calc_tm(seq, celsius=True, na_conc=0.020, mg_conc=0.003, fa_conc=0, is_verbose=False, curve_step=0.025, curve_range=20, tt_mode='DNA:DNA', curve_outpath=f'{gene_dir}/curve.tsv')
        tm_oligo=tm[4]
    except (OverflowError, ValueError, ZeroDivisionError) as e:
        # Some amplicons break the oligo_melting curve; degrade to an empty frame
        # rather than aborting the whole validation run.
        shared_log.logger.warning(f"Melting curve failed for sequence (len {len(seq)}): {type(e).__name__}.")
        empty = pd.DataFrame({'seq': [np.nan], 'Tm': [np.nan], 'Helicity': [np.nan]})
        return (melting_temp, corr_melting_temp, empty)

    if opts and opts.get('curve_tm_corr'):
        fgc = (seq.count("G") + seq.count("C")) / float(len(seq))
        tm_oligo = Bio.SeqUtils.MeltingTemp.chem_correction(
            tm_oligo, DMSO=dmso, GC=fgc*100, DMSOfactor=dmso_factor)
    #corr_melting_Temp_oligo=Bio.SeqUtils.MeltingTemp.chem_correction(tm_oligo, DMSO=primer_args['dmso'], GC=fgc*100)
    
    curve_files=list(gene_dir.glob("curve.tsv"))
    
    curve_files=sorted(curve_files)
    curve_files=curve_files[-1]    

    df=pd.read_table(curve_files, names=('seq', 'Tm', 'Helicity'))

    dissociation_fraction=(df.iloc[:,2])
    helicity=1-dissociation_fraction
    df.iloc[:,2]=helicity

    #melting curve
    #df.to_csv(f'{data_dir}/melting_{primer_args['gene']}_exon_{primer_args['exon']}_subprimer_{primer_args['subprimer']}_pair_{primer_args['primer_pair']}.csv')
    
    return (melting_temp, corr_melting_temp, df)

def main():
    
    primer_args = dict(PRIMER_ARGS)

    parser = argparse.ArgumentParser(description='Obtain FASTA sequence from exons.')
    parser.add_argument('--gene', help="Selects gene of interest.")
    parser.add_argument('--exon', type=int, help="Selects exon of interest.")
    parser.add_argument('--trim_utr', action=argparse.BooleanOptionalAction, default=DATA_RETRIEVAL_ARGS['trim_utr'], help="Adds trimming for 5' and 3' UTRs to include only coding regions (--no-trim_utr to disable)")
    parser.add_argument('--padding', type=int, default=DATA_RETRIEVAL_ARGS['padding'], help="Applies padding to include splice site regions")
    parser.add_argument('--data_dir', default=DATA_RETRIEVAL_ARGS['data_dir'], help="Selects data folder to write files to.")
    parser.add_argument('--extra_padding', default=DATA_RETRIEVAL_ARGS['extra_padding'], help="Applies further padding to increase chances of finding an adequate primer.")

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

    parser.add_argument('--left_primer', default=None, help="Sequence of a left primer to check and around which to design right primers.")
    parser.add_argument('--right_primer', default=None, help="Sequence of a right primer to check and around which to design left primers.")    

    parser.add_argument('--dmso', default=MELTING_ARGS['dmso'], help="DMSO percentage to consider for melting curve purposes.")
    parser.add_argument('--dmso_factor', default=MELTING_ARGS['dmso_factor'], help="DMSO factor to consider for melting curve purposes.")


    args = parser.parse_args()

    primer_args={'PRIMER_MIN_SIZE': args.primer_min_size,
                'PRIMER_OPT_SIZE': args.primer_opt_size,
                'PRIMER_MAX_SIZE': args.primer_max_size,

                'PRIMER_MIN_TM': args.primer_min_tm,
                'PRIMER_OPT_TM': args.primer_opt_tm,
                'PRIMER_MAX_TM': args.primer_max_tm,

                'PRIMER_MIN_GC': args.primer_min_gc,
                'PRIMER_OPT_GC': args.primer_opt_gc,
                'PRIMER_MAX_GC': args.primer_max_gc,

                'PRIMER_NUM_RETURN': args.primer_num_return,
                }
    
    data_dir = Path(args.data_dir)

    gene_dir = choose_directory(args.gene, data_dir)

    seq=obtain_sequence(args.gene, args.exon, args.trim_utr, args.padding, data_dir, args.left_primer, args.right_primer, primer_args)
    thermodynamics(seq, gene_dir, args.dmso, args.dmso_factor)

if __name__ == "__main__":
    main()
