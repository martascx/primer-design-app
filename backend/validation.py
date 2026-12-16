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

"""Primer Validation Script
~~~~~~~~~~~~~~~~~~~~~~~~

Opens Excel file in a given gene's directory ('data/gene') and checks it, outputting comparison between primer penalties (manually searched primers vs. Primer3)
and DMSO temperature mixes (manually searched primers vs. melting temperature algorithms) in .csv files for comparison.
"""

import pandas as pd
from pathlib import Path
import numpy as np
import re
import os
from backend.primers import (
    custom_primer_search,
    convert_coordinates,
    save_primers,
    primers_dataframe,
    pick_other_primers,
    remove_outdated_files,
    PRIMER_ARGS,
    MISPRIME_LIBS,
)
import argparse
from tools.melting import MELTING_ARGS, thermodynamics, recommend_dmso_mix
from backend.data_retrieval import obtain_gene_fasta, obtain_fasta, choose_directory, DATA_RETRIEVAL_ARGS
from log import shared_log
import primer3

# Primer workbook pattern: any .xlsx inside a gene folder, newest version last
# so ``workbook_files()[-1]`` is the current sheet.
WORKBOOK_GLOB = '*.xlsx'


def workbook_files(gene_dir, pattern=WORKBOOK_GLOB):
    """List candidate primer workbooks in one gene folder.

    Args:
        gene_dir (Path): per-gene data folder.
        pattern (str, optional): glob used to pick candidates.

    Returns:
        list[Path]: matching workbooks, lexicographically sorted; empty when
        the folder holds none.
    """
    return sorted(Path(gene_dir).glob(pattern))


# Canonical column names, duplicated as literals so this module never imports
# the ingestors (choosing one is the caller's job).
COL_GENE = 'Gene'

COL_EXON = 'Exons'

COL_EXONS_COVERED = 'Exons covered by primers'

COL_PRIMER_FW = 'Primer Forward'

COL_PRIMER_RV = 'Primer Reverse'

def _design_replacement_primers(row, padding, trim_utr, data_dir, primer_args, misprime_lib=None):
    """Design Primer3 primers for one canonical-schema row.

    Shared by validate_primer_set for both datasets: takes the pair's
    anchored primers, re-designs in the same region, converts coordinates,
    and extracts the best pair's data.

    Returns:
        dict with keys: Primer3 Forward/Reverse Primer, Primer3 penalties,
        transcript; or a dict of NaNs when no primers are found.
    """
    gene = row[COL_GENE]
    exon = row[COL_EXON]
    left = str(row[COL_PRIMER_FW]).strip()
    right = str(row[COL_PRIMER_RV]).strip()

    result = {
        'Primer3 Forward Primer': np.nan,
        'Primer3 Reverse Primer': np.nan,
        'Penalty Values (Forward Primer)': np.nan,
        'Penalty Values (Reverse Primer)': np.nan,
        'MANE ID': np.nan,
    }

    if pd.isna(exon):
        return result

    try:
        primers_tmp = custom_primer_search(gene, exon, trim_utr, padding, data_dir, left, right,
                                      primer_args, misprime_lib=misprime_lib)
        for primer in primers_tmp:
            if primers_tmp[primer]['PRIMER_PAIR_NUM_RETURNED'] == 0:
                shared_log.logger.warning('No primers found. Increasing padding and retrying.')
                padding = padding * 2
                primers_tmp = custom_primer_search(gene, exon, trim_utr, padding, data_dir, left, right,
                                      primer_args, misprime_lib=misprime_lib)
        primers = convert_coordinates(primers_tmp, gene, exon, trim_utr, padding, data_dir)
        primer_list = save_primers(primers)
        primers_df = primers_dataframe(primer_list)
    except Exception:
        shared_log.logger.exception(f"Primer re-design failed for {gene} exon {exon}.")
        return result

    if primers_df is None or primers_df.empty:
        shared_log.logger.warning('No primers were found.')
        return result

    try:
        result['MANE ID'] = primers_df.at[0, 'Transcript']
    except KeyError:
        result['MANE ID'] = np.nan
    result['Primer3 Forward Primer'] = primers_df.at[0, 'Left Primer Sequence']
    result['Primer3 Reverse Primer'] = primers_df.at[0, 'Right Primer Sequence']
    result['Penalty Values (Forward Primer)'] = primers_df.at[0, 'Left primer penalty value']
    result['Penalty Values (Reverse Primer)'] = primers_df.at[0, 'Right primer penalty value']
    return result

def _original_penalties(row, padding, trim_utr, data_dir, primer_args):
    """Penalty values of the ORIGINAL (lab/database) primer pair."""
    penalties = {
        'Forward Primer Penalty (In Database)': np.nan,
        'Reverse Primer Penalty (In Database)': np.nan,
    }
    if pd.isna(row[COL_EXON]):
        return penalties
    try:
        left = str(row[COL_PRIMER_FW]).strip()
        right = str(row[COL_PRIMER_RV]).strip()
        primers_tmp = pick_other_primers(row[COL_GENE], row[COL_EXON], trim_utr, padding,
                                    data_dir, left, right, primer_args)
        # pick_other_primers returns a flat dict; convert_coordinates wants the
        # {'0': {...}} shape. Wrap so both paths behave alike.
        if isinstance(primers_tmp, dict) and 'PRIMER_PAIR_NUM_RETURNED' in primers_tmp:
            primers_tmp = {'0': primers_tmp}
        primers = convert_coordinates(primers_tmp, row[COL_GENE], row[COL_EXON], trim_utr, padding, data_dir)
        for subprimer in primers:
            for key in primers[subprimer].keys():
                if key == 'PRIMER_LEFT':
                    for element in (primers[subprimer][key]):
                        penalties['Forward Primer Penalty (In Database)'] = round(float(element['PENALTY']), 3)
                        break
                if key == 'PRIMER_RIGHT':
                    for element in (primers[subprimer][key]):
                        penalties['Reverse Primer Penalty (In Database)'] = round(float(element['PENALTY']), 3)
                        break
    except Exception:
        shared_log.logger.exception(f"Penalty evaluation failed for {row[COL_GENE]} exon {row[COL_EXON]}.")
    return penalties

def validate_primer_set(dataset, primer_args, padding, trim_utr, data_dir, dmso_factor=None, misprime_lib=None):
    """Unified validation for any canonical-schema dataset.

    Dataset-agnostic validation: re-designs the same region with Primer3 and
    compares penalty values (lab pair vs Primer3 pair). Dataset-agnostic, so it
    works on any frame in the canonical schema.

    Args:
        dataset (DataFrame): canonical schema (see backend.ingestion_common) —
            produced by whichever ingestor the caller chose
            (ingestion_qprimer, or a user-built DataFrame).
        primer_args (dict): primer design parameters.
        padding (int): padding for splice site regions.
        trim_utr (bool): whether to trim UTRs.
        data_dir (Path): folder containing the gene's data.
        dmso_factor (float): kept for signature compatibility with the legacy
            tm_validation/dmso_validation wrappers; unused here because DMSO
            recommendation is produced by those wrappers (see note below).
        misprime_lib (dict, optional): mispriming library for primer3.

    Returns:
        DataFrame: per-pair validation results (original + Primer3 columns).

    Note:
        DMSO mix recommendation is deliberately NOT part of this pipeline. Every
        caller compares penalty values only, and the lab's MIX reference is used
        by the legacy `dmso_validation`/`tm_validation` paths that
        `tools/batch_validation.py` drives. Computing it here produced three
        all-NaN columns on output; `compare_pcr_mixes` then marked every row
        unvalidated.
    """
    shared_log.logger.info(f'Validating {len(dataset)} primer pair(s).')
    rows_design = []
    rows_penalty = []

    for _, row in dataset.iterrows():
        # design replacement primers with Primer3
        rows_design.append(_design_replacement_primers(
            row, padding, trim_utr, data_dir, primer_args,
            misprime_lib=misprime_lib))

        # penalties of the ORIGINAL (lab/database) pair
        rows_penalty.append(_original_penalties(
            row, padding + int(DATA_RETRIEVAL_ARGS.get('extra_padding', 0)),
            trim_utr, data_dir, primer_args))

    design_df = pd.DataFrame(rows_design)
    penalty_df = pd.DataFrame(rows_penalty)

    base_cols = [c for c in dataset.columns if c not in (COL_EXONS_COVERED,)]
    out = dataset[base_cols].reset_index(drop=True).copy()
    out = pd.concat(objs=(out, design_df.reset_index(drop=True),
                          penalty_df.reset_index(drop=True)), axis=1)

    out = out.reset_index(drop=True)

    return out

def load_excel_batch(file, gene, exon, trim_utr, padding, data_dir, left_primer, right_primer, primer_args, dmso, dmso_factor, misprime_lib=None):
    """
    Loads Excel file containing primer information and creates a .csv with all previous information alongside best primer pair 
    information and recommended DMSO mix for each exon.

    Args:
        file (Pandas DataFrame): parsed data from given Excel file.
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): A dictionary of primer design parameters.
        dmso (int): DMSO percentage for melting temperature correction.
        dmso_factor (int): How much should Tm decrease per percent DMSO.
  
    Returns:
        table_db (Pandas DataFrame): Parsed data from given Excel file.
        table_df (Pandas DataFrame): Parsed Primer3 data obtained for given gene/exon alongise best primer pair information 
        and recommended DMSO mix for each exon.
        None: If Excel file is not found or primers cannot be obtained.
    """
    header=pd.read_excel(file, nrows=3, header=None)
    
    header=pd.DataFrame.transpose(header)

    geneName=(header.loc[1,0])

    refSeq=(header.loc[0,1]+header.loc[1,1])
    table=pd.read_excel(file, skiprows=4, usecols=(4,5,7,9,11))
    primer_pair_name=table.iloc[:,0]

    mix=table.iloc[:,2] #DMSO mix used

    fw=table.iloc[:,3] #Forward primers
    
    for idx, value in fw.items():
        if str(value).strip()=='': 
            fw[idx]=np.nan

    fw=fw.dropna()
    
    rv=table.iloc[:,4] #reverse primers

    for idx, value in rv.items():
        if str(value).strip()=='': 
            rv[idx]=np.nan

    gene=geneName


    (fasta, exon_dict) = obtain_gene_fasta(gene, padding, data_dir=data_dir)

    i=0
    index=None
    truncate=False
    for values in primer_pair_name: 
        if values in ["OK/NOK", 'Date', 'Primer Name', 'Revision Date', 'Responsable', 'Approved (VR)', 'Justification/Notes']: 
            index=i
            truncate=True
            break
        else: 
            i+=1

    exons=list()
    total_exons=list()

    for i in range(0, len(fw)):
        primers_tmp=list()

        forward=fw.iloc[i]
        forward=forward.upper()
        forward=forward.strip()

        reverse=rv.iloc[i]
        reverse=reverse.upper()

        reverse=primer3.p3helpers.reverse_complement(reverse.strip())

        if ((forward in fasta.seq) and (reverse in fasta.seq)):
            match_fw=(re.search(forward.strip(), str(fasta.seq)))
            match_rv=(re.search(reverse, str(fasta.seq)))
            
            fw_start=(match_fw.start())
            rv_end=(match_rv.end())

            tmp=(sorted(exon_dict.items()))
            tmp_exons=list()

            for exon, coords in tmp:
                exon_start, exon_end = coords
                if fw_start is not None and rv_end is not None:
                    if int(fw_start) <= exon_end and int(rv_end) >= exon_start:
                        tmp_exons.append(exon)
            exons.append(int(tmp_exons[0]))
            total_exons.append(tuple(tmp_exons))
        elif ((forward not in fasta.seq) and (reverse in fasta.seq)):
            match_fw=(re.search(forward.strip(), str(fasta.seq)))
            match_rv=(re.search(reverse, str(fasta.seq)))

            rv_end=(match_rv.end())

            tmp=(sorted(exon_dict.items()))
            tmp_exons=list()

            for exon, coords in tmp:
                exon_start, exon_end = coords
                if match_fw is None and rv_end is not None:
                    if int(rv_end) >= exon_start:
                        tmp_exons.append(exon)
            exons.append(int(tmp_exons[0]))
            total_exons.append(tuple(tmp_exons))

        else:
            exons.append(np.nan)
            total_exons.append((np.nan))  

    exons=pd.Series(exons, copy=False, name='Exons', dtype=pd.Int64Dtype())
    total_exons=pd.Series(total_exons, copy=False, name='Exons covered by primers', dtype=object)

    table_db=pd.concat(objs=(primer_pair_name, exons, total_exons, mix, fw, rv), axis=1)
    
    if truncate:
        table_db=table_db.truncate(after=index-1)

    table_db=table_db.dropna(how='all') #keep NAs associated with entries (e.g.: no mix registered) and discard fully empty lines from table

    table_db=table_db.reset_index(drop=True)

    fw = table_db.iloc[:,4]
    rv = table_db.iloc[:,5]
    fw = fw.reset_index(drop=True)
    rv = rv.reset_index(drop=True)

    gene=geneName
    exons=table_db.iloc[:,1] 

    refseq_df=list() #RefSeq registered in Excel file
    mane_df=list() #MANE code
    primer_fw_df=list()
    primer_rv_df=list()
    penalty_left_df=list()
    penalty_right_df=list()
    mix_df=list()

    l=0
    for exon in exons:
        if pd.isna(exon):
            refseq_df.append(refSeq)
            mane_df.append(np.nan)
            primer_fw_df.append(np.nan)
            primer_rv_df.append(np.nan)
            mix_df.append(np.nan)
            penalty_left_df.append(np.nan)
            penalty_right_df.append(np.nan)
            l=l+1
            continue

        else:
            left_primer = (fw.iloc[l]).strip()
            right_primer = (rv.iloc[l]).strip()

            primers_tmp=custom_primer_search(gene, exon, trim_utr, padding, data_dir, left_primer,
                                         right_primer, primer_args,
                                         misprime_lib=misprime_lib)
            for primer in primers_tmp:
                if primers_tmp[primer]['PRIMER_PAIR_NUM_RETURNED']==0:
                    shared_log.logger.warning('No primers found. Increasing padding and retrying.')
                    padding=padding*2
                    primers_tmp=custom_primer_search(gene, exon, trim_utr, padding, data_dir, left_primer,
                                         right_primer, primer_args,
                                         misprime_lib=misprime_lib)
            primers=convert_coordinates(primers_tmp, gene, exon, trim_utr, padding, data_dir)
            primer_list=save_primers(primers)
            primers_df=primers_dataframe(primer_list)

            if primers_df.empty:
                refseq_df.append(refSeq)
                mane_df.append(np.nan)
                primer_fw_df.append(np.nan)
                primer_rv_df.append(np.nan)
                mix_df.append(np.nan)
                penalty_left_df.append(np.nan)
                penalty_right_df.append(np.nan)

            elif primers_df is not None:
                for j in primers_df: 
                    if j=='Transcript':
                    #transcript matching is not checked. Instead, flag discrepancies between RefSeq and MANE when outputting validation graph.
                        transcript = primers_df[j][0] #taking solely the best primer pair
                        refseq_df.append(refSeq)
                        mane_df.append(transcript)
                        primer_fw=primers_df.at[0, 'Left Primer Sequence']
                        primer_fw_df.append(primer_fw)

                        primer_rv=primers_df.at[0, 'Right Primer Sequence']
                        primer_rv_df.append(primer_rv)

                        penalty_left=primers_df.at[0, 'Left primer penalty value']
                        penalty_left_df.append(penalty_left)

                        penalty_right=primers_df.at[0, 'Right primer penalty value']
                        penalty_right_df.append(penalty_right)

                        fasta = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
                        seq=fasta.seq

                        
                        recommended_mix, _ = recommend_dmso_mix(seq, choose_directory(gene, data_dir), dmso_factor)
                        mix_df.append(recommended_mix)
            
            else: shared_log.logger.warning('No primers were found.')
            try:
                if transcript != refSeq:
                    shared_log.logger.warning(f"Discrepancy between RefSeq and MANE for gene {geneName}.")
            except UnboundLocalError: #if no transcript exists because there are no primers found
                continue

            l+=1

    primer_fw_df=pd.Series(primer_fw_df, copy=False, name='Primer3 Forward Primer')
    primer_rv_df=pd.Series(primer_rv_df, copy=False, name='Primer3 Reverse Primer')
    mix_df=pd.Series(mix_df, copy=False, name='Primer3 Mix')
    penalty_left_df=pd.Series(penalty_left_df, copy=False, name='Penalty Values (Forward Primer)')
    penalty_right_df=pd.Series(penalty_right_df, copy=False, name='Penalty Values (Reverse Primer)')
    refseq_df=pd.Series(refseq_df, copy=False, name='RefSeq code')
    mane_df=pd.Series(mane_df, copy=False, name='MANE ID')

    table_df=(pd.concat(objs=(table_db.iloc[:,0:2],table_db.iloc[:,3], refseq_df, mane_df, primer_fw_df, primer_rv_df, mix_df, penalty_left_df, penalty_right_df), axis=1))
    
    table_df=table_df.reset_index(drop=True)
    table_df=table_df.bfill()
    table_df=table_df.dropna()
    
    return(table_db, table_df, geneName)

def load_excel(gene, exon, trim_utr, padding, data_dir, left_primer, right_primer, primer_args, dmso, dmso_factor, misprime_lib=None):
    #DEBUG: output files will not be created while validation in batch is being performed.

    """
    Loads Excel file containing primer information and creates a .csv with all previous information alongside best primer pair 
    information and recommended DMSO mix for each exon.
    
    Args:
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): A dictionary of primer design parameters.
        dmso (int): DMSO percentage for melting temperature correction.
        dmso_factor (int): How much should Tm decrease per percent DMSO.

    Returns:
        table_db (Pandas DataFrame): Parsed data from given Excel file.
        table_df (Pandas DataFrame): Parsed Primer3 data obtained for given gene/exon alongside best primer pair information 
        and recommended DMSO mix for each exon.
        None: If Excel file is not found or primers cannot be obtained.
    """    
    gene=gene.upper()
    remove_outdated_files(gene)
    shared_log.logger.info(f'Creating primer database for gene {gene}.')
    gene_dir=choose_directory(gene, data_dir)
    file = workbook_files(gene_dir)
    if not file:
        shared_log.logger.error(f'No primer workbook (*.xlsx) found in {gene_dir}.')
        return (None, None)

    try:
        header=pd.read_excel(file[0], nrows=3, header=None)
    except FileNotFoundError:
        return (None, None)
    
    header=pd.DataFrame.transpose(header)
    
    geneName=(header.loc[1,0])
    gene=geneName

    refSeq=(header.loc[0,1]+header.loc[1,1])
    
    table=pd.read_excel(file[0], skiprows=4, usecols=(4,5,7,9,11))
    primer_pair_name=table.iloc[:,0]

    mix=table.iloc[:,2] #DMSO mix used

    fw=table.iloc[:,3] #Forward primers
    
    for idx, value in fw.items():
        if str(value).strip()=='': 
            fw[idx]=np.nan

    fw=fw.dropna()
    
    rv=table.iloc[:,4] #reverse primers

    for idx, value in rv.items():
        if str(value).strip()=='': 
            rv[idx]=np.nan

    (fasta, exon_dict) = obtain_gene_fasta(gene, padding, data_dir)
    i=0
    index=None
    truncate=False
    for values in primer_pair_name: 
        if values in ["OK/NOK", 'Date', 'Primer Name', 'Revision Date', 'Responsable', 'Approved (VR)', 'Justification/Notes']: 
            index=i
            truncate=True
            break
        else: 
            i+=1
    exons=list()
    total_exons=list()

    for i in range(0, len(fw)):
        primers_tmp=list()

        forward=fw.iloc[i]
        forward=forward.upper()
        forward=forward.strip()

        reverse=rv.iloc[i]
        reverse=reverse.upper()

        reverse=primer3.p3helpers.reverse_complement(reverse.strip())

        if ((forward in fasta.seq) and (reverse in fasta.seq)):
            match_fw=(re.search(forward.strip(), str(fasta.seq)))
            match_rv=(re.search(reverse, str(fasta.seq)))
            
            fw_start=(match_fw.start())
            rv_end=(match_rv.end())

            tmp=(sorted(exon_dict.items()))
            tmp_exons=list()

            for exon, coords in tmp:
                exon_start, exon_end = coords
                if fw_start is not None and rv_end is not None:
                    if int(fw_start) <= exon_end and int(rv_end) >= exon_start:
                        tmp_exons.append(exon)
            exons.append(int(tmp_exons[0]))
            total_exons.append(tuple(tmp_exons))
        
        elif ((forward not in fasta.seq) and (reverse in fasta.seq)):
            match_fw=(re.search(forward.strip(), str(fasta.seq)))
            match_rv=(re.search(reverse, str(fasta.seq)))

            rv_end=(match_rv.end())

            tmp=(sorted(exon_dict.items()))
            tmp_exons=list()

            for exon, coords in tmp:
                exon_start, exon_end = coords
                if match_fw is None and rv_end is not None:
                    if int(rv_end) >= exon_start:
                        tmp_exons.append(exon)
            exons.append(int(tmp_exons[0]))
            total_exons.append(tuple(tmp_exons))

        else:
            exons.append(np.nan)  
            total_exons.append((np.nan))

    exons=pd.Series(exons, copy=False, name='Exons', dtype=pd.Int64Dtype())
    total_exons=pd.Series(total_exons, copy=False, name='Exons covered by primers', dtype=object)

    table_db=pd.concat(objs=(primer_pair_name, exons, total_exons, mix, fw, rv), axis=1)
    if truncate:
        table_db=table_db.truncate(after=index-1)
    
    table_db=table_db.dropna(how='all') #keep NAs associated with entries (e.g.: no mix registered) and discard fully empty lines from table

    filepath = os.path.join(gene_dir, f"{geneName}_db.csv") #export raw data obtained from excel for tracking purposes
    table_db.to_csv(filepath,index=False)

    table_db=table_db.dropna() #discard any entries that are not fully complete

    table_db=table_db.reset_index(drop=True)

    gene=geneName
    exons=table_db.iloc[:,1] 
    fw=table_db.iloc[:,4]
    rv=table_db.iloc[:,5]

    refseq_df=list() #RefSeq registered in Excel file
    mane_df=list() #MANE code
    primer_fw_df=list()
    primer_rv_df=list()
    penalty_left_df=list()
    penalty_right_df=list()
    mix_df=list()

    l=0
    for exon in exons:
        if pd.isna(exon):
            refseq_df.append(refSeq)
            mane_df.append(np.nan)
            primer_fw_df.append(np.nan)
            primer_rv_df.append(np.nan)
            mix_df.append(np.nan)
            penalty_left_df.append(np.nan)
            penalty_right_df.append(np.nan)
            l=l+1
            continue

        else:
            left_primer = (fw.iloc[l]).strip()
            right_primer = (rv.iloc[l]).strip()

            primers_tmp=custom_primer_search(gene, exon, trim_utr, padding,
                                             data_dir, left_primer,
                                             right_primer, primer_args,
                                             misprime_lib=misprime_lib)
            for primer in primers_tmp:
                if primers_tmp[primer]['PRIMER_PAIR_NUM_RETURNED']==0:
                    shared_log.logger.warning('No primers found. Increasing padding and retrying.')
                    padding= padding + padding
                    primers_tmp=custom_primer_search(gene, exon, trim_utr, padding, data_dir, left_primer,
                                         right_primer, primer_args,
                                         misprime_lib=misprime_lib)
            primers=convert_coordinates(primers_tmp, gene, exon, trim_utr, padding, data_dir)
            primer_list=save_primers(primers)
            primers_df=primers_dataframe(primer_list)

            if primers_df.empty:
                refseq_df.append(refSeq)
                mane_df.append(np.nan)
                primer_fw_df.append(np.nan)
                primer_rv_df.append(np.nan)
                mix_df.append(np.nan)
                penalty_left_df.append(np.nan)
                penalty_right_df.append(np.nan)

            elif primers_df is not None:
                for j in primers_df: 
                    if j=='Transcript':
                    #transcript matching is not checked. Instead, flag discrepancies between RefSeq and MANE when outputting validation graph.
                        transcript = primers_df[j][0] #taking solely the best primer pair
                        refseq_df.append(refSeq)
                        mane_df.append(transcript)
                        primer_fw=primers_df.at[0, 'Left Primer Sequence']
                        primer_fw_df.append(primer_fw)

                        primer_rv=primers_df.at[0, 'Right Primer Sequence']
                        primer_rv_df.append(primer_rv)

                        penalty_left=primers_df.at[0, 'Left primer penalty value']
                        penalty_left_df.append(penalty_left)

                        penalty_right=primers_df.at[0, 'Right primer penalty value']
                        penalty_right_df.append(penalty_right)

                        fasta = obtain_fasta(gene, exon, trim_utr, padding, data_dir)
                        seq=fasta.seq
                        
                        recommended_mix, _ = recommend_dmso_mix(seq, gene_dir, dmso_factor)
                        mix_df.append(recommended_mix)
            
            else: shared_log.logger.warning('No primers were found.')
            l+=1
            try:
                if transcript != refSeq:
                    shared_log.logger.warning(f"Discrepancy between RefSeq and MANE for gene {gene}.")
            except UnboundLocalError: #if no transcript exists because there are no primers found
                continue
            
            
    primer_fw_df=pd.Series(primer_fw_df, copy=False, name='Primer3 Forward Primer')
    primer_rv_df=pd.Series(primer_rv_df, copy=False, name='Primer3 Reverse Primer')
    mix_df=pd.Series(mix_df, copy=False, name='Primer3 Mix')
    penalty_left_df=pd.Series(penalty_left_df, copy=False, name='Penalty Values (Forward Primer)')
    penalty_right_df=pd.Series(penalty_right_df, copy=False, name='Penalty Values (Reverse Primer)')
    refseq_df=pd.Series(refseq_df, copy=False, name='RefSeq code')
    mane_df=pd.Series(mane_df, copy=False, name='MANE ID')
    
    table_df=(pd.concat(objs=((table_db.iloc[:,0].dropna()).reset_index(drop=True), (exons.dropna()).reset_index(drop=True), (total_exons.dropna()).reset_index(drop=True), refseq_df, mane_df, primer_fw_df, primer_rv_df, mix_df, penalty_left_df, penalty_right_df), axis=1))
    
    table_df=table_df.reset_index(drop=True)
    table_df=table_df.bfill()
    table_df=table_df.dropna()
    
    filepath = os.path.join(gene_dir, f"{geneName}_primer3.csv")
    table_df.to_csv(filepath,index=False)

    return(table_db, table_df)

def compare_pcr_mixes(pcr_column, recommended_column):
    """Compare 'MIX N' PCR conditions against recommended mixes per row.

    audit 5.4: single implementation of the ~20-line 'MIX\\d+' comparison
    block that appeared verbatim in tm_validation and dmso_validation.

    Args:
        pcr_column (Pandas Series): lab-registered PCR conditions ('MIX N').
        recommended_column (Pandas Series): recommended mixes ('New Mix').

    Returns:
        Pandas Series (bool, name='Validation'): True where the registered
        mix matches the recommendation.
    """
    ##TODO: Implement check for LR60 mix (and others)
    validation_df = list()
    for i in range(0, len(pcr_column)):
        try:
            pcr=((pcr_column).iloc[i]).strip()
            pcr=pcr.upper()
            pcr = re.search(r'MIX\s*\d+', pcr)
            if pcr:
                pcr=pcr.group(0)
                pcr = pcr.replace(" ", "") #if MIX has whitespace
                if pd.isna((recommended_column).iloc[i]):
                    validation_df.append(False)
                else:
                    mix=((recommended_column).iloc[i]).strip()
                    pcr=pcr.strip()
                    if pcr==mix:
                        validation_df.append(True)
                    else: validation_df.append(False)
            else: validation_df.append(False)
        except AttributeError:
            validation_df.append(False)
            continue
    return pd.Series(validation_df, copy=False, name='Validation')

def tm_validation(file, primer3_file, gene, exon, trim_utr, padding, data_dir, left_primer, right_primer, dmso_factor):
    #DEBUG: output files will not be created while validation in batch is being performed.
    """
    Compares PCR mixes between two melting temperature calculation algorithms in exons of the same gene and writes all previous
    information and boolean values of PCR mixes per exon to a .csv file.
    
    Args:
        file (Pandas DataFrame): parsed data from given Excel file.
        primer3_file (Pandas DataFrame): parsed Primer3 data obtained for given gene/exon alongise best primer pair 
            information and recommended DMSO mix for each exon.
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): A dictionary of primer design parameters.
        dmso (int): DMSO percentage for melting temperature correction.
        dmso_factor (int): How much should Tm decrease per percent DMSO.
    """
    
    gene_dir = choose_directory(gene, data_dir)

    i=0
    mix_df=list()
    refSeq=(primer3_file.iloc[:,3])
    mane=(primer3_file.iloc[:,4])
    tm_dmso_0=list() #original value of Tm calculations (i.e., when %DMSO=0).
    tm_dmso=list() #final value of Tm calculated according to DMSO percentage.

    #note: reverse primers are represented as the complementary sequence to the FASTA sequence obtained.

    for e in (file['Exons']):
        if pd.isna(e):
            mix_df.append(None)
            tm_dmso_0.append(None)
            tm_dmso.append(None)
            i+=1
        else:
            primer_fw=(file['Primer Forward']).iloc[i]
            primer_fw=(primer_fw.strip()).upper()

            primer_rv=(file['Primer Reverse']).iloc[i]

            exon=e

            fasta = obtain_fasta(gene, exon, trim_utr, padding, data_dir)

            if fasta is None:
                shared_log.logger.error(f"Could not fetch FASTA for {gene} exon {exon}; skipping row {i}.")
                mix_df.append(None)
                tm_dmso_0.append(None)
                tm_dmso.append(None)
                i+=1
                continue

            seq=fasta.seq

            primer_rv=(primer3.p3helpers.reverse_complement((primer_rv).strip().upper()))

            exon=e
                        
            if primer_fw in seq and primer_rv in seq:
                fw_ind=(seq.index(primer_fw.strip()))
                rv_ind=(seq.index(primer_rv.strip()))

                seq=(seq[fw_ind-1:rv_ind])
                mix_rec, tm_zero = recommend_dmso_mix(seq, gene_dir, dmso_factor, record_zero=True)
                if mix_rec is None:
                    mix_rec = 'Mix 6'
                if tm_zero is not None:
                    tm_dmso_0.append(tm_zero)
                else:
                    # helper never ran a 0% pass (no fit) -> compute it once
                    (_, tm_zero2, _c) = thermodynamics(seq, gene_dir, 0, dmso_factor)
                    tm_dmso_0.append(tm_zero2)
                mix_df.append(mix_rec)
                tm_dmso.append(tm_zero if tm_zero is not None else tm_zero2)
                shared_log.logger.info(f"Melting curve data created for gene {gene}, exon {exon}.")
                i+=1
                
            else: 
                tm_dmso_0.append(None)
                mix_df.append(None)
                tm_dmso.append(None)
                i+=1
            

    mix_df=pd.Series(mix_df, copy=False, name='New Mix')
    
    refSeq=pd.Series(refSeq, copy=False, name='RefSeq code')
    mane=pd.Series(mane, copy=False, name='MANE ID')
    tm_dmso_0=pd.Series(tm_dmso_0, copy=False, name='Tm (DMSO=0%)')
    tm_dmso=pd.Series(tm_dmso, copy=False, name='Tm after DMSO')

    file=(pd.concat(objs=(file['Primer Pair Name'], file['Exons covered by primers'], file['Primer Forward'], file['Primer Reverse'], refSeq, mane, tm_dmso_0, tm_dmso,file['PCR Condition Sanger'], mix_df), axis=1))
    file=file.reset_index(drop=True)

    validation_df=compare_pcr_mixes(file['PCR Condition Sanger'], file['New Mix'])

    file=(pd.concat(objs=(file, validation_df), axis=1))

    file.round(decimals=1)

    filepath = os.path.join(gene_dir, f"{gene}_validation_mix.csv")
    file.to_csv(filepath,index=False)

    return(file)

def penalty_validation(table_db, table_df, gene, exon, trim_utr, padding, extra_padding, data_dir, left_primer, right_primer, primer_args):
    #DEBUG: output files will not be created while validation in batch is being performed.
    """
    Allows for comparison of two primer pairs of the same gene/exon, and comparison of penalty values calculated by Primer3.

    Args:
        table_db (Pandas DataFrame): Parsed data from given Excel file.
        table_df (Pandas DataFrame): Parsed Primer3 data obtained for given gene/exon.
        gene (str): Gene name.
        exon (int): Exon number.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        extra_padding (int): Extra padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
        left_primer (str or None): Sequence of a left primer to anchor design.
        right_primer (str or None): Sequence of a right primer to anchor design.
        primer_args (dict): A dictionary of primer design parameters.
    """
    
    gene_dir = choose_directory(gene, data_dir)

    padding=int(padding)+int(extra_padding)
    shared_log.logger.info('Generating lab primers.')
    fw=table_db.iloc[:,4]
    rv=table_db.iloc[:,5]
    exons=table_db.iloc[:,1]
    primer_pair_name=table_db.iloc[:,0]

    penalty_left_df=list()
    penalty_right_df=list()

    for i in range(0, len(table_db)):
        if pd.isna(exons.iloc[i]):
            penalty_left_df.append(None)
            penalty_right_df.append(None)
            continue
        else:
            left_primer=(fw.iloc[i]).strip()
            right_primer = (rv.iloc[i]).strip()

            exon=exons.iloc[i]
            
            primers_tmp=pick_other_primers(gene, exon, trim_utr, padding, data_dir, left_primer,
                               right_primer, primer_args)
            primers=convert_coordinates(primers_tmp, gene, exon, trim_utr, padding, data_dir)

            for subprimer in primers:
                for key in primers[subprimer].keys():
                    if key == 'PRIMER_LEFT':
                        for element in (primers[subprimer][key]):
                            penalty_left_df.append(round(float(element['PENALTY']), 3))
                            break

                    if key == 'PRIMER_RIGHT':
                        for element in (primers[subprimer][key]):
                            penalty_right_df.append(round(float(element['PENALTY']), 3))
                            break
                        
    penalty_fw=table_df.iloc[:,8]
    penalty_rv=table_df.iloc[:,9]
    
    penalty_left_df=pd.Series(penalty_left_df, copy=False, name='Forward Primer Penalty (In Database)')
    penalty_right_df=pd.Series(penalty_right_df, copy=False, name='Reverse Primer Penalty (In Database)')
    penalty_fw=pd.Series(penalty_fw, copy=False, name='Forward Primer Penalty (Primer3)')
    penalty_rv=pd.Series(penalty_rv, copy=False, name='Reverse Primer Penalty (Primer3)')
    
    file=(pd.concat(objs=(primer_pair_name, exons, penalty_left_df, penalty_right_df, penalty_fw, penalty_rv), axis=1))

    filepath = os.path.join(gene_dir, f"{gene}_validation_penalty.csv")
    file.to_csv(filepath,index=False)

    return(file)

def dmso_validation(file, dmso_factor, gene, trim_utr, padding, data_dir):
    """
    Allows for comparison of melting temperatures with different DMSO factors.
    Args:
        file (Pandas DataFrame): parsed data from given Excel file.
        dmso_factor (int): How much should Tm decrease per percent DMSO.
        gene (str): Gene name.
        trim_utr (bool): Whether to trim UTRs.
        padding (int): Padding for splice site regions.
        data_dir (Path): BASE data directory (holds the genome JSON); the
            per-gene folder is derived from it (gene_dir = data_dir/gene).
    """
    i=0
    gene_dir = choose_directory(gene, data_dir)
    tm_dmso_0=list() #original value of Tm calculations (i.e., when %DMSO=0).
    tm_dmso=list() #final value of Tm calculated according to DMSO percentage.
    mix_df=list()
    factor=list()

    #note: reverse primers are represented as the complementary sequence to the FASTA sequence obtained.

    for e in (file['Exons']):
        if pd.isna(e):
            mix_df.append(None)
            tm_dmso_0.append(None)
            tm_dmso.append(None)
            factor.append(dmso_factor)
            i+=1
        else:
            primer_fw=(file['Primer Forward']).iloc[i]
            primer_fw=(primer_fw.strip()).upper()

            primer_rv=(file['Primer Reverse']).iloc[i]

            exon=e

            fasta = obtain_fasta(gene, exon, trim_utr, padding, data_dir)

            if fasta is None:
                shared_log.logger.error(f"Could not fetch FASTA for {gene} exon {exon}; skipping row {i}.")
                mix_df.append(None)
                tm_dmso_0.append(None)
                tm_dmso.append(None)
                factor.append(dmso_factor)
                i+=1
                continue

            seq=fasta.seq

            primer_rv=(primer3.p3helpers.reverse_complement((primer_rv).strip().upper()))

            
            if primer_fw in seq and primer_rv in seq:
                fw_ind=(seq.index(primer_fw.strip()))
                rv_ind=(seq.index(primer_rv.strip()))

                seq=(seq[fw_ind-1:rv_ind])
                mix_rec, tm_zero = recommend_dmso_mix(seq, gene_dir, dmso_factor, record_zero=True)
                if mix_rec is None:
                    mix_rec = 'Mix 6'
                if tm_zero is not None:
                    tm_dmso_0.append(tm_zero)
                else:
                    # helper never ran a 0% pass (no fit) -> compute it once
                    (_, tm_zero2, _c) = thermodynamics(seq, gene_dir, 0, dmso_factor)
                    tm_dmso_0.append(tm_zero2)
                mix_df.append(mix_rec)
                tm_dmso.append(tm_zero if tm_zero is not None else tm_zero2)
                factor.append(dmso_factor)
                i+=1
                
            else: 
                tm_dmso_0.append(None)
                mix_df.append(None)
                tm_dmso.append(None)
                factor.append(dmso_factor)
                i+=1
            
    mix_df=pd.Series(mix_df, copy=False, name='New Mix')
    tm_dmso_0=pd.Series(tm_dmso_0, copy=False, name='Tm (DMSO=0%)')
    tm_dmso=pd.Series(tm_dmso, copy=False, name='Tm after DMSO')
    factor=pd.Series(factor, copy=False, name='DMSO factor')

    file=(pd.concat(objs=(file['Primer Pair Name'], file['Exons covered by primers'], file['Primer Forward'], file['Primer Reverse'], tm_dmso_0, tm_dmso, file['PCR Condition Sanger'], mix_df, factor), axis=1))
    file=file.reset_index(drop=True)

    validation_df=compare_pcr_mixes(file['PCR Condition Sanger'], file['New Mix'])

    dmso_file=(pd.concat(objs=(file, validation_df), axis=1))

    dmso_file.round(decimals=3)

    return(dmso_file)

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
    parser.add_argument('--mispriming_library', default='HUMAN', choices=('NONE', 'HUMAN', 'RODENT_AND_SIMPLE', 'RODENT', 'DROSOPHILA'), help="Mispriming library for primer3 (matches the app's PRIMER_MISPRIMING_LIBRARY).")

    args = parser.parse_args()

    primer_args={'PRIMER_MIN_SIZE': args.primer_min_size,
                'PRIMER_OPT_SIZE': args.primer_opt_size,
                'PRIMER_MAX_SIZE': args.primer_max_size,

                'PRIMER_MIN_TM': args.primer_min_tm,
                'PRIMER_OPT_TM': args.primer_opt_tm,
                'PRIMER_MAX_TM': args.primer_max_tm,

                'PRIMER_MIN_GC': args.primer_min_gc,
                'PRIMER_OPT_GC_PERCENT': args.primer_opt_gc,
                'PRIMER_MAX_GC': args.primer_max_gc,

                'PRIMER_NUM_RETURN': args.primer_num_return,
                }
    
    data_dir = Path(args.data_dir)
    table = None
    primer3_table = None
    if args.gene:
        # parity with the app: pass the selected mispriming library to primer design
        misprime_lib = MISPRIME_LIBS.get(args.mispriming_library)

        table, primer3_table = load_excel(args.gene, args.exon, args.trim_utr, args.padding, data_dir, args.left_primer, args.right_primer, primer_args, args.dmso, args.dmso_factor, misprime_lib=misprime_lib)

    if table is not None:
        tm_validation(table, primer3_table, args.gene, args.exon, args.trim_utr, args.padding, data_dir, args.left_primer, args.right_primer, args.dmso_factor)
        penalty_validation(table, primer3_table, args.gene, args.exon, args.trim_utr, args.padding, args.extra_padding, data_dir, args.left_primer, args.right_primer, primer_args)
        shared_log.logger.info('All files created successfully.')
    else: shared_log.logger.error('No compatible file found.')

# Calling main function
if __name__ == "__main__":
    main()
