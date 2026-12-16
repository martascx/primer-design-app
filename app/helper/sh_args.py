# Copyright (c) 2006, 2007 Andreas Untergasser and Harm Nijveen
# Copyright (c) 1996-2006 Whitehead Institute for Biomedical Research
# Copyright (C) 2023-2026 Alberto Pessoa <pessoa.am@gmail.com>
# Copyright (C) 2026 Marta Carvalho <martasc@ua.pt>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# See COPYING-GPL3 for the full GPLv3 license.

"""Tooltip metadata for the design form.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Field labels and help text keyed by primer3/form argument name. Deliberately
import-free so it can be read without pulling in the backend.
"""

# Field metadata for UI tooltips, using standard primer3 parameter names
sh_args = {
    # Gene-specific fields (custom)
    "gene": {
        "label": "[Gene](/Help#GENE)",
        "help": "Target gene.",
    },
    "exon": {
        "label": "[Exon](/Help#EXON)",
        "help": "Target exon.",
    },
    "exon_part": {
        "label": "[Exon Portion](/Help#EXON_PART)",
        "help": "If too large, choose specific exon portion according to coordinates. If N/A, exon is fully composed of an UTR region.",
    },
    "padding": {
        "label": "[Padding](/Help#PADDING)",
        "help": "Flanking sequence added on both sides of the exon before design.",
    },
    "trim_utr": {
        "label": "[Trim UTR Regions](/Help#TRIM_UTR_REGIONS)",
        "help": "Restrict design to the coding portion of the transcript.",
    },
    "coordinates": {
        "label": "[Genomic Coordinates](/Help#COORDINATES)",
        "help": "Genomic position of the pasted sequence, e.g. chr1:g.32817794_32816738.",
    },
    "REVERSE_STRAND": {
        "label": "[Reverse Strand](/Help#REVERSE_STRAND)",
        "help": "Tick when the supplied sequence is the reverse complement of the "
                "genomic region, i.e. it reads 5'->3' on the minus strand. Used to "
                "place the primers on the genomic coordinates and to build the "
                "external links.",
    },
    "variant_refseq": {
        "label": "[RefSeq](/Help#VARIANT_REFSEQ)",
        "help": "Transcript whose exon structure governs where the variant is placed.",
    },
    "variant": {
        "label": "[Variant](/Help#VARIANT)",
        "help": "Variant the amplicon must cover, in HGVS c. notation (e.g. c.2656C>T).",
    },
    "refseq": {
        "label": "[RefSeq](/Help#REFSEQ)",
        "help": "Transcript accession used to annotate the pasted sequence.",
    },
    # Primer3 standard fields
    "SEQUENCE_PRIMER": {
        "label": "[Fix Left Primer](/Help#FIX_LEFT_PRIMER)",
        "help": "Left primer to use as-is; only the right primer is designed.",
    },
    "SEQUENCE_PRIMER_REVCOMP": {
        "label": "[Fix Right Primer](/Help#FIX_RIGHT_PRIMER)",
        "help": "Right primer to use as-is; only the left primer is designed.",
    },
    "M13_TAILS": {
        "label": "[Add M13 Tails](/Help#M13_TAILS)",
        "help": "Apply the M13 sequencing tails as Primer3 overhangs "
                "(forward on the left primer, reverse on the right primer).",
    },
    # General Settings
    "PRIMER_PRODUCT_SIZE_RANGE": {
        "label": "[Product Size Ranges](/Help#PRIMER_PRODUCT_SIZE_RANGE)",
        "help": "Space-separated size ranges for PCR products.",
    },
    "PRIMER_MIN_SIZE": {
        "label": "[Min Primer Size](/Help#PRIMER_SIZE)",
        "help": "Minimum length for primer candidates.",
    },
    "PRIMER_OPT_SIZE": {
        "label": "[Primer Size](/Help#PRIMER_SIZE)",
        "help": "Optimal length for primer design.",
    },
    "PRIMER_MAX_SIZE": {
        "label": "[Max Primer Size](/Help#PRIMER_SIZE)",
        "help": "Maximum length for primer candidates.",
    },
    "PRIMER_MIN_TM": {
        "label": "[Min Tm](/Help#PRIMER_TM)",
        "help": "Minimum melting temperature for primers (°C).",
    },
    "PRIMER_OPT_TM": {
        "label": "[Opt Tm](/Help#PRIMER_TM)",
        "help": "Optimal melting temperature for primers (°C).",
    },
    "PRIMER_MAX_TM": {
        "label": "[Max Tm](/Help#PRIMER_TM)",
        "help": "Maximum melting temperature for primers (°C).",
    },
    "PRIMER_PAIR_MAX_DIFF_TM": {
        "label": "[Max Tm Difference](/Help#PRIMER_MAX_DIFF_TM)",
        "help": "Maximum difference in Tm between left and right primers.",
    },
    "PRIMER_MIN_GC": {
        "label": "[Min GC%](/Help#PRIMER_GC_PERCENT)",
        "help": "Minimum GC content percentage.",
    },
    "PRIMER_OPT_GC_PERCENT": {
        "label": "[Opt GC%](/Help#PRIMER_GC_PERCENT)",
        "help": "Optimal GC content percentage.",
    },
    "PRIMER_MAX_GC": {
        "label": "[Max GC%](/Help#PRIMER_GC_PERCENT)",
        "help": "Maximum GC content percentage.",
    },
    "PRIMER_SALT_MONOVALENT": {
        "label": "[Monovalent Salt (mM)](/Help#PRIMER_SALT_MONOVALENT)",
        "help": "Concentration of monovalent cations in reaction mix.",
    },
    "PRIMER_DNA_CONC": {
        "label": "[Primer DNA Concentration (nM)](/Help#PRIMER_DNA_CONC)",
        "help": "Concentration of annealing oligos to template.",
    },
    "PRIMER_SALT_DIVALENT": {
        "label": "[Divalent Salt (mM)](/Help#PRIMER_SALT_DIVALENT)",
        "help": "Concentration of divalent cations in reaction mix.",
    },
    "PRIMER_DNTP_CONC": {
        "label": "[dNTP Concentration (mM)](/Help#PRIMER_DNTP_CONC)",
        "help": "Concentration of dNTPs in reaction mix.",
    },
    "PRIMER_MISPRIMING_LIBRARY": {
        "label": "[Mispriming Library](/Help#PRIMER_MISPRIMING_LIBRARY)",
        "help": "Mispriming/repeat library to check against.",
    },
    # Advanced Settings
    "PRIMER_MAX_POLY_X": {
        "label": "[Max Poly-X](/Help#PRIMER_MAX_POLY_X)",
        "help": "Maximum run of identical bases allowed.",
    },
    "PRIMER_MAX_NS_ACCEPTED": {
        "label": "[Max #Ns](/Help#PRIMER_MAX_NS_ACCEPTED)",
        "help": "Maximum number of N's allowed in primer.",
    },
    "PRIMER_NUM_RETURN": {
        "label": "[Number To Return](/Help#PRIMER_NUM_RETURN)",
        "help": "Number of primer pairs to return.",
    },
    "PRIMER_MAX_SELF_ANY": {
        "label": "[Max Self Complementarity](/Help#PRIMER_MAX_SELF_ANY)",
        "help": "Maximum self-complementarity score.",
    },
    "SCRIPT_PRIMER_TM_FORMULA": {
        "label": "[Tm Formula](/Help#PRIMER_TM_SANTALUCIA)",
        "help": "Thermodynamic formula for Tm calculation.",
    },
    "SCRIPT_PRIMER_SALT_CORRECTIONS": {
        "label": "[Salt Corrections](/Help#SCRIPT_PRIMER_SALT_CORRECTIONS)",
        "help": "Salt correction formula for Tm calculation.",
    },
    "PRIMER_GC_CLAMP": {
        "label": "[GC Clamp](/Help#PRIMER_GC_CLAMP)",
        "help": "Number of G or C residues at 3' end.",
    },
    "PRIMER_MAX_SELF_END": {
        "label": "[Max 3' Complementarity](/Help#PRIMER_MAX_SELF_END)",
        "help": "Maximum 3' self-complementarity score.",
    },
    "PRIMER_MAX_END_STABILITY": {
        "label": "[Max 3' Stability](/Help#PRIMER_MAX_END_STABILITY)",
        "help": "Maximum \u0394G for 3' stability.",
    },
    "PRIMER_MAX_LIBRARY_MISPRIMING": {
        "label": "[Max Library Mispriming](/Help#PRIMER_MAX_LIBRARY_MISPRIMING)",
        "help": "Maximum library mispriming event score.",
    },
    "PRIMER_MAX_TEMPLATE_MISPRIMING": {
        "label": "[Max Template Mispriming](/Help#PRIMER_MAX_TEMPLATE_MISPRIMING)",
        "help": "Maximum template mispriming event score.",
    },
    "SCRIPT_PRIMER_NAME_ACRONYM_LEFT": {
        "label": "[Left Primer Acronym](/Help#PRIMER_NAMING)",
        "help": "Prefix for left primer names.",
    },
    "SCRIPT_PRIMER_NAME_ACRONYM_RIGHT": {
        "label": "[Right Primer Acronym](/Help#PRIMER_NAMING)",
        "help": "Prefix for right primer names.",
    },
    "PRIMER_PAIR_MAX_LIBRARY_MISPRIMING": {
        "label": "[Pair Max Library Mispriming](/Help#PRIMER_PAIR_MAX_LIBRARY_MISPRIMING)",
        "help": "Maximum library mispriming for primer pair.",
    },
    "PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING": {
        "label": "[Pair Max Template Mispriming](/Help#PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING)",
        "help": "Maximum template mispriming for primer pair.",
    },
    "SCRIPT_PRIMER_NAME_ACRONYM_SPACER": {
        "label": "[Primer Name Spacer](/Help#PRIMER_NAMING)",
        "help": "Spacer character for primer names.",
    },
    "PRIMER_PRODUCT_MIN_TM": {
        "label": "[Product Min Tm](/Help#PRIMER_PRODUCT_TM)",
        "help": "Minimum melting temperature for PCR product.",
    },
    "PRIMER_PRODUCT_OPT_TM": {
        "label": "[Product Opt Tm](/Help#PRIMER_PRODUCT_TM)",
        "help": "Optimal melting temperature for PCR product.",
    },
    "PRIMER_PRODUCT_MAX_TM": {
        "label": "[Product Max Tm](/Help#PRIMER_PRODUCT_TM)",
        "help": "Maximum melting temperature for PCR product.",
    },
    "PRIMER_PRODUCT_SIZE_OPT": {
        "label": "[Product Size Opt](/Help#PRIMER_PRODUCT_SIZE_OPT)",
        "help": "Optimal PCR product size.",
    },
    "SCRIPT_PRIMER_LIBERAL_BASE": {
        "label": "[Liberal Base](/Help#PRIMER_LIBERAL_BASE)",
        "help": "Treat ambiguous bases liberally.",
    },
    "SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS": {
        "label": "[Lib Ambiguity Codes Consensus](/Help#SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS)",
        "help": "If True, treat ambiguity codes in libraries as consensus.",
    },
    "SCRIPT_PRIMER_LOWERCASE_MASKING": {
        "label": "[Use Lowercase Masking](/Help#SCRIPT_PRIMER_LOWERCASE_MASKING)",
        "help": "Treat lowercase letters as masked sequence.",
    },
    # FASTA custom fields
    "seq_id": {
        "label": "[Sequence ID](/Help#PRIMER_SEQUENCE_ID)",
        "help": "Identifier reproduced in the result, to match a pair back to its input.",
    },
    "SEQUENCE_TEMPLATE": {
        "label": "[Sequence:](/Help#SEQUENCE)",
        "help": "5 ->3 , as ACGTNacgtn -- other letters treated as N -- numbers and blanks ignored.",
    },
    "SCRIPT_EXCLUDED_REGION": {
        "label": "[Excluded Regions:](/Help#EXCLUDED_REGION)",
        "help": "Primer oligos may not overlap any region specified in this tag. The associated value must be a space-separated list of start,length pairs.",
    },
    "SCRIPT_TARGET": {
        "label": "[Targets:](/Help#TARGET)",
        "help": "If one or more Targets is specified then a legal primer pair must flank at least one of them.",
    },
    "SCRIPT_INCLUDED_REGION": {
        "label": "[Included Region:](/Help#INCLUDED_REGION)",
        "help": "A sub-region of the given sequence in which to pick primers.",
    },
}

# Constants for dropdown selections
table_th = {"Breslauer et al. 1986": 0, "SantaLucia 1998": 1}
table_salt = {"Schildkraut and Lifson 1965": 0, "SantaLucia 1998": 1, "Owczarzy et. 2004": 2}