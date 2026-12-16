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

"""Help-page content.
~~~~~~~~~~~~~~~~~~

Markdown for the standalone Help page, keyed by anchor. The key *is* the URL
fragment: `app/pages/help.py` renders each entry as `<div id="<key>">`, and the
form tooltips in `sh_args` link to `/Help#<key>`. Renaming a key therefore
breaks every link to it, so a key is renamed only together with the tooltip that
points at it.

Wording follows the upstream Primer3Plus help
(https://www.primer3plus.com/primer3plusHelp.html) where the underlying
parameter behaves the same here, but describes the workflow of *this* tool rather
than the Primer3Plus web form. Current values are deliberately not quoted: the
form shows them, and repeating them here only creates something else to keep in
sync.

The locked-parameter section documents exactly the primer3 arguments that
`backend.primers.PRIMER_ARGS` sets but the form does not expose, so that the
section and the exposed fields are kept in step by hand when either changes.
"""

sh_help = {
    # ------------------------------------------------------------------
    # Overview / navigation
    # ------------------------------------------------------------------
    "OVERVIEW": """## What this tool does
This application designs PCR primer pairs for Sanger sequencing of a gene, an exon
or an arbitrary FASTA sequence, and it scores primer pairs that already exist in the
laboratory.

Three tasks are available, chosen from the **Task** dropdown:

- [Primer Design](#TASK_GENERAL_DESIGN) - pick primers for a gene and exon that the
  application fetches for you.
- [Primer Design with Variant](#TASK_VARIANT_DESIGN) - the same, but a genomic
  variant must fall inside the amplicon.
- [Custom Primer Design](#TASK_CUSTOM_DESIGN) - pick primers from a FASTA sequence
  you paste yourself.

Everything the primer-picking engine computes is a *candidate* pair, ranked by
[penalty](#PAIR_PENALTY_VALUE). No pair is experimentally validated. Read
[Limitations](#LIMITATIONS) before ordering anything; the
[section index](#NAVIGATION) lists everything on this page.
""",

    "NAVIGATION": """## Reading this help
Every input on the form has a tooltip, and the label of any field that mirrors a
Primer3 parameter links back to this page. Start with the [overview](#OVERVIEW).

- [Tasks](#SCRIPT_TASK) - what each of the three modes does.
- [Input Parameters](#INPUT_PARAMETERS_LIST) - the form fields.
- [Primer Parameters](#PRIMER_PARAMETERS) - the numeric constraints.
- [Results](#OUTPUT_PARAMETERS_LIST) - how to read what comes back.
- [Locked Parameters](#UNMODIFIABLE_PARAMETERS) - values the form does not expose.
- [Limitations](#LIMITATIONS) - what the output does and does not mean.
- [Cautions](#CAUTIONS) - problems no parameter can fix.
""",

    # ------------------------------------------------------------------
    # Tasks
    # ------------------------------------------------------------------
    "SCRIPT_TASK": """## Tasks

- [Primer Design](#TASK_GENERAL_DESIGN)
- [Primer Design with Variant](#TASK_VARIANT_DESIGN)
- [Custom Primer Design](#TASK_CUSTOM_DESIGN)
""",

    "TASK_GENERAL_DESIGN": """## Primer Design
Design a pair for one exon of one gene. You choose a [gene](#GENE) and an
[exon](#EXON); the application fetches the reference sequence itself, so there is no
FASTA to paste.

How the target is derived:

1. The exon's coding region is taken from the transcript shown next to the gene name.
2. [Padding](#PADDING) bases of flanking sequence are added on both sides.
3. [Trim UTR](#TRIM_UTR_REGIONS) drops 5' and 3' UTR sequence when it is on.
4. The exon becomes the target, so a returned pair must flank it.

If an exon is too long to sequence in one read, choose a
[specific portion](#EXON_PART) first. Use [Custom Primer Design](#TASK_CUSTOM_DESIGN)
when the template must be an exact sequence you control.
""",

    "TASK_VARIANT_DESIGN": """## Primer Design with Variant
Design a pair that amplifies across a specific genomic variant, for example to
confirm a variant by Sanger sequencing.

You supply a [RefSeq](#VARIANT_REFSEQ) and a [variant](#VARIANT); the variant is
placed inside the target, so every returned pair spans it. Everything else matches
[Primer Design](#TASK_GENERAL_DESIGN).

Because the variant position is the point of the exercise, check the
[coordinates](#TRANSCRIPT_COORDINATES) before committing to a pair: they are what the
[external links](#EXTERNAL_LINKS) and the ordering sheet are built from.
""",

    "TASK_CUSTOM_DESIGN": """## Custom Primer Design
Design a pair from a sequence you paste, when the template is not simply an exon: a
promoter region, an intronic boundary, a synthetic construct, or a locus whose
annotation is not in the local reference.

Paste the [template sequence](#SEQUENCE) and optionally restrict where primers land:

- [Excluded regions](#EXCLUDED_REGION) - primers may not overlap these.
- [Targets](#TARGET) - a legal pair must flank at least one of these.
- [Included region](#INCLUDED_REGION) - primers must sit inside this window.

With no regions given, the pair may land anywhere that satisfies the
[primer parameters](#PRIMER_PARAMETERS).

Two inputs are worth supplying so the result stays usable: a
[sequence ID](#PRIMER_SEQUENCE_ID), which is echoed into the output, and the
[genomic coordinates](#COORDINATES), which is what lets the application build genomic
links and transcript coordinates.

Tick [Reverse Strand](#REVERSE_STRAND) when the pasted sequence is the reverse
complement of the genomic region. Getting this wrong silently mirrors every
coordinate in the output.
""",

    # ------------------------------------------------------------------
    # Input lists
    # ------------------------------------------------------------------
    "INPUT_PARAMETERS_LIST": """## Input Parameters

- [General inputs](#INPUT_PARAMETERS)
- [Gene-based inputs](#GENERAL_DESIGN)
- [Variant input](#VARIANT_DESIGN)
- [FASTA-based inputs](#CUSTOM_PRIMER_DESIGN)
- [Primer parameters](#PRIMER_PARAMETERS)
""",

    "INPUT_PARAMETERS": """## General Input Parameters

[Gene](#GENE), [exon](#EXON) and [padding](#PADDING) are shared by the two
gene-based tasks; the remaining fields belong to a single task each. See
[Tasks](#SCRIPT_TASK) for which is which.

Values the form does not expose are collected under
[Locked Parameters](#UNMODIFIABLE_PARAMETERS).
""",

    "GENERAL_DESIGN": """## Gene-based Inputs

- [Gene](#GENE)
- [Exon](#EXON)
- [Exon Portion](#EXON_PART)
- [Padding](#PADDING)
- [Trim UTR Regions](#TRIM_UTR_REGIONS)
""",

    "GENE": """## Gene
The gene to design for. Case does not matter - `BRCA2` and `brca2` behave
identically.

The choice list is built from the local genome annotation, and the transcript shown
beside the gene name is the one the application will use. If a gene is missing from
the list, its annotation is absent from the local reference data rather than
mistyped.
""",

    "EXON": """## Exon
The exon to amplify, numbered as annotated on the transcript shown next to the
[gene](#GENE).

The returned pair must flank this exon, which is what makes the result usable for
sequencing a specific coding region.
""",

    "EXON_PART": """## Exon Portion
Splits a long exon into sequenceable windows. The choices are `c.` coordinates, and
`N/A` means the exon has no coding content after
[UTR trimming](#TRIM_UTR_REGIONS) - it is entirely UTR - so no coding window can be
offered.

Leave this at the first entry unless the exon is longer than one sequencing read.
Choosing a portion narrows the [target](#TARGET) to that window.
""",

    "PADDING": """## Padding
Extra flanking sequence, in bases, added on both sides of the exon before design.

Padding is what gives the optimiser room to work. With no padding the pair is forced
onto the exon boundaries, so the constraint often cannot be met; with a generous
value the optimiser can trade a little distance from the boundary for a better
[penalty](#PAIR_PENALTY_VALUE).

Raising padding enlarges the candidate search space and therefore run time, and it
lets the pair drift further from the exon - which is why the amplicon position is
worth confirming in the results.
""",

    "TRIM_UTR_REGIONS": """## Trim UTR Regions
When on, 5' and 3' UTR sequence is removed so design is restricted to the coding
portion of the transcript.

Leave it on when the goal is to sequence coding exons. Turn it off when the region of
interest is itself untranslated - a 3' UTR variant, say - because trimming would
remove the very sequence you need to amplify.
""",

    "VARIANT_DESIGN": """## Variant Input

- [RefSeq](#VARIANT_REFSEQ)
- [Variant](#VARIANT)

Both are required by the [variant task](#TASK_VARIANT_DESIGN).
""",

    "VARIANT_REFSEQ": """## RefSeq (variant task)
The transcript whose exon structure governs where the variant is placed and how the
pair is positioned around it.

Use the transcript the reporting laboratory uses for that gene. A different
transcript can put the same genomic variant in a different exon, which changes the
amplicon you get.
""",

    "VARIANT": """## Variant
The variant the amplicon must cover, in HGVS `c.` notation - for example
`c.2656C>T`.

The variant is converted to a genomic position and placed inside the
[target](#TARGET), so every returned pair spans it. If the description cannot be
resolved, design still proceeds and the genomic coordinates are still reported; see
[Limitations](#LIMITATIONS) for what that means.
""",

    "CUSTOM_PRIMER_DESIGN": """## FASTA-based Inputs

- [Template Sequence](#SEQUENCE)
- [Sequence ID](#PRIMER_SEQUENCE_ID)
- [Genomic Coordinates](#COORDINATES)
- [RefSeq](#REFSEQ)
- [Reverse Strand](#REVERSE_STRAND)
- [Excluded Regions](#EXCLUDED_REGION)
- [Targets](#TARGET)
- [Included Region](#INCLUDED_REGION)
- [Primer Overhangs](#SEQUENCE_OVERHANG)
""",

    "SEQUENCE": """## Template Sequence
The sequence to design from, written 5' to 3' on the strand you want the left primer
to sit on.

`A`, `C`, `G`, `T` and `N` are meaningful. Other IUPAC ambiguity codes are accepted
because [Liberal Base](#PRIMER_LIBERAL_BASE) is on, but they are converted to `N`
internally. Whitespace and digits are ignored, so a pasted GenBank block is fine.

If this sequence is the reverse complement of the genomic region, tick
[Reverse Strand](#REVERSE_STRAND), otherwise every coordinate in the output is
mirrored.
""",

    "PRIMER_SEQUENCE_ID": """## Sequence ID
An identifier for the template, reproduced in the result and in the exported files.

It is what lets you match a primer pair back to its input when several are designed
in one batch. Use something stable and specific - gene, exon and amplicon position -
rather than a number you would have to look up later.
""",

    "COORDINATES": """## Genomic Coordinates
The genomic position of the pasted [template](#SEQUENCE), in the form
`chr1:g.32817794_32816738`.

It is used to express each pair as
[transcript and genomic coordinates](#TRANSCRIPT_COORDINATES) and to build the
[external links](#EXTERNAL_LINKS). Without it, design still works but the result
carries no genomic position, so the links and the ordering sheet cannot be filled in.

A descending pair such as `32817794_32816738` describes a region on the minus strand;
combine it with [Reverse Strand](#REVERSE_STRAND) rather than reversing the numbers
alone.
""",

    "REFSEQ": """## RefSeq (FASTA task)
The transcript accession used to annotate the pasted sequence - for example
`NM_003680`.

Supplying it lets the application label the amplicon with transcript coordinates
alongside the genomic ones. Leave it empty when the template has no transcript, such
as a synthetic construct.
""",

    "REVERSE_STRAND": """## Reverse Strand
Tick when the pasted [sequence](#SEQUENCE) is the reverse complement of the genomic
region, that is, when it reads 5' to 3' on the minus strand.

The flag decides how primer positions are projected back onto the genome, so it
affects the [genomic coordinates](#TRANSCRIPT_COORDINATES) and every
[external link](#EXTERNAL_LINKS) built from them.

If the coordinates in the result come out mirrored relative to what you expected,
this flag is the usual cause.
""",

    "TARGET": """## Targets
If one or more targets are given, a legal primer pair must flank at least one of
them. A target is a simple-repeat site, a single-base substitution, or - in the
gene-based tasks - the exon the application set for you.

The value is a space-separated list of `start,length` pairs, where `start` is the
index of the first base of the target and `length` counts subsequent bases.

Primers are not forbidden from overlapping a target; that is what
[Excluded Regions](#EXCLUDED_REGION) are for. See also
[Primer Mispairing Score](#PAIR_MISPAIRING_SCORE), which rises when a pair can prime
from an ectopic site.
""",

    "EXCLUDED_REGION": """## Excluded Regions
Primers may not overlap any region listed here. The value is a space-separated list
of `start,length` pairs.

Use it to keep primers off low-quality sequence, off repetitive elements such as Alu
or LINE insertions, and off known polymorphic sites that would otherwise cause
allele-specific failure.

Overlap is tested against the primer, not the amplicon, so an excluded region between
the two primers is allowed and merely needs the amplicon to span it.
""",

    "INCLUDED_REGION": """## Included Region
Restricts primer binding to a sub-region of the template. The value is a
`start,length` pair.

It is the inverse of [Excluded Regions](#EXCLUDED_REGION): rather than naming what to
avoid, you name the only window allowed. This is the direct way to force design into
a high-quality stretch of a long read.

Supplying both is legal but the intersection applies, so an included region that does
not overlap the targets yields no primers.
""",

    # ------------------------------------------------------------------
    # Primer parameters
    # ------------------------------------------------------------------
    "PRIMER_PARAMETERS": """## Primer Parameters
The numeric constraints handed to the primer-picking engine.

Minimum and maximum values are hard filters: a candidate outside them is discarded.
Optimal values are not filters - they are the centre of the
[penalty](#PAIR_PENALTY_VALUE) function, so a pair may deviate from the optimum and
still be returned, just ranked lower.

The values are tuned for Sanger sequencing of human exons and are narrower than stock
Primer3. Sections follow the form:

- [Product size](#PRIMER_PRODUCT_SIZE_RANGE)
- [Primer size](#PRIMER_SIZE)
- [Melting temperature](#PRIMER_TM)
- [GC content](#PRIMER_GC_PERCENT)
- [Reaction chemistry](#PRIMER_SALT_MONOVALENT)
- [Specificity](#PRIMER_MISPRIMING_LIBRARY)
- [Sequence constraints](#PRIMER_MAX_POLY_X)
- [Thermodynamics](#PRIMER_TM_SANTALUCIA)
- [Fixed primers and tails](#SEQUENCE_PRIMER_FIXED)

Arguments the form does not expose are under
[Locked Parameters](#UNMODIFIABLE_PARAMETERS).
""",

    "PRIMER_SIZE": """## Primer Size
Minimum, optimum and maximum primer length in bases.

Minimum and maximum are hard limits. The optimum drives the penalty: a primer shorter
or longer than the optimum is still legal but costs penalty in proportion to the
difference.

The ceiling is kept low so a pair stays specific in a complex genome and cheap to
synthesise. 36 bp is the hard technical limit imposed by the melting-temperature
model.
""",

    "PRIMER_TM": """## Primer $T_m$
Minimum, optimum and maximum melting temperature of a primer, in Celsius.

Minimum and maximum are hard limits; the optimum is the centre of the penalty
function. Keeping the band tight is what makes pairs from different exons behave
alike on the same PCR programme.

$T_m$ is computed from nearest-neighbour thermodynamics:

$$T_m = \\frac{\\Delta H}{\\Delta S + R \\ln\\left(\\frac{C}{4}\\right)}$$

where $\\Delta H$ and $\\Delta S$ are the summed nearest-neighbour enthalpy and
entropy changes for the duplex, $R$ is the gas constant and $C$ is the annealing
oligo concentration from [Primer DNA Concentration](#PRIMER_DNA_CONC).

The parameter set and salt correction are pinned rather than exposed - see
[Thermodynamic Parameter Set](#PRIMER_TM_SANTALUCIA).
""",

    "PRIMER_MAX_DIFF_TM": """## Maximum $T_m$ Difference
The largest allowed difference, in Celsius, between the left and right primer's
melting temperatures:

$$\\left| T_m^{\\text{left}} - T_m^{\\text{right}} \\right| \\le \\Delta T_m^{\\max}$$

The band is kept tight, far tighter than Primer3's permissive limit. A small
difference means both primers anneal over roughly the same temperature window, which
is what allows one annealing temperature per run instead of a gradient.
""",

    "PRIMER_GC_PERCENT": """## Primer GC%
Minimum, optimum and maximum percentage of G and C in a primer.

Minimum and maximum are hard limits; the optimum drives the penalty:

$$\\text{GC\\%} = 100 \\cdot \\frac{N_G + N_C}{N_{\\text{unambiguous}}}$$

The band is kept narrow, much narrower than Primer3's. That keeps $T_m$ and annealing
behaviour predictable across a plate; very GC-rich primers are also prone to
secondary structure, which [Max Self Complementarity](#PRIMER_MAX_SELF_ANY) then has
to police.
""",

    "PRIMER_SALT_MONOVALENT": """## Monovalent Salt Concentration (mM)
Millimolar concentration of monovalent cations - usually KCl or NaCl - in the PCR
reaction.

$T_m$ is salt-dependent: raising the salt stabilises the duplex and therefore raises
the calculated $T_m$ for the same sequence. If you change this value you must change
the annealing temperature to match, otherwise the pair is returned with a $T_m$ that
no longer reflects your buffer.

Divalent cations are handled separately by [Divalent Salt](#PRIMER_SALT_DIVALENT),
which is converted into an equivalent monovalent contribution using

$$[\\text{M}^+]_{\\text{eff}} = [\\text{M}^+] + 120\\sqrt{[\\text{M}^{2+}] - [\\text{dNTP}]}$$

so this field is the base value that correction starts from.
""",

    "PRIMER_SALT_DIVALENT": """## Divalent Salt Concentration (mM)
Millimolar concentration of divalent cations, normally Mg²⁺.

Magnesium stabilises the duplex considerably, so it is folded into an equivalent
monovalent concentration before $T_m$ is calculated:

$$[\\text{M}^+]_{\\text{eff}} = [\\text{M}^+] + 120\\sqrt{[\\text{M}^{2+}] - [\\text{dNTP}]}$$

If dNTPs exceed divalent cations the square-root term is dropped entirely, so an
unbalanced pair of values does not produce a spurious correction.

This is set to zero here on purpose: the archived penalties in the laboratory
database were scored without magnesium, so leaving it off keeps new designs
comparable with the database. Set it only if you want $T_m$ to reflect a
magnesium-containing buffer - and set [dNTP concentration](#PRIMER_DNTP_CONC) at the
same time, or the correction is applied to the wrong baseline.
""",

    "PRIMER_DNTP_CONC": """## dNTP Concentration (mM)
Total millimolar concentration of deoxynucleotide triphosphates.

It is used only together with [Divalent Salt](#PRIMER_SALT_DIVALENT): dNTPs chelate
magnesium, so part of the Mg²⁺ is unavailable for duplex stabilisation. The
correction subtracts the dNTP concentration from the divalent concentration.

A reaction mix with 0.2 mM of each of ATP, CTP, GTP and TTP has a total of 0.8 mM.
Setting this without setting divalent salt, or vice versa, gives a misleading $T_m$.
""",

    "PRIMER_DNA_CONC": """## Primer DNA Concentration (nM)
Nanomolar concentration of annealing oligo used in the $T_m$ calculation.

This is not the concentration of primer in the tube. It is the effective
concentration of primer actually annealed to template over a cycle, which is much
lower, and it is empirically determined rather than measured. That is what makes the
calculated $T_m$ useful as a *relative* ranking between candidates rather than an
absolute physical constant.

Changing it shifts every $T_m$, therefore every penalty, and breaks comparability
with archived scores.
""",

    "PRIMER_MISPRIMING_LIBRARY": """## Mispriming Library
A repeat library each candidate primer is screened against.

Every candidate is aligned against every library entry, and primers whose alignment
score exceeds [Max Library Mispriming](#PRIMER_MAX_LIBRARY_MISPRIMING) are rejected.
This is the mechanism that keeps primers off interspersed repeats, which would
otherwise yield extra bands.

`HUMAN` includes transposons, `RODENT_AND_SIMPLE` and `RODENT` are the rodent
equivalents, `DROSOPHILA` covers transposons in that genome, and `NONE` disables the
screen entirely - faster, but it drops the repeat check.
""",

    "PRIMER_MAX_POLY_X": """## Max Poly-X
The longest run of a single base allowed inside a primer; a value of 4 means no more
than four consecutive identical bases.

Mononucleotide runs cause polymerase slippage and mispriming and make synthesis less
reliable. `N` residues count toward the run in the worst case, so `GGGNNN` violates a
limit of 5.

The limit here is stricter than Primer3's.
""",

    "PRIMER_MAX_NS_ACCEPTED": """## Max #Ns
The number of ambiguous (`N`) bases tolerated inside a primer.

Zero means any primer overlapping an `N` is discarded, which is the right choice for
clean reference sequence.

Raise it only when the template genuinely contains `N`s in the target region: one
allows a primer to span a single ambiguous position at the cost of a degenerate
synthesis mix. Prefer [Excluded Regions](#EXCLUDED_REGION) where the ambiguous
stretch is avoidable.
""",

    "PRIMER_MAX_SELF_ANY": """## Max Self Complementarity
The maximum local alignment score allowed when a primer is compared against itself.

It scores *any* self-binding anywhere along the primer, which predicts the tendency
of primers to anneal to each other rather than to template. The pairwise
complementarity between the two primers of a pair is governed by the locked
[Pair Max Complementarity](#UNMODIFIABLE_PARAMETERS) arguments.

This is the broader of the two self-complementarity checks; the one that specifically
predicts primer-dimers is [Max 3' Complementarity](#PRIMER_MAX_SELF_END).

Raising it is the first thing to try when no pair can be found in a GC-rich region.
""",

    "PRIMER_MAX_SELF_END": """## Max 3' Complementarity
The maximum 3'-anchored alignment score when a primer is compared against itself.

Unlike [Max Self Complementarity](#PRIMER_MAX_SELF_ANY) this is anchored at the 3'
end - the end the polymerase extends from. A high score predicts primer-dimers: the
primer uses another copy of itself as template and amplifies a short product instead
of the target, and both primers are then unavailable.

It should never be set above the `Any` value, because a local alignment score is
always at least as large as the corresponding global one.
""",

    "PRIMER_MAX_LIBRARY_MISPRIMING": """## Max Library Mispriming
The maximum weighted similarity allowed between a primer and any sequence in the
selected [mispriming library](#PRIMER_MISPRIMING_LIBRARY).

A negative value disables the library screen entirely. Lowering it makes the screen
stricter and may leave a repeat-rich region with no legal primer at all - usually the
signal to widen [padding](#PADDING) instead.
""",

    "PRIMER_MAX_TEMPLATE_MISPRIMING": """## Max Template Mispriming
The maximum similarity allowed between a primer and an ectopic site *in the template
itself*.

This catches a primer that also binds elsewhere in the same amplicon region, a common
problem in genes with repeated exons or in duplicated loci. It is a different check
from the library screen: the library holds known repeats, the template holds this
gene.

A negative value disables it. The paired version is
[Pair Max Template Mispriming](#PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING).
""",

    "PRIMER_PAIR_MAX_LIBRARY_MISPRIMING": """## Pair Max Library Mispriming
The maximum allowed *sum* of the two primers' library mispriming scores against a
single library sequence.

It is stricter than checking each primer alone, because it asks whether the pair as a
unit could amplify a repeat - both primers must land near the same repeat entry for
that to happen. It is set to roughly twice the per-primer limit, so a pair is allowed
the combined budget of its two primers and no more.
""",

    "PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING": """## Pair Max Template Mispriming
The maximum allowed *sum* of both primers' similarity to ectopic sites in the
template, with the two primers in an orientation that would permit amplification.

This is the direct predictor of a wrong-sized band: the per-primer check can pass
while the pair together still primes from a duplicated region.

The thermodynamic form of the same check is locked in the backend; see
[Locked Parameters](#UNMODIFIABLE_PARAMETERS).
""",

    "PRIMER_PRODUCT_SIZE_RANGE": """## Product Size Ranges
A space-separated list of allowed amplicon size ranges, in base pairs, written as
`low-high`.

Order matters. The **first** range is filled before any later one is considered,
regardless of penalty, and later ranges are used only when enough pairs cannot be
found in the earlier ones. The list is therefore a priority ranking, not a set of
equally acceptable options.

The ordering favours the 400-800 bp window, the comfortable range for Sanger
sequencing, and falls back to short or long amplicons only when nothing in the
preferred bands is possible.

Amplicon size includes the primers themselves. When M13 tails are added the tail
length is *not* counted here - see [Product Size](#PRODUCT_SIZE) for how the reported
value differs.
""",

    "PRIMER_PRODUCT_SIZE_OPT": """## Product Size Opt
The preferred amplicon size, in base pairs.

Zero means "no preference": it disables the size term in the penalty function
entirely, so sizing is governed solely by the ordered ranges in
[Product Size Ranges](#PRIMER_PRODUCT_SIZE_RANGE).

A non-zero optimum adds a penalty proportional to the distance from it:

$$P_{\\text{size}} = w^{\\text{gt}} \\max(0, L - L_{\\text{opt}}) + w^{\\text{lt}} \\max(0, L_{\\text{opt}} - L)$$

where $L$ is the product length. That costs run time and is rarely worth it when the
ranges already express the preference.
""",

    "PRIMER_PRODUCT_TM": """## Product $T_m$
Minimum, optimum and maximum melting temperature of the amplicon as a whole.

This is separate from primer $T_m$: it describes the product. It matters only if the
amplicon is used in a hybridisation step; for Sanger sequencing it can be left at its
permissive limits. An optimum of zero means no optimum is imposed.
""",

    "PRIMER_TM_SANTALUCIA": """## Thermodynamic Parameter Set
Which nearest-neighbour parameter set, and therefore which $T_m$ formula, is used:

$$T_m = \\frac{\\Delta H}{\\Delta S + R \\ln\\left(\\frac{C}{4}\\right)}$$

with $\\Delta H$ and $\\Delta S$ summed from the chosen parameter table.

Two options exist:

1. **Breslauer et al. 1986** with the Rychlik 1990 $T_m$ method - the behaviour of
   Primer3 before version 1.1.
2. **SantaLucia 1998** - the modern, generally recommended set.

This application pins option 1, and it is exposed on the form so that the choice is
visible. That is not an oversight: the archived primer penalties were scored with it,
and switching parameter sets shifts every $T_m$ and therefore every penalty, which
would make new designs incomparable with the historical records.

Changing it also changes which [salt correction](#SCRIPT_PRIMER_SALT_CORRECTIONS)
model is appropriate, because not every salt model supports every parameter set.
""",

    "SCRIPT_PRIMER_SALT_CORRECTIONS": """## Salt Correction Method
Which formula converts $T_m$ from standard conditions to the salt concentration you
specified. Three are available:

1. **Schildkraut and Lifson 1965** - the original Primer3 behaviour, applied as

   $$T_m^{\\text{corr}} = T_m + 16.6 \\log_{10}[\\text{M}^+]$$

2. **SantaLucia 1998** - the modern correction.
3. **Owczarzy et al. 2004** - for magnesium-rich buffers.

This application uses option 1 for comparability with archival scores. The choice
interacts with [Monovalent Salt](#PRIMER_SALT_MONOVALENT) and
[Divalent Salt](#PRIMER_SALT_DIVALENT), so changing salt without changing this gives
an inconsistent $T_m$. Option 2 is the one to switch to if you need modern values.
""",

    "PRIMER_LIBERAL_BASE": """## Liberal Base
When on, unrecognised IUPAC ambiguity codes in the template are converted to `N` so
design proceeds instead of aborting.

This application leaves it on, which is why a pasted sequence containing `R`, `Y` or
similar is accepted at all. The practical consequence is that an ambiguity code
behaves exactly like an `N`: a primer over it is rejected unless
[Max #Ns](#PRIMER_MAX_NS_ACCEPTED) allows it.
""",

    "SCRIPT_PRIMER_LOWERCASE_MASKING": """## Use Lowercase Masking
When on, lowercase letters in the template are treated as masked: a primer may not
overlap a lowercase base at its 3' end.

It is off here, which matters because soft-masked FASTA - repeats in lowercase - is
common. Left off, lower and upper case are equivalent, so a repeat-masked region is
*not* automatically avoided; use
[Mispriming Library](#PRIMER_MISPRIMING_LIBRARY) or
[Excluded Regions](#EXCLUDED_REGION) for that instead.
""",

    "SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS": """## Lib Ambiguity Codes Consensus
When on, an ambiguity code in the mispriming library is treated as a consensus code,
so any matching base in the primer scores as a perfect match.

This is on here, matching Primer3Plus rather than stock Primer3. The caution is that a
library entry containing a long run of `N` would then match every primer perfectly,
making every candidate illegal and the search appear to hang. It is safe with the
bundled libraries, which contain no such runs.
""",

    "PRIMER_GC_CLAMP": """## GC Clamp
The number of consecutive G or C residues required at the 3' end of both primers.

A single anchoring G/C at the 3' end stabilises the end the polymerase extends from,
which improves efficiency. Zero removes the requirement; more than one makes the 3'
end sticky and increases mispriming.
""",

    "PRIMER_NUM_RETURN": """## Number of Primers To Return
The maximum number of primer pairs to return.

Pairs come back in [penalty](#PAIR_PENALTY_VALUE) order, lowest first, so the first
row is the optimiser's best answer and later rows are fallbacks. Returning more pairs
does not improve the best pair; it costs run time and gives you more alternatives.
""",

    "PRIMER_MAX_END_STABILITY": """## Max 3' Stability
The maximum $\\Delta G$, in kcal/mol, for disruption of the last five 3' bases of a
primer:

$$\\Delta G = \\Delta H - T\\Delta S$$

Higher values mean a more stable 3' end. An over-stable 3' end misprimes readily,
because a partial match can still initiate extension, so this caps it.

The achieved value contributes to each primer's penalty, shown in the
[primer information](#PRIMER_PARAMETER_RESULTS) table.
""",

    "PRIMER_NAMING": """## Primer Naming Scheme
How returned primers are labelled in the results and in exported files: an acronym
per side, separated by a spacer character.

The acronyms exist so that a naming convention from another laboratory can be
matched, and so that exports sort and filter cleanly.

These are display settings only - changing them never alters which pairs are designed
or how they score.
""",

    # ------------------------------------------------------------------
    # Fixed primers / tails
    # ------------------------------------------------------------------
    "SEQUENCE_PRIMER_FIXED": """## Fixing One Primer
One side of the pair can be constrained while the optimiser chooses the other.

- [Fix Left Primer](#FIX_LEFT_PRIMER) - the left primer is given; only a right primer
  is searched for.
- [Fix Right Primer](#FIX_RIGHT_PRIMER) - the mirror case.

Use this to keep a primer that already works, or to force a pair to start at a
specific position. The given primer must occur in the template on the correct strand
and - because it is used even if it violates the parameters - the
[statistics](#PRIMER_STATISTICS) show exactly what was violated.
""",

    "FIX_LEFT_PRIMER": """## Fix Left Primer
The left primer sequence to use as-is; only the right primer is designed.

The sequence must be a substring of the template on the forward strand. See
[Fixing One Primer](#SEQUENCE_PRIMER_FIXED).
""",

    "FIX_RIGHT_PRIMER": """## Fix Right Primer
The right primer sequence to use as-is; only the left primer is designed.

The sequence must be a substring of the *reverse complement* of the template, because
that is the strand a right primer anneals to. See
[Fixing One Primer](#SEQUENCE_PRIMER_FIXED).
""",

    "SEQUENCE_OVERHANG": """## Primer Overhangs (M13 Tails)
An overhang is a short sequence appended 5' to a primer that does not bind the
template. It is how sequencing tails are attached: the tail provides a universal
binding site for the sequencing primer, so one chemistry works for every amplicon.

Three consequences explain output that otherwise looks wrong:

1. The tail is included in the reported primer sequence, so the sequence shown is
   longer than the part that binds the template.
2. The tail is included in secondary-structure and dimer calculations, so a tail can
   itself raise self-complementarity scores.
3. The tail is **not** counted in
   [Product Size Ranges](#PRIMER_PRODUCT_SIZE_RANGE), but it **is** counted in the
   product size the engine reports. That is why the results distinguish
   [Product Size with M13](#PRODUCT_SIZE) from the plain amplicon length.

The tails are supplied through the locked overhang arguments rather than edited
per run; see [Add M13 Tails](#M13_TAILS).
""",

    "M13_TAILS": """## Add M13 Tails
Applies the M13 sequencing tails as overhangs: forward tail on the left primer,
reverse tail on the right.

Turn it on when the amplicons will be sequenced with M13 primers, which is the usual
workflow here. Turn it off when the primers are used directly as PCR primers only,
because a tail then adds cost and length without benefit.

The tail sequence itself is fixed in the backend, not editable per run. Enabling it
changes several reported values, because a tail is included in the primer sequence,
in the secondary-structure scores, and in the product size the engine reports - while
[Product Size Ranges](#PRIMER_PRODUCT_SIZE_RANGE) does not count it. That is why the
results distinguish [Product Size with M13](#PRODUCT_SIZE) from the plain amplicon
length.
""",

    # ------------------------------------------------------------------
    # Results
    # ------------------------------------------------------------------
    "OUTPUT_PARAMETERS_LIST": """## Results

- [Reading the output](#OUTPUT_PARAMETERS)
- [Per-primer results](#PRIMER_PARAMETER_RESULTS)
- [Per-pair results](#PRIMER_PAIR_PARAMETERS)
- [Coordinates](#TRANSCRIPT_COORDINATES)
- [FASTA sequence](#FASTA_SEQUENCE)
- [External links](#EXTERNAL_LINKS)
- [Primer statistics](#PRIMER_STATISTICS)
""",

    "OUTPUT_PARAMETERS": """## Reading the Output
Results are grouped per primer and per primer pair.

Per primer: [penalty](#PENALTY_VALUE), [sequence](#PRIMER_SEQUENCE),
[length](#PENALTY_SEQUENCE_LENGTH), [$T_m$](#RESULTS_PRIMER_TM),
[self-binding](#PRIMER_SELF_BINDING), [3' binding](#PRIMER_3_BINDING) and the
[hairpin structure](#HAIRPIN_STRUCTURE).

Per pair: [pair penalty](#PAIR_PENALTY_VALUE), [product size](#PRODUCT_SIZE),
[product $T_m$](#PRODUCT_TM), [mispairing score](#PAIR_MISPAIRING_SCORE) and
[coordinates](#TRANSCRIPT_COORDINATES).
""",

    "PRIMER_PARAMETER_RESULTS": """## Primer Parameter Results
One row per returned primer. The columns describe the primer itself, independently of
its partner, except where a column is explicitly a pair measure.

Lower is better for every penalty and structural score. A primer with a low individual
penalty can still be part of a poor pair, because the pair is scored separately - see
[Pair Penalty Value](#PAIR_PENALTY_VALUE).
""",

    "PENALTY_VALUE": """### Penalty Value
The contribution of this individual primer to the objective function. Lower is better.

The penalty is a weighted sum of how far the primer deviates from the optimum values
you set, plus penalties for structural problems:

$$P = \\sum_i w_i \\, \\left| x_i - x_i^{\\text{opt}} \\right| + P_{\\text{structure}}$$

where $x_i$ runs over $T_m$, GC content and length. Because it aggregates everything
into one number, comparing penalties is meaningful only among pairs designed under the
*same* parameter set.

A penalty of exactly zero means the primer hit every optimum and triggered no
structural penalty. It does not mean the primer is validated.
""",

    "PRIMER_SEQUENCE": """### Primer Sequence
The oligo sequence as it will be ordered.

The left primer is written 5' to 3' on the same strand as the template. The right
primer is written 5' to 3' on the opposite strand, so it is *not* the reverse
complement of what you find by searching the template - that is the correct ordering
form, and what a synthesis vendor expects.

When [M13 tails](#M13_TAILS) are on, the tail is included at the 5' end.
""",

    "PENALTY_SEQUENCE_LENGTH": """### Primer Sequence Length
Length of the oligo in bases.

When [tails](#M13_TAILS) are on this includes the tail, so it is longer than the
portion that anneals to the template. If you need the annealing length, subtract the
tail length.

The length term in the [penalty](#PENALTY_VALUE) applies to the portion that binds,
not to the tail.
""",

    "RESULTS_PRIMER_TM": """### Primer $T_m$
Melting temperature of the primer, in Celsius.

This is the value the penalty was computed from, using the
[thermodynamic parameter set](#PRIMER_TM_SANTALUCIA) and
[salt correction](#SCRIPT_PRIMER_SALT_CORRECTIONS) in force. Compare it against the
[primer $T_m$ limits](#PRIMER_TM), not against a $T_m$ from another tool, which may
use a different parameter set.

The annealing temperature in the PCR is set *below* this value, typically by 6-10 °C;
see [Limitations](#LIMITATIONS).
""",

    "PRIMER_SELF_BINDING": """### Primer Tendency for Self-Binding
The calculated tendency of this primer to bind to itself anywhere along its length.

This is the *achieved* score, to be read against
[Max Self Complementarity](#PRIMER_MAX_SELF_ANY), which is the limit. A high value
means the primer may anneal to a copy of itself instead of to template, reducing the
effective primer concentration.

The 3'-anchored version, which is the one that actually predicts primer-dimers, is
[Tendency for 3' End to Bind](#PRIMER_3_BINDING).
""",

    "PRIMER_3_BINDING": """### Primer Tendency for 3' End to Bind
The calculated tendency of this primer's 3' end to bind to an identical primer.

This is the primer-dimer predictor. Primers that bind each other at their 3' ends are
extended by polymerase into a short product, and both primers are consumed, so the
target is never amplified even though the pair looks fine by $T_m$ and GC content.

Read it against [Max 3' Complementarity](#PRIMER_MAX_SELF_END). A non-zero value here
is a stronger warning than a high [self-binding](#PRIMER_SELF_BINDING) score.
""",

    "HAIRPIN_STRUCTURE": """### Hairpin Structure Presence
A flag, with a drawing when a structure was found. Empty means the primer does not
fold into a hairpin.

A drawing is shown whenever a hairpin was found; the hairpin's contribution is folded
into the primer's [penalty](#PENALTY_VALUE).
""",

    "PRIMER_PAIR_PARAMETERS": """## Primer Pair Results
One row per returned pair. These columns describe the pair as a unit, and the pair is
what you actually order.

A pair can be worse than the sum of its parts, which is why it is scored separately:
cross-dimerisation, product size and product $T_m$ are properties of the combination,
not of either primer.
""",

    "PAIR_PENALTY_VALUE": """### Pair Penalty Value
The objective function evaluated for the pair. Lower is better, and this is what the
results are ranked by.

It combines both primers' penalties with pair-level terms:

$$P_{\\text{pair}} = w \\left( P_{\\text{left}} + P_{\\text{right}} \\right) + P_{\\Delta T_m} + P_{\\text{size}} + P_{\\text{product}} + P_{\\text{dimer}} + P_{\\text{misprime}}$$

This is the number to quote when comparing designs under the same parameters. It is
not comparable across different parameter sets, and it is not a measure of
experimental success.
""",

    "PRODUCT_SIZE": """### Product Size
Amplicon length in base pairs, including both primers.

When [M13 tails](#M13_TAILS) are on, the results show two values:

- **Product Size (bp)** - the amplicon as it exists in the template, which is what the
  sequencing read must cover.
- **Product Size with M13 (bp)** - the same amplicon with the tails counted, which is
  the size the engine reports and the size a gel would show.

The distinction exists because the picking engine includes overhangs in its product
size while [Product Size Ranges](#PRIMER_PRODUCT_SIZE_RANGE) excludes them. With tails
off, only one size is shown.
""",

    "PRODUCT_TM": """### Product $T_m$
Melting temperature of the amplicon as a whole, in Celsius.

For Sanger sequencing this is informational: the amplicon is denatured, not annealed as
a unit. It matters if the product is used for a hybridisation step, or if you are
checking that a product is distinguishable from a primer-dimer.
""",

    "PAIR_MISPAIRING_SCORE": """### Primer Mispairing Score
The mispairing score of the pair.

A high value means the pair could amplify from somewhere other than the intended site,
typically in a duplicated region or a gene family. It is the score behind
[Pair Max Template Mispriming](#PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING).

Read it as a warning, not a verdict: a moderate score in a repeat-rich gene is common,
and the way to confirm is an in-silico PCR rather than the score alone.
""",

    "TRANSCRIPT_COORDINATES": """### Transcript and Genomic Coordinates
Where the amplicon sits, expressed two ways.

- **Transcript coordinates** are HGVS `c.` coordinates on the transcript used for
  design, which is what a clinical report expects.
- **Genomic coordinates** are `chrN:start-end` on the assembly, which is what genome
  browsers and the external links expect.

Both are derived from the sequence actually used, including [padding](#PADDING) and
[reverse-strand](#REVERSE_STRAND) handling. If they look mirrored, check the
reverse-strand flag.

The transcript coordinate depends on variant resolution: when the variant cannot be
resolved the genomic coordinates are still reported but the transcript coordinate
cannot be, and the result says so rather than showing a wrong number.
""",

    "FASTA_SEQUENCE": """## FASTA Sequence
The template sequence the design ran on, with the amplicon highlighted and the primers
marked.

This is the authoritative record of what was searched. In the gene-based tasks it is
the fetched exon plus [padding](#PADDING) after [UTR trimming](#TRIM_UTR_REGIONS); in
the [custom task](#TASK_CUSTOM_DESIGN) it is exactly what you pasted.

Check it when a result surprises you: it shows at a glance whether padding, trimming or
the strand flag did what you expected. How it is drawn is described under
[FASTA sequence display](#FASTA_SEQUENCE_DISPLAY).
""",

    "FASTA_SEQUENCE_DISPLAY": """## FASTA Sequence Display
The template with the amplicon and primers marked: the amplicon is highlighted and the
primers are shown in a contrasting colour.

Because it is the exact searched sequence, it is also the thing to paste into an
in-silico PCR tool when validating a pair. See [FASTA Sequence](#FASTA_SEQUENCE).
""",

    "EXTERNAL_LINKS": """## External Links
Per-pair links to downstream tools, built from the
[genomic coordinates](#TRANSCRIPT_COORDINATES) and the primer sequences.

Typical destinations are in-silico PCR, population-frequency lookups for the amplicon,
variant databases and mismatch checking against the local reference. The links are the
fastest way to confirm a pair is specific before ordering it.

A link cannot be built when its input is missing - most often because no genomic
coordinates were supplied in the [custom task](#TASK_CUSTOM_DESIGN). A missing link is a
missing input, not a broken pair. The full list is under
[available external tools](#EXT_LINKS).
""",

    "EXT_LINKS": """## Available External Tools
The link set covers in-silico PCR, gnomAD, a SNP check, melting-curve prediction,
ClinVar and Primer-BLAST.

They are conveniences, not checks performed by this tool: nothing here is validated
automatically. Following at least the in-silico PCR link is strongly recommended before
ordering primers. See [External Links](#EXTERNAL_LINKS).
""",

    "PRIMER_STATISTICS": """## Primer Statistics
Counts describing how the optimiser reached its answer: how many candidate primers and
pairs it examined, and how many it rejected for each reason.

This is the diagnosis panel. When no pair is returned, or fewer than expected, the
counts say which constraint eliminated the candidates - usually a $T_m$ band that is
too tight or a product size range that cannot be satisfied within the available
[padding](#PADDING). The counts themselves are laid out in the
[statistics table](#PRIMER_STATISTICS_TABLE).
""",

    "PRIMER_STATISTICS_TABLE": """### Statistics Table
The per-constraint rejection counts.

Read it when the result is empty: the largest rejection count names the parameter to
relax first. Widening [padding](#PADDING) is often the cheaper fix, because it gives the
optimiser more room instead of loosening quality criteria.
""",

    # ------------------------------------------------------------------
    # Locked parameters
    # ------------------------------------------------------------------
    "UNMODIFIABLE_PARAMETERS": """## Locked Parameters
These are the primer3 arguments that `backend.primers.PRIMER_ARGS` sets but the form
does **not** expose. They are fixed for every run, so the only way to change one is to
edit that dictionary.

Two reasons drive the list:

- **Comparability.** The archived penalties in the laboratory database were scored
  under this exact configuration. Changing a thermodynamics or mispriming argument
  shifts every score and makes new designs incomparable with historical records.
- **No useful per-run choice.** Several arguments are inert for this workflow -
  sequencing-task spacing, base-quality cutoffs, internal oligo settings - because the
  tool never uses the primer3 tasks they belong to.

This section lists the arguments that the form deliberately does not expose; it
is updated whenever `backend.primers.PRIMER_ARGS` or the form changes.

**Melting temperature and thermodynamics**

- `PRIMER_DMSO_CONC` and `PRIMER_DMSO_FACTOR` - DMSO is not modelled in the design
  $T_m$. This application reports a recommended DMSO mix from the amplicon's melting
  behaviour instead, so folding an assumed DMSO level into design would double-count.
- `PRIMER_FORMAMIDE_CONC` - formamide is not modelled; this laboratory does not use
  it.
- `PRIMER_ANNEALING_TEMP` - only relevant to the bound-fraction calculation, whose
  limits are also locked and inactive, so this cannot reject a pair.
- `PRIMER_MIN_BOUND`, `PRIMER_OPT_BOUND`, `PRIMER_MAX_BOUND` - the bound-fraction
  limits, deliberately left inactive. Selection is by $T_m$, which has decades of
  wet-lab validation; the $\\Delta G$ matching route is still experimental upstream.

**Secondary structure**

- `PRIMER_MAX_SELF_ANY_TH`, `PRIMER_MAX_SELF_END_TH`, `PRIMER_MAX_HAIRPIN_TH` - the
  thermodynamic form of the structure limits. The score-based forms are on the form;
  these are fixed so the two models cannot drift apart.
- `PRIMER_PAIR_MAX_COMPL_ANY`, `PRIMER_PAIR_MAX_COMPL_ANY_TH`,
  `PRIMER_PAIR_MAX_COMPL_END`, `PRIMER_PAIR_MAX_COMPL_END_TH` - cross-dimerisation
  between the two primers of a pair. The per-primer equivalents are exposed, so these
  keep the pair-level budget fixed at the same scale.
- `PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING_TH` - the thermodynamic form of the pair
  template mispriming check.
- `PRIMER_SECONDARY_STRUCTURE_ALIGNMENT` - draws the structures rather than only
  scoring them. Seeing *where* two primers contact is what distinguishes a damaging
  3'-end dimer from a harmless internal one.
- `PRIMER_THERMODYNAMIC_OLIGO_ALIGNMENT` and
  `PRIMER_THERMODYNAMIC_TEMPLATE_ALIGNMENT` - which alignment model is used for oligo
  and template checks respectively.

**Behaviour and output**

- `PRIMER_PICK_ANYWAY` - a primer supplied through
  [Fix Left Primer](#FIX_LEFT_PRIMER) or [Fix Right Primer](#FIX_RIGHT_PRIMER) is used
  even if it violates the parameters. That is the point of fixing a primer; the
  penalty and the statistics report what was violated.
- `PRIMER_FIRST_BASE_INDEX` - 1-based, so every coordinate in the results matches
  GenBank and HGVS conventions.
- `PRIMER_EXPLAIN_FLAG` - collects the counts behind
  [Primer Statistics](#PRIMER_STATISTICS). Without them a failed search is
  indistinguishable from a misconfiguration.

**Candidate spacing and scoring internals**

- `PRIMER_MIN_LEFT_THREE_PRIME_DISTANCE` and
  `PRIMER_MIN_RIGHT_THREE_PRIME_DISTANCE` - minimum base distance between the 3' ends
  of two returned primers of the same side, which stops the result list filling with
  near-identical pairs.
- `PRIMER_INSIDE_PENALTY` and `PRIMER_OUTSIDE_PENALTY` - position penalties around the
  [target](#TARGET). Left inactive so that flanking the target is a hard requirement
  rather than a scored preference.
- `PRIMER_MAX_END_GC` - cap on G/C in the last five 3' bases, complementing
  [GC Clamp](#UNMODIFIABLE_PARAMETERS) and
  [Max 3' Stability](#PRIMER_MAX_END_STABILITY).
- `PRIMER_MIN_3_PRIME_OVERLAP_OF_JUNCTION` and
  `PRIMER_MIN_5_PRIME_OVERLAP_OF_JUNCTION` - exon-junction overlap thresholds. This
  tool does not use the junction tasks, so these are inert.

**Inert for this workflow**

- `PRIMER_SEQUENCING_LEAD`, `PRIMER_SEQUENCING_SPACING`,
  `PRIMER_SEQUENCING_INTERVAL`, `PRIMER_SEQUENCING_ACCURACY` - only consulted by the
  primer3 sequencing task, which this tool never invokes.
- `PRIMER_MIN_QUALITY`, `PRIMER_MIN_END_QUALITY`, `PRIMER_QUALITY_RANGE_MIN`,
  `PRIMER_QUALITY_RANGE_MAX` - base-quality filters, which need a per-base quality
  array. This tool designs from reference sequence, not from reads.
""",

    "LIMITATIONS": """## Limitations
Read this before ordering anything.

**A low penalty is not a validated primer.** The penalty is a weighted distance from
the optimum values you set. It says the pair fits the model well, not that it will
amplify cleanly. Confirm with an in-silico PCR via the
[external links](#EXTERNAL_LINKS), then in the laboratory.

**The parameters are tuned for Sanger sequencing of human exons.** They are
deliberately tighter than stock Primer3 - narrower $T_m$ and GC bands, a lower product
size ceiling. They are a poor fit for qPCR, for multiplex panels, or for non-human
templates, where different trade-offs apply.

**The model does not model magnesium or DMSO.** Both are held at zero by design, and
the thermodynamic parameter set and salt correction follow Primer3's pre-1.1
behaviour. This is intentional for comparability with archived scores. The resulting
$T_m$ values should not be compared with values from modern Primer3 or from a vendor's
calculator.

**Sequence quality cannot be fixed by the optimiser.** If the template contains
repeats, vector contamination or low-quality base calls, no parameter setting will
rescue the design. Screen the template first: that is what
[Excluded Regions](#EXCLUDED_REGION), the
[mispriming library](#PRIMER_MISPRIMING_LIBRARY) and
[lowercase masking](#SCRIPT_PRIMER_LOWERCASE_MASKING) mitigate - they do not cure it.

**Variant resolution can fail.** If the variant description cannot be resolved to a
genomic position - because a service is unavailable or the accession is wrong - design
still runs and the genomic coordinates are still reported, but the transcript coordinate
cannot be. The result says so explicitly rather than showing a number you might trust.
""",

    "CAUTIONS": """## Cautions
These are issues that must be handled *before* design, because no parameter can
compensate for them afterwards.

**Sequence quality.** Low-quality base calls produce primers that do not match the real
template. Clip or inspect traces, and turn low-quality stretches into `N`s or
[excluded regions](#EXCLUDED_REGION). When designing from single-pass sequence, restrict
design to the high-quality interior with an
[included region](#INCLUDED_REGION).

**Vector and chimeric sequence.** Primers designed on vector contamination amplify the
vector. Screen the template by similarity search before designing.

**Repetitive elements.** Repeats cause extra bands and mispriming. The
[mispriming library](#PRIMER_MISPRIMING_LIBRARY) screens known repeats;
[excluded regions](#EXCLUDED_REGION) handle the cases it misses.

**Annotation drift.** Gene symbols and transcripts change between annotation releases.
Confirm that the [gene](#GENE) and transcript shown are the ones the reporting laboratory
uses, otherwise the exon numbering in the result will not match theirs.
""",
}
