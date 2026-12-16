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

"""Static About-page content.
~~~~~~~~~~~~~~~~~~~~~~~~~~

Markdown text for the app's About page and the qPrimer tab.
"""

app_about="""
## Primer Design and Validation Tool

Primer Design and Validation Tool is a web application for gene and exon primer design,
downstream analysis of primer pairs, and validation against a previously designed
primer set. Primer design uses **primer3-py** and the Shiny for Python interface.

The application provides three design tasks:

- **Primer Design with Variant**: resolves an HGVS `c.` variant and RefSeq accession
  through Mutalyzer, identifies the affected gene and exon, and designs primers.
- **General Primer Design**: designs primers around a gene and exon, optionally
  limited to an exon portion and extended with padding.
- **Custom Primer Design with FASTA Sequence**: designs primers on a supplied sequence,
  with optional coordinates, RefSeq accession, target regions and excluded regions.

The application also provides an M13 sequencing-tail option, mispriming libraries,
M13-inclusive amplicon sizes, melting-temperature analysis and links to Primer-BLAST,
gnomAD and UCSC. The command-line interface exposes the same design backend and
supports fixed left primer, fixed right primer and dual-primer modes.

This application was developed by Marta Carvalho as part of the Master's thesis
**Development of a Web App for Laboratory Primer Design**, completed within the
Master's in Clinical Bioinformatics (Genome specialization) at the University of Aveiro.

The initial port of Primer3 to Shiny for Python was created by Alberto Pessoa
in [Primer3-Shiny](https://github.com/pessoa-am/Primer3-Shiny). This project
extends that foundation for laboratory primer design and validation.

### Project licence

Copyright (C) 2023-2026 Alberto Pessoa <pessoa.am@gmail.com>

Copyright (C) 2026 Marta Carvalho <martasc@ua.pt>

Project-authored original code is distributed under the **GNU Affero General Public
License v3.0 or later**:

```
This program is free software: you can redistribute it and/or modify
it under the terms of the GNU Affero General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU Affero General Public License for more details.

You should have received a copy of the GNU Affero General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.

See LICENSE for the full AGPLv3 license.
```

A small number of files contain material derived from Primer3Plus and Primer3:

- `app/helper/helper.py`: Primer3Plus layout and formatting of libprimer3 output
- `app/helper/sh_about.py`: Primer3 and Primer3Plus notices
- `app/helper/sh_args.py`: Primer3 and Primer3Plus parameter definitions and help text
- `app/helper/sh_help.py`: Primer3 and Primer3Plus help text
- `backend/misprime_libs.py`: Primer3Plus mispriming libraries

These files are distributed under the **GNU General Public License v3.0 or later**:

```
This program is free software: you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or
(at your option) any later version.

This program is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
GNU General Public License for more details.

You should have received a copy of the GNU General Public License
along with this program.  If not, see <https://www.gnu.org/licenses/>.

See COPYING-GPL3 for the full GPLv3 license.
```

These files retain their applicable GPL terms and are not relicensed under the
AGPL. Redistribution of combined project builds must comply with both the GPL and
AGPL requirements.

### Bundled components

`log`, `hgnc`, `panelapp`, and `biomart` are bundled copies of platform components
used by this project. Each is distributed under its original MIT licence and ships
with its own `LICENSE` file. `biomart` includes a minimal fork of apybiomart.
"""

sh_about = """
## Primer3Plus
### Primer3Plus - Download Primer3Plus Program and Source Code
[Primer3 source code](http://sourceforge.net/projects/primer3/) is available from SourceForge.

### Primer3Plus - Copyright Notice and Disclaimer
Copyright (c) 2006, 2007
by Andreas Untergasser and Harm Nijveen
All rights reserved.

```
Primer3Plus is free software; you can redistribute it and/or modify
it under the terms of the GNU General Public License as published by
the Free Software Foundation; either version 2 of the License, or
(at your option) any later version.

Primer3Plus is distributed in the hope that it will be useful,
but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
GNU General Public License for more details.

To receive a copy of the GNU General Public License,
write to the Free Software Foundation, Inc., 51 Franklin St,
Fifth Floor, Boston, MA 02110-1301 USA.
```

### Citing Primer3Plus
Andreas Untergasser, Harm Nijveen, Xiangyu Rao, Ton Bisseling, René Geurts, and Jack A.M. Leunissen: **Primer3Plus, an enhanced web interface to Primer3** Nucleic Acids Research 2007 35: W71-W74; doi:10.1093/nar/gkm306

### Acknowledgments of Primer3Plus
We thank Gerben Bijl for extensive beta-testing.

## Primer3
### Primer3 - Download Primer3 Program and Source Code
[Primer3 source code](http://sourceforge.net/projects/primer3/) is available from SourceForge.

### Primer3 - Copyright Notice and Disclaimer
Copyright (c) 1996,1997,1998,1999,2000,2001,2004,2006
Whitehead Institute for Biomedical Research, [Steve Rozen](http://jura.wi.mit.edu/rozen/), and Helen Skaletsky
All rights reserved.

```
Redistribution and use in source and binary forms, with or without
modification, are permitted provided that the following conditions are
met:

   * Redistributions of source code must retain the above copyright
notice, this list of conditions and the following disclaimer.
   * Redistributions in binary form must reproduce the above
copyright notice, this list of conditions and the following disclaimer
in the documentation and/or other materials provided with the
distribution.
   * Neither the names of the copyright holders nor contributors may
be used to endorse or promote products derived from this software
without specific prior written permission.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
"AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
OWNERS OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
```

### Citing Primer3
We request that use of this software be cited in publications as:

[Steve Rozen](http://jura.wi.mit.edu/rozen/) and Helen J. Skaletsky (2000) [Primer3 on the WWW for general users and for biologist programmers.](http://jura.wi.mit.edu/rozen/papers/rozen-and-skaletsky-2000-primer3.pdf) In: Krawetz S, Misener S (eds) *Bioinformatics Methods and Protocols: Methods in Molecular Biology.* Humana Press, Totowa, NJ, pp 365-386.

### Acknowledgments of Primer3
The development of Primer3 and the Primer3 web site was funded by Howard Hughes Medical Institute and by the National Institutes of Health, [National Human Genome Research Institute.](http://www.nhgri.nih.gov/) under grants R01-HG00257 (to David C. Page) and P50-HG00098 (to Eric S. Lander).

We thank [Centerline Software, Inc.](http://www.centerline.com) for use of their TestCenter memory-error, -leak, and test-coverage checker.

Primer3 was a complete re-implementation of an earlier program: Primer 0.5 (*Steve Lincoln, Mark Daly, and Eric S. Lander*). *Lincoln Stein* championed the idea of making Primer3 a software component suitable for high-throughput primer design.
"""


qprimer_about="""
### About qPrimer

[qPrimerDB](https://qprimerdb.biodb.org/) is a comprehensive primer database providing
thermodynamics-based, gene-specific pre-computed qPCR primer pairs across 147 organisms.
It provides batch download of best gene-specific primer pairs as a useful resource for
gene expression analysis.

The dataset loaded in this application is derived from the *Homo sapiens*
[GCF_009914755.1_T2T-CHM13v2.0](https://qprimerdb.biodb.org/downloads) **Best Primers** export.
The published `.xls.zip` archive contains a tab-separated table:

[Homo_sapiens__GCF_009914755.1_T2T-CHM13v2.0.best.primers.xls.zip](https://qprimerdb.biodb.org/tmp/qprimerdb/downloads/Homo_sapiens__GCF_009914755.1_T2T-CHM13v2.0.best.primers.xls.zip)

The shipped application reads two pre-built tables under `data/_qprimer/`:

- `qprimer_db_0604.csv`: 5,151 pairs in 642 mapped genes, used for lookup by gene.
- `qprimer_p3_df.csv`: 1,721 rows, used for the whole-database grid and penalty analysis.

These tables are read-only. The qPrimer tab does not start primer design runs. Missing tables
leave the tab empty. They can be rebuilt from a supplied export with:

- `python -m backend.ingestion_qprimer <export>`
- `python -m tools.qprimer_validation <export>`

The qPrimerDB export and derived tables are third-party data, not project source code.
Citation of the dataset is not a licence grant. Redistribution or publication using these
tables should confirm the terms with qPrimerDB.

### Citing qPrimerDB
If qPrimerDB contributes to your work, please cite:

Kun Lu, Tian Li, Jian He, Wei Chang, Rui Zhang, Miao Liu, Mengna Yu, Yonghai Fan, Jinqi Ma, Wei Sun, Cunmin Qu, Liezhao Liu, Nannan Li, Ying Liang, Rui Wang, Wei Qian, Zhanglin Tang, Xinfu Xu, Bo Lei, Kai Zhang, Jiana Li. **qPrimerDB: A thermodynamics-based gene-specific qPCR primer database for 147 organisms.** Nucleic Acids Research. 2018, 46: D1229-D1236. [PubMed](https://pubmed.ncbi.nlm.nih.gov/28977518/)
"""