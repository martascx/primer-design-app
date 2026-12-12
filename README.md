# Primer Design Tool

A Python and Shiny application for **gene and exon primer design**, for the
**downstream analysis of primer pairs** and for the **validation of a design
against a previously designed primer set**. Primer design itself is delegated to
[Primer3](https://primer3.org/) through the `primer3-py` binding; the project
supplies the layers around it, namely the retrieval of the reference data, the
management of the design parameters, the presentation of the results, the
integration with the external platforms used for downstream analysis, and the
validation of a design against an existing set.

Two interfaces expose the same backend:

- **Web application** (Shiny): the three design tasks, the results of a design,
  the links to the external platforms and a qPrimer dataset browser.
- **Command line**: every backend module runs on its own, per gene and exon or in
  batch, so that a design or a validation can be scripted.

This application was developed by Marta Carvalho as part of the Master's thesis
**Development of a Web App for Laboratory Primer Design**, completed within the
Master's in Clinical Bioinformatics (Genome specialization) at the University of Aveiro.

The initial port of Primer3 to Shiny for Python was created by Alberto Pessoa
in [Primer3-Shiny](https://github.com/pessoa-am/Primer3-Shiny). This project
extends and develops that foundation for laboratory primer design and validation.

## Design tasks

| Task | Input | What it does |
|---|---|---|
| Primer Design with Variant | HGVS `c.` variant and RefSeq accession | Resolves the variant through Mutalyzer to a gene and an exon, and designs primers around it. Default task. |
| General Primer Design | Gene and exon, optionally an exon portion and a padding | Designs primer pairs surrounding the exon. |
| Custom Primer Design with FASTA Sequence | A sequence, optionally with coordinates, a RefSeq accession, and target, included or excluded regions | Designs primers on a supplied sequence. |

Two further modes are available on the command line, through `--left_primer` and
`--right_primer` on the design command: **fix one primer** and design the other,
or supply **both primers** to obtain their parameters and to design new pairs
around the region that they delimit.

## Project architecture

```
primer_design_tool/
├── README.md
├── LICENSE                     # AGPL-3.0 (project)
├── COPYING-GPL3                # GPL-3.0 (Primer3-derived modules)
├── THIRD-PARTY-NOTICES         # upstream Primer3 and Primer3Plus notices
├── environment.yml
├── Dockerfile                  # conda-based image, serves on :8000
├── docker-compose.yml          # single service, mounts ./data
├── app/
│   ├── primer_app.py           # Shiny server, form, results, qPrimer tab
│   ├── icons.py
│   ├── helper/                 # tooltips, help text, about text, rendering helpers
│   └── pages/                  # help.py, about.py (mounted Starlette applications)
├── backend/
│   ├── data_retrieval.py       # genome cache, NCBI and Mutalyzer retrieval, exon tiling
│   ├── primers.py              # Primer3 design, coordinates, files for downstream analysis
│   ├── validation.py           # primer-set validation, penalty comparison
│   ├── misprime_libs.py        # Primer3 mispriming libraries
│   └── ingestion_common.py / ingestion_qprimer.py   # canonical schema and ingestion
├── tools/
│   ├── melting.py              # thermodynamics and recommendation of the DMSO mix
│   ├── batch_validation.py     # batch validation over the folders of the genes
│   └── qprimer_validation.py   # qPrimer workbook to comparison CSV
├── documentation.ipynb         # developer documentation
├── primer_retrieval.ipynb      # quick start guide
└── (bundled MIT dependencies)
    ├── log/                    # shared logger used by every module
    ├── hgnc/                   # HGNC symbol <-> ID mapper (reference data cache)
    ├── biomart/                # BioMart MANE + clinical transcript fetcher
    └── panelapp/               # PanelApp panel downloader
```

`log`, `hgnc`, `biomart` and `panelapp` are bundled copies of the platform
components this project depends on; each ships its own MIT `LICENSE`.

## Installation

```bash
conda env create -f environment.yml
conda activate primer_design_tool
```

The project is deliberately **not** pip-installable: `backend`, `app` and
`tools` resolve from the working directory, so run every command from the
repository root.

## Running the web application

```bash
python -m shiny run app/primer_app.py --port 8147 --reload
```

| Path | Content |
|---|---|
| `/PrimerTool` | The design application (redirected from `/`). |
| `/Help` | In-app help, rendered from `app/helper/sh_help.py`. |
| `/About` | About page. |

The application has two top-level tabs:

- **Design Primers**: the three design tasks, with the Main, Primer Parameters
  and Advanced Settings panels and a Results tab for each run.
- **qPrimer**: read-only browsers over a qPrimer primer dataset, namely the
  whole-database grid, the lookup by gene and the exploratory analysis of the
  penalty values.

The qPrimer tab only **reads** tables that were produced beforehand, which live
in `data/_qprimer/`; it never starts a design run. When a table is absent the tab
renders empty and names the command that produces it.

### Docker

```bash
docker compose up --build
```

The application is then served at http://localhost:8000.

The image uses the same `environment.yml` conda environment as a local
installation and runs `python -m shiny run app/primer_app.py` from the repository
root. It mounts `./data`, so that every artifact produced at run time persists on
the host in a single directory:

| Path under `data/` | Content |
|---|---|
| `hg38_<date>.json` | genome cache (ships with the image, and the mount takes precedence) |
| `<GENE>/` | per-gene FASTA files, primer JSON files and melting curves |
| `_qprimer/` | qPrimer dataset tables |
| `logs/` | application log file |
| `hgnc/`, `biomart/`, `panelapp/` | reference caches created by a genome rebuild |

To serve the application on a different host port, change the mapping in
`docker-compose.yml`:

```yaml
ports:
  - "8080:8000"
```

Files under `data/` are written by the user of the container, so on Linux a
folder that has to be removed from the host is removed through a container:

```bash
docker run --rm -v "$PWD/data:/d" alpine rm -rf /d/<GENE>
```

## Genome cache

Gene and exon coordinates come from a dated JSON cache,
`data/hg38_<YYYY-MM-DD>.json`. **A ready-to-use cache ships with the project** as
`data/hg38_2026-11-25.json`, with 19 302 genes, so that a fresh clone can design
primers without network access.

To rebuild or refresh the cache, which needs network access and takes several
minutes:

```bash
python -m backend.data_retrieval build-genome
```

The same rebuild happens automatically when the cache is absent or older than
seven days, so with network access it is usually enough to start the application.
Set `PRIMER_DATA_DIR` to point at a different data directory.

The bundled `biomart` package also needs the HGNC reference data on the first
build, which it downloads and caches itself. The PanelApp and ClinGen gene sets are
fetched at the same time; `python -m panelapp.pa_panels --country UK` refreshes
the PanelApp set on its own.

## Command-line usage

All commands run from the repository root as `python -m <module>`, and every
entry point answers `--help`.

| Command | Purpose |
|---|---|
| `python -m backend.primers design --gene G --exon N` | General design for a gene and an exon; writes the files for downstream analysis. `--left_primer` and `--right_primer` fix a primer. |
| `python -m backend.primers design-variant --variant "c.2929C>T" --refseq NM_001379291.1` | Resolves a variant through Mutalyzer and designs around it. |
| `python -m backend.primers design-fasta [--example \| --fasta SEQ]` | Designs on a supplied sequence; `--coordinates`, `--refseq` and `--reverse_strand` enable the annotation and the links. |
| `python -m backend.data_retrieval build-genome` | Builds or refreshes the genome cache from BioMart; `--force` rebuilds regardless of age. |
| `python -m backend.data_retrieval obtain-fasta --gene G --exon N` | Retrieves the FASTA window of one exon. |
| `python -m backend.data_retrieval obtain-gene-fasta --gene G` | Retrieves the FASTA sequence of a whole gene. |
| `python -m backend.validation --gene G --exon N` | Validates the stored primer set of a gene and an exon against a new design. |
| `python -m tools.melting --gene G --exon N` | Melting temperatures and curves, with the recommendation of the DMSO mix. |
| `python -m tools.batch_validation` | Batch validation over the folders of the genes. |
| `python -m backend.ingestion_qprimer <export>` | Writes `data/_qprimer/qprimer_db_0604.csv` from the published qPrimer export; `--output` changes the destination. |
| `python -m tools.qprimer_validation <export>` | Validates the same export and writes `data/_qprimer/qprimer_p3_df.csv`; `--output` changes the destination. |
| `python -m panelapp.pa_panels --country UK` | Downloads the PanelApp panels used by the clinical transcript build. |

Every design command accepts `--primer_*` overrides for the minimum, optimum and
maximum size, the melting temperature, the GC content and the number of pairs
returned, as well as `--trim_utr` and `--no-trim_utr`, `--padding` and
`--mispriming_library {NONE,HUMAN,RODENT_AND_SIMPLE,RODENT,DROSOPHILA}`. The
defaults come from the constants of the modules, namely `PRIMER_ARGS`,
`SCRIPT_ARGS` and `SEQUENCE_ARGS` in `backend/primers.py` and
`DATA_RETRIEVAL_ARGS` in `backend/data_retrieval.py`, which are also the single
source of the web form.

The two qPrimer commands that rebuild the shipped tables take a long time, and
both should run unattended rather than in an interactive shell. Building
`qprimer_db_0604.csv` fetches the FASTA of every gene it maps, one request per
gene, and then locates the covered exon of each pair; the FASTA is cached in
`data/<GENE>/`, so a second run reuses it. Building `qprimer_p3_df.csv` re-designs
every pair with Primer3 and converts the coordinates of each pair through
Mutalyzer, one round trip per pair, over the 6 813 `NM_` pairs of the archive.
Each command writes its table only at the end, so an interrupted run leaves the
shipped tables untouched.

## Data directory (`data/`)

`data/` holds the shipped reference artifacts plus **all** runtime output:
per-gene results, the application logs, and the reference caches downloaded by
the bundled components. Its root can be overridden with the `PRIMER_DATA_DIR`
environment variable (default: `<repo>/data`); the component caches have their
own optional overrides (`HGNC_DATA_DIR`, `BIOMART_DATA_DIR`,
`BIOMART_CACHE_DIR`, `PANELAPP_DATA_DIR`, `PRIMER_LOG_DIR`), each defaulting
under the same `data/` root.

| Artifact | Producer | Shipped? |
|---|---|---|
| `hg38_<date>.json` | `python -m backend.data_retrieval build-genome` (BioMart) | **Yes**: `hg38_2026-11-25.json`, with 19 302 genes. Rebuilt automatically when older than seven days. |
| `_qprimer/qprimer_db_0604.csv` | `python -m backend.ingestion_qprimer <export>` | **Yes**: 5 151 pairs in 642 genes, which drives the browser by gene. |
| `_qprimer/qprimer_p3_df.csv` | `python -m tools.qprimer_validation <export>` | **Yes**: 1 721 rows, which drive the database grid and its exploratory analysis. |
| `<GENE>/` folders | design runs / retrieval commands | No: created on demand. |
| `logs/` | `log/shared_log.py` | No: created on the first log entry. |
| `hgnc/`, `biomart/`, `panelapp/` | bundled MIT components | No: created on the first genome build or panel download. |

Both qPrimer tables derive from the qPrimerDB entry for *Homo sapiens*
`GCF_009914755.1_T2T-CHM13v2.0`, Best Primers. The dataset is published on the
[downloads page](https://qprimerdb.biodb.org/downloads); the current file is
[`Homo_sapiens__GCF_009914755.1_T2T-CHM13v2.0.best.primers.xls.zip`](https://qprimerdb.biodb.org/tmp/qprimerdb/downloads/Homo_sapiens__GCF_009914755.1_T2T-CHM13v2.0.best.primers.xls.zip).
It is a tab-separated table despite the `.xls` name, and holds 10 237 primer
pairs; the shipped `qprimer_db_0604.csv` is the subset whose genes could be
mapped, 5 151 pairs in 642 genes. See the in-app qPrimer → About tab for the
citation.

Per-gene **validation** commands read a primer workbook from the gene folder
(`data/<GENE>/*.xlsx`); the sheet layout expected by `backend.validation` is
described in `documentation.ipynb`, together with the columns that the validation
reads (`Primer Pair Name`, `Exons`, `PCR Condition Sanger`, `Primer Forward` and
`Primer Reverse`).


## Design behaviour worth knowing

- **M13 sequencing tails** are implemented as native Primer3
  `SEQUENCE_OVERHANG_*` arguments (checkbox in the application; the command line
  exposes the opt-out `--no-m13_tails`). Tails are enabled by default. The
  results report the amplicon size and the tail-inclusive size separately, and
  the external links always use the plain primer.
- **Mispriming libraries**, with HUMAN as the default, are shared by the
  application and by every command through `MISPRIME_LIBS`.
- **`trim_utr` is enabled by default** and **padding defaults to 500**, so a
  design covers the coding exons and the splice-site regions. Both are adjusted
  per run.
- **Coordinates**: the genomic coordinates, the HGVS transcript positions and the
  windows used by the external links (Primer-BLAST, gnomAD, UCSC) are computed
  from the design. The `REVERSE_STRAND` checkbox, and the corresponding flag,
  set the orientation of a custom FASTA input whose coordinates carry no strand
  marker.
- **The recommended DMSO mix** of a pair comes from
  `tools.melting.recommend_dmso_mix`, which calculates the melting temperature by
  nearest-neighbour thermodynamics under the buffer conditions of the assay and
  applies a decrease of 0.75 °C per percentage of DMSO.

## Design decisions

Three decisions shape the structure of the project.

The parameters of a design are defined once, in the backend constants, and are
read both by the command line and by the web form. A parameter therefore cannot
differ between the two interfaces, and a default that is changed for the
laboratory is changed in one place.

The analytical work is kept out of the interface. Design, validation and
thermodynamics live in `backend` and `tools`, each with its own command line, and
the interface calls them. A design can thus be reproduced from a script or from a
batch run without the interface, and a batch failure is investigated with the
same code that produced it.

The reference annotation is a dated cache rather than a live query. A design can
be reproduced with the annotation that was current when it was made, an outdated
cache is recognised and rebuilt, and a run that cannot refresh the cache falls
back to the cache already on disk instead of stopping.

## Licensing

### Project

Copyright (C) 2023-2026 Alberto Pessoa <pessoa.am@gmail.com>  
Copyright (C) 2026 Marta Carvalho <martasc@ua.pt>

The original code of this project is distributed under the **GNU Affero General
Public License v3.0 or later** (see `LICENSE`).

A small number of files contain material derived from Primer3Plus and Primer3 and
are distributed under the **GNU General Public License v3.0 or later** (see
`COPYING-GPL3` for the licence and `THIRD-PARTY-NOTICES` for the upstream
notices). The material incorporated is GPL-2.0-or-later, which permits
distribution here under version 3. Each of these files states its provenance in
its header:

- `app/helper/helper.py`, for the Primer3Plus layout and the formatting of
  libprimer3 output
- `app/helper/sh_about.py`, for the Primer3 and Primer3Plus notices, reproduced
  verbatim
- `app/helper/sh_args.py`, for the parameter definitions and help text of Primer3
  and Primer3Plus
- `app/helper/sh_help.py`, for the help text of Primer3 and Primer3Plus
- `backend/misprime_libs.py`, for the mispriming libraries of Primer3Plus

The remaining project-authored modules contain original work and are distributed
under the AGPL-3.0-or-later.

The GPL-3.0-or-later files retain their applicable licensing terms and are not
relicensed under the AGPL. Redistribution of the project, including any combined
work containing these files, must comply with the applicable GPL and AGPL
requirements.

Third-party notices for Primer3 and Primer3Plus are reproduced on the in-app Help
page and in `THIRD-PARTY-NOTICES`.

### Bundled components (MIT)

The following components are bundled under their original MIT licence, and each
ships its own `LICENSE`:

- `log/`
- `hgnc/`
- `panelapp/`
- `biomart/`, which includes a minimal fork of apybiomart

### Reference data

The files under `data/` that were not produced by this project are third-party
datasets, not original source code, and remain subject to the terms of their
providers:

| Data | Source | Version |
|---|---|---|
| genome cache (`data/hg38_2026-11-25.json`) | Ensembl BioMart, MANE and clinical transcripts | built 2026-11-25 |
| qPrimer tables (`data/_qprimer/`) | qPrimerDB, *Homo sapiens* best-primer export | `GCF_009914755.1_T2T-CHM13v2.0` |

The citation of a dataset is not a grant of permission to redistribute it. The
qPrimer tables were obtained from the public qPrimerDB download and are
redistributed unchanged, together with a comparison derived from them; they are
not covered by the licence of this project. The qPrimerDB download page states no
explicit licence, so anyone intending to redistribute or publish work that
includes these tables should confirm the terms with qPrimerDB first. The genome
cache is subject in the same way to the Ensembl and NCBI data-use policies.

Neither dataset is required in order to build or run the application. The genome
cache is rebuilt with `python -m backend.data_retrieval build-genome`, which
fetches the annotation directly, and the qPrimer comparison is regenerated with
`python -m tools.qprimer_validation` from a workbook that you supply. Removing
`data/_qprimer/` leaves the application working, with the qPrimer tab empty.
