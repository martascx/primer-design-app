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

"""Primer design web application.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Shiny app with three tasks (gene/exon design, variant-driven design and a custom
FASTA sequence), plus a qPrimer dataset browser.

**Original change log:**

- Added button to copy text for SNPCheck, Bisearch and uMelt platforms
- Output now equal to Primer3Plus.
- Added recommended DMSO mix according to amplicon formed by primer pairs
- Support added for large exons
- Improved GnomAD integration
- Fixed bugs with genes on chromosomes X and Y
- UI changes due to 'Exon Portion' button being added.
"""

from shiny import App, ui, render, reactive
from shinywidgets import output_widget, render_widget
from backend.data_retrieval import (
    DATA_DIR, GENE_META_KEYS, obtain_fasta, get_exons, obtain_gene,
    get_transcript, exon_length, load_json,
)
from backend.primers import (
    generate_json, save_primers, primers_dataframe,
    fasta_primers, variant_search, input_coordinates, parse_region_spec,
    primer_genomic_windows, MISPRIME_LIBS, PRIMER_ARGS, SEQUENCE_ARGS,
    SCRIPT_ARGS, M13_OVERHANG_ARGS, MISPRIME_LIB_DEFAULT,
    EXAMPLE_VALUES_PRIMERS, EXAMPLE_VALUES_FASTA, EXAMPLE_VALUES_VARIANTS,
)
from tools.melting import recommend_dmso_mix
from app.helper.sh_about import qprimer_about
from app.helper.sh_args import sh_args, table_th, table_salt
from app.helper.helper import COLORS, wrap_fasta_html, draw_dimer, draw_hairpin #sequence_block not found
from backend.data_retrieval import parse_sequence_description
from app.pages.help import app as help_app
from app.pages.about import app as about_app
from log import shared_log
from app.icons import question_circle_fill, copy_button
import pandas as pd
import numpy as np
import threading
import shinyswatch
import re
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from starlette.applications import Starlette
from starlette.routing import Mount, Route
from starlette.responses import RedirectResponse
import plotly.express as px
import plotly.graph_objects as go
import matplotlib.pyplot as plt
import seaborn as sns
import ptitprince as pt #necessary for half-violin plots
from functools import lru_cache

QPRIMER_DATASET_DIR = DATA_DIR / '_qprimer'

# {gene: 'GENE (NM_xxxxx)'}: values stay bare symbols, only the label carries
# the transcript get_exons also picks.
GENE_CACHE = {}

# 'idle' -> 'loading' -> 'ready' | 'failed': drives the loading feedback only.
_GENOME_LOAD_STATE = 'idle'

_GENOME_LOAD_LOCK = threading.Lock()

TITLE = "Primer Design Tool"

NS = "primer-design"

PLOT_COLORS = ["#8D1313", "#FFD308"]

SHIFT = 0.1


def label_tooltip(key, label=None):
    """
    Create UI label with tooltip from sh_args metadata.
    Displays question circle icon with help text on hover.
    """
    if key not in sh_args:
        return label or key
    
    arg_info = sh_args[key]
    display_label = label or arg_info.get('label', key)
    help_text = arg_info.get('help', '')
    
    if help_text:
        return ui.tooltip(
            ui.markdown(display_label + ' ' + question_circle_fill),
            help_text,
            placement='right',
        )
    else:
        return ui.span(display_label)

def get_genes(data_dir):
    """
    Build the gene selectize choices from a genome JSON file.

    One load_json feeds both the gene list and the transcript shown next to
    it, so the label can never drift from the transcript get_exons picks
    (the first RefSeq key carrying exons).

    Args:
        data_dir (Path): BASE data directory holding the genome JSON.

    Returns:
        dict[str, str]: Ordered {gene: 'GENE (NM_xxxxx)'} mapping. The value
            is the bare gene symbol; the transcript is label-only, and is
            omitted when the gene has no annotated transcript.
    """
    shared_log.logger.info("Getting gene data.")

    data = load_json(data_dir=data_dir)

    genes = {}
    for gene, record in data.items():
        transcript = next(
            (key for key, value in record.items()
             if key not in GENE_META_KEYS
             and isinstance(value, list) and value and value[0].get('exons')),
            None)
        genes[gene] = f"{gene} ({transcript})" if transcript else gene

    return genes

def _start_gene_cache_load():
    """Start the one process-wide background gene-cache build, then return.

    Called from server(); the 'loading' -> 'ready'/'failed' transition on
    _GENOME_LOAD_STATE is what drives the loading banner. Repeated calls (one
    per Shiny session) are no-ops, so a second browser tab never re-parses the
    27 MB genome JSON.

    A failed genome refresh is not retried here: load_json() already falls back
    to the newest existing file when its own rebuild attempt fails, so the only
    failure this can still see is "no genome file at all".
    """
    global _GENOME_LOAD_STATE

    with _GENOME_LOAD_LOCK:
        if _GENOME_LOAD_STATE != 'idle':
            return
        _GENOME_LOAD_STATE = 'loading'

    def _build():
        global GENE_CACHE, _GENOME_LOAD_STATE
        try:
            GENE_CACHE = get_genes(data_dir=DATA_DIR)
        except Exception as exc:
            shared_log.logger.warning(f"Gene cache build failed ({exc}).")
        with _GENOME_LOAD_LOCK:
            _GENOME_LOAD_STATE = 'ready' if GENE_CACHE else 'failed'

    threading.Thread(target=_build, name="gene-cache-load", daemon=True).start()

def _exon_part_choices(gene, trim_utr, padding, exon, data_dir=DATA_DIR):
    """c.-coordinate portion choices for one exon, for the dropdown.

    Thin UI shim over the backend tiling: converts data_retrieval.exon_length
    (start, end) tuples into the 'c.<start>_<end>' strings the selectize
    displays, with the app-only 'N/A' fallback when the exon is not part of
    the gene (e.g. stale selection after switching genes).
    """
    if not exon:
        return []
    try:
        chunks = exon_length(gene, exon, trim_utr=trim_utr,
                             padding=padding, data_dir=data_dir)
    except Exception:
        return []
    if not chunks:
        return ['N/A']
    return [f'c.{start}_{end}' for start, end in chunks]

# Every rendered input and its default, keyed by input id, derived from the
# same backend constants as the widgets so reset and initial state agree.
_FORM_DEFAULTS = {**PRIMER_ARGS, **SEQUENCE_ARGS, **SCRIPT_ARGS,
                  'PRIMER_MISPRIMING_LIBRARY': MISPRIME_LIB_DEFAULT,
                  'variant': '', 'variant_refseq': '', 'coordinates': '',
                  'refseq': '', 'seq_id': ''}

# The padding fields share one default but are separate widgets.
_FORM_DEFAULTS['padding_variant'] = SCRIPT_ARGS['padding']

page_primers = ui.page_fluid(

    ui.row(
        ui.layout_columns(
            ui.input_selectize(
                'task',
                label='Task:',
                choices=[
                    'Primer Design with Variant',
                    'General Primer Design',
                    'Custom Primer Design with FASTA Sequence'
                ]
            ),
            ui.row(
            ui.column(6,
                      ui.div(style="height: 2em;"),
            ),
            ui.column(2,
            ui.div(style="height: 2em;"),
            ui.input_action_button("reset_form", "Reset Form", width="100%"),
            ),
            ui.column(2,
            ui.div(style="height: 2em;"),
            ui.input_action_button("load_example_primers", "Load Example", width="100%"),
            ),
            ui.column(2,
            ui.div(style="height: 2em;"),
            ui.input_action_button("primer3", "Get Primers", width="100%"),
            ),
            ),
            col_widths=[3,9]
        )
    ),

    ui.output_ui('primers_tabs_container'),

    # Static markup on purpose: it must show before the websocket connects.
    # Last child, so removing it never shifts anything above it.
    ui.div(
        ui.tags.img(src="https://usagif.com/wp-content/uploads/loading-58.gif",
                    style="width:24px; vertical-align:middle; margin-right:8px;"),
        "Loading gene list...",
        id="geneloading_banner",
        style="display: flex; align-items: center; gap: 0.6em;"
               " padding: 0.6em; margin: 0.5em 0; font-size: 0.9em;"
               " color: #6c757d;",
    ),
)


page_qprimers = ui.page_fluid(
    ui.navset_card_tab(
        ui.nav_panel('View Database', 
                    ui.card(
                    ui.h6("Compare primers between qPrimer and with the optimization algorithm."),
                    ui.column(12,
                                ui.row(
                                    ui.layout_columns(
                                        ui.card(ui.output_data_frame("summary_qprimer")),
                                        col_widths=[12])),
                                    )
                    ),
        ),

        ui.nav_panel('View Primers by Gene',
                    ui.card(
                    ui.h6("View qPrimer-database primer pairs for one gene."),
                    ui.column(12,
                                ui.row(
                                    ui.layout_columns(
                                        ui.input_text(id="gene_qprimer", label="Gene", placeholder="e.g.: BRCA2"),
                                        ui.input_action_button(id='qprimers_gene', label='View Primers'),
                                        col_widths=[9,3])),
                                    ),
                    ui.output_ui('qprimer_gene_message'),
                    ui.output_data_frame("qprimer_gene_table"),
                    )
        ),

        ui.nav_panel("Database EDA", 
                     ui.layout_columns(
                         ui.h4('Scatter plot'),
                         ui.p('If below the Comparison line, primer pair benefited from algorithm optimization.'),
                         ui.card(output_widget('scatter_plot')),
                         ui.h4('Half-violin Plot and Boxplot'),
                         ui.card(ui.output_plot('half_violin_plot')),
                         ui.h4('Histogram of Distribution of Penalty Value Gaps'),
                         ui.card(ui.output_plot('histogram')),
                         col_widths=[12,12,12]
                     )
        ),
        
        ui.nav_panel("About", 
                     ui.div(
                        ui.markdown(qprimer_about),
                        id="about"
                        )
        ),
        
    )
)



app_ui = ui.page_fluid(

    ui.tags.script("""
    async function copyText(text) {
        await navigator.clipboard.writeText(text);
    }
    """),

    ui.tags.head(
        ui.tags.base(target="_blank"),
        ui.tags.style("""
            /* force vertical scrollbar */
            body { overflow-y: scroll; }
            /* link text color for card-header class*/
            .card-header a { color: #FFF; text-decoration: none; !important; }
            /* remove width from th elements in dataframes to allow for better responsiveness */
            th { width: auto !important; }
            /* tooltip styling */
            p[data-bs-toggle="tooltip"] { display: flex; justify-content: space-between; align-items: center; max-width: 300px; }
            .control-label { width: 100%; }
            /* the custom-FASTA sequence box fills its column */
            .sequence-fill { display: flex; flex-direction: column; height: 100%; }
            /* width:100% is required: shiny's .shiny-input-container defaults to
               a fixed 300px, and bslib's own width:100% rule only targets direct
               children of the grid, which the wrapper now sits in front of. */
            .sequence-fill > .shiny-input-container { flex: 1 1 auto; display: flex; flex-direction: column; width: 100%; }
            .sequence-fill > .shiny-input-container > .form-control { flex: 1 1 auto; resize: vertical; }
        """)
    ),

    ui.div({"style":"padding: 20px;"},

    ui.panel_title(title=ui.span("Primer Design Tool", style="font-weight:bold; color: #E95420; font-size: 30px"),
                window_title="Primer Design Tool"),
    ),

    ui.navset_card_tab(
        ui.nav_panel("Design Primers", page_primers),
        ui.nav_panel("qPrimer", page_qprimers),
        ui.nav_spacer(),
        ui.nav_control(ui.a("Help", href='/Help', target="_blank")),
        ui.nav_control(ui.a("About", href='/About', target='_blank'))
    ),

    theme=shinyswatch.get_theme("united")
)

def server(input, output, session):
    """Shiny server: wires the form, the design run and every results render.

    One background thread builds the gene cache; everything else is per-session.
    """
    # Start the one process-wide background gene-cache build. Non-blocking: the
    # form renders immediately and picks the choices up when they arrive.
    _start_gene_cache_load()

    progression = ui.tags.img(src="https://usagif.com/wp-content/uploads/loading-58.gif",
                              style="width:40px; vertical-align:middle; margin-right:8px;")
    # Defaults come from the backend constants (see _FORM_DEFAULTS).
    current_task = reactive.Value('Primer Design with Variant')

    # -----------------------------
    # STATE
    # -----------------------------
    index = reactive.Value(0)
    primer_df = reactive.Value(None)
    primer_statistics = reactive.Value(None)
    primer_links = reactive.Value(None)
    sequence = reactive.Value(None)
    id = reactive.Value(None)
    fasta_coords = reactive.Value({'target': None, 'excluded_region': None})
    task_gene = reactive.Value(None)
    task_exon = reactive.Value(None)
    task_exon_part = reactive.Value(None)
    variant_coordinates = reactive.Value(None)
    variant_coordinates_start = reactive.Value(None)
    input_variant = reactive.Value(None)

    def _clear_design_state():
        """Drop the current results so nothing stale can be shown.

        Clears the results frame plus every cached artefact the result renders
        read (statistics, links, sequence, description and the FASTA/variant
        coordinates). primer_df is what the Results-tab effect keys on, so
        clearing it also removes the tab.
        """
        index.set(0)
        primer_df.set(None)
        primer_statistics.set(None)
        primer_links.set(None)
        sequence.set(None)
        id.set(None)
        fasta_coords.set({'target': None, 'excluded_region': None})
        variant_coordinates.set(None)
        variant_coordinates_start.set(None)

    def _reset_form():
        """Put every rendered input back to its starting value.

        The selectize chain is set explicitly rather than left to the
        gene -> exon -> exon_part effects: they only react to *changes*, so on
        a task switch (where the widget ids are re-created with no value) they
        would leave the dependants empty. Selecting the first gene, its first
        exon and that exon's first portion is exactly what the form shows on a
        cold start.
        """
        for field_id, value in _FORM_DEFAULTS.items():
            if field_id in ('gene', 'exon', 'exon_part'):
                continue  # handled below, with choices
            try:
                session.send_input_message(field_id, {"value": value})
            except Exception:
                pass  # input not rendered for the current task

        if not GENE_CACHE:
            return
        # selected-only: re-sending the ~600 KB choices made a reset take seconds.
        gene = next(iter(GENE_CACHE))
        ui.update_selectize('gene', selected=gene)
        trim_utr = SCRIPT_ARGS['trim_utr']
        padding = SCRIPT_ARGS['padding']
        try:
            exons = get_exons(input_gene=gene, trim_utr=trim_utr,
                              padding=padding, data_dir=DATA_DIR)
            exon_list = sorted(exon['number'] for exon in exons)
        except Exception:
            exon_list = []
        first_exon = exon_list[0] if exon_list else None
        if first_exon is None:
            ui.update_selectize('exon', choices=[])
            ui.update_selectize('exon_part', choices=[])
            ui.update_navset('primers_navset', selected='Main')
            return
        ui.update_selectize('exon', choices=exon_list,
                            selected=str(first_exon))
        parts = _exon_part_choices(gene, trim_utr, padding, first_exon,
                                   data_dir=DATA_DIR)
        ui.update_selectize('exon_part', choices=parts,
                            selected=parts[0] if parts else None)
        ui.update_navset('primers_navset', selected='Main')

    @lru_cache(maxsize=None)
    def _qprimer_penalties_cached():
        return _build_qprimer_penalties()

    def helper_qprimer():
        """Processed qPrimer penalty table, cached non-reactively."""
        return _qprimer_penalties_cached()

    def _build_qprimer_penalties():
        """Read the recorded qPrimer comparison table; never runs a design pass.

        The table is produced OFFLINE by ``tools.qprimer_validation``. The lab
        side arrives as 'Forward/Reverse Primer Penalty (In Database)' with the
        current pipeline naming, or in the legacy positional layout (5/6 = lab
        penalties, 9/10 = Primer3); both are supported so an existing CSV never
        has to be regenerated.

        Returns:
            pd.DataFrame: pair penalties plus the Gap (positive = redesign
            better), or an empty frame when the table is absent.
        """
        from backend.ingestion_common import add_pair_penalty_columns

        table_path = QPRIMER_DATASET_DIR / 'qprimer_p3_df.csv'
        if not table_path.is_file():
            shared_log.logger.warning(
                f"qPrimer comparison table not found at {table_path}; the "
                "qPrimer pages will be empty.")
            return pd.DataFrame()

        df = pd.read_csv(table_path)

        if {'Forward Primer Penalty (In Database)',
            'Reverse Primer Penalty (In Database)'}.issubset(df.columns):
            # NEW pipeline naming (validate_primer_set output): pair-level
            # penalty columns come from the shared backend aggregation
            qprimer_df = add_pair_penalty_columns(df, drop_source=True)
            # Collapse qPrimer's sliding-window variants (same pair, 1-2 base shift).
            qprimer_df = qprimer_df.drop_duplicates(
                subset=['Genes', 'RefSeq', 'Exons',
                        'Pair Penalty Value (qPrimer)',
                        'Pair Penalty Value (Primer3)'], keep='first')
            qprimer_df = qprimer_df.dropna()
            return qprimer_df.round(3)
        # legacy layout (positional): 5/6 = db penalties, 9/10 = Primer3
        fw_db = df.iloc[:, 5]
        rv_db = df.iloc[:, 6]
        db = fw_db + rv_db

        fw_p3 = df.iloc[:, 9]
        rv_p3 = df.iloc[:, 10]
        p3 = fw_p3 + rv_p3

        penalty_df = pd.concat(objs=(df.iloc[:, 0:7], db, df.iloc[:, 7:], p3), axis=1)
        penalty_df = penalty_df.rename(columns={
            0: 'Pair Penalty Value (qPrimer)',
            1: 'Pair Penalty Value (Primer3)',
        })
        difference = penalty_df.iloc[:, 5] - penalty_df.iloc[:, 10]

        differences = pd.Series(list(difference), copy=False, name='Gap')

        qprimer_df = (pd.concat(objs=(penalty_df, differences), axis=1))
        # collapse qPrimer sliding-window primer variants (same gene/RefSeq,
        # penalties and Primer3 output, primer differing by 1-2 bases)
        qprimer_df = qprimer_df.drop_duplicates(
            subset=['Genes', 'RefSeq', 'Exons',
                    'Pair Penalty Value (qPrimer)',
                    'Pair Penalty Value (Primer3)'], keep='first')
        qprimer_df = qprimer_df.dropna()
        return qprimer_df.round(3)

    @render.data_frame
    def summary_qprimer():
        return render.DataGrid(helper_qprimer(), filters=True, selection_mode="rows")

    @render_widget
    def scatter_plot():
        qprimer_df = helper_qprimer()
        if qprimer_df.empty:
            return go.Figure()

        max_val=max([qprimer_df['Pair Penalty Value (qPrimer)'].max(), qprimer_df['Pair Penalty Value (Primer3)'].max()])

        fig=px.scatter(
            qprimer_df,
            x='Pair Penalty Value (qPrimer)',
            y='Pair Penalty Value (Primer3)',
            hover_name='Genes'
        )
        fig.update_traces(marker=dict(color='rgba(152, 0, 0, .8)'))

        fig.add_trace(
            go.Scatter(
            x=[0, max_val],
            y=[0, max_val] ,
            mode='lines',
            name='Comparison',
            marker_color='black'
            )
        )
        return fig

    @render.plot
    def histogram():
        qprimer_df = helper_qprimer()
        if qprimer_df.empty:
            return plt.figure()

        ax = sns.histplot(qprimer_df['Gap'], bins=50, kde=True, color=PLOT_COLORS[0])

        ax.set(xlabel='Gap Between Primer Pair Penalties', ylabel='Count', title='Distribution of Gaps between Primer Pairs')

        return(ax)

    @render.plot
    def half_violin_plot():
        penalty_df_qprimer = helper_qprimer()
        if penalty_df_qprimer.empty:
            return plt.figure()

        df_melted_qprimer=penalty_df_qprimer.melt(value_vars=['Pair Penalty Value (qPrimer)', 'Pair Penalty Value (Primer3)'], var_name="method", value_name='penalty')

        #method essentially transforms your data from long to wide format.

        ## half-violin plot

        fig, ax = plt.subplots(figsize=(7,6))
        methods= ['Pair Penalty Value (qPrimer)', 'Pair Penalty Value (Primer3)']

        boxplot_data = [
            df_melted_qprimer[df_melted_qprimer['method'] == method]['penalty'].values
            for method in methods
            ]
      
        positions = [0,1]

        # The style of the line that represents the median.
        medianprops = {"linewidth": 1.5, "color": "#a9a9a9", "solid_capstyle": "butt"}
        # The style of the box ... This is also used for the whiskers
        boxprops = {"linewidth": 1.5, "color": "#a9a9a9"}


        pt.half_violinplot(
            x="method", y="penalty", scale = "area", 
            palette=PLOT_COLORS, inner=None, data=df_melted_qprimer, width=1,
            ax=ax
        )

        for i, method in enumerate(methods):
            data = df_melted_qprimer[df_melted_qprimer["method"] == method]
            x = i + np.random.uniform(high=0.2, size=len(data))
            y = data["penalty"]
            ax.scatter(x, y, color=PLOT_COLORS[i], alpha=0.6)

        # Positions are shifted now
        shift = 0.1
        positions = [0 + shift, 1 + shift]

        ax.boxplot(
            boxplot_data, 
            vert=True, 
            positions=positions, 
            manage_ticks=False,
            showfliers = False, # Do not show the outliers beyond the caps.
            showcaps = False,   # Do not show the caps
            medianprops = medianprops,
            whiskerprops = boxprops,
            boxprops = boxprops
        )

        # Finally, add labels and a title
        ax.set_xlabel("Method", fontsize=15)
        ax.set_ylabel("Penalty", fontsize=15)
        ax.set_title("Comparison of Pair Penalty Values per Method", fontsize=18)

        # Change size of tick labels
        ax.tick_params(labelsize=13)

        return(ax)

    # -----------------------------
    # qPrimer: View Primers by Gene (dataset CSV via backend ingestor)
    # -----------------------------
    @output
    @render.ui
    @reactive.event(input.qprimers_gene, ignore_none=True)
    def qprimer_gene_message():
        from backend.ingestion_qprimer import list_dataset_genes
        gene_q = (input.gene_qprimer.get() or '').upper()
        genes = list_dataset_genes(QPRIMER_DATASET_DIR / 'qprimer_db_0604.csv')
        if not genes:
            return ui.p("qPrimer dataset not available.")
        if gene_q not in genes:
            return ui.p(f"Gene '{gene_q}' not found in the qPrimer dataset.")
        return ui.div()

    @render.data_frame
    @reactive.event(input.qprimers_gene, ignore_none=True)
    def qprimer_gene_table():
        from backend.ingestion_qprimer import ingest_dataset_view
        gene_q = (input.gene_qprimer.get() or '').upper()
        df = ingest_dataset_view(QPRIMER_DATASET_DIR / 'qprimer_db_0604.csv', gene=gene_q)
        if df.empty:
            return pd.DataFrame()
        display_cols = ['Gene', 'RefSeq', 'Primer Forward', 'Primer Reverse']
        return df[[c for c in display_cols if c in df.columns]]

    # Per session, not per process: every browser tab needs its own copy of the
    # ~600 KB choice list, and every session must clear its own banner.
    gene_choices_sent = reactive.Value(False)

    @reactive.effect
    @reactive.event(input.task)
    def init_gene_choices():
        """Push the gene choices once per session, then clear the banner.

        Sent once per session (not on every task switch) because the payload is
        ~600 KB; re-sending it on each switch would stall the client.
        """
        if gene_choices_sent.get():
            return

        if GENE_CACHE:
            ui.update_selectize('gene', choices=GENE_CACHE)
            ui.remove_ui("#geneloading_banner")
            gene_choices_sent.set(True)
            return

        if _GENOME_LOAD_STATE == 'failed':
            ui.notification_show("Gene list unavailable - check the logs.",
                                 id="geneloading", duration=None, type="error")
            return

        ui.notification_show(ui.tags.div(progression, "Loading gene list..."),
                             id="geneloading", duration=None, type="message")
        reactive.invalidate_later(1)  # re-check once the build lands

    # Form tabs, rendered ONCE: reads no reactive value, so the form DOM is never
    # rebuilt; gene choices are pushed by init_gene_choices, not embedded.
    @output
    @render.ui
    def primers_tabs_container():
        tabs = [
            ui.nav_panel(
                "Main",
                ui.column(12,
                    ui.panel_conditional(
                        "input.task == 'General Primer Design'",
                        ui.row(
                            ui.layout_columns(
                                ui.div(
                                    label_tooltip("gene"),
                                    ui.input_selectize("gene", None,
                                                       choices=[]),
                                ),
                                ui.div(
                                    label_tooltip("exon"),
                                    ui.input_selectize("exon", None, choices=[]),
                                ),
                                ui.div(
                                    label_tooltip("exon_part"),
                                    ui.input_selectize("exon_part", None, choices=[]),
                                ),
                                ui.div(
                                    label_tooltip("padding"),
                                    ui.input_numeric("padding", None, value=SCRIPT_ARGS["padding"]),
                                ),
                                
                                col_widths=[3,3,3,3]
                            )
                        ),
                    ),
                    ui.panel_conditional(
                        "input.task == 'Primer Design with Variant'",
                        ui.row(
                            ui.layout_columns(
                                ui.div(
                                    label_tooltip("variant_refseq"),
                                    ui.input_text("variant_refseq", label=None, placeholder='NM_004036.5'),
                                ),
                                ui.div(
                                    label_tooltip("variant"),
                                    ui.input_text("variant", label=None, placeholder='c.2656C>T'),
                                ),
                                ui.div(
                                    label_tooltip("padding"),
                                    ui.input_numeric("padding_variant", None, value=SCRIPT_ARGS["padding"]),
                                ),
                                
                                col_widths=[4,4,4]
                            )
                        ),
                    ),
                    ui.panel_conditional(
                        "input.task == 'Custom Primer Design with FASTA Sequence'",
                        ui.TagList(
                            ui.HTML('<div style="text-align:center;font-weight:bold">Note: primer picking is forced in this mode.</div>'),
                            ui.layout_columns(
                                # Left column: the three small fields stacked.
                                ui.div(
                                    ui.input_text("seq_id", label_tooltip("seq_id"), placeholder="e.g.: NC_000012..."),
                                    ui.input_text("coordinates", label_tooltip("coordinates"), placeholder="e.g.: chr1:g.32817794_32816738"),
                                    ui.input_text("refseq", label_tooltip("refseq"), placeholder="e.g.: NM_003680"),
                                    # No strand marker in the coordinates: orientation comes from the checkbox.
                                    ui.input_checkbox("REVERSE_STRAND", label_tooltip("REVERSE_STRAND"),
                                                      value=SCRIPT_ARGS["REVERSE_STRAND"]),
                                ),
                                # Flex wrapper: height="100%" needs a sized parent to fill the column.
                                ui.div(
                                    ui.input_text_area(
                                        "SEQUENCE_TEMPLATE",
                                        label_tooltip("SEQUENCE_TEMPLATE"),
                                        placeholder="Sequence...",
                                        height="100%",
                                    ),
                                    class_="sequence-fill",
                                ),
                                col_widths=[4, 8],
                            ),
                            ui.layout_columns(
                                ui.input_text("SCRIPT_EXCLUDED_REGION", label_tooltip("SCRIPT_EXCLUDED_REGION")),
                                ui.input_text("SCRIPT_TARGET", label_tooltip("SCRIPT_TARGET")),
                                ui.input_text("SCRIPT_INCLUDED_REGION", label_tooltip("SCRIPT_INCLUDED_REGION")),
                                col_widths=[4,4,4]
                            ),
                        )
                    ),
                    ui.row(
                        ui.layout_columns(
                            ui.div(
                                label_tooltip("SEQUENCE_PRIMER"),
                                ui.input_text("SEQUENCE_PRIMER", None),
                            ),
                            ui.div(
                                label_tooltip("SEQUENCE_PRIMER_REVCOMP"),
                                ui.input_text("SEQUENCE_PRIMER_REVCOMP", None),
                            ),
                            ui.div(
                                    label_tooltip("trim_utr"),
                                    ui.input_checkbox("trim_utr", None,
                                                      value=SCRIPT_ARGS["trim_utr"]),
                                ),
                            ui.div(
                                label_tooltip("M13_TAILS"),
                                ui.input_checkbox(
                                    "M13_TAILS", None,
                                    value=SCRIPT_ARGS["M13_TAILS"],
                                ),
                            ),
                            ui.div(
                                ui.markdown("[Help](/Help#GENERAL_DESIGN)")
                            ),
                            col_widths=[3,3,2,2,2]
                        )                    )
                )
            ),
            ui.nav_panel(
                "Primer Parameters",
                ui.column(12,
                    ui.input_text("PRIMER_PRODUCT_SIZE_RANGE", label_tooltip("PRIMER_PRODUCT_SIZE_RANGE"), value=PRIMER_ARGS["PRIMER_PRODUCT_SIZE_RANGE"], width="100%"),
                    ui.row(
                        ui.column(2, ui.markdown("**[Primer Size](/Help#PRIMER_SIZE)**")),
                        ui.column(10,
                            ui.row(
                                ui.column(2, ui.input_numeric("PRIMER_MIN_SIZE", label_tooltip("PRIMER_MIN_SIZE"), value=PRIMER_ARGS["PRIMER_MIN_SIZE"])),
                                ui.column(2, ui.input_numeric("PRIMER_OPT_SIZE", label_tooltip("PRIMER_OPT_SIZE"), value=PRIMER_ARGS["PRIMER_OPT_SIZE"])),
                                ui.column(2, ui.input_numeric("PRIMER_MAX_SIZE", label_tooltip("PRIMER_MAX_SIZE"), value=PRIMER_ARGS["PRIMER_MAX_SIZE"])),
                                ui.column(6)
                            )
                        ),
                    ),
                    ui.row(
                        ui.column(2, ui.markdown("**[Primer Tm](/Help#PRIMER_TM)**")),
                        ui.column(10,
                            ui.row(
                                ui.column(2, ui.input_numeric("PRIMER_MIN_TM", label_tooltip("PRIMER_MIN_TM"), value=PRIMER_ARGS["PRIMER_MIN_TM"])),
                                ui.column(2, ui.input_numeric("PRIMER_OPT_TM", label_tooltip("PRIMER_OPT_TM"), value=PRIMER_ARGS["PRIMER_OPT_TM"])),
                                ui.column(2, ui.input_numeric("PRIMER_MAX_TM", label_tooltip("PRIMER_MAX_TM"), value=PRIMER_ARGS["PRIMER_MAX_TM"])),
                                ui.column(6, ui.row(
                                    ui.column(5, ui.input_numeric("PRIMER_PAIR_MAX_DIFF_TM", label_tooltip("PRIMER_PAIR_MAX_DIFF_TM"), value=PRIMER_ARGS["PRIMER_PAIR_MAX_DIFF_TM"])),
                                    ui.column(7)
                                ))
                            )
                        ),
                    ),
                    ui.row(
                        ui.column(2, ui.markdown("**[Primer %GC](/Help#PRIMER_GC_PERCENT)**")),
                        ui.column(10,
                            ui.row(
                                ui.column(2, ui.input_numeric("PRIMER_MIN_GC", label_tooltip("PRIMER_MIN_GC"), value=PRIMER_ARGS["PRIMER_MIN_GC"])),
                                ui.column(2, ui.input_numeric("PRIMER_OPT_GC_PERCENT", label_tooltip("PRIMER_OPT_GC_PERCENT"), value=PRIMER_ARGS["PRIMER_OPT_GC_PERCENT"])),
                                ui.column(2, ui.input_numeric("PRIMER_MAX_GC", label_tooltip("PRIMER_MAX_GC"), value=PRIMER_ARGS["PRIMER_MAX_GC"])),
                            )
                        ),
                    ),
                    ui.row(
                        ui.column(6, ui.input_numeric("PRIMER_SALT_MONOVALENT", label_tooltip("PRIMER_SALT_MONOVALENT"), value=PRIMER_ARGS["PRIMER_SALT_MONOVALENT"])),
                        ui.column(6, ui.input_numeric("PRIMER_DNA_CONC", label_tooltip("PRIMER_DNA_CONC"), value=PRIMER_ARGS["PRIMER_DNA_CONC"]))
                    ),
                    ui.row(
                        ui.column(6, ui.input_numeric("PRIMER_SALT_DIVALENT", label_tooltip("PRIMER_SALT_DIVALENT"), value=PRIMER_ARGS["PRIMER_SALT_DIVALENT"])),
                        ui.column(6, ui.input_numeric("PRIMER_DNTP_CONC", label_tooltip("PRIMER_DNTP_CONC"), value=PRIMER_ARGS["PRIMER_DNTP_CONC"]))
                    ),
                    ui.input_selectize(
                        "PRIMER_MISPRIMING_LIBRARY",
                        label_tooltip("PRIMER_MISPRIMING_LIBRARY"),
                        choices=("NONE", "HUMAN", "RODENT_AND_SIMPLE", "RODENT", "DROSOPHILA"),
                        selected=MISPRIME_LIB_DEFAULT
                    ),
                )
            ),
            ui.nav_panel(
                "Advanced Settings",
                ui.column(12,
                    ui.row(
                        ui.column(6,
                            ui.input_numeric("PRIMER_MAX_POLY_X", label_tooltip("PRIMER_MAX_POLY_X"), value=PRIMER_ARGS["PRIMER_MAX_POLY_X"]),
                            ui.input_numeric("PRIMER_MAX_NS_ACCEPTED", label_tooltip("PRIMER_MAX_NS_ACCEPTED"), value=PRIMER_ARGS["PRIMER_MAX_NS_ACCEPTED"]),
                            ui.input_numeric("PRIMER_NUM_RETURN", label_tooltip("PRIMER_NUM_RETURN"), value=PRIMER_ARGS["PRIMER_NUM_RETURN"]),
                            ui.input_numeric("PRIMER_MAX_SELF_ANY", label_tooltip("PRIMER_MAX_SELF_ANY"), value=PRIMER_ARGS["PRIMER_MAX_SELF_ANY"]),
                        ),
                        ui.column(6,
                            ui.input_selectize(
                                "SCRIPT_PRIMER_TM_FORMULA",
                                label_tooltip("SCRIPT_PRIMER_TM_FORMULA"),
                                choices=tuple(table_th.keys()),
                                selected=list(table_th.keys())[0]
                            ),
                            ui.input_selectize(
                                "SCRIPT_PRIMER_SALT_CORRECTIONS",
                                label_tooltip("SCRIPT_PRIMER_SALT_CORRECTIONS"),
                                choices=tuple(table_salt.keys()),
                                selected=list(table_salt.keys())[0]
                            ),
                            ui.input_numeric("PRIMER_GC_CLAMP", label_tooltip("PRIMER_GC_CLAMP"), value=PRIMER_ARGS["PRIMER_GC_CLAMP"]),
                            ui.input_numeric("PRIMER_MAX_SELF_END", label_tooltip("PRIMER_MAX_SELF_END"), value=PRIMER_ARGS["PRIMER_MAX_SELF_END"]),
                        ),
                    ),
                    ui.row(
                        ui.column(6),
                        ui.column(6,
                            ui.input_numeric("PRIMER_MAX_END_STABILITY", label_tooltip("PRIMER_MAX_END_STABILITY"), value=PRIMER_ARGS["PRIMER_MAX_END_STABILITY"]),
                        ),
                    ),
                    ui.row(
                        ui.column(6,
                            ui.input_numeric("PRIMER_MAX_LIBRARY_MISPRIMING", label_tooltip("PRIMER_MAX_LIBRARY_MISPRIMING"), value=PRIMER_ARGS["PRIMER_MAX_LIBRARY_MISPRIMING"]),
                            ui.input_numeric("PRIMER_MAX_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_MAX_TEMPLATE_MISPRIMING"), value=PRIMER_ARGS["PRIMER_MAX_TEMPLATE_MISPRIMING"]),
                            ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_LEFT", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_LEFT"), value=SCRIPT_ARGS["SCRIPT_PRIMER_NAME_ACRONYM_LEFT"]),
                            ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_RIGHT", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_RIGHT"), value=SCRIPT_ARGS["SCRIPT_PRIMER_NAME_ACRONYM_RIGHT"]),
                        ),
                        ui.column(6,
                            ui.input_numeric("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING", label_tooltip("PRIMER_PAIR_MAX_LIBRARY_MISPRIMING"), value=PRIMER_ARGS["PRIMER_PAIR_MAX_LIBRARY_MISPRIMING"]),
                            ui.input_numeric("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING", label_tooltip("PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING"), value=PRIMER_ARGS["PRIMER_PAIR_MAX_TEMPLATE_MISPRIMING"]),
                            ui.input_text("SCRIPT_PRIMER_NAME_ACRONYM_SPACER", label_tooltip("SCRIPT_PRIMER_NAME_ACRONYM_SPACER"), value=SCRIPT_ARGS["SCRIPT_PRIMER_NAME_ACRONYM_SPACER"]),
                        ),
                    ),
                    ui.row(
                        ui.column(2, ui.markdown("**Product Tm:**")),
                        ui.column(10,
                            ui.row(
                                ui.column(4, ui.input_numeric("PRIMER_PRODUCT_MIN_TM", label_tooltip("PRIMER_PRODUCT_MIN_TM"), value=PRIMER_ARGS["PRIMER_PRODUCT_MIN_TM"])),
                                ui.column(4, ui.input_numeric("PRIMER_PRODUCT_OPT_TM", label_tooltip("PRIMER_PRODUCT_OPT_TM"), value=PRIMER_ARGS["PRIMER_PRODUCT_OPT_TM"])),
                                ui.column(4, ui.input_numeric("PRIMER_PRODUCT_MAX_TM", label_tooltip("PRIMER_PRODUCT_MAX_TM"), value=PRIMER_ARGS["PRIMER_PRODUCT_MAX_TM"])),
                            )
                        ),
                    ),
                    ui.row(
                        ui.column(2, ui.markdown("**Product Size (Opt):**")),
                        ui.column(10,
                            ui.row(
                                ui.column(4),
                                ui.column(4, ui.input_numeric("PRIMER_PRODUCT_SIZE_OPT", label_tooltip("PRIMER_PRODUCT_SIZE_OPT"), value=PRIMER_ARGS["PRIMER_PRODUCT_SIZE_OPT"])),
                                ui.column(4),
                            )
                        ),
                    ),
                    ui.row(
                        ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LIBERAL_BASE", label_tooltip("SCRIPT_PRIMER_LIBERAL_BASE"), value=SCRIPT_ARGS["SCRIPT_PRIMER_LIBERAL_BASE"])),
                        ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS", label_tooltip("SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"), value=SCRIPT_ARGS["SCRIPT_PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS"])),
                        ui.column(4, ui.input_checkbox("SCRIPT_PRIMER_LOWERCASE_MASKING", label_tooltip("SCRIPT_PRIMER_LOWERCASE_MASKING"), value=SCRIPT_ARGS["SCRIPT_PRIMER_LOWERCASE_MASKING"])),
                    ),
                )
            ),
        ]
        
        return ui.navset_card_tab(*tabs, id="primers_navset")
    
    # ---------------- results tab ----------------
    # Inserted/removed here; the label distinguishes 'nothing to do' from 'count
    # changed'.
    results_tab_label = reactive.Value(None)

    def _results_tab_panel(num_primers):
        """Build the Results nav panel carrying the given pair count.

        Args:
            num_primers (int): Number of primer pairs, shown in the tab title.

        Returns:
            shiny.ui.nav_panel: Panel holding the results card, valued
                'results_tab' so it can be addressed by later updates.
        """
        return ui.nav_panel(
            ui.markdown(f"**Results** ({num_primers})"),
            ui.column(12, ui.output_ui('primer_card')),
            value="results_tab",
        )

    @reactive.effect
    def _sync_results_tab():
        """Keep the Results tab in step with primer_df, leaving the form alone.

        Inserting a panel (instead of re-rendering the whole container, which is
        what the app used to do) is what stops the form being rebuilt on every
        design run: shiny.js initialises the inputs and binds the outputs of a
        freshly inserted panel itself.

        This effect only re-runs when primer_df changes, i.e. on a design run,
        a reset or a task switch -- never while the user is just editing the
        form. So re-selecting the tab on every run cannot yank the page away
        mid-edit. When the pair count is unchanged the panel is left in place
        and only the selection is refreshed; otherwise the old panel is
        removed, because its title carries the count.
        """
        df = primer_df.get()
        label = None if df is None else len(df)

        if label == results_tab_label.get():
            if label is not None:
                ui.update_navset("primers_navset", selected="results_tab")
            return

        if results_tab_label.get() is not None:
            ui.remove_nav_panel("primers_navset", "results_tab")
        if label is not None:
            ui.insert_nav_panel("primers_navset", _results_tab_panel(label),
                                target=None, position="after", select=True)
        results_tab_label.set(label)

    # Task change: clear results and reset the form. Also fires on connect
    # (task is None) — harmless, the reset is idempotent.
    @reactive.Effect
    def _():
        task = input.task()
        if task == current_task.get():
            return
        current_task.set(task)
        _clear_design_state()
        _reset_form()

    @reactive.calc
    def exon_choices():
        gene = input.gene.get()
        if not gene:
            return []
        # direct backend call — sorted exon numbers are exactly what
        # get_exons returns (it sorts by number itself)
        try:
            exons = get_exons(input_gene=gene, trim_utr=input.trim_utr.get(),
                              padding=input.padding.get(), data_dir=DATA_DIR)
        except Exception:
            return []
        return sorted(exon['number'] for exon in exons)

    @reactive.effect
    @reactive.event(input.gene, input.trim_utr, input.padding)
    def update_exon_choices():
        ui.update_selectize('exon', choices=exon_choices())

    @reactive.effect
    @reactive.event(input.exon, input.gene, input.trim_utr, input.padding)
    def exon_parts():
        exon = input.exon.get()
        if not exon:
            ui.update_selectize('exon_part', choices=[])
            return
        # Depends on gene/trim_utr/padding too: a gene switch keeps the exon
        # number, so listening to input.exon alone left a stale c.-range.
        choices = _exon_part_choices(
            input.gene.get(), input.trim_utr.get(), input.padding.get(),
            exon, data_dir=DATA_DIR)
        ui.update_selectize('exon_part', choices=choices)

    @reactive.effect
    @reactive.event(input.gene)
    def reset_exon():
        # A gene change invalidates the exon number, so dependants are cleared and
        # repopulated by update_exon_choices / exon_parts.
        ui.update_selectize('exon', selected=None)

    # -----------------------------
    # MAIN PRIMER LOGIC (UNIFIED)
    # -----------------------------
    @reactive.effect
    @reactive.event(input.primer3, ignore_none=True)
    def primer_list():
        try:
            # One progress panel for the whole run: it updates in place, toasts do not.
            with ui.Progress(min=0, max=100) as progress:
                _primer_list_impl(progress)
        except Exception as e:
            # Clear the loading id: a design failure must still surface to the user.
            shared_log.logger.exception('Primer design failed.')
            ui.notification_show(
                f"Primer design failed: {type(e).__name__}: {e}",
                duration=None, type="error")
        finally:
            # ui.Progress closes itself; clearing a missing notification is a no-op.
            for _nid in ('geneloading',):
                ui.notification_remove(id=_nid)

    # Stage weights from a measured run (FASTA 3.5 s, primer3 0.1 s,
    # Mutalyzer 7.3 s); equal quarters left the bar at 0 % during the fetch.
    _DESIGN_STAGES = (('Retrieving FASTA sequence...', 30),
                      ('Finding primers...', 5),
                      ('Retrieving transcript coordinates...', 55),
                      ('Preparing results...', 10))

    def _design_step(progress, stage, detail=""):
        """Move the progress bar to the start of `stage`.

        Args:
            progress (shiny.ui.Progress): The run's progress bar.
            stage (str): Stage name, one of the keys of _DESIGN_STAGES.
            detail (str, optional): De-emphasised second line. `detail` is always
                sent (even empty): Progress.set keeps the previous detail when
                it is omitted, which leaked "Primer pair 7 of 7" into later
                stages.
        """
        start = 0
        for name, weight in _DESIGN_STAGES:
            if name == stage:
                break
            start += weight
        progress.set(start, message=stage, detail=detail)

    def _coordinates_progress(progress, done, total):
        """Fill the transcript-coordinate slice of the bar, one step per pair.

        This is the slow stage (one Mutalyzer round-trip per primer pair), so it
        is the only one that animates continuously instead of jumping.

        Args:
            progress (shiny.ui.Progress): The run's progress bar.
            done (int): Pairs annotated so far (0-based).
            total (int): Pairs to annotate.
        """
        start = 0
        span = 0
        for name, weight in _DESIGN_STAGES:
            if name == 'Retrieving transcript coordinates...':
                span = weight
                break
            start += weight
        progress.set(start + span * (done / max(total, 1)),
                     message='Retrieving transcript coordinates...',
                     detail=f'Primer pair {done + 1} of {total}')

    def _primer_list_impl(progress):
        task = current_task.get()

        # primer3 globals: PRIMER_ARGS is the baseline, rendered inputs override it.
        # Never narrow to rendered keys (SECONDARY_STRUCTURE_ALIGNMENT gates all
        # *_STUCT output); `key in input` avoids SilentException.
        primer_args = {k: v for k, v in PRIMER_ARGS.items()
                       if k.startswith('PRIMER_')}
        for key in primer_args:
            if key in input:
                primer_args[key] = getattr(input, key).get()
        num_return = getattr(input, 'PRIMER_NUM_RETURN').get()
        if not isinstance(num_return, (int, float)) or num_return < 1:
            num_return = PRIMER_ARGS['PRIMER_NUM_RETURN']
        primer_args['PRIMER_NUM_RETURN'] = int(num_return)

        # The UI renders these three flags under SCRIPT_* ids while primer3
        # expects the bare PRIMER_* names; the id is just the prefix + name.
        for primer_key in ('PRIMER_LIBERAL_BASE',
                           'PRIMER_LIB_AMBIGUITY_CODES_CONSENSUS',
                           'PRIMER_LOWERCASE_MASKING'):
            try:
                value = getattr(input, 'SCRIPT_' + primer_key).get()
                # checkboxes arrive as booleans; primer3 wants 1/0 for these flags
                if isinstance(value, bool):
                    value = int(value)
                if value not in (None, ''):
                    primer_args[primer_key] = value
            except Exception:
                pass
        # SCRIPT_PRIMER_TM_FORMULA / SCRIPT_PRIMER_SALT_CORRECTIONS selectize choices
        # are display keys whose dict VALUES are primer3's numeric indices (table_th/table_salt).
        try:
            formula_key = input.SCRIPT_PRIMER_TM_FORMULA.get()
            if formula_key is not None and formula_key in table_th:
                primer_args['PRIMER_TM_FORMULA'] = table_th[formula_key]
        except Exception:
            pass
        try:
            salt_key = input.SCRIPT_PRIMER_SALT_CORRECTIONS.get()
            if salt_key is not None and salt_key in table_salt:
                primer_args['PRIMER_SALT_CORRECTIONS'] = table_salt[salt_key]
        except Exception:
            pass

        # Tails go through the backend's `overhangs` arg (SEQUENCE args, not
        # globals); None means untailed.
        try:
            use_m13 = bool(input.M13_TAILS.get())
        except Exception:
            use_m13 = SCRIPT_ARGS["M13_TAILS"]

        overhangs = M13_OVERHANG_ARGS if use_m13 else None

        # Extract mispriming library separately - pass as native misprime_lib parameter to backend
        mispriming_lib_name = getattr(input, 'PRIMER_MISPRIMING_LIBRARY').get()
        misprime_lib = None
        if mispriming_lib_name and mispriming_lib_name != 'NONE':
            misprime_lib = MISPRIME_LIBS.get(mispriming_lib_name)

        # -----------------------------
        # STEP 1: GET SEQUENCE
        # -----------------------------
        fasta_dict = None
        fasta = None
        coordinates = None
        variant_start = None
        local_fasta_coords = {'target': None, 'excluded_region': None}

        if task == 'General Primer Design':
            gene_tmp=(input.gene.get())
            task_gene.set(gene_tmp)
            task_exon.set(input.exon.get())
            task_exon_part.set(input.exon_part.get())
            _design_step(progress, 'Retrieving FASTA sequence...',
                         detail=f'Gene {gene_tmp}, exon {input.exon.get()}')
            fasta_dict = obtain_fasta(
                gene_tmp,
                input.exon.get(),
                input.trim_utr.get(),
                input.padding.get(),
                DATA_DIR,
                input.exon_part.get()
            )
            if fasta_dict:
                fasta = fasta_dict['fasta']
                local_fasta_coords = {
                    'target': fasta_dict.get('target'),
                    'excluded_region': fasta_dict.get('excluded_region')
                }
            seq = str(fasta.seq) if fasta else None
            sequence_id = fasta.id if fasta else None

        elif task == 'Primer Design with Variant':
            _design_step(progress, 'Retrieving FASTA sequence...',
                         detail='Resolving the variant to a gene and exon...')

            found = variant_search(input.variant.get(),
                                   input.variant_refseq.get(),
                                   data_dir=DATA_DIR)
            if found is None:
                # variant_search returns None for an unusable variant; unpacking it
                # would raise a bare TypeError. Say what is actually wrong.
                raise ValueError(
                    "Could not resolve the variant "
                    f"'{input.variant.get()}' in '{input.variant_refseq.get()}'. "
                    "Check the RefSeq accession and the HGVS c. description.")
            variant_gene, variant_exon, coordinates, variant_start = found
            gene_tmp=(variant_gene)
            task_gene.set(gene_tmp)
            task_exon.set(variant_exon)
            # Folded into the progress detail instead of a separate
            # notification, so a run reports through one element only.
            _design_step(progress, 'Retrieving FASTA sequence...',
                         detail=f'Gene {gene_tmp}, exon {task_exon.get()}')
            fasta_dict = obtain_fasta(
                gene_tmp,
                task_exon.get(),
                input.trim_utr.get(),
                input.padding_variant.get(),
                DATA_DIR,
                coordinates
            )
            if fasta_dict:
                fasta = fasta_dict['fasta']
                local_fasta_coords = {
                    'target': fasta_dict.get('target'),
                    'excluded_region': fasta_dict.get('excluded_region')
                }
            seq = str(fasta.seq) if fasta else None
            sequence_id = fasta.id if fasta else None

        else:
            # Custom FASTA input
            seq = input.SEQUENCE_TEMPLATE.get()
            sequence_id = str(input.coordinates.get())+str(input.seq_id.get())
            gene, _ = obtain_gene(input.refseq.get(), data_dir=DATA_DIR)
            task_gene.set(gene)

        # cache
        
        sequence.set(seq)
        id.set(sequence_id)
        fasta_coords.set(local_fasta_coords)
        input_variant.set(input.variant.get())

        if coordinates != None:
            variant_coordinates.set(coordinates)
        if variant_start != None:
            variant_coordinates_start.set(variant_start)


        # -----------------------------
        # STEP 2: PRIMER INPUTS
        # -----------------------------
        left_primer = input.SEQUENCE_PRIMER.get() or None
        right_primer = input.SEQUENCE_PRIMER_REVCOMP.get() or None

        # Optional regions, parsed by the shared backend parser.
        if (task == 'General Primer Design' or task == 'Primer Design with Variant') and local_fasta_coords['target']:
            target_pos, target_len = local_fasta_coords['target']
            list_target = [target_pos, target_len]
        else:
            list_target = parse_region_spec(input.SCRIPT_TARGET.get())
        
        list_included = parse_region_spec(input.SCRIPT_INCLUDED_REGION.get())
        
        if (task == 'General Primer Design' or task == 'Primer Design with Variant') and local_fasta_coords['excluded_region']:
            list_excluded = local_fasta_coords['excluded_region']
        else:
            list_excluded = parse_region_spec(input.SCRIPT_EXCLUDED_REGION.get())

        # -----------------------------
        # STEP 3: PRIMER3 CALL (UNIFIED)
        # -----------------------------
        
        if task == 'General Primer Design':
            _design_step(progress, 'Finding primers...')
            primers_tmp, flag, extra_padding = generate_json(
                input.gene.get(), input.exon.get(), input.trim_utr.get(),
                input.padding.get(), DATA_DIR, left_primer, right_primer,
                primer_args, overhangs=overhangs, fasta=fasta_dict,
                target=local_fasta_coords['target'],
                excluded_region=local_fasta_coords['excluded_region'],
                misprime_lib=misprime_lib, coordinates=input.exon_part.get(),
                progress=lambda d, t: _coordinates_progress(progress, d, t))
            if flag == True:
                ui.notification_show(
                    f"No primers found on the first run. "
                    f"Padding increased to {extra_padding}.",
                    duration=5, type="warning")
        
        elif task == 'Primer Design with Variant':
            _design_step(progress, 'Finding primers...')
            primers_tmp, flag, extra_padding = generate_json(
                task_gene.get(), task_exon.get(), input.trim_utr.get(),
                input.padding_variant.get(), DATA_DIR, left_primer, right_primer,
                primer_args, overhangs=overhangs, fasta=fasta_dict,
                target=local_fasta_coords['target'],
                excluded_region=local_fasta_coords['excluded_region'],
                misprime_lib=misprime_lib, coordinates=input.exon_part.get(),
                progress=lambda d, t: _coordinates_progress(progress, d, t))
            if flag == True:
                ui.notification_show(
                    f"No primers found on the first run. "
                    f"Padding increased to {extra_padding}.",
                    duration=8, type="warning")

        else:
            _design_step(progress, 'Finding primers...')
            primers_tmp = fasta_primers(
                seq,
                task_gene.get(),
                sequence_id,
                list_excluded,
                list_target,
                list_included,
                left_primer,
                right_primer,
                primer_args,
                overhangs=overhangs,
                misprime_lib=misprime_lib
            )
            # Unwrap fasta_primers' {'0': flat} shape; every consumer expects the flat dict.
            if isinstance(primers_tmp, dict) and 'PRIMER_PAIR_NUM_RETURNED' not in primers_tmp:
                primers_tmp = primers_tmp.get('0', primers_tmp)
            if input.coordinates.get() != '':
                # No strand marker in the coordinates: take it from the checkbox, or a
                # revcomp sequence gets forward-strand coords.
                primers_tmp = input_coordinates(
                    input.coordinates.get(), input.refseq.get(), primers_tmp,
                    strand=-1 if input.REVERSE_STRAND.get() else 1,
                    progress=lambda d, t: _coordinates_progress(progress, d, t))

        # -----------------------------
        # STEP 4: POST-PROCESS (minimal changes)
        # -----------------------------
        _design_step(progress, 'Preparing results...')
        num_primers = primers_tmp.get("PRIMER_PAIR_NUM_RETURNED", 0)
        if 'PRIMER_GENE' not in primers_tmp:
            primers_tmp['PRIMER_GENE'] = task_gene.get()
        if 'PRIMER_EXON' not in primers_tmp:
            primers_tmp['PRIMER_EXON'] = task_exon.get()
        if 'PRIMER_CHROMOSOME' not in primers_tmp:
            primers_tmp['PRIMER_CHROMOSOME'] = None
        if 'PRIMER_TRANSCRIPT' not in primers_tmp:
            primers_tmp['PRIMER_TRANSCRIPT'] = None
        for i in range(num_primers):
            if f'PRIMER_{i}_TRANSCRIPT_COORDINATES' not in primers_tmp:
                primers_tmp[f'PRIMER_{i}_TRANSCRIPT_COORDINATES'] = None
        primer_list_result = save_primers(primers_tmp)
        primers_df = primers_dataframe(primer_list_result)
        

        primer_statistics.set(primers_tmp)
        primer_links.set(primer_list_result)
        primer_df.set(primers_df)
        progress.set(100, message='Done', detail=f'{num_primers} primer pair(s)')
       
        if task == 'Custom Primer Design with FASTA Sequence':
            # Keep the coordinates in the description: tool_links_helper parses it,
            # so a bare seq_id disabled every window-based link.
            seq = Seq(input.SEQUENCE_TEMPLATE.get())
            seq_record = SeqRecord(seq, input.seq_id.get())
            seq_record.description = f"{seq_record.id} Gene {task_gene.get()}, {input.seq_id.get()}"
            sequence.set(seq_record.seq)
            # id() is the description consumed by the external-links logic and
            # downstream_files; it must stay the coordinate-bearing string.
            id.set(sequence_id)
        
        else:
            if fasta is not None:
                sequence.set(fasta.seq)
                id.set(fasta.id)

    # Nav-button state is computed inline in the nav_buttons render (single
    # source of truth); a parallel update effect targeted stale elements.

    @reactive.effect
    @reactive.event(input.first, ignore_none=True)
    def first_pair():
        index.set(0)

    @reactive.effect
    @reactive.event(input.previous, ignore_none=True)
    def previous_pair():
        idx = index.get()
        if idx > 0:
            index.set(idx - 1)

    @reactive.effect
    @reactive.event(input.next, ignore_none=True)
    def next_pair():
        df = primer_df.get()
        idx = index.get()
        if idx < len(df) - 1:
            index.set(idx + 1)

    @reactive.effect
    @reactive.event(input.last, ignore_none=True)
    def last_pair():
        df = primer_df.get()
        if df is not None:
            index.set(len(df) - 1)



    
    # Unified reset - handles both task forms
    @reactive.effect
    @reactive.event(input.reset_form, ignore_none=True)
    def reset_all():
        _clear_design_state()
        _reset_form()

    # Unified load example - handles both tasks
    @reactive.Effect
    @reactive.event(input.load_example_primers, ignore_none=True)
    def load_examples():
        task = current_task.get()

        def _apply(example_dict):
            for key, value in example_dict.items():
                try:
                    session.send_input_message(key, {"value": value})
                except Exception:
                    pass  # inputs not yet rendered are skipped

        if task == 'General Primer Design':
            _apply(EXAMPLE_VALUES_PRIMERS)
        elif task == 'Primer Design with Variant':
            _apply(EXAMPLE_VALUES_VARIANTS)
        else:
            _apply(EXAMPLE_VALUES_FASTA)

    # -----------------------------
    # UNIFIED CARD
    # -----------------------------
    @output
    @render.ui
    def nav_buttons():
        df = primer_df.get()
        idx = index.get()

        no_data = df is None
        single_or_less = (not no_data and len(df) <= 1)
        at_first = (not no_data and idx == 0)
        at_last = (not no_data and idx >= len(df) - 1)

        return ui.row(
            ui.layout_columns(
                ui.input_action_button("first", "First Primer Pair",
                                    disabled=no_data or single_or_less or at_first),
                ui.input_action_button("previous", "Previous Primer Pair",
                                    disabled=no_data or single_or_less or at_first),
                ui.input_action_button("next", "Next Primer Pair",
                                    disabled=no_data or single_or_less or at_last),
                ui.input_action_button("last", "Last Primer Pair",
                                    disabled=no_data or single_or_less or at_last),
                col_widths=[3, 3, 3, 3],
            )
        )

    @output
    @render.ui
    def primer_card():
        df = primer_df.get()
        if df is None:
            return None
        return ui.output_ui("nav_buttons"), ui.card(
                    ui.card_header(ui.output_text('num_primers')),
                    ui.card(
                        ui.card_header(ui.markdown("[Sequence](/Help#SEQUENCE)"), class_="bg-warning"),
                        ui.output_ui('display_fasta'),
                        class_="card border-warning mb-3"
                    ),
                    ui.card(
                        ui.card_header(ui.markdown("[Primer Information](/Help#PRIMER_PARAMETER_RESULTS)"), class_="bg-primary"),
                        ui.output_ui('primers_df'),
                        class_="card border-primary mb-3"
                    ),
                    ui.layout_columns(
                        ui.card(
                            ui.card_header(ui.markdown("[Primer Pair Results](/Help#PRIMER_PAIR_PARAMETERS)"), class_="bg-primary"),
                            ui.output_ui('primer_pair_df'),
                            class_="card border-primary mb-3"
                        ),
                        ui.card(
                            ui.card_header(ui.markdown("[External Links](/Help#EXTERNAL_LINKS)"), class_="bg-warning"),
                            ui.output_ui('external_links_ui'),
                            class_="card border-warning mb-3"
                        ),
                        col_widths=[6, 6]
                    ),
                    ui.card(
                        ui.card_header(ui.markdown("[Statistics](/Help#PRIMER_STATISTICS)"), class_="bg-secondary"),
                        ui.output_ui('primer_explain_df'),
                        class_="card border-secondary mb-3"
                    ),
                ),

    # -----------------------------
    # OUTPUTS (UNIFIED)
    # -----------------------------
    @render.text
    def num_primers():
        df = primer_df.get()
        idx = index.get()
        if df is not None:
            return f"Primer Pair {idx + 1}"
        return "No primers available."

    @output
    @render.ui
    def primer_pair_df():
        df = primer_df.get()
        if df is None or len(df) == 0:
            return ui.div()
        current_df = df.iloc[index.get()]

        rows = []
        
        rows.append(('Penalty Value (Pair)', str(current_df['Sum of penalty values of each pair'])))
        # With tails, primer3's value includes them: show the amplicon and that value.
        if 'Product Size with M13' in current_df.index:
            rows.append(('Product Size with M13 (bp)', str(current_df['Product Size with M13'])))
        rows.append(('Product Size (bp)', str(current_df['Product Size'])))
        rows.append(('Product TM (ºC)', str(current_df['Product TM'])))
        rows.append(('Primer Mispairing Score', str(current_df['Mispriming score for primer pair'])))

        # Transcript used for the design (meeting §3.1: consistent transcript
        # display across the app — shown pre-design AND in the results).
        if 'Transcript' in current_df.index and current_df['Transcript'] not in [None, 'N/A', '']:
            rows.append(('Transcript', str(current_df['Transcript'])))
        elif task_gene.get():
            try:
                transcript = get_transcript(task_gene.get(), data_dir=DATA_DIR)
                if transcript:
                    rows.append(('Transcript', str(transcript)))
            except Exception:
                pass

        if 'Transcript Coordinates' in current_df.index and current_df['Transcript Coordinates'] not in [None, 'N/A', '']:
            rows.append(('Transcript Coordinates (HGVS)', str(current_df['Transcript Coordinates'])))
        
        if 'Genomic coordinates' in current_df.index and current_df['Genomic coordinates'] not in [None, 'N/A', '']:
            rows.append(('Genomic Coordinates', str(current_df['Genomic coordinates'])))

        mix=dmso_mix(current_df['Left Primer Sequence Coordinates (start)'], current_df['Right Primer Sequence Coordinates (start)'], sequence.get())
        rows.append(('Recommended DMSO Mix', str(mix)))
        
        return ui.tags.table(
            ui.tags.tbody(
                *[
                    ui.tags.tr(
                        ui.tags.td(ui.tags.strong(param), style="padding: 0.5em; border-bottom: 1px solid #ddd; width: 50%;"),
                        ui.tags.td(value, style="padding: 0.5em; border-bottom: 1px solid #ddd; font-family: monospace;")
                    )
                    for param, value in rows
                ]
            ),
            style="width: 100%; border-collapse: collapse; font-size: 0.95em;"
        )

    @output
    @render.ui
    def primer_explain_df():
        df = primer_statistics.get()
        if df is None:
            return ui.div()

        left_explain = df.get('PRIMER_LEFT_EXPLAIN', 'N/A')
        right_explain = df.get('PRIMER_RIGHT_EXPLAIN', 'N/A')
        pair_explain = df.get('PRIMER_PAIR_EXPLAIN', 'N/A')
        
        return ui.tags.table(
            ui.tags.tbody(
                ui.tags.tr(
                    ui.tags.td(ui.tags.strong("Left Primer"), style="padding: 0.5em; border-bottom: 1px solid #ddd; width: 20%; background-color: #f9f9f9;"),
                    ui.tags.td(str(left_explain), style="padding: 0.5em; border-bottom: 1px solid #ddd; font-family: monospace; font-size: 0.9em;")
                ),
                ui.tags.tr(
                    ui.tags.td(ui.tags.strong("Right Primer"), style="padding: 0.5em; border-bottom: 1px solid #ddd; width: 20%; background-color: #f9f9f9;"),
                    ui.tags.td(str(right_explain), style="padding: 0.5em; border-bottom: 1px solid #ddd; font-family: monospace; font-size: 0.9em;")
                ),
                ui.tags.tr(
                    ui.tags.td(ui.tags.strong("Primer Pair"), style="padding: 0.5em; border-bottom: 1px solid #ddd; width: 20%; background-color: #f9f9f9;"),
                    ui.tags.td(str(pair_explain), style="padding: 0.5em; border-bottom: 1px solid #ddd; font-family: monospace; font-size: 0.9em;")
                ),
            ),
            style="width: 100%; border-collapse: collapse; font-size: 0.9em;"
        )

    @output
    @render.ui
    def primers_df():
        primer_data = primer_df.get()
        if primer_data is None or len(primer_data) == 0:
            return ui.div()
        df = primer_data.iloc[index.get()]
        primer_links_data = primer_links.get()
        
        # Get naming parameters from form (with safe defaults)
        try:
            spacer = input.SCRIPT_PRIMER_NAME_ACRONYM_SPACER.get() or ''
        except:
            spacer = ''
        try:
            left_acronym = input.SCRIPT_PRIMER_NAME_ACRONYM_LEFT.get() or ''
        except:
            left_acronym = ''
        try:
            right_acronym = input.SCRIPT_PRIMER_NAME_ACRONYM_RIGHT.get() or ''
        except:
            right_acronym = ''
        
        # Construct Sequence ID
        if current_task.get() == "Custom Primer Design with FASTA Sequence":
            seq_id=input.seq_id.get()
        else:
            try:
                seq_id = f"{task_gene.get()}{spacer}Ex{task_exon.get()}"
            except:
                seq_id = ''
        
        pair_number = index.get() + 1
        content = []
        
        def build_primer_section(primer_type, type_name, color, acronym):
            
            """Build LEFT or RIGHT primer detailed section from dataframe and links."""
            prefix = 'Left' if primer_type == 'LEFT' else 'Right'
            primer_key = 'LEFT' if primer_type == 'LEFT' else 'RIGHT'
            seq = df.get(f'{prefix} Primer Sequence', '—')
            length = df.get(f'{prefix} Primer Sequence Length', '—')
            tm = df.get(f'{prefix} Primer TM', '—')
            gc = df.get(f'{prefix} Primer GC%', '—')
            start = df.get(f'{prefix} Primer Sequence Coordinates (start)', '—')
            self_any = df.get(f'Tendency to bind itself ({prefix.lower()})', '—')
            self_end = df.get(f"Tendency for 3'end to bind ({prefix.lower()})", '—')
            penalty = df.get(f'{prefix} primer penalty value', 'N/A')
            
            primer_name = f"{seq_id}{spacer}{pair_number}{acronym}"
            
            # Header
            primer_html = f'<div style="margin: 1em 0 0.5em 0; padding: 0.5em; background-color: {color}; color: black; border-radius: 0.25em;"><strong>{type_name} {pair_number}: {primer_name}</strong></div>'
            section = [ui.HTML(primer_html)]

            # With tails on, the backend publishes both oligos; show them side by
            # side, each with its own copy button.
            tailed_seq = df.get(f'{prefix} Primer with M13 Tail', None)
            if primer_type == 'LEFT':
                plain_label = 'Copy Forward Primer'
                tailed_label = 'Copy M13+primer (forward)'
            else:
                plain_label = 'Copy Reverse Primer'
                tailed_label = 'Copy M13+primer (reverse)'

            def _seq_cell(sequence, copy_title, tag, button_id):
                """One 'sequence + copy button' cell of the sequence row.

                The copy button is a Shiny action button (so it matches the
                app's other buttons); the clipboard write still has to happen in
                the browser, hence the onclick, because navigator.clipboard
                requires the user gesture and would be lost across a server
                round-trip.
                """
                return ui.div(
                    ui.tags.span(
                        sequence,
                        style="font-family: monospace; font-size: 0.9em;"
                               " word-break: break-all;",
                    ),
                    ui.input_action_button(
                        button_id,
                        ui.markdown(copy_button),
                        onclick=f"copyText(`{sequence}`)",
                        title=copy_title,
                        style="padding: 0.1em 0.4em;",
                    ),
                    ui.tags.span(tag, style="font-size: 0.75em; color: #6c757d;"),
                    style="display: flex; align-items: center; gap: 0.5em;"
                           " padding: 0.5em; background-color: #f0f0f0;"
                           " border-radius: 0.25em;",
                )

            cells = []
            side = primer_type.lower()
            if tailed_seq not in (None, '—', ''):
                cells.append(_seq_cell(tailed_seq, tailed_label, 'M13+primer',
                                       f'copy_{side}_m13'))
            if seq not in (None, '—', ''):
                cells.append(_seq_cell(seq, plain_label, 'primer',
                                       f'copy_{side}'))
            if cells:
                section.append(ui.div(
                    *cells,
                    style="display: flex; flex-wrap: wrap; gap: 0.5em;"
                          " margin: 0.5em 0;",
                ))
            
            # Stats table
            stats_cols = [
                ('Start', start),
                ('Length', f'{length} bp' if length != '—' else length),
                ('Tm', f'{tm}°C' if tm != '—' else tm),
                ('GC', f'{gc}%' if gc != '—' else gc),
                ('Any', self_any),
                ('End', self_end),
                ('Penalty', penalty),
            ]
            
            table_html = '<table style="width: 100%; border-collapse: collapse; margin: 0.5em 0; font-size: 0.9em;">'
            table_html += '<tbody><tr>'
            for label, value in stats_cols:
                table_html += f'<td style="padding: 0.4em; text-align: center; border: 1px solid #ddd;"><strong style="font-size: 0.85em;">{label}:</strong></td>'
                table_html += f'<td style="padding: 0.4em; text-align: center; border: 1px solid #ddd; font-family: monospace;">{value}</td>'
            table_html += '</tr></tbody></table>'
            section.append(ui.HTML(table_html))
            
            # Get secondary structures and mispriming from primer_links if available
            if primer_links_data:
                primer_info = None
                
                # Extract primer pair index from DataFrame to match with primer_links structure
                # DataFrame rows map to 'primer i' keys in the nested structure
                pair_idx = df.get('Pair', index.get())
                
                # Search for matching primer_info in primer_links_data
                for primer_name, primer_data in primer_links_data.items():
                    target_key = f'primer {pair_idx}'
                    if target_key in primer_name:
                        primer_info = primer_data
                        break
                
                # Fallback: if exact match not found, use first available (legacy behavior)
                if primer_info is None and primer_links_data:
                    for subprimer_name, subprimer_data in primer_links_data.items():
                        for primer_num_key, data in subprimer_data.items():
                            primer_info = data
                            break
                        if primer_info:
                            break
                
                if primer_info:
                    # Self Any Structure
                    self_any_struct = None
                    for key in primer_info:
                        if key.startswith(f'PRIMER_{primer_key}') and 'SELF_ANY_STUCT' in key:
                            self_any_struct = primer_info[key]
                            break
                    
                    if self_any_struct:
                        self_any_struct = draw_dimer(self_any_struct)
                        struct_html = '<div style="margin: 0.8em 0 0.3em 0;"><strong style="font-size: 0.9em;">Self Any Secondary Structure:</strong></div>'
                        struct_html += f'<pre style="margin: 0.3em 0; padding: 0.5em; background-color: #f9f9f9; border-radius: 0.25em; font-size: 0.85em; overflow-x: auto; line-height: 1.4;">{self_any_struct}</pre>'
                        section.append(ui.HTML(struct_html))
                    
                    # Self End Structure
                    self_end_struct = None
                    for key in primer_info:
                        if key.startswith(f'PRIMER_{primer_key}') and 'SELF_END_STUCT' in key:
                            self_end_struct = primer_info[key]
                            break
                    
                    if self_end_struct:
                        self_end_struct = draw_dimer(self_end_struct)
                        struct_html = '<div style="margin: 0.8em 0 0.3em 0;"><strong style="font-size: 0.9em;">Self End Secondary Structure:</strong></div>'
                        struct_html += f'<pre style="margin: 0.3em 0; padding: 0.5em; background-color: #f9f9f9; border-radius: 0.25em; font-size: 0.85em; overflow-x: auto; line-height: 1.4;">{self_end_struct}</pre>'
                        section.append(ui.HTML(struct_html))
                    
                    # Hairpin Structure
                    hairpin_struct = None
                    for key in primer_info:
                        if key.startswith(f'PRIMER_{primer_key}') and 'HAIRPIN_STUCT' in key:
                            hairpin_struct = primer_info[key]
                            break
                    
                    if hairpin_struct:
                        hairpin_struct = draw_hairpin(hairpin_struct)
                        struct_html = '<div style="margin: 0.8em 0 0.3em 0;"><strong style="font-size: 0.9em;">Hairpin Secondary Structure:</strong></div>'
                        struct_html += f'<pre style="margin: 0.3em 0; padding: 0.5em; background-color: #f9f9f9; border-radius: 0.25em; font-size: 0.85em; overflow-x: auto; line-height: 1.4;">{hairpin_struct}</pre>'
                        section.append(ui.HTML(struct_html))
                    
                    # Library Mispriming (only if mispriming library was selected)
                    lib_misprime = None
                    for key in primer_info:
                        if key.startswith(f'PRIMER_{primer_key}') and 'LIBRARY_MISPRIMING' in key:
                            lib_misprime = primer_info[key]
                            break
                    
                    if lib_misprime is not None:
                        misprime_html = '<div style="margin: 0.8em 0 0.3em 0;"><strong style="font-size: 0.9em;">Library Mispriming Score:</strong></div>'
                        misprime_html += f'<div style="margin: 0.3em 0; padding: 0.5em; background-color: #f9f9f9; border-radius: 0.25em; font-size: 0.9em; font-family: monospace;">{lib_misprime}</div>'
                        section.append(ui.HTML(misprime_html))
            
            return section
        
        # Left Primer
        content.extend(build_primer_section('LEFT', 'Left Primer', '#8383FC', left_acronym))
        
        # Right Primer
        content.extend(build_primer_section('RIGHT', 'Right Primer', '#FCFC83', right_acronym))
        
        return ui.div(*content)

    # -----------------------------
    # FASTA DISPLAY
    # -----------------------------    
    @output
    @render.ui
    def display_fasta():
        """Display cached sequence with all primer3 regions highlighted."""
        seq = sequence.get()
        
        if seq is None:
            return ui.div(ui.p("No sequence available"))
        
        primer_data = primer_df.get()
        
        if primer_data is None or len(primer_data) == 0:
            return ui.div(ui.p("No sequence available"))
        
        df = primer_data.iloc[index.get()]
        left_start = df['Left Primer Sequence Coordinates (start)']
        left_len = df['Left Primer Sequence Length']
        right_start = df['Right Primer Sequence Coordinates (start)']
        right_len = df['Right Primer Sequence Length']

        task = current_task.get()
        
        # For general design, use actual target/excluded from obtain_fasta()
        # For custom FASTA, use user-provided regions
        if task == 'General Primer Design':
            coords = fasta_coords.get()
            coordinates = input.exon_part.get()
            target = [coords['target']] if coords['target'] is not None else None
            excluded = coords['excluded_region'] if coords['excluded_region'] is not None else None
            included = None
            variant_start=None

        elif task == 'Primer Design with Variant':
            coords = fasta_coords.get()
            gene=(primer_data['Gene'].iloc[0])
            exon=(primer_data['Exon'].iloc[0])
            variant_start=variant_coordinates_start.get()
            target = [coords['target']] if coords['target'] is not None else None
            excluded = coords['excluded_region'] if coords['excluded_region'] is not None else None
            included = None
        else:
            # Custom FASTA mode - use user inputs (dash syntax allowed here,
            # matching the historical display parser)
            excluded = parse_region_spec(input.SCRIPT_EXCLUDED_REGION.get(),
                                        allow_dash=True)
            target = parse_region_spec(input.SCRIPT_TARGET.get(),
                                       allow_dash=True)
            included = parse_region_spec(input.SCRIPT_INCLUDED_REGION.get(),
                                        allow_dash=True)
            variant_start=None
        
        highlighted = wrap_fasta_html(
            seq,
            left_start=left_start,
            left_len=left_len,
            right_start=right_start,
            right_len=right_len,
            excluded_region=excluded,
            target=target,
            included_region=included,
            variant=variant_start
        )
        
        # Build legend based on task
        if task == 'General Primer Design':
            gene = task_gene.get()
            exon = task_exon.get()
            coordinates = task_exon_part.get()
            legend_items = [
                ('Left Primer', COLORS['LEFT']),
                (f'Gene: {gene}, Exon: {exon}, Coordinates: {coordinates} (TARGET)', COLORS['TARGET']),
                ('Exon Offset Regions (EXCLUDED)', COLORS['EXCLUDED_REGION']),
                ('Right Primer', COLORS['RIGHT']),
            ]
        elif task == 'Primer Design with Variant':            
            legend_items = [
                ('Left Primer', COLORS['LEFT']),
                (f'Gene: {gene}, Exon: {exon} (TARGET)', COLORS['TARGET']),
                (f'Variant: {input_variant.get()}', COLORS['VARIANT']),
                ('Exon Offset Regions (EXCLUDED)', COLORS['EXCLUDED_REGION']),
                ('Right Primer', COLORS['RIGHT']),
            ]
        else:
            legend_items = [
                ('Custom FASTA Sequence Regions', None),  # Header item
            ]
            if excluded:
                legend_items.append(('Excluded Region', COLORS['EXCLUDED_REGION']))
            if target:
                legend_items.append(('Target Region', COLORS['TARGET']))
            if included:
                legend_items.append(('Included Region', COLORS['INCLUDED_REGION']))
            legend_items.extend([
                ('Left Primer', COLORS['LEFT']),
                ('Right Primer', COLORS['RIGHT']),
            ])
        
        # Build legend HTML
        legend_html = "<div style='margin-bottom: 1em; padding: 0.8em; background-color: #f9f9f9; border-radius: 4px;'>"
        legend_html += "<div style='display: flex; flex-wrap: wrap; gap: 1em;'>"
        for label, color in legend_items:
            if color is None:
                # Header item (Custom FASTA title)
                legend_html += f"<div style='width: 100%; font-weight: bold;'>{label}</div>"
            else:
                # Color legend item
                legend_html += "<div style='display: flex; align-items: center; gap: 0.4em;'>"
                legend_html += f"<span style='display: inline-block; width: 16px; height: 16px; background-color: {color}; border: 1px solid #999;'></span>"
                legend_html += f"<span>{label}</span>"
                legend_html += "</div>"
        legend_html += "</div></div>"

        return ui.div(
            ui.HTML(legend_html),
            ui.tags.pre(
                ui.HTML(highlighted),
                style="""
                    font_family: monospace;
                    white-space: pre-wrap;
                    word-break: break-word;
                    font-size: 13px;
                """
            )
        )
    
    def tool_links_helper():
        """Extract link data from primer results and sequence description.
        Returns dict with link parameters. Handles both RefSeq and custom FASTA sequences.

        R2: all strand-aware window math is delegated to
        backend.primers.primer_genomic_windows (the same function
        downstream_files uses); this app wrapper keeps only the link-table
        concerns (chromosome letter mapping, gene symbol, mut_description
        formatting and the custom-FASTA fallbacks).
        """
        i = index.get()
        description = id.get()
        primers = primer_links.get()

        if description is None or primers is None:
            return None

        # Initialize result dict
        result = {
            'fwd': None,
            'rev': None,
            'primer5_start': None,
            'primer5_end': None,
            'primer3_start': None,
            'primer3_end': None,
            'mut_description': None,
            'gene_symbol': None,
            'chromosome_ref': None,
            'chromosome_number': None,
            'chromosome_letter': None, #X and Y chromosomes, for compatability purposes with external links
            'genomic_coordinates_start': None,
            'genomic_coordinates_end': None,
            'primer_fw_start': None,
            'primer_rv_start': None,
            'primer_fw_end': None,
            'primer_rv_end': None
        }

        # Try to parse as RefSeq ID
        parsed = parse_sequence_description(description)
        if parsed:
            result['chromosome_ref'] = parsed['chromosome_ref']
            result['chromosome_number'] = parsed['chromosome_number']
            if result['chromosome_number'] == 23:
                result['chromosome_letter'] = 'X'
            elif result['chromosome_number'] == 24:
                result['chromosome_letter'] = 'Y'
            else:
                result['chromosome_letter'] = result['chromosome_number']
            if current_task.get() == "Custom Primer Design with FASTA Sequence":
                # No strand marker here, and the gene is no guide (either strand);
                # follow the checkbox.
                strand = -1 if input.REVERSE_STRAND.get() else 1
            else:
                strand = parsed['strand']
            coords_start = parsed['coords_start']
            coords_end = parsed['coords_end']
            try:
                padding = int(input.padding.get())
            except (TypeError, ValueError):
                # empty/hidden padding field (e.g. custom FASTA task) must
                # not kill every external link downstream
                padding = 0
        else:
            # Custom FASTA sequence - just extract primers
            _, strand = obtain_gene(input.refseq.get(), data_dir=DATA_DIR)
            coords_start = None
            coords_end = None
            padding = 0

        # Extract gene symbol + the genomic coordinates annotated by
        # input_coordinates (independent of the FASTA window)
        for _, b in primers.items():
            for key, value in b.items():
                if key == f'PRIMER_{i}_GENOMIC_COORDINATES_START':
                    result['genomic_coordinates_start'] = value
                elif key == f'PRIMER_{i}_GENOMIC_COORDINATES_END':
                    result['genomic_coordinates_end'] = value
                elif key == 'PRIMER_GENE':
                    result['gene_symbol'] = value

        # Delegate ALL window math to the shared backend function
        if parsed and coords_start is not None and coords_end is not None:
            try:
                windows = primer_genomic_windows(i, primers, strand,
                                                  coords_start, coords_end,
                                                  padding)
                result.update(windows)
                # Mutalyzer description: forward-strand g. description of
                # the amplicon span (kept app-side: it's a URL, not a window)
                if result['genomic_coordinates_start'] is not None and result['genomic_coordinates_end'] is not None:
                    result['mut_description'] = (
                        f"{result['chromosome_ref']}: g."
                        f"{result['genomic_coordinates_start']}_"
                        f"{result['genomic_coordinates_end']}")
            except Exception:
                pass
        return result

    @output
    @render.ui
    def external_links_ui():
        """Build Shiny UI for external links based on current primer selection."""
        link_data = tool_links_helper()
        if not link_data:
            return ui.div()

        # Build links dictionary
        gene_links= {
            "Mastermind": (f"https://mastermind.genomenon.com/detail?gene={link_data['gene_symbol']}"
                           if link_data['gene_symbol'] else None),
            "NCBI": (f"https://www.ncbi.nlm.nih.gov/gene?term=({link_data['gene_symbol']}[Gene%20Name])%20AND%20(human[Organism])"
                    if link_data['gene_symbol'] else None),
            #"OMIM": f"https://omim.org/entry/{omim_id}" if omim_id else None,
            "PubMed": (f"https://www.ncbi.nlm.nih.gov/pubmed?term={link_data['gene_symbol']}"
                    if link_data['gene_symbol'] else None),
            "UniProt": (
                f"https://www.uniprot.org/uniprotkb?query=%28gene%3A{link_data['gene_symbol']}%29+AND+%28organism_id%3A9606%29"
                if link_data['gene_symbol'] else None),
            #"Ensembl Gene": f"https://ensembl.org/Homo_sapiens/Gene/Summary?g={hgnc_id}",
            "ClinVar": (
                    f"https://www.ncbi.nlm.nih.gov/clinvar/?term={link_data['gene_symbol']}[gene]"
                    if link_data['gene_symbol'] else None
                ),

        }

        variant_links= {
            "GnomAD (Forward Primer)": (
                f"https://gnomad.broadinstitute.org/region/"
                f"{link_data['chromosome_letter']}-{link_data['primer_fw_start']}-{link_data['primer_fw_end']}"
                f"?dataset=gnomad_r4"
                if all([
                    (link_data['chromosome_number']),
                    link_data['primer_fw_start'],
                    link_data['primer_fw_end']
                ]) else None
            ),
            "GnomAD (Reverse Primer)": (
                f"https://gnomad.broadinstitute.org/region/"
                f"{link_data['chromosome_letter']}-{link_data['primer_rv_start']}-{link_data['primer_rv_end']}"
                f"?dataset=gnomad_r4"
                if all([
                    link_data['chromosome_number'],
                    link_data['primer_rv_start'],
                    link_data['primer_rv_end']
                ]) else None
            ),
            "Mutalyzer": (
                f"https://mutalyzer.nl/normalizer/{link_data['mut_description']}"
                if link_data['mut_description'] else None
            ),
            
        }

        genome_browsers= {
            "UCSC Genome Browser": (
                f"https://genome.ucsc.edu/cgi-bin/hgTracks?"
                f"db=hg38&position="
                f"{link_data['chromosome_letter']}%3A{link_data['genomic_coordinates_start']}%2D{link_data['genomic_coordinates_end']}"
                if all([
                    link_data['chromosome_number'],
                    link_data['genomic_coordinates_start'],
                    link_data['genomic_coordinates_end']
                ]) else None
            ),
        }

        tool_links = {
            "UCSC InSilico PCR": (
                f"https://genome.ucsc.edu/cgi-bin/hgPcr?"
                f"org=Human&db=hg38&wp_target=genome"
                f"&wp_f={link_data['fwd']}&wp_r={link_data['rev']}"
                f"&Submit=Submit&wp_size=4000&wp_perfect=15&wp_good=15"
                f"&boolshad.wp_flipReverse=0&wp_append=on&boolshad.wp_append=0"
                if all([link_data['fwd'], link_data['rev']]) else None
            ),
            "Primer-BLAST": (
                f"https://www.ncbi.nlm.nih.gov/tools/primer-blast/?"
                f"INPUT_SEQUENCE={link_data['chromosome_ref']}"
                f"&PRIMER5_START={link_data['primer5_start']}"
                f"&PRIMER5_END={link_data['primer5_end']}"
                f"&PRIMER3_START={link_data['primer3_start']}"
                f"&PRIMER3_END={link_data['primer3_end']}"
                f"&PRIMER_LEFT_INPUT={link_data['fwd']}"
                f"&PRIMER_RIGHT_INPUT={link_data['rev']}"
                f"&PRIMER_SPECIFICITY_DATABASE=refseq_representative_genomes"
                if all([
                    link_data['chromosome_ref'],
                    link_data['primer5_start'], link_data['primer5_end'],
                    link_data['primer3_start'], link_data['primer3_end'],
                    link_data['fwd'], link_data['rev']
                ]) else None
            ),
            
            "BiSearch": "https://bisearch.pbrg.hu/?m=genompsearch",
            "SNPCheck v4": "https://genetools.org/SNPCheck/snpcheck.htm",
            "uMelt v3": "https://www.dna-utah.org/umelt/quartz/um3.php",
            
        }

        return ui.row(
                ui.column(6,
                    ui.h4("Gene Links"),
                    link_table(gene_links, link_data)
                ),
            
                ui.column(6,
                    ui.h4("Tool Links"),
                    link_table(tool_links, link_data)
                ),
                ui.column(6,
                    ui.br(),
                    ui.h4("Genome Browsers"),
                    link_table(genome_browsers, link_data)
                ),
                ui.column(6,
                    ui.br(),
                    ui.h4("Variant Links"),
                    link_table(variant_links, link_data),
                ),
            ),
            
    
    def link_table(link_dict, link_data=None):
        """Build one link table. link_data is the (single) tool_links_helper
        result for this render, so it is never recomputed per row."""
        link_rows = []
        for name, url in link_dict.items():
            # unique, stable id for the row's copy button
            button_id = 'copy_link_' + re.sub(r'[^a-z0-9]+', '_', name.lower()).strip('_')
            if name == "SNPCheck v4":
                text=snp_check(link_data)
                if url:
                    link_rows.append(
                    ui.tags.tr(
                        ui.tags.td(
                            ui.tags.a(name, href=url, target="_blank", style="color: #0066cc; text-decoration: none; font-weight: 500;"),
                            style="padding: 0.6em; border-bottom: 1px solid #ddd;"
                        ),
                        ui.tags.td(
                            ui.input_action_button(
                            button_id,
                            ui.markdown(copy_button),
                            onclick=f"copyText(`{text}`)",
                            title="Copy Text",
                            style="padding: 0.1em 0.4em;",
                            ),

                        )
                    )
                )
            elif name == "uMelt v3":
                text=umelt(sequence.get())
                if url:
                    link_rows.append(
                    ui.tags.tr(
                        ui.tags.td(
                            ui.tags.a(name, href=url, target="_blank", style="color: #0066cc; text-decoration: none; font-weight: 500;"),
                            style="padding: 0.6em; border-bottom: 1px solid #ddd;"
                        ),
                        ui.tags.td(
                            ui.input_action_button(
                            button_id,
                            ui.markdown(copy_button),
                            onclick=f"copyText(`{text}`)",
                            title="Copy Sequence",
                            style="padding: 0.1em 0.4em;",
                            ),

                        )
                    )
                )
                    
            elif name == "BiSearch":
                text = (f"{link_data['fwd']} {link_data['rev']}"
                        if link_data and link_data['fwd'] and link_data['rev']
                        else '')

                if url:
                    link_rows.append(
                    ui.tags.tr(
                        ui.tags.td(
                            ui.tags.a(name, href=url, target="_blank", style="color: #0066cc; text-decoration: none; font-weight: 500;"),
                            style="padding: 0.6em; border-bottom: 1px solid #ddd;"
                        ),
                        ui.tags.td(
                            ui.input_action_button(
                            button_id,
                            ui.markdown(copy_button),
                            onclick=f"copyText(`{text}`)",
                            title="Copy Text",
                            style="padding: 0.1em 0.4em;",
                            ),

                        )
                    )
                )

            elif url:
                link_rows.append(
                    ui.tags.tr(
                        ui.tags.td(
                            ui.tags.a(name, href=url, target="_blank", style="color: #0066cc; text-decoration: none; font-weight: 500;"),
                            style="padding: 0.6em; border-bottom: 1px solid #ddd;"
                        )
                    )
                )
            else:
                link_rows.append(
                    ui.tags.tr(
                        ui.tags.td(
                            name,
                            style="padding: 0.6em; border-bottom: 1px solid #ddd; color: #999; cursor: not-allowed;"
                        )
                    )
                )
        return ui.tags.table(
            ui.tags.tbody(*link_rows),
            style="width: 100%; border-collapse: collapse; font-size: 0.95em;"
        )
    
    def umelt(fasta):
        """Returns amplicon bordered by primers."""
        primer_data = primer_df.get()
        df = primer_data.iloc[index.get()]
        left_start = df['Left Primer Sequence Coordinates (start)']
        right_start = df['Right Primer Sequence Coordinates (start)']
        
        seq=(fasta[left_start-1:right_start])

        return seq

    def snp_check(link_data):
        """Returns text for pasting in SNP Check platform."""
        if not link_data:
            return ""
        
        i = index.get()
        primers = primer_links.get()
        
        if not primers:
            return ""
        
        # Get subprimer name
        subprimers = next(iter(primers.keys()), "")
        subprimers = re.sub(r'\s', '_', subprimers)
        return (
            f'{subprimers}_pair{i} '
            f'{link_data["fwd"]} '
            f'{link_data["rev"]} '
            f'{link_data['chromosome_letter']}'
        )
    
    def dmso_mix(left_primer, right_primer, fasta):
        """Returns recommended DMSO mix according to sequence bordered by obtained primers.

        Delegates to the shared backend helper (tools.melting.recommend_dmso_mix)
        so the app and CLI use the same DMSO ladder and threshold (parity).
        """
        if fasta is None:
            return 'N/A'  # sequence not cached (e.g. results cleared)
        seq = fasta[left_primer - 1:right_primer]
        # recommend_dmso_mix hands this dir to thermodynamics, which writes
        # curve.tsv there: use the per-gene folder, not the data root.
        gene_dir = task_gene.get()
        mix, _ = recommend_dmso_mix(seq, DATA_DIR / gene_dir if gene_dir else DATA_DIR, 0.75)
        if mix is None:
            return 6  # beyond the ladder; matches 'Mix 6' fallback in backend.validation
        return int(mix.split()[-1])  
    
main_app = App(app_ui, server)

def root_redirect(request):
    """Redirect `/` to the app mounted at `/PrimerTool`."""
    return RedirectResponse(url="/PrimerTool")

app = Starlette(
    routes=[
        Route("/", root_redirect),
        Mount("/PrimerTool", app=main_app),
        Mount("/Help", app=help_app),
        Mount("/About", app=about_app),
    ]
)