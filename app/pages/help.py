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

"""Help page (standalone Starlette app).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Mounted at /Help; renders app/helper/sh_help.py.
"""

from shiny import App, ui
from app.helper.sh_help import sh_help

help_content=[]
for section_key, section_content in sh_help.items():
    help_content.append(
        ui.div(
            ui.markdown(section_content),
            id=section_key,
        )
    )

app_ui = ui.page_fluid(
    ui.head_content(
        ui.tags.script("""
            window.MathJax = {
              tex: {
                inlineMath: [['$', '$'], ['\\\\(', '\\\\)']],
                displayMath: [['$$', '$$'], ['\\\\[', '\\\\]']]
              },
              svg: { fontCache: 'global' }
            };
        """),
        ui.tags.script(
            id="MathJax-script",
            async_=True,
            src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"
        ),
        ui.tags.style("""
            .header-title { font-size: 2.5em; font-weight: bold; margin-bottom: 0.5em; }
            .container-fluid { max-width: 1200px; margin: 0 auto; padding: 0 1rem; }
            @media (max-width: 1200px) { .container-fluid { max-width: 100%; } }
            .header-subtitle { font-size: 1.1em; color: #666; margin-bottom: 1em; }
            h2 { border-bottom: 1px solid #ddd; padding-bottom: 0.5em; margin-top: 1.5em; }
            /* h3 marks a results column documented under its table section, so it
               must read as a subordinate heading rather than a new topic. */
            h3 { font-size: 1.25em; margin-top: 1.1em; color: #333; }
            /* Keep a linked section clear of the top edge when jumped to. */
            div[id] { scroll-margin-top: 1rem; }
        """),
        # The page is ~30k px tall with ~115 anchor targets. Bootstrap sets
        # `scroll-behavior: smooth` globally, which makes a fragment jump animate
        # over thousands of pixels and makes native hash navigation unreliable at
        # this size. Jump instantly instead, and re-run after MathJax replaces the
        # TeX so the target offset is final.
        ui.tags.script("""
            (function () {
              function jumpToHash() {
                var id = decodeURIComponent(location.hash.slice(1));
                if (!id) return;
                var el = document.getElementById(id);
                if (!el) return;
                var top = el.getBoundingClientRect().top + window.pageYOffset - 16;
                try {
                  window.scrollTo({top: top, behavior: 'instant'});
                } catch (e) {
                  window.scrollTo(0, top);
                }
              }
              window.addEventListener('load', function () {
                jumpToHash();
                setTimeout(jumpToHash, 300);
                setTimeout(jumpToHash, 1200);
              });
              window.addEventListener('hashchange', jumpToHash);
              document.addEventListener('DOMContentLoaded', jumpToHash);
            })();
        """)
    ),
    *help_content,
)

app=App(app_ui, server=None)