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

"""About page (standalone Starlette app).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Mounted at /About.
"""

from shiny import App, ui
from app.helper.sh_about import sh_about, app_about


app_ui = ui.page_fluid(
    ui.navset_card_tab(
        ui.nav_panel('About this App', 
                     ui.card(
                         ui.markdown(app_about),
                         id='app_about'
                         ),
        ),
        ui.nav_panel("About Primer3", 
                     ui.div(
                        ui.markdown(sh_about),
                        id="about"
                        )
    ),
        
    )
)

app=App(app_ui, server=None)