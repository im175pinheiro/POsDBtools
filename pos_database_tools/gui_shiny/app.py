"""
Variant Search Tool - Shiny Web Application

Web interface for easy exploration of the POs (Previous Occurrences) database, part of the 
POs Database Tools project. Provides interactive genomic variant search capabilities for 
tertiary analysis with proband-based and genomic position search modes.

"""

# ------------------------------------------------------------------------------
# App Architecture:
# 1. Supporting Functions - Database connection and utility functions
# 2. UI Layout - User interface components with modular design  
# 3. Server Logic - Reactive event handling and dynamic content rendering
# 4. App Launcher - Application initialization and configuration
# ------------------------------------------------------------------------------

import json
import os
import re
import sys
import traceback
from pathlib import Path

import pandas as pd
import pymysql
import shinyswatch
import yaml
from shiny import App, module, reactive, render, ui

try:
    from ..tools.hgnc_mapper import HGNCMapper
except ImportError:
    # Ensure project root is in sys.path
    ROOT = os.path.dirname(os.path.dirname(__file__))
    if ROOT not in sys.path:
        sys.path.append(ROOT)

    from tools.hgnc_mapper import HGNCMapper

TITLE = "Variant Search Tool"
NS = "var_search" # Namespace identifier

# -----------------------------------------------------------
# ------------------- supporting functions ------------------
# -----------------------------------------------------------

# These are non-shiny but essential to keep a modular structure.

def load_db_config():
    """
    Load database configuration from YAML file specified by DB_CONFIG environment variable.
    
    Returns:
        dict: Database configuration parameters
        
    Raises:
        FileNotFoundError: If DB_CONFIG environment variable is not set or file doesn't exist
    """

    env_path = os.environ.get("DB_CONFIG")
    file_yaml = Path(env_path)

    if not file_yaml.exists():
        raise FileNotFoundError(
            f"DB configuration not found: {file_yaml}."
            "Set DB_CONFIG environment variable to the path of the db_config.yaml"
        )

    with open(file_yaml, "r") as file:
        config = yaml.safe_load(file)
    return config["database"]


def run_query(query, params=None):
    """
    Executes an SQL query using database credentials loaded from a YAML file.\n
    This function provides a reusable and secure way to run SQL queries with optional params,
    in the configured MariaDB.\n
    This is important to avoid SQL injections.\n
    It uses context managers (with) to ensure connections and cursors are properly closed after use,
    even if there is an error.\n 
    This is also very helpful in keeping the code neat.\n
    It handles exceptions by returning a formatted traceback string.\n
    *Can be **plugged into any reactive effect***

    Args:
        query (str): The SQL query to execute. Can contain placeholders (%s) for parameters.
        params (tuple or list, optional): Values to safely substitute into the queries placeholders

    Returns:
    - list[tuple] or string: The result of the query as a list of tuples if successfull or a traceback
    string if an error occurs.
    """

    db_config = load_db_config()

    try:
        with pymysql.connect(
            host=db_config["host"],
            user=db_config["user"],
            port=db_config["port"],
            password=db_config["password"],
            database=db_config["name"], 
            charset="utf8mb4",
            cursorclass=pymysql.cursors.DictCursor #returns results(rows) as dicts
        ) as connection:
            with connection.cursor() as cursor:
                cursor.execute(query, params or ())
                return cursor.fetchall()
    except Exception:
        return traceback.format_exc()


# Initialize HGNC mapper once for efficiency
hgnc_mapper = HGNCMapper()


def hgnc_ids_to_genes(hgnc_ids):
    """
    Converts HGNC IDs to their corresponding gene symbols.

    Args:
        hgnc_ids: HGNC IDs, as a JSON string (eg: '["HGNC:9479"]') or list (eg: ["HGNC:16979", "HGNC:4888"] or ["HGNC:10303"] ).

    Returns:
        str: comma-separated gene symbols corresponding to the given HGNC IDs.

        Retunrs an ampty string if no valid IDs are provided.
    """
    if not hgnc_ids:
        return ""
    if isinstance(hgnc_ids,str):
        try:
            ids = json.loads(hgnc_ids)
        except Exception:
            ids = [hgnc_ids]
    else:
        ids = hgnc_ids

    gene_names = [hgnc_mapper.hgnc_to_gene(hid) for hid in ids if hid]
    return ", ".join([g for g in gene_names if g])


# -----------------------------------------------------------
# --------------------------- UI ----------------------------
# -----------------------------------------------------------

@module.ui
def app_ui(show_title=True):
    return ui.page_fluid(

    ui.div({"style":"padding: 20px;"},

    ui.panel_title(title=ui.span(TITLE, style="font-weight:bold; color: #E95420; font-size: 30px"),
                window_title=TITLE) if show_title else None,

    # Possibility to add a logo at the top-right corner
    # ui.div(ui.img(src="logo.png", height="50px"),
    #        style="position: absolute; top: 10px; right: 10px;"),

    ui.hr() if show_title else None,

    ui.row(
        ui.column(4,
                    ui.layout_columns(
                        ui.input_radio_buttons(id="mode",
                                                label=ui.HTML("<span style='font-weight: bold; font-size: 20px;'>Search Mode</span>"),
                                                choices= ["By Proband", "By Genomic Position"]),
                        ui.input_action_button("reset_form", "Reset Form"),
                        col_widths=[12,4])),
        ui.column(8,
                    ui.row(
                        ui.panel_conditional(
                            "input.mode == 'By Proband'",
                            ui.layout_columns(
                                ui.input_text(id="proband", label="Enter Proband", placeholder="e.g.: P0018"),
                                ui.output_ui("filters_ui"),
                                ui.input_action_button(id="search_proband", label="Search", class_="btn-primary"),
                                col_widths=[7,5,3])),

                        ui.panel_conditional(
                            "input.mode == 'By Genomic Position'",
                            ui.layout_columns(
                                ui.input_text("genomic_pos", "Enter Genomic Position", placeholder="e.g.: 17:58695030A>G"),
                                ui.div(),
                                ui.input_action_button(id="search_genomic_pos", label="Search",class_="btn-primary"),
                                col_widths=[7,5,3]))))),

    # Only show the sidebar layout when a search has been performed
    ui.panel_conditional(
        "(input.search_proband > 0 ) || (input.search_genomic_pos > 0 )",
        ui.layout_sidebar(
            # What is actually inside the sidebar (on the left)
            ui.sidebar(
                    ui.panel_conditional(
                        "input.mode == 'By Proband'",
                        ui.output_ui("proband_results_title"),
                        ui.output_data_frame("Proband_matches_table")),
                    ui.panel_conditional(
                        "input.mode == 'By Genomic Position'",
                        ui.output_ui("genomic_pos_results_title"),
                        ui.output_data_frame("genomic_pos_matches_table")),
                    width=900),

            # Content that goes on the right and is expandable when sidebar is retracted
            # Shows details when an item is clicked from the Results (matches) table
            ui.output_ui("right_side_content")
        )
    ),


    # JavaScript to handle 'Details' button clicks - from both Results and Related Cases tables
    ui.tags.script(f"""
    document.addEventListener("click", function(e) {{
        if (e.target && e.target.id.startsWith("detail_")) {{
            const id = parseInt(e.target.id.replace("detail_", ""));
            //Shiny.setInputValue("{NS}-selected_detail_id", id, {{priority: "event"}});
            // Add a random suffix to force reactivity (user presses the same view again after hiding results)
            Shiny.setInputValue("{NS}-selected_detail_id", id + '_' + Math.random(), {{priority: "event"}});

            // If clicked from the Related Cases table
            if (e.target.dataset.origin === "related") {{
                const proband = e.target.dataset.proband;
                const caso = e.target.dataset.caso;

                // Set search mode to Proband
                //Shiny.setInputValue("{NS}-mode", "By Proband", {{priority: "event"}});

                // Set proband input field
                Shiny.setInputValue("{NS}-proband", proband, {{priority: "event"}});

                // Clear case filter
                Shiny.setInputValue("{NS}-case_filter", "All", {{priority: "event"}});

                Shiny.setInputValue("{NS}-search_origin", "related", {{priority: "event"}});

                // Trigger proband search
                setTimeout(() => {{Shiny.setInputValue("{NS}-search_proband", Math.random(), {{priority: "event"}});}}, 100);
            }} else {{
                Shiny.setInputValue("{NS}-search_origin", "manual", {{priority: "event"}});
            }}
        }}
        if (e.target && (e.target.id === "search_proband" || e.target.id === "search_genomic_pos")) {{
                    Shiny.setInputValue("{NS}-search_origin", "manual", {{priority: "event"}});}}
    }});
    """)),

    # Hidden element to handle page refresh
    ui.output_ui("refresh_script"),

    theme=shinyswatch.get_theme("united")
)


# ---------------------------------------------------------
# ------------------------ Server -------------------------
# ---------------------------------------------------------
@module.server
def app_server(input, output, session):

    # Core data storage - reactive values that trigger UI updates
    matches_df = reactive.Value(pd.DataFrame())
    detail_df = reactive.Value(pd.DataFrame())
    related_df = reactive.Value(pd.DataFrame())
    
    # Search state tracking
    last_searched_proband = reactive.Value("")
    last_searched_genomic_pos = reactive.Value("")

    # Counters that reset to 0 when changing modes
    proband_search_counter = reactive.Value(0)
    genomic_search_counter = reactive.Value(0)
    
    # UI state management
    has_right_content = reactive.Value(False) # Track detail panel visibility
    found_proband_names = reactive.Value([]) # Stores actual proband names for filters
    refresh_trigger = reactive.Value(0) # Page refresh control


    # Supporting reactive effects for state management
    @reactive.effect
    def clear_on_mode_change():
        """Clear all data and reset UI when user switches between search modes."""
        _ = input.mode()  # Trigger on mode change
        
        # Reset all data stores
        matches_df.set(pd.DataFrame())
        detail_df.set(pd.DataFrame())
        related_df.set(pd.DataFrame())
        has_right_content.set(False)
        found_proband_names.set([])

        # Clear input fields
        ui.update_text("proband", value="", session=session)
        ui.update_text("genomic_pos", value="", session=session)
        
        # Reset search counters
        proband_search_counter.set(0)
        genomic_search_counter.set(0)

    @reactive.effect
    @reactive.event(input.search_proband)
    def update_last_searched_proband():
        proband_search_counter.set(proband_search_counter.get() + 1)
        last_searched_proband.set(input.proband())

    @reactive.effect
    @reactive.event(input.search_genomic_pos)
    def update_last_searched_genomic_pos():
        genomic_search_counter.set(genomic_search_counter.get() + 1)
        last_searched_genomic_pos.set(input.genomic_pos())

    @reactive.effect
    @reactive.event(input.search_proband)
    def clear_details_on_proband_search():
        if input.search_origin() != "related":
            detail_df.set(pd.DataFrame())
            related_df.set(pd.DataFrame())
            has_right_content.set(False)

    @reactive.effect
    @reactive.event(input.search_genomic_pos)
    def clear_details_on_genomic_pos_search():
        if input.search_origin() != "related":
            detail_df.set(pd.DataFrame())
            related_df.set(pd.DataFrame())
            has_right_content.set(False)


    # ------------------------------------
    # ---------- Proband Search ----------
    # ------------------------------------
    @output
    @render.ui
    def filters_ui():
        """
        Dynamic case filter dropdown that appears after successful proband search.
        Populates choices with case names found in the actual search results.
        """

        if proband_search_counter.get() == 0 or input.search_proband() == 0 or not input.proband():
            return

        # Use the case names from the actual search results
        ref_list = found_proband_names.get()
        if not ref_list:
            return None

        return ui.input_select("case_filter", "Filter by Case", choices=["All"] + ref_list)

    @reactive.effect
    @reactive.event(input.search_proband)
    def load_proband_matches():
        """
        Load matches for that proband (plus Case filter) from the DB when 'Search' is clicked
        Smart search: uses regex to find proband with or without P_/P prefix
        """
        proband_value = input.proband().strip()

        # If user input already has a P_ or P prefix, search exactly
        if proband_value.startswith("P_") or proband_value.startswith("P"):
            query = """
                SELECT m.ID, v.vcf_shorthand "Genomic Position", v.hgnc_ids "Gene", v.type "Type", m.classification "Classification", m.toReview "To Review", m.includeInReport "Include in Report", p.case_name
                FROM Main m
                JOIN Probands p ON m.proband_ID = p.proband_ID
                JOIN Variants v ON m.variant_ID = v.variant_ID
                WHERE p.proband_name = %s
            """
            results = run_query(query, (proband_value,))
        else:
            # If no prefix provided, use regex to match P_XXXX or PXXXX patterns
            # Add more regex patterns as needed

            # The regex pattern: ^P_?{user_input}$ matches P_{number} or P{number}
            regex_pattern = f"^P_?{re.escape(proband_value)}$"

            query = """
                SELECT m.ID, v.vcf_shorthand "Genomic Position", v.hgnc_ids "Gene", v.type "Type", m.classification "Classification", m.toReview "To Review", m.includeInReport "Include in Report", p.case_name
                FROM Main m
                JOIN Probands p ON m.proband_ID = p.proband_ID
                JOIN Variants v ON m.variant_ID = v.variant_ID
                WHERE p.proband_name REGEXP %s
            """
            results = run_query(query, (regex_pattern,))

        # If an error occurred, the result will be a string (error trace)
        # otherwise, it's a list of dicts -> convert to dataframe and store it, and get the case filters
        if isinstance(results, str):
            matches_df.set(pd.DataFrame({"Error": [results]})) # store the error as one-row dataframe
            found_proband_names.set([])
        else:
            df_results = pd.DataFrame(results)
            matches_df.set(df_results) # stores actual results
            # Extract unique proband names from results for filtering
            if not df_results.empty and "case_name" in df_results.columns:
                # Get unique proband names from the actual results
                # Group all rows by case_name, then extract the first appearance (first row) of that case
                # convert it right back into a regular df
                unique_probands = df_results.groupby('case_name').first().reset_index()
                # unique is a redundancy, but ensures no duplicates in the final list
                found_proband_names.set(unique_probands["case_name"].unique().tolist())
            else:
                found_proband_names.set([])

        ui.update_text("proband", value=proband_value, session=session)


    @output
    @render.ui
    def proband_results_title():
        df=matches_df()
        if not last_searched_proband() or df.empty:
            return None
        label = last_searched_proband()
        if input.case_filter() and input.case_filter() != "All":
            label += f" / {input.case_filter()}"

        return ui.h3(["Results for ", ui.span(label , style="color:#E95420")])


    @output
    @render.data_frame
    def Proband_matches_table():
        """
        Display results of load_proband_matches() in a table
        """
        df = matches_df()
        if df.empty:

            # Informative error messages to the user
            if proband_search_counter.get() == 0 or input.search_proband() == 0:
                return pd.DataFrame()

            if re.match(r"^[A-Za-z0-9]+:", input.proband()) and not input.mode() == "By Genomic Position":
                ui.modal_show(ui.modal(
                    ui.card_header(" Genomic Position entered", class_="bg-warning", style="font-size:22px"),
                    ui.p("This seems to be a Genomic Position for variant identification.\nPlease select the alternative search mode.", style="font-size:18px"),
                    easy_close=True
                ))
            return pd.DataFrame({"Message": ["No variants found."]})
        
        # There is an actual Error in retrieving data.
        if "Error" in df.columns:
            return pd.DataFrame({"Message" :
                                    ["Couldn't retrieve information for this proband.\nPlease check your input and try again.\nIf the problem persists, contact support."],
                                    "Technical Details": [ui.details("Show", ui.pre(df.iloc[0]["Error"]), open=False)]})

        if input.case_filter() and input.case_filter() != "All":
            df = df[df["case_name"] == input.case_filter()]
        else:
            df=df.copy()
        if df.empty:
            return pd.DataFrame({"Message": ["No variants found for this specific case."]})

        # Truncate long Genomic Position strings for better display
        if "Genomic Position" in df.columns:
            df["Genomic Position"] = df["Genomic Position"].map(lambda x: f"{x[:25]}..." if len(x)>25 else x)

        # HGNC ids back to Gene
        if "Gene" in df.columns:
            df["Gene"] = df["Gene"].map(hgnc_ids_to_genes)

        # HTML for Details button and checkmarks:
        df["Details"] = df["ID"].map(
            lambda _id: ui.HTML(f'<button id="detail_{_id}" class="btn btn-link">View</button>')
        )

        df["To Review"] = df["To Review"].map(
            lambda val: ui.HTML('<div style="text-align:center; color: green;">&#10003;</div>')
            if val==1 else ""
        )

        df["Include in Report"] = df["Include in Report"].map(
            lambda val: ui.HTML('<div style="text-align:center; color: orange">&#10003;</div>')
            if val==1 else ""
        )

        #drop the last column (w/out creating a new variable), needed to filter, not needed to display
        return render.DataTable((df.drop(columns=["case_name"])).set_index("ID"),
                                styles=[
                                        {"location":"body","cols":[0],"style":{"width":"400px"}}])


    # -----------------------------------------
    # ---------- Genomic Position Search ----------
    # -----------------------------------------
    @reactive.effect
    @reactive.event(input.search_genomic_pos)
    def load_genomic_pos_matches():
        """
        Load matches for that Genomic Position from the DB when 'Search' is clicked
        """
        query = """
            SELECT m.ID, p.proband_name "Proband", p.case_name "Case", v.hgnc_ids "Gene",  v.type "Type", m.classification "Classification", m.toReview "To Review", m.includeInReport "Include in Report"
            FROM Main m
            JOIN Probands p ON m.proband_ID = p.proband_ID
            JOIN Variants v ON m.variant_ID = v.variant_ID
            WHERE v.vcf_shorthand = %s
        """
        results = run_query(query, (input.genomic_pos(),))
        if isinstance(results, str):
            matches_df.set(pd.DataFrame({"Error": [results]}))
        else:
            matches_df.set(pd.DataFrame(results))

    @output
    @render.ui
    def genomic_pos_results_title():
        df=matches_df()
        if not last_searched_genomic_pos() or df.empty:
            return None
        
        return ui.h3(["Results for ", ui.span(last_searched_genomic_pos() , style="color:#E95420")])



    @output
    @render.data_frame
    def genomic_pos_matches_table():
        """
        Display results of load_genomic_pos_matches() in a table
        """
        df = matches_df()
        if df.empty:
            # Informative error messages to the user's input
            if genomic_search_counter.get() == 0 or input.search_genomic_pos() == 0:
                return pd.DataFrame()
            if input.genomic_pos().startswith("P") and not input.mode() == "By Proband":
                ui.modal_show(ui.modal(
                    ui.card_header(" Proband identification entered", class_="bg-warning", style="font-size:22px"),
                    ui.p("This seems to be a Proband identification.\nPlease select the alternative search mode.", style="font-size:18px"),
                    easy_close=True
                ))
            return pd.DataFrame({"Message": ["No matches found."]})
        # There is an actual Error in retrieving data.
        if "Error" in df.columns:
            return pd.DataFrame({"Message" :
                                    ["Couldn't retrieve information for this genomic position.\nPlease check your input and try again.\nIf the problem persists, contact support."],
                                    "Technical Details": [ui.details("Show", ui.pre(df.iloc[0]["Error"]), open=False)]})

        else:
            df=df.copy()

        # HGNC ids back to Gene
        if "Gene" in df.columns:
            df["Gene"] = df["Gene"].map(hgnc_ids_to_genes)

        # HTML for Details button and checkmarks:
        df["Details"] = df["ID"].map(
            lambda _id: ui.HTML(f'<button id="detail_{_id}" class="btn btn-link">View</button>')
        )

        df["To Review"] = df["To Review"].map(
            lambda val: ui.HTML('<div style="text-align:center; color: green;">&#10003;</div>')
            if val==1 else ""
        )

        df["Include in Report"] = df["Include in Report"].map(
            lambda val: ui.HTML('<div style="text-align:center; color: orange">&#10003;</div>')
            if val==1 else ""
        )

        return render.DataTable(df.set_index("ID"))


    # ---------------------------------
    # ---------- Detail View ----------
    # ---------------------------------
    @reactive.effect
    @reactive.event(input.selected_detail_id) #only runs when the button View is clicked
    def load_detail_view():
        """
        When a detail button is clicked from Results table, loads the full variant info for that ID
        """
        selected_raw = input.selected_detail_id()

        if selected_raw is None:
            detail_df.set(pd.DataFrame())
            return

        selected_id=int(str(selected_raw).split('_')[0])

        query = """
            SELECT m.*, v.*, p.proband_name, p.case_name
            FROM Main m
            JOIN Variants v ON m.variant_ID = v.variant_ID
            JOIN Probands p ON m.proband_ID = p.proband_ID
            WHERE m.ID = %s
        """
        result = run_query(query, (selected_id,))

        if isinstance(result, str):
            detail_df.set(pd.DataFrame({"Error": [result]}))
        else:
            detail_df.set(pd.DataFrame(result))

    @reactive.effect
    def update_right_content_status():
        """
        Track whether there's content to show on the right side
        """
        df = detail_df()
        has_content = not df.empty and input.selected_detail_id() is not None
        has_right_content.set(has_content)


    @reactive.effect
    @reactive.event(input.clear_detail)
    def reset_detail_view():
        """
        When the 'Hide Results' button is clicked
        """
        detail_df.set(pd.DataFrame())
        related_df.set(pd.DataFrame())
        has_right_content.set(False)


    @output
    @render.ui
    def interpretation_card():
        df = detail_df()
        if df.empty:
            if matches_df().empty:
                return None
            # if no detail has been selected or loaded, show nothing
            return None

        # extract the field of interest from the first and only row
        assessment = df.loc[0]["variantAssessment"]

        # if no assessment available
        if not assessment:
            assessment = "No Interpretation available."

        return ui.card(
            ui.card_header("Interpretation", class_="bg-primary", style="font-size:20px"),
            ui.p(assessment),
            class_="card border-primary mb-3"
        )

    @output
    @render.ui
    def information_card():
        df = detail_df()
        if df.empty:
            if matches_df().empty:
                return None
            # if no detail has been selected or loaded, show nothing
            return None

        vcf_shorthand = df.loc[0]["vcf_shorthand"]
        gene = hgnc_ids_to_genes(df.loc[0]["hgnc_ids"])
        type_of_var = df.loc[0]["type"]
        effect = df.loc[0]["effect"]
        zygosity = df.loc[0]["zygosity"]
        protein = df.loc[0]["protein"]
        transcript = df.loc[0]["transcript"]
        cdna = df.loc[0]["cdna"]
        classification = df.loc[0]["classification"]

        if all(v is None or v == "" for v in [gene, type_of_var, effect, zygosity, protein, transcript]):
            return ui.p("No Information available.")

        return ui.card(
            ui.card_header("Variant Information", class_="bg-warning", style="font-size:20px"),
            ui.h5([ui.span(vcf_shorthand, style="color: orange")]),
            ui.card(ui.row(
                ui.column(4,
                            ui.p([ui.span("Gene: ", style="font-weight:bold"), gene]),
                            ui.p([ui.span("cDNA: ", style="font-weight:bold"), cdna]),
                            ui.p([ui.span("Protein: ", style="font-weight:bold"), protein]),
                            ui.p([ui.span("Transcript: ", style="font-weight:bold"), transcript])),
                ui.column(8,
                            ui.p([ui.span("Type of variation: ", style="font-weight:bold"), type_of_var]),
                            ui.p([ui.span("Effect: ", style="font-weight:bold"), effect]),
                            ui.p([ui.span("Zygosity: ", style="font-weight:bold"), zygosity]),
                            ui.p([ui.span("Classification: ", style="font-weight:bold"), classification])))
                ,class_="card border-warning mb-3"),class_="card border-warning mb-3")


    # ---------------------------------
    # --------- Related Cases ---------
    # ---------------------------------

    @reactive.effect
    @reactive.event(input.selected_detail_id)
    def load_related_cases():
        """
        Load matches for that Universal_ID but not the same case it is showing
        """
        df = detail_df()

        if df.empty:
            related_df.set(pd.DataFrame())
            return

        vcf_shorthand = df.loc[0]["vcf_shorthand"]
        selected_id = input.selected_detail_id()
        query_related = """
            SELECT m.ID, p.proband_name "Proband", p.case_name "Case"
            FROM Main m
            JOIN Probands p ON m.proband_ID = p.proband_ID
            JOIN Variants v ON m.variant_ID = v.variant_ID
            WHERE v.vcf_shorthand = %s AND m.ID != %s
        """
        related_results = run_query(query_related, (vcf_shorthand, selected_id, ))

        if isinstance(related_results, str):
            related_df.set(pd.DataFrame({"Error": [related_results]}))
        else:
            related_df.set(pd.DataFrame(related_results))


    @output
    @render.data_frame
    def related_cases_table():
        """
        Display results of load_related_cases() in a table
        """
        df = related_df()
        if df.empty:
            return pd.DataFrame()
        if "Error" in df.columns:
            return pd.DataFrame({"Error": [df.iloc[0]['Error']]})

        # this details column has a custom HTML button per row, so the variables can be used in JS
        df["Details"] = [
            ui.HTML(f'<button id="detail_{row["ID"]}" class="btn btn-link" '
                    f'data-proband="{row["Proband"]}" '
                    f'data-caso="{row["Case"]}" '
                    f'data-origin="related">View</button>'
                    )
            for _, row in df.iterrows()
        ]

        return render.DataTable(df.set_index("ID"))



    @output
    @render.ui
    def related_cases_card():
        df_detail = detail_df()
        df_related = related_df()
        if df_detail.empty:
            return None
        if df_related.empty:
            return ui.card(ui.card_header(f"Related Cases", class_="bg-secondary", style="font-size:20px"),
                            ui.p("No Related Cases found."))
        nr_of_rc=len(df_related)
        return ui.card(
            ui.card_header(f"Related Cases ({nr_of_rc})", class_="bg-secondary", style="font-size:20px"),
            ui.output_data_frame("related_cases_table"),
            class_="card border-secondary",
            style="max-height: 300px; overflow-y: auto;")


    # ---------------------------------
    # ------- Case Information --------
    # ---------------------------------
    @output
    @render.ui
    def case_information_card():
        df = detail_df()
        if df.empty:
            return None
        proband = df.loc[0]["proband_name"]
        case = df.loc[0]["case_name"]
        return ui.card(
            ui.card_header(f"Case Information", class_="bg-secondary", style="font-size:20px"),
            ui.p([ui.span("Proband: ", style="font-weight:bold"), proband]),
            ui.p([ui.span("Case: ", style="font-weight:bold"), case]),
            class_="card border-secondary mb-3")


    # --------------------------------
    # ---------- Reset Form ----------
    # --------------------------------
    @reactive.effect
    @reactive.event(input.reset_form)
    def reset_all():
        # Clear reactive values
        matches_df.set(pd.DataFrame())
        detail_df.set(pd.DataFrame())
        related_df.set(pd.DataFrame())
        has_right_content.set(False)
        last_searched_proband.set("")
        last_searched_genomic_pos.set("")

        # Clear inputs using correct update functions
        ui.update_text("proband", value="", session=session)
        ui.update_text("genomic_pos", value="", session=session)
        ui.update_radio_buttons("mode", selected="By Proband", session=session)
        ui.update_select("case_filter", choices=["All"], selected="All", session=session)

        # Trigger page refresh by updating the refresh trigger
        refresh_trigger.set(refresh_trigger.get() + 1)

    @output
    @render.ui
    def right_side_content():
        """
        Renders the right side content only when there's actual content to display
        """
        if not has_right_content.get():
            return None

        return ui.div(
            ui.output_ui("information_card"),
            ui.output_ui("interpretation_card"),
            ui.panel_conditional(
                "input.mode == 'By Proband'",
                ui.output_ui("related_cases_card")),
            ui.panel_conditional(
                "input.mode == 'By Genomic Position'",
                ui.output_ui("case_information_card")),
            ui.input_action_button(id="clear_detail", label="Hide Results", class_="btn-light"))

    @output
    @render.ui
    def refresh_script():
        # This will trigger whenever refresh_trigger changes
        trigger_value = refresh_trigger.get()
        if trigger_value > 0:
            return ui.tags.script("location.reload();")
        return ui.div()


# ---------------------------------
# ------------ Run App ------------
# ---------------------------------
app = App(
    ui=app_ui(NS),  # << instantiate module with ID "main"
    server=lambda input, output, session: app_server(NS)  # << pass ID to server
)