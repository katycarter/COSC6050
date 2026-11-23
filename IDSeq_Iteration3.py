import pandas as pd
import numpy as np
import mygene
import streamlit as st
import streamlit.components.v1 as components
import networkx as nx
import gseapy as gp
import matplotlib.pyplot as plt
import html
import plotly.express as px
import time
import uuid
import httpx

from datetime import datetime
from pathlib import Path
from gseapy import enrichment_map
from pyvis.network import Network
from matplotlib import colormaps
from matplotlib.colors import Normalize, to_hex
from Bio import Entrez, Medline


# Streamlit UI layout settings:
# Set the page to wide layout
st.set_page_config(layout="wide")
# Setting sidebars
which_tool = st.sidebar.radio(f"**Please select an analysis:**", 
                              ["Single gene lookup",
                               "CSV loader",
                               "PubMed Lookup",
                               "Ortholog finder"])

mg = mygene.MyGeneInfo()


# method to sort and select positive pathway hits, cutoff is 1.5 by default, but can be overridden
# returns the sorted and selected results
def selectPosPathways(gseaResult, cutoff = 1.5):
    # first sort by positive, descending values
    res_sorted = gseaResult.res2d.loc[
        gseaResult.res2d["NES"].sort_values(ascending=False).index
    ]

    # set hard cutoff for greater than 1.5 to remove negative selections
    res_sorted = res_sorted[res_sorted['NES'] > cutoff]
    return res_sorted

# method to sort and select negative pathway hits, cutoff is -1.5 by default, but can be overridden
# returns the sorted and selected results
def selectNegPathways(gseaResult, cutoff = -1.5):
    # first sort by positive, descending values
    res_sorted = gseaResult.res2d.loc[
        gseaResult.res2d["NES"].sort_values(ascending=False).index
    ]

    # set hard cutoff for greater than 1.5 to remove negative selections
    res_sorted = res_sorted[res_sorted['NES'] < cutoff]
    return res_sorted

# function for running GSEA, returns a GSEA object
def runGSEA(result, gene_col, sort_col):
    if species_select == "mouse":
        gene_sets = 'mh.all.v2026.2.Mm.symbols.gmt'
    elif species_select == "human":
        gene_sets = 'MSigDB_Hallmark_2020'

    # get the gene list from the df, sort by selected col
    ranked_genes = result[[gene_col, sort_col]].dropna()
    ranked_genes = ranked_genes.sort_values(sort_col, ascending=False)

    pre_res = gp.prerank(
        rnk=ranked_genes,
        gene_sets=gene_sets,
        outdir=None,
        permutation_num=1000,
        seed=42,
    )

    # Remove the hallmark label for simplicity in plotting
    pre_res.res2d['Term'] = pre_res.res2d['Term'].str.replace(
        r'^HALLMARK_', '', regex=True
    )
    return pre_res



#     return "\n".join(lines)
def wrap_items(items, max_chars=35, line_break="\n"):
    if isinstance(items, str):
        elements = items.split(";")
    else:
        elements = items

    elements = [
        str(item).strip()
        for item in elements
        if str(item).strip()
    ]

    lines = []
    current_line = ""

    for item in elements:
        candidate = f"{current_line}; {item}" if current_line else item

        if len(candidate) > max_chars and current_line:
            lines.append(current_line)
            current_line = item
        else:
            current_line = candidate

    if current_line:
        lines.append(current_line)

    return line_break.join(lines)

def assembleVolcano(result_df):
    fig = px.scatter(
        result_df,
        x="jitter_NES",
        y="-log10FDR",
        color="NES",
        title="Pathways Enriched",
        template="plotly_white",
        color_continuous_scale="Viridis",
        custom_data=[
            "genes_hover",
            "Tag %",
            "FDR q-val",
            "FWER p-val",
            "Term",
        ],
    )

    fig.update_traces(
        hovertemplate=(
            "<b>Pathway:</b> %{customdata[4]}<br>"
            "<b>Normalized Enrichment Score (NES):</b> %{x:.2f}<br>"
            "<b>FWER p-val:</b> %{customdata[3]:.3g}<br>"
            "<b>FDR q-val:</b> %{customdata[2]:.3g}<br>"
            "<b>Genes found in pathway:</b> %{customdata[1]}<br>"
            "<b>Leading Edge Genes:</b><br>%{customdata[0]}"
            "<extra></extra>"
        ),
        marker=dict(size=8),
    )

    fig.update_layout(
        xaxis_title="Normalized Enrichment Score (NES)",
        yaxis_title="-log10(FDR)",
        xaxis_title_font=dict(size=14),
        yaxis_title_font=dict(size=14),
    )

    fig.add_vline(
        x=1.5, line_dash="dash", line_color="gray"
    )
    fig.add_vline(
        x=-1.5, line_dash="dash", line_color="gray"
    )
    fig.add_hline(
        y=-np.log10(0.05 + 10**-20),
        line_dash="dash",
        line_color="red",
    )

    return fig


def pathwayVolcano(result_df):
    result_df = result_df.sort_values(
        by="NES",
        ascending=True,
    ).copy()

    #result_df["genes_hover"] = result_df["Lead_genes"].apply(wrap_items)
    result_df["genes_hover"] = result_df["Lead_genes"].apply(
        lambda x: wrap_items(x, max_chars=35, line_break="<br>")
    )

    result_df["-log10FDR"] = -np.log10(
        result_df["FDR q-val"] + 10**-20
    )

    # Use the input DataFrame's length, not a global variable
    result_df["jitter_NES"] = (
        result_df["NES"]
        + np.random.uniform(-0.15, 0.15, size=len(result_df))
    )

    return assembleVolcano(result_df)

# function to create pathway connection graph, sort gseaDF before running
def pathwayConnectionGraph(sorted_results, height="750px", width="100%"):
    # Build pathway enrichment map
    nodes, edges = enrichment_map(sorted_results)

    # Construct graph
    G = nx.from_pandas_edgelist(
        edges,
        source="src_idx",
        target="targ_idx",
        edge_attr=[
            "jaccard_coef",
            "overlap_coef",
            "overlap_genes",
        ],
    )

    # Create interactive PyVis network
    net = Network(
        height=height,
        width=width,
        bgcolor="#ffffff",
        font_color="#222222",
        directed=False,
        notebook=False,
        cdn_resources="in_line",
    )

    # Color nodes by NES
    nes_values = nodes.loc[list(G.nodes()), "NES"].astype(float)
    max_abs_nes = max(abs(nes_values).max(), 1e-9)
    norm = Normalize(vmin=-max_abs_nes, vmax=max_abs_nes)
    cmap = colormaps["viridis"]

    # Add nodes
    for node_id in G.nodes():
        row = nodes.loc[node_id]

        nes = float(row["NES"])
        hits_ratio = float(row["Hits_ratio"])

        pathway_name = str(row["Term"])

        # HTML-escape text displayed in tooltips
        title = (
            f"{html.escape(pathway_name)} \n"
            f"NES: {nes:.3f} \n"
            f"Tag %: {row['Tag %']:} \n"
            f"FDR q-val: {row['FDR q-val']:.3f} \n"
            f"FWER: {row['FWER p-val']:.3f}"
        )

        net.add_node(
          str(node_id),
          label=pathway_name,
          title=title,
          color=to_hex(cmap(norm(nes))),
          size=max(10, min(35, hits_ratio * 100)),
          borderWidth=1,
          font={
              "size": 12,
              "face": "Arial"
          },
        )

    # Add edges
    for source, target, data in G.edges(data=True):
        jaccard = float(data.get("jaccard_coef", 0))
        overlap = float(data.get("overlap_coef", 0))
        genes = data.get("overlap_genes", "")

        # Handle missing overlap genes
        if genes is None:
            genes = ""

        gene_list = [
            gene.strip()
            for gene in str(genes).split(",")
            if gene.strip()
        ]

        wrapped_genes = wrap_items(gene_list, max_chars=35)

        tooltip = (
            f"Jaccard similarity: {jaccard:.3f} \n"
            f"Overlap coefficient: {overlap:.3f} \n"
            f"Shared genes ({len(gene_list)}):\n"
            f"{html.escape(wrapped_genes)}"
        )

        net.add_edge(
            str(source),
            str(target),
            value=max(jaccard, 0.001),
            title=tooltip,
            color="#999999",
        )

    # Configure interactive physics and appearance
    net.set_options("""
      {
        "nodes": {
          "shape": "dot",
          "scaling": {
            "min": 10,
            "max": 35
          },
          "font": {
            "size": 12,
            "strokeWidth": 3,
            "strokeColor": "#ffffff"
          }
        },
        "edges": {
          "smooth": {
            "type": "continuous"
          },
          "scaling": {
            "min": 1,
            "max": 5
          },
          "color": {
            "color": "#aaaaaa",
            "highlight": "#555555"
          }
        },
        "physics": {
          "enabled": true,
          "solver": "forceAtlas2Based",
          "forceAtlas2Based": {
            "gravitationalConstant": -100,
            "centralGravity": 0.005,
            "springLength": 200,
            "springConstant": 0.04,
            "damping": 0.6,
            "avoidOverlap": 1
          },
          "minVelocity": 0.75,
          "stabilization": {
            "enabled": true,
            "iterations": 500,
            "fit": true
          }
        },
        "interaction": {
          "hover": true,
          "navigationButtons": true,
          "zoomView": true,
          "dragView": true
        }
      }
      """)

    return net



class ParquetDatabase:

    def __init__(self, directory="."):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)

    def get_available_species(self):
        """Return unique species with available Parquet databases."""

        species = {
            path.stem.rsplit("_", 1)[0]
            for path in self.directory.glob("*.parquet")
        }

        return sorted(species, key=str.casefold)

    def get_latest_database(self, species):
        """Return the newest database file for a species."""

        files = list(
            self.directory.glob(f"{species}_*.parquet")
        )

        if not files:
            return None

        # Sort using the date portion of the filename.
        files.sort(
            key=lambda path: datetime.strptime(
                path.stem.rsplit("_", 1)[1], "%Y-%m-%d"
            ),
            reverse=True,
        )

        return files[0]

    def load_database(self, ref_path):
        """Load a Parquet database into a DataFrame."""

        ref_path = Path(ref_path)

        if not ref_path.exists():
            raise FileNotFoundError(ref_path)

        return pd.read_parquet(ref_path)

    def update_database(self, ref_path, species):
        """
        Download and create a replacement Parquet database.

        The existing database is preserved until the new database
        has been successfully written and validated.
        """

        ref_path = Path(ref_path)

        fields = (
            "symbol,name,summary,entrezgene,"
            "taxid,type_of_gene"
        )

        max_attempts = 4

        # Retrieve records with retry handling.
        for attempt in range(1, max_attempts + 1):
            try:
                res = mg.query(
                    "*",
                    species=species,
                    fields=fields,
                    fetch_all=True
                )

                gene_list = pd.DataFrame(list(res))
                break

            except httpx.HTTPStatusError as e:
                status = e.response.status_code

                if status < 500 or attempt == max_attempts:
                    raise

                time.sleep(2 ** attempt)

        if gene_list.empty:
            raise RuntimeError(
                f"No records retrieved for {species}."
            )

        if "symbol" not in gene_list.columns:
            raise RuntimeError(
                "Retrieved data is missing the symbol column."
            )

        gene_list["lowerSymbol"] = (
            gene_list["symbol"]
            .astype("string")
            .str.casefold()
        )

        # Generate the new database filename.
        today = datetime.now().date()
        new_path = self.directory / (
            f"{species}_{today}.parquet"
        )

        # Generate a unique temporary filename.
        temp_path = self.directory / (
            f".{uuid.uuid4().hex}.tmp.parquet"
        )

        try:
            # Write and validate the new database.
            gene_list.to_parquet(temp_path, index=False)

            pd.read_parquet(temp_path)

            # Replace the destination only after validation.
            temp_path.replace(new_path)

        finally:
            temp_path.unlink(missing_ok=True)

        # Remove the old database only after the new one exists.
        if ref_path != new_path and ref_path.exists():
            ref_path.unlink()

        return new_path


class pubmed_lookup:

    def __init__(self, email, tool="IDSeq", api_key=None):

        Entrez.email = email
        Entrez.tool = tool

        if api_key:
            Entrez.api_key = api_key

        self.species_terms = {
            "human": '"Humans"[MeSH Terms]',
            "homo sapiens": '"Humans"[MeSH Terms]',

            "mouse": '"Mice"[MeSH Terms]',
            "mice": '"Mice"[MeSH Terms]',
            "mus musculus": '"Mice"[MeSH Terms]'
        }
            

    def search_gene(self, gene_symbol, species, max_articles=5):

        """
        Search PubMed for articles associated with a specified gene symbol
        and restrict results to selected species.
        """

        # Validate gene symbol
        if not isinstance(gene_symbol, str) or not gene_symbol.strip():
            raise ValueError("Please enter a valid gene symbol.")

        # Validate species
        if not isinstance(species, str) or not species.strip():
            raise ValueError("Please select a species.")

        # Validate article number
        if not isinstance(max_articles, int) or max_articles < 1:
            raise ValueError("Number of articles must be at least 1.")

        gene_symbol = gene_symbol.strip()
        species = species.strip().casefold()

        # Species filter
        if species not in self.species_terms:
            raise ValueError(f"Species '{species}' is not currently supported")
        species_filter = self.species_terms[species]

        
        #combine gene symbol and species filter
        search_term = (
            f'"{gene_symbol}"[Title/Abstract] AND '
            f'{species_filter}')
        

        # Search PubMed.
        with Entrez.esearch(
            db="pubmed",
            term=search_term,
            retmax=max_articles,
            sort="relevance"
        ) as handle:

            search_results = Entrez.read(handle)

        pubmed_ids = search_results["IdList"]

        columns = [
            "Gene Symbol",
            "PMID",
            "Title",
            "Authors",
            "Journal",
            "Publication Date",
            "PubMed URL"
        ]

        if not pubmed_ids:
            return pd.DataFrame(columns=columns)

        # Retrieve article records.
        with Entrez.efetch(
            db="pubmed",
            id=",".join(pubmed_ids),
            rettype="medline",
            retmode="text"
        ) as handle:

            records = list(Medline.parse(handle))

        articles = []

        for record in records:

            pmid = record.get("PMID", "")

            articles.append({

                "Gene Symbol": gene_symbol,
                
                "Species": species,

                "PMID": pmid,

                "Title": record.get("TI", "Title unavailable"),

                "Authors": "; ".join(
                    record.get("AU", [])
                ),

                "Journal": record.get(
                    "JT", "Journal unavailable"
                ),

                "Publication Date": record.get(
                    "DP", "Date unavailable"
                ),

                "PubMed URL": (
                    f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
                    if pmid else ""
                )
            })

        return pd.DataFrame(articles, columns=columns)


# Initialize PubMed lookup.
pubmed = pubmed_lookup(
    email="your_email@example.com"
)


# Cache PubMed searches for one hour.
@st.cache_data(ttl=3600, show_spinner=False)
def cached_pubmed_search(gene_symbol, species, max_articles):

    return pubmed.search_gene(
        gene_symbol=gene_symbol,
        species=species,
        max_articles=max_articles
    )





st.header("IDSeq")

st.subheader("Welcome to IDSeq, the tool that helps to bridge differential expression data and biological interpretation.")

# Initialise database manager.
db = ParquetDatabase(directory=".")

# Retrieve available species.
parquet_species_available = db.get_available_species()

if not parquet_species_available:
    st.warning("No Parquet databases available.")
    st.stop()

st.space(size="small")

st.subheader("Before we begin, we need some information from you.")

# Species selection.
st.write("Which species are you interested in studying?")
species_select = st.selectbox(
    "Species currently available in IDSeq:",
    parquet_species_available,
)

# Find the latest database.
ref_path = db.get_latest_database(species_select)

if ref_path is None:
    st.error(f"No database found for {species_select}.")
    st.stop()

# Load database.
ref = db.load_database(ref_path)

# Display database information.
date_of_db_creation = ref_path.stem.rsplit("_", 1)[1]

st.space(size="small")

st.write(
    f"Date of the last {species_select} database creation: "
    f"{date_of_db_creation}."
)

st.write(
    "Would you like to update the database? Warning: this can take a while..."
)

st.write("Note: if you do not wish to update the database, proceed without clicking the button.")

# Update database.
if st.button("Update database"):

    try:
        with st.spinner(
            "Updating database. This will take several minutes..."
        ):

            ref_path = db.update_database(
                ref_path,
                species_select,
            )

            # Reload the newly created database.
            ref = db.load_database(ref_path)

        st.success("Database updated successfully!")

    except Exception as e:
        st.error(f"Database update failed: {e}")



# Function for looking up a gene symbol.
def lookup(query_symbol):
    matching_row = ref.loc[
        ref["lowerSymbol"] == query_symbol.casefold()
    ]
    return matching_row


# Function for uploading a CSV file.
def csv_uploader() -> pd.DataFrame | None:
    # Prompt the user to upload a CSV file.
    upload_file = st.file_uploader(
        "Upload your CSV",
        type=["csv"],
    )

    if upload_file is not None:
        df = pd.read_csv(upload_file)

        st.success("CSV uploaded successfully")
        st.write(
            f"Your file contains {df.shape[0]} genes "
            f"and {df.shape[1]} columns."
        )
        st.write("Preview:")
        st.dataframe(df.head())

        return df

    else:
        st.warning("No gene databases found.")
        return None

st.space(size="small")

st.subheader("Now, you are ready to begin your analysis!")
st.write("Please select your desired analysis tool in the sidebar.")

st.space(size="small")

# Single-gene lookup tool.
if which_tool == "Single gene lookup":
    "Welcome to the single gene lookup function."
    "Please enter the gene symbol you would like to look up."

    gene_symbol = st.text_input("Gene symbol:")

    if gene_symbol:  # Case in which the gene symbol is provided.
        # Extract the matching row from the database.
        gene_res = lookup(gene_symbol)

        if not gene_res.empty:
            # gene symbol was found
            # Display the gene information.
            st.subheader("Gene name and Entrez ID:")

            st.write(
                f"The full gene name for **{gene_symbol}** is "
                f"**{gene_res['name'].iloc[0]}**."
            )
            st.write(
                f"**Entrez ID: {gene_res['entrezgene'].iloc[0]}**"
            )
            st.write(
                f"**Gene type: {gene_res['type_of_gene'].iloc[0]}**"
            )

            summary = gene_res["summary"].iloc[0]

            if pd.notna(summary):
                # The gene was found and the summary contains a value.
                st.write(f"**Summary: {summary}**")
            else:
                # The gene was found, but the summary is missing.
                st.write("Sorry, no summary is available for that gene.")

            

            st.subheader("Related PubMed Articles")
            st.write("Note: Articles are retreived using PubMed MeSH filters.",
             "Not all articles may be relevant to selected species.")

            num_articles = st.number_input(
                "Number of PubMed articles to retrieve: ",
                min_value = 1,
                max_value = 10,
                value = 5,
                key = "single_gene_pubmed_number")

            if st.button("Search PubMed", key = "single_gene_pubmed_button"):
                with st.spinner("Searching PubMed..."):
                    try:
                        pubmed_results = cached_pubmed_search(
                            gene_symbol,
                            species_select,
                            int(num_articles))
                        if not pubmed_results.empty:
                            st.success(f"Retrieved {len(pubmed_results)} articles.")
                            st.dataframe(pubmed_results, use_container_width=True)
                            st.download_button(
                                label = "Download PubMed Results",
                                data = pubmed_results.to_csv(index=False),
                                file_name = f"{gene_symbol}_pubmed_results.csv",
                                mime = "text/csv",
                                key = "single_gene_pubmed_download")
                        else:
                            st.info("No PubMed articles were found for this gene.")
                    except Exception as e:
                        st.error(f"PubMed lookup failed: {e}")

        else:
            # The gene symbol was not found.
            st.warning(
                f'No record of the gene: "{gene_symbol}", '
                "please try a different gene symbol."
            )
 

# CSV loader tool.
elif which_tool == "CSV loader":

    st.write("Welcome to the CSV loader function.")

    df = csv_uploader()

    if df is not None:

        # Select the gene symbol column.
        gene_col = st.selectbox(
            "Which column is the gene symbol column?",
            df.columns,
            key="csv_gene_column"
        )

        # Match uploaded genes to the reference database.
        result = pd.merge(
            df,
            ref,
            left_on=gene_col,
            right_on="symbol",
            how="inner",
        )

        # Display annotated sample output.
        st.subheader("Sample Output:")
        st.dataframe(result.head())

        # Allow the user to download annotated data.
        st.subheader("Save annotated data!")

        st.download_button(
            label="Download CSV",
            data=result.to_csv(index=False),
            file_name="gene_results.csv",
            mime="text/csv",
        )

        # Choose which analysis to perform.
        st.divider()
        st.subheader("Additional Analysis")

        analysis_choice = st.selectbox(
            "What would you like to do with your gene list?",
            [
                "-- Select an option --",
                "Run GSEA",
                "PubMed Lookup"
            ],
            key="csv_analysis_choice"
        )

        # --------------------------------------------------
        # OPTION 1: RUN GSEA
        # --------------------------------------------------

        if analysis_choice == "Run GSEA":

            st.subheader("Running GSEA for Enriched Pathways")

            sort_col = st.selectbox(
                "Which column do you wish to sort genes with for GSEA?",
                ["-- Select a column --"] + list(df.columns),
                key="gsea_sort_column"
            )

            if sort_col == "-- Select a column --":

                st.info("Please select a column to sort genes on before running GSEA.")

            else:

                st.write(
                    "Genes are being ranked for GSEA based on the selected column. "
                    "Select a different column to change the ranking."
                )

                # Sort genes in descending order.
                df_sorted = df.sort_values(
                    by=sort_col,
                    ascending=False,
                )

                # Run GSEA.
                gseaResult = runGSEA(result, gene_col, sort_col)

                # Prepare GSEA results for download.
                gseaResultForDL = gseaResult.res2d.sort_values(
                    by="NES",
                    ascending=False
                )

                st.dataframe(gseaResultForDL)

                st.download_button(
                    label="Download GSEA Results",
                    data=gseaResultForDL.to_csv(index=False),
                    file_name="gsea_results.csv",
                    mime="text/csv",
                )

                # Display enriched pathways.
                st.subheader("Displaying enriched pathways")

                fig = pathwayVolcano(gseaResult.res2d)

                st.plotly_chart(
                    fig,
                    use_container_width=True,
                    key="pathway_volcano",
                )

                st.write(
                    "How to use this plot: "
                    "Each point represents a pathway that is enriched or de-enriched. "
                    "Points above the red dashed line have an FDR Q-value < 0.05. "
                    "Points outside the gray vertical lines have an NES < -1.5 or > 1.5. "
                    "Each point can be hovered over to display pathway information. "
                    "FDR Q-value: Expected proportion of false positives among statistically significant pathways. "
                    "FWER p-value: Chance of one false positive across all tests. "
                    "Genes found in pathway: Genes enriched in the dataset / total genes associated with that pathway. "
                    "Leading edge genes: Genes in the dataset that influenced the enrichment of that pathway."
                )

                # Positively enriched pathway network.
                st.subheader("Positively Enriched Pathway Network")

                st.write(
                    "This interactive graph shows the top enriched pathways and "
                    "which genes connect them. Pathways are selected using NES > 1.5. "
                    "Pathways that do not share genes will not appear."
                )

                pos = selectPosPathways(gseaResult)

                net = pathwayConnectionGraph(
                    pos,
                    height="750px",
                    width="100%"
                )

                html_content = net.generate_html()

                components.html(
                    html_content,
                    height=800,
                    scrolling=False,
                )

                # Negatively enriched pathway network.
                st.subheader("Negatively Enriched Pathway Network")

                st.write(
                    "This interactive graph shows the top negatively enriched pathways "
                    "and which genes connect them. Pathways are selected using NES < -1.5. "
                    "Pathways that do not share genes will not appear."
                )

                neg = selectNegPathways(gseaResult)

                net = pathwayConnectionGraph(
                    neg,
                    height="750px",
                    width="100%"
                )

                html_content = net.generate_html()

                components.html(
                    html_content,
                    height=800,
                    scrolling=False,
                )

        # --------------------------------------------------
        # OPTION 2: PUBMED LOOKUP
        # --------------------------------------------------

        elif analysis_choice == "PubMed Lookup":

            st.subheader("PubMed Article Lookup")
            st.write(
                "Search PubMed for research articles related to the genes "
                "in your uploaded CSV. Searches will be restricted to the "
                "species selected at the beginning of the application.")

            # Get unique gene symbols from the uploaded CSV.
            genes_to_search = (
                df[gene_col]
                .dropna()
                .astype(str)
                .str.strip()
            )

            genes_to_search = [
                gene for gene in genes_to_search.unique()
                if gene
            ]

            total_genes = len(genes_to_search)

            st.write(f"**Unique gene symbols found in CSV:** {total_genes}")

            # Let the user choose how many genes to search.
            num_genes = st.number_input(
                "How many gene symbols would you like to search?",
                min_value=1,
                max_value=max(1, total_genes),
                value=min(10, max(1, total_genes)),
                step=1,
                key="csv_pubmed_gene_count"
            )

            # Let the user choose how many articles per gene.
            num_articles = st.number_input(
                "Maximum number of articles per gene:",
                min_value=1,
                max_value=20,
                value=5,
                step=1,
                key="csv_pubmed_article_count"
            )

            st.write(
                f"IDSeq will search {int(num_genes)} gene symbols "
                f"and retrieve up to {int(num_articles)} articles per gene."
            )

            if st.button("Search PubMed", key="csv_pubmed_search"):

                # Select the requested number of genes.
                selected_genes = genes_to_search[:int(num_genes)]

                all_articles = []
                failed_genes = []

                progress_bar = st.progress(0)
                status_text = st.empty()

                # Search PubMed for each selected gene.
                for i, gene in enumerate(selected_genes):

                    status_text.write(
                        f"Searching PubMed for {gene} "
                        f"({i + 1} of {len(selected_genes)})..."
                    )

                    try:

                        gene_articles = cached_pubmed_search(
                            gene,
                            species_select,
                            int(num_articles)
                        )

                        if not gene_articles.empty:
                            all_articles.append(gene_articles)

                    except Exception as e:

                        failed_genes.append(gene)

                        st.warning(
                            f"PubMed search failed for {gene}: {e}"
                        )

                    progress_bar.progress(
                        (i + 1) / len(selected_genes)
                    )

                status_text.write("PubMed search completed.")

                # Combine results from all genes.
                if all_articles:

                    pubmed_results = pd.concat(
                        all_articles,
                        ignore_index=True
                    )

                    st.success(
                        f"Found {len(pubmed_results)} articles "
                        f"for {len(selected_genes)} genes searched."
                    )

                    st.dataframe(pubmed_results)

                    st.download_button(
                        label="Download PubMed Results",
                        data=pubmed_results.to_csv(index=False),
                        file_name="pubmed_results.csv",
                        mime="text/csv",
                    )

                else:

                    st.info(
                        "No PubMed articles were found for the selected genes."
                    )

                if failed_genes:

                    st.warning(
                        "Some genes could not be searched: "
                        + ", ".join(failed_genes)
                    )

                    
# PubMed Tool
elif which_tool == "PubMed Lookup":
    "Welcome to the PubMed lookup tool."
    "Please enter the gene symbol you would like to search."

    gene_symbol_pm = st.text_input("Gene Symbol: ")

    st.write("Note: Articles are retreived using PubMed MeSH filters.",
             "Not all articles may be relevant to selected species.")

    num_articles = st.number_input(
        "Number of PubMed articles to retrieve: ",
        min_value = 1,
        max_value = 10,
        value = 5,
        key = "single_gene_pubmed_number")

    if st.button("Search PubMed", key = "single_gene_pubmed_button"):
        with st.spinner("Searching PubMed..."):
            try:
                pubmed_results = cached_pubmed_search(
                    gene_symbol_pm,
                    species_select,
                    int(num_articles))
                if not pubmed_results.empty:
                    st.success(f"Retrieved {len(pubmed_results)} articles.")
                    st.dataframe(pubmed_results, use_container_width=True)
                    st.download_button(
                        label = "Download PubMed Results",
                        data = pubmed_results.to_csv(index=False),
                        file_name = f"{gene_symbol_pm}_pubmed_results.csv",
                        mime = "text/csv",
                        key = "single_gene_pubmed_download")
                else:
                    st.info("No PubMed articles were found for this gene.")
            except Exception as e:
                st.error(f"PubMed lookup failed: {e}")




# Ortholog Finder
elif which_tool == "Ortholog finder":
    
    st.write("Welcome to the Ortholog finder function.")
    
    # Prompt the user to select the source and target species for the ortholog search.
    "Please specify the source and target species for your ortholog search."
    "Note: The scientific names for these species are: H. sapiens, M. muscularis, R. norvegicus, C. elegans, D. rerio, and D. melanogaster."
    ortholog_species = ["human", 
                        "mouse", 
                        "rat", 
                        "nematode", 
                        "zebrafish", 
                        "fruitfly"]

    # Allow the user to select the source species.
    source_species = st.selectbox(
        f"I would like to find an ortholog of a gene **from**:",
         ortholog_species,
    )

    # Allow the user to select the target species.
    target_species = st.selectbox(
        "**to**:",
         ortholog_species,
    )

    # Prompt the user to enter the gene symbol.
    st.write("Please enter the gene symbol for which you would like to find the known orthologs.")
    
    o_gene_symbol = st.text_input("Gene symbol:", key = "o_gene_symbol")

    # If there were any extra spaces, get rid of those before proceeding
    o_gene_symbol = o_gene_symbol.strip()
    

    # Establish taxonomy IDs for each species available, which will be used to decipher homologene results.
    taxonomy_ids = {
        "human": 9606,
        "mouse": 10090, 
        "rat": 10116, 
        "nematode": 6239, 
        "zebrafish": 7955, 
        "fruitfly": 7227
    }

    # Obtain the taxonomy ID for the source species.
    source_taxonomy_id = taxonomy_ids.get(source_species)

    # Obtain the taxonomy ID for the target species that the user chose.
    target_taxonomy_id = taxonomy_ids.get(target_species)

    if  st.button("Find Ortholog"): # Case in which the user presses the button, "Find Ortholog"
        
        # Query MyGene for the corresponding symbol, name, and homologene information for the symbol the user typed in.
        source_gene = mg.query(
            o_gene_symbol,
            scopes = "symbol",
            species=source_taxonomy_id,
            fields="symbol,name,homologene",
            size=10,
        )

        # Initialize the source_hit variable as "None"
        source_hit = None
        # Extract the hits for that query.
        source_hit = source_gene.get("hits", [])

        # Marker to determine which hit contains the correct symbol and target species orthologs
        marker = 0

        # Booleans to determine whether certain things were found
        symbol_found = False
        symbol_matches = False
        homologene_info_found = False

        # If the query comes back with at least one hit
        if source_hit:

            # Search the hits until you find one that matches the symbol of interest and contains homologene data
            # For each hit, if the source hit has appropriate homologene data, it is extracted. Otherwise, go to the next hit.
            for hit in source_hit:
                hit_symbol = hit.get("symbol") or ""
                hit_homologs = hit.get("homologene")
                hit_homolog_genes = (hit_homologs or {}).get("genes") or []
                
                if hit_symbol.lower() == o_gene_symbol.lower():
                    symbol_found = True
                    symbol_matches = True
                
                if hit_homologs != None and hit_homolog_genes:
                    homologene_info_found = True

                if symbol_matches == True and homologene_info_found == True:
                    break

                # Reset these booleans to false if both weren't true at the same time
                symbol_matches = False
                homologene_info_found = False

                marker += 1


            # If a matching symbol was found with homologene data, then proceed. Otherwise, the gene was not found and the user receives that message.
            if marker < len(source_hit):

                # Extract that hit of the MyGene query.
                top_source_hit = source_hit[marker]
                # Extract the properly capitalized source species gene for displaying to the user later
                source_gene = top_source_hit.get("symbol") or ""
                # Extract the homologs for that top hit.
                homologs = top_source_hit.get("homologene") or {}
                list_of_genes = homologs.get("genes") or []
                # Establishing the target_gene variable and setting it to None.
                target_gene = None
                
                # Establishing target_genes variable in case there are multiple orthologs returned
                target_genes = []

                # Searching and finding the gene that corresponds to the species the user chose.
                for taxid, entrez_id in list_of_genes:
                    
                    # If the species is found in the list of homologs, stop searching.
                    if taxid == target_taxonomy_id:
                        target_gene_symbol = mg.getgene(entrez_id, fields = "symbol")
                        target_gene = target_gene_symbol.get("symbol")

                        # If multiple putative orthologs were found, append those as well to the results each time it loops.
                        target_genes.append(target_gene)

                    
                # If putative ortholog(s) were found (there may be multiple), display them for the user.
                if target_genes:
                    
                    st.write(
                    f"According to existing HomoloGene records, the putative ortholog(s) for {source_gene} in the {target_species} include the following:"
                    )

                    for gene in target_genes:
                        st.write(f"{gene}")
                
                    # Otherwise, there is no ortholog found.
                else:
                    st.warning(
                    f'There were no putative orthologs found in HomoloGene records for {o_gene_symbol} in {target_species}.'
                    )
            
            # If no hit was found matching the user's entry and containing homologene data: 
            else:

                # If the symbol was at least found, this means the ortholog info is probably just not available.
                if symbol_found == True:
                    st.warning(
                    f"{o_gene_symbol} was found in the {source_species} gene database. However, ortholog information was not available in HomoloGene for that gene symbol."
                    )
                # Otherwise, this means that the symbol was not even found.
                else:
                    st.warning(
                    f"{o_gene_symbol} was not found in the {source_species} gene database. Please ensure that the gene spelling and source species are correct."
                    )

        # If the gene came back with no hits matching the user's entry,
        # this also means that the gene was not found, and the user should check spelling and source species.
        else:
            st.warning(
            f"{o_gene_symbol} was not found in the gene database. Please ensure that the gene spelling and source species are correct."
            )
            
