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

mg = mygene.MyGeneInfo()

# Here we present code for our selected user stories. This code is NOT the entire program, and would not run by itself,
# This is only intended to demonstrate methods and classes from select user stories


#########################################################


# 1) Methods for running GSEA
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

##########################################################

# 2) Methods built to help visualize GSEA results

# function used to assemble the GSEA volcano plot figure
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

# helper function to run the assembly of the volcano plot
def pathwayVolcano(result_df):
    result_df = result_df.sort_values(
        by="NES",
        ascending=True,
    ).copy()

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

# function to create pathway connection graph for GSEA second visualization, sort gseaDF before running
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

##################################################################

# 3)  class built for performing the literature lookup function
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

#################################################################


# 4) Not built into a function yet, but this is our implementation of the ortholog finder


# Ortholog Finder
elif which_tool == "Ortholog finder":
    
    st.write("Welcome to the Ortholog finder function.")
    
    # Prompt the user to enter the gene symbol.
    st.write("Please enter the gene symbol for which you would like to find the known orthologs.")
    
    o_gene_symbol = st.text_input("Gene symbol:", key = "o_gene_symbol")
    
    # Prompt the user to select the source and target species for the ortholog search.
    "Please specify the source and target species for your ortholog search."
    "Note: The scientific names for these species are: H. sapiens, M. muscularis, R. norvegicus, C. elegans, D. rerio, and D. melanogaster."
    ortholog_species = {"human", "mouse", "rat", "nematode", "zebrafish", "fruitfly"}

    # Allow the user to select the source species.
    source_species = st.selectbox(
        f"I would like to find an ortholog of {o_gene_symbol} **from**:",
         ortholog_species,
    )

    # Allow the user to select the target species.
    target_species = st.selectbox(
        "**to**:",
         ortholog_species,
    )

    # Establish taxonomy IDs for each species available, which will be used to decipher homologene results.
    taxonomy_ids = {
        "human": 9606,
        "mouse": 10090, 
        "rat": 10116, 
        "nematode": 6239, 
        "zebrafish": 7955, 
        "fruitfly": 7227
    }

    # Obtain the taxonomy ID for the target species that the user chose.
    target_taxonomy_id = taxonomy_ids.get(target_species)

    if o_gene_symbol: # Case in which the gene symbol is provided.
        
        # Query MyGene for the corresponding symbol, name, and homologene information for the symbol the user typed in.
        source_gene = mg.query(
            f"symbol:{o_gene_symbol}",
            species=source_species,
            fields="symbol,name,homologene",
            size=10,
        )

        # Extract the hits for that query.
        source_hit = source_gene.get("hits", [])

        # If the source gene symbol is confirmed to be in the database as belonging to the source species
        # and an ortholog is found in the target species, the target gene name symbol will be displayed for the user.
        if source_hit:

            # Extract the top hit of the MyGene query.
            top_source_hit = source_hit[0]
            # Extract the properly capitalized source species gene for displaying to the user later
            source_gene = top_source_hit.get("symbol", [])
            # Extract the homologs for that top hit.
            homologs = top_source_hit.get("homologene", {})
            list_of_genes = homologs.get("genes", [])
            # Establishing the target_gene variable and setting it to None.
            target_gene = None

            # Searching and finding the gene that corresponds to the species the user chose.
            for taxid, entrez_id in list_of_genes:
                if taxid == target_taxonomy_id:
                    target_gene_symbol = mg.getgene(entrez_id, fields = "symbol")
                    target_gene = target_gene_symbol.get("symbol", [])
                else:
                    continue

            # If the target_gene variable still contains None, this means that no ortholog was found in the target species.
            # Display that there were no orthologs found.
            if target_gene == None:
                st.warning(
                f'There are no orthologs found for {o_gene_symbol} in {target_species}.'
            )

            # Display the ortholog found.
            st.write(
                f"The {target_species} gene that is an ortholog of **{source_gene}** in {source_species} is "
                f"**{target_gene}**."
            )

        else:
            # The ortholog of that gene in the selected species was not found.
            # Display that there were no orthologs found.
            st.warning(
                f'There are no orthologs found for {o_gene_symbol} in {target_species}.'
            )
