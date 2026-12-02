import pandas as pd
import numpy as np
import mygene
import streamlit as st
import streamlit.components.v1 as components
import networkx as nx
import gseapy as gp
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
# Note that this requires a hidden folder titled ".streamlit" in which to place config.toml
# Set the page to wide layout
st.set_page_config(layout="wide")
st.logo("logo.jpg", size="large")
# Setting sidebars
which_tool = st.sidebar.radio(f"**Please select an analysis:**", 
                              ["Single gene lookup",
                               "CSV loader",
                               "PubMed Lookup",
                               "Ortholog finder"])

mg = mygene.MyGeneInfo()


class GSEAAnalyzer:

    GENE_SETS = {
        "mouse": "mh.all.v2026.2.Mm.symbols.gmt",
        "human": "MSigDB_Hallmark_2020",
    }

    def __init__(self, species="mouse", gene_sets=None):
        self.species = species.lower()

        if gene_sets is None:
            if self.species not in self.GENE_SETS:
                raise ValueError(
                    f"Unsupported species: {species}. "
                    f"Choose from {list(self.GENE_SETS)}."
                )
            gene_sets = self.GENE_SETS[self.species]

        self.gene_sets = gene_sets
        self.results = None

    
    # Analysis
    def run(
        self,
        result,
        gene_col,
        sort_col,
        permutation_num=1000,
        seed=42,
        **kwargs,
    ):
        
        ranked_genes = result[[gene_col, sort_col]].dropna().copy()

        ranked_genes = ranked_genes.sort_values(
            sort_col,
            ascending=False,
        )

        self.results = gp.prerank(
            rnk=ranked_genes,
            gene_sets=self.gene_sets,
            outdir=None,
            permutation_num=permutation_num,
            seed=seed,
            **kwargs,
        )

        # Simplify pathway names for plotting
        self.results.res2d["Term"] = (
            self.results.res2d["Term"]
            .str.replace(r"^HALLMARK_", "", regex=True)
        )

        return self.results

    @property
    def res2d(self):
        """Convenience accessor for the GSEA results DataFrame."""

        if self.results is None:
            raise RuntimeError("Run GSEA before accessing results.")

        return self.results.res2d


    # Pathway filtering
    def select_pathways(self, direction="positive", cutoff=None):

        if direction not in ("positive", "negative"):
            raise ValueError(
                "direction must be 'positive' or 'negative'."
            )

        if cutoff is None:
            cutoff = 1.5 if direction == "positive" else -1.5

        if direction == "positive" and cutoff < 0:
            raise ValueError("Positive cutoff must be non-negative.")

        if direction == "negative" and cutoff > 0:
            raise ValueError("Negative cutoff must be non-positive.")

        ascending = direction == "negative"

        sorted_results = self.res2d.sort_values(
            "NES",
            ascending=ascending,
        )

        if direction == "positive":
            return sorted_results[
                sorted_results["NES"] > cutoff
            ]

        return sorted_results[
            sorted_results["NES"] < cutoff
        ]

# select positive or negatively enriched pathways
    def select_pos_pathways(self, cutoff=1.5):
        return self.select_pathways(
            direction="positive",
            cutoff=cutoff,
        )

    def select_neg_pathways(self, cutoff=-1.5):

        return self.select_pathways(
            direction="negative",
            cutoff=cutoff,
        )


    # Utility methods
    @staticmethod
    # wrap genes so they can be displayed properly in the visualizations
    def wrap_items(items, max_chars=35, line_break="\n"):
        """
        Wrap semicolon-separated items or an iterable into lines.
        """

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
            candidate = (
                f"{current_line}; {item}"
                if current_line
                else item
            )

            if len(candidate) > max_chars and current_line:
                lines.append(current_line)
                current_line = item
            else:
                current_line = candidate

        if current_line:
            lines.append(current_line)

        return line_break.join(lines)

  
    # Volcano plot
    def assemble_volcano(self, result_df):
        """
        Construct the Plotly volcano plot.
        """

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
                "<b>Leading Edge Genes:</b><br>"
                "%{customdata[0]}"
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
            x=1.5,
            line_dash="dash",
            line_color="gray",
        )

        fig.add_vline(
            x=-1.5,
            line_dash="dash",
            line_color="gray",
        )

        fig.add_hline(
            y=-np.log10(0.05 + 10**-20),
            line_dash="dash",
            line_color="red",
        )

        return fig

    def pathway_volcano(
        self,
        result_df=None,
        jitter=0.15,
        seed=42,
    ):

        if result_df is None:
            result_df = self.res2d

        result_df = result_df.sort_values(
            by="NES",
            ascending=True,
        ).copy()

        result_df["genes_hover"] = result_df["Lead_genes"].apply(
            lambda x: self.wrap_items(
                x,
                max_chars=35,
                line_break="<br>",
            )
        )

        result_df["-log10FDR"] = -np.log10(
            result_df["FDR q-val"] + 10**-20
        )

        rng = np.random.default_rng(seed)

        result_df["jitter_NES"] = (
            result_df["NES"]
            + rng.uniform(
                -jitter,
                jitter,
                size=len(result_df),
            )
        )

        return self.assemble_volcano(result_df)
    
    def pathway_connection_graph(
        self,
        sorted_results=None,
        height="750px",
        width="100%",
    ):

        if sorted_results is None:
            sorted_results = self.res2d.sort_values(
                "NES",
                ascending=False,
            )

        nodes, edges = enrichment_map(sorted_results)

        # Extract leading-edge genes for every pathway node
        node_genes = {}

        for node_id, row in nodes.iterrows():

            leading_genes = row["Lead_genes"]

            if pd.isna(leading_genes):
                gene_set = set()
            else:
                gene_set = {
                    gene.strip()
                    for gene in str(leading_genes).split(";")
                    if gene.strip()
                }

            node_genes[node_id] = gene_set


        # Identify genes that occur in multiple pathway nodes
        gene_counts = {}

        for genes in node_genes.values():
            for gene in genes:
                gene_counts[gene] = gene_counts.get(gene, 0) + 1


        # Identify genes unique to each pathway node
        unique_node_genes = {
            node_id: {
                gene
                for gene in genes
                if gene_counts[gene] == 1
            }
            for node_id, genes in node_genes.items()
        }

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

        net = Network(
            height=height,
            width=width,
            bgcolor="#ffffff",
            font_color="#222222",
            directed=False,
            notebook=False,
            cdn_resources="in_line",
        )

        if G.number_of_nodes() == 0:
            return net

        nes_values = nodes.loc[
            list(G.nodes()),
            "NES",
        ].astype(float)

        max_abs_nes = max(abs(nes_values).max(), 1e-9)

        norm = Normalize(
            vmin=-max_abs_nes,
            vmax=max_abs_nes,
        )

        cmap = colormaps["viridis"]

        # Add nodes
        for node_id in G.nodes():

            row = nodes.loc[node_id]

            nes = float(row["NES"])
            hits_ratio = float(row["Hits_ratio"])

            pathway_name = str(row["Term"])

            # Extract leading-edge genes
            gene_list = sorted(node_genes[node_id])

            wrapped_genes = self.wrap_items(
                gene_list,
                max_chars=35
            )

            # Extract unique leading-edge genes
            unique_genes = sorted(unique_node_genes[node_id])

            wrapped_unique_genes = self.wrap_items(
                unique_genes,
                max_chars=35
            )

            # Node tooltip
            title = (
                f"{html.escape(pathway_name)} \n"
                f"NES: {nes:.3f}\n"
                f"Tag %: {html.escape(str(row['Tag %']))}\n"
                f"FDR q-val: {row['FDR q-val']:.3g}\n"
                f"FWER: {row['FWER p-val']:.3g}\n"
                f"Leading Edge Genes ({len(gene_list)}):\n"
                f"{html.escape(wrapped_genes)}\n\n"
                f"Unique Leading Edge Genes ({len(unique_genes)}):\n"
                f"{html.escape(wrapped_unique_genes)}"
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
                    "face": "Arial",
                },
            )

        # Add edges
        for source, target, data in G.edges(data=True):

            jaccard = float(data.get("jaccard_coef", 0))
            overlap = float(data.get("overlap_coef", 0))
            genes = data.get("overlap_genes", "")

            if genes is None:
                genes = ""

            gene_list = [
                gene.strip()
                for gene in str(genes).split(",")
                if gene.strip()
            ]

            wrapped_genes = self.wrap_items(
                gene_list,
                max_chars=35,
            )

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

        # Configure network appearance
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
    
  


class EnrichmentNetwork:

    def __init__(
        self,
        result_df,
        pathway_col,
        gene_col,
        score_col,
        delimiter=";",
    ):

        self.df = result_df.copy()

        self.pathway_col = pathway_col
        self.gene_col = gene_col
        self.score_col = score_col
        self.delimiter = delimiter

        # Validate columns
        required_cols = [
            pathway_col,
            gene_col,
            score_col,
        ]

        missing = [
            col for col in required_cols
            if col not in self.df.columns
        ]

        if missing:
            raise ValueError(
                f"Missing columns: {missing}"
            )

        # Validate pathway names
        self.df = self.df.dropna(
            subset=[pathway_col, score_col]
        )

        if self.df[pathway_col].duplicated().any():
            raise ValueError(
                "Duplicate pathway names detected. "
                "Please ensure each pathway has a unique name."
            )

        # Ensure scores are numeric
        self.df[score_col] = pd.to_numeric(
            self.df[score_col],
            errors="coerce",
        )

        self.df = self.df.dropna(
            subset=[score_col]
        )

        # Parse leading-edge genes
        self.df["_genes"] = self.df[gene_col].apply(
            self._parse_genes
        )

    # Parse genes using the user-selected delimiter
    def _parse_genes(self, genes):

        if isinstance(genes, (list, tuple, set)):
            elements = genes

        elif isinstance(genes, str):
            elements = genes.split(self.delimiter)

        else:
            return set()

        return {
            str(gene).strip()
            for gene in elements
            if str(gene).strip()
        }

    # Select the most positive and negative pathways
    @staticmethod
    def select_extreme_pathways(
        result_df,
        sort_col,
        n=15,
    ):

        if sort_col not in result_df.columns:
            raise ValueError(
                f"Column '{sort_col}' not found."
            )

        if n < 1:
            raise ValueError(
                "n must be at least 1."
            )

        results = result_df.copy()

        results[sort_col] = pd.to_numeric(
            results[sort_col],
            errors="coerce",
        )

        results = results.dropna(
            subset=[sort_col]
        )

        positive = results.loc[
            results[sort_col] > 0
        ].nlargest(n, sort_col)

        negative = results.loc[
            results[sort_col] < 0
        ].nsmallest(n, sort_col)

        return positive, negative

    # Construct pathway nodes and edges
    def build_network_data(self, selected_results):

        pathways = {}

        for _, row in selected_results.iterrows():

            pathway = str(row[self.pathway_col])

            pathways[pathway] = {
                "genes": row["_genes"],
                "score": float(row[self.score_col]),
            }

        nodes = []
        edges = []

        # Count gene occurrences
        gene_counts = {}

        for data in pathways.values():

            for gene in data["genes"]:

                gene_counts[gene] = (
                    gene_counts.get(gene, 0) + 1
                )

        # Identify unique genes
        for pathway, data in pathways.items():

            genes = data["genes"]

            unique_genes = {
                gene
                for gene in genes
                if gene_counts[gene] == 1
            }

            nodes.append({
                "pathway": pathway,
                "score": data["score"],
                "genes": genes,
                "unique_genes": unique_genes,
            })

        # Calculate pathway overlap
        pathway_names = list(pathways.keys())

        for i, pathway_1 in enumerate(pathway_names):

            for pathway_2 in pathway_names[i + 1:]:

                genes_1 = pathways[pathway_1]["genes"]
                genes_2 = pathways[pathway_2]["genes"]

                shared_genes = genes_1 & genes_2

                if not shared_genes:
                    continue

                union = genes_1 | genes_2

                jaccard = (
                    len(shared_genes) / len(union)
                    if union else 0
                )

                overlap = (
                    len(shared_genes) / min(
                        len(genes_1),
                        len(genes_2),
                    )
                    if min(len(genes_1), len(genes_2)) > 0
                    else 0
                )

                edges.append({
                    "source": pathway_1,
                    "target": pathway_2,
                    "jaccard": jaccard,
                    "overlap": overlap,
                    "genes": shared_genes,
                })

        return nodes, edges

    # Generate interactive network
    def pathway_connection_graph(
        self,
        selected_results,
        height="750px",
        width="100%",
    ):

        nodes, edges = self.build_network_data(
            selected_results
        )

        net = Network(
            height=height,
            width=width,
            bgcolor="#ffffff",
            font_color="#222222",
            directed=False,
            notebook=False,
            cdn_resources="in_line",
        )

        if not nodes:
            return net

        scores = [
            node["score"]
            for node in nodes
        ]

        max_abs_score = max(
            max(abs(score) for score in scores),
            1e-9,
        )

        norm = Normalize(
            vmin=-max_abs_score,
            vmax=max_abs_score,
        )

        cmap = colormaps["viridis"]

        # Add nodes
        for node in nodes:

            score = node["score"]

            genes = sorted(node["genes"])
            unique_genes = sorted(node["unique_genes"])

            wrapped_genes = GSEAAnalyzer.wrap_items(
                genes,
                max_chars=35,
            )

            wrapped_unique = GSEAAnalyzer.wrap_items(
                unique_genes,
                max_chars=35,
            )

            title = (
                f"{html.escape(node['pathway'])}\n"
                f"Score: {score:.3f}\n"
                f"Leading Edge Genes ({len(genes)}):\n"
                f"{html.escape(wrapped_genes)}\n\n"
                f"Unique Leading Edge Genes "
                f"({len(unique_genes)}):\n"
                f"{html.escape(wrapped_unique)}"
            )

            net.add_node(
                node["pathway"],
                label=node["pathway"],
                title=title,
                color=to_hex(cmap(norm(score))),
                size=max(
                    10,
                    min(35, len(genes) * 1.5),
                ),
                borderWidth=1,
                font={
                    "size": 12,
                    "face": "Arial",
                },
            )

        # Add edges
        for edge in edges:

            wrapped_genes = GSEAAnalyzer.wrap_items(
                sorted(edge["genes"]),
                max_chars=35,
            )

            tooltip = (
                f"Jaccard similarity: "
                f"{edge['jaccard']:.3f}\n"
                f"Overlap coefficient: "
                f"{edge['overlap']:.3f}\n"
                f"Shared genes "
                f"({len(edge['genes'])}):\n"
                f"{html.escape(wrapped_genes)}"
            )

            net.add_edge(
                edge["source"],
                edge["target"],
                value=max(edge["jaccard"], 0.001),
                title=tooltip,
                color="#999999",
            )

        # Configure network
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


class LeadingEdgeExplorer:
    """
    Shared leading-edge gene analysis and annotation.

    Works with both GSEAAnalyzer and EnrichmentNetwork
    through a common DataFrame interface.
    """

    ANNOTATION_COLUMNS = [
        "Gene Symbol",
        "Gene Name",
        "Gene Type",
        "Summary",
    ]

    def __init__(
        self,
        results,
        pathway_col="Term",
        gene_col="Lead_genes",
        delimiter=";",
    ):

        self.df = results.copy()
        self.pathway_col = pathway_col
        self.gene_col = gene_col
        self.delimiter = delimiter

        # Validate required columns
        required = [pathway_col, gene_col]

        missing = [
            col for col in required
            if col not in self.df.columns
        ]

        if missing:
            raise ValueError(
                f"Missing required columns: {missing}"
            )


    # Extract genes from a pathway
    def get_pathway_genes(self, pathway):

        row = self.df.loc[
            self.df[self.pathway_col] == pathway,
            self.gene_col
        ]

        if row.empty or pd.isna(row.iloc[0]):
            return set()

        genes = row.iloc[0]

        if isinstance(genes, (list, tuple, set)):
            elements = genes

        else:
            elements = str(genes).split(self.delimiter)

        return {
            str(gene).strip()
            for gene in elements
            if str(gene).strip()
        }


    # Compare leading-edge genes

    def compare_genes(
        self,
        pathways,
        mode="total",
    ):

        if not pathways:
            return []

        if len(pathways) > 2:
            raise ValueError(
                "Select one or two pathways."
            )

        if mode not in ("total", "shared", "unique"):
            raise ValueError(
                "Mode must be total, shared, or unique."
            )

        gene_sets = [
            self.get_pathway_genes(pathway)
            for pathway in pathways
        ]

        if len(gene_sets) == 1:
            return sorted(gene_sets[0])

        genes_1, genes_2 = gene_sets

        if mode == "shared":
            genes = genes_1 & genes_2

        elif mode == "unique":
            genes = genes_1 ^ genes_2

        else:
            genes = genes_1 | genes_2

        return sorted(genes)


    # Annotate genes
    def annotate_genes(
        self,
        pathways,
        lookup,
        mode="total",
    ):
        """
        Retrieve and annotate leading-edge genes
        from selected pathways.
        """

        genes = self.compare_genes(
            pathways=pathways,
            mode=mode,
        )

        annotations = []

        for gene in genes:

            try:
                annotation = annotate_gene(
                    gene_symbol=gene,
                    lookup=lookup,
                )

                if annotation is not None:
                    annotations.append(annotation)

            except Exception as e:
                print(f"Annotation failed for {gene}: {e}")

        return pd.DataFrame(
            annotations,
            columns=self.ANNOTATION_COLUMNS,
        )



    # Available pathways
    @property
    def pathways(self):

        return (
            self.df[self.pathway_col]
            .dropna()
            .unique()
            .tolist()
        )



class LeadingEdgeExplorerUI:

    def __init__(
        self,
        explorer,
        lookup,
        species,
        key_prefix="leading_edge",
    ):

        self.explorer = explorer
        self.lookup = lookup
        self.species = species
        self.key = key_prefix

        # Session state keys
        self.gene_df_key = f"{self.key}_gene_df"
        self.pubmed_key = f"{self.key}_pubmed"

        if self.gene_df_key not in st.session_state:
            st.session_state[self.gene_df_key] = None

        if self.pubmed_key not in st.session_state:
            st.session_state[self.pubmed_key] = {}


    # Main interface
    def render(self):

        st.subheader("Leading Edge Gene Explorer")

        pathways = self.explorer.pathways

        if not pathways:
            st.warning("No pathways available.")
            return

        # Select analysis type
        analysis_mode = st.radio(
            "Select pathway analysis:",
            [
                "Individual pathway",
                "Compare two pathways",
            ],
            horizontal=True,
            key=f"{self.key}_analysis_mode",
        )

        # Individual pathway
        if analysis_mode == "Individual pathway":

            selected = st.selectbox(
                "Select a pathway:",
                pathways,
                key=f"{self.key}_single_pathway",
            )

            selected_pathways = [selected]
            gene_mode = "total"

        # Compare two pathways
        else:

            if len(pathways) < 2:
                st.warning(
                    "At least two pathways are required for comparison."
                )
                return

            col1, col2 = st.columns(2)

            with col1:
                pathway_1 = st.selectbox(
                    "First pathway:",
                    pathways,
                    key=f"{self.key}_pathway_1",
                )

            pathway_2_options = [
                p for p in pathways if p != pathway_1
            ]

            with col2:
                pathway_2 = st.selectbox(
                    "Second pathway:",
                    pathway_2_options,
                    key=f"{self.key}_pathway_2",
                )

            selected_pathways = [
                pathway_1,
                pathway_2,
            ]

            gene_mode = st.selectbox(
                "Select genes to retrieve:",
                ["total", "shared", "unique"],
                format_func=lambda x: {
                    "total": "Total leading-edge genes",
                    "shared": "Shared genes",
                    "unique": "Unique genes",
                }[x],
                key=f"{self.key}_gene_mode",
            )

        # Retrieve annotations
        if st.button(
            "Retrieve Gene Information",
            key=f"{self.key}_retrieve",
        ):

            with st.spinner("Retrieving gene annotations..."):

                gene_df = self.explorer.annotate_genes(
                    pathways=selected_pathways,
                    lookup=self.lookup,
                    mode=gene_mode,
                )

            st.session_state[self.gene_df_key] = gene_df

            # Clear old PubMed searches
            st.session_state[self.pubmed_key] = {}

        # Display results
        self.display_annotations()


    # Display annotations and PubMed results
    def display_annotations(self):

        gene_df = st.session_state[self.gene_df_key]

        if gene_df is None:
            return

        if gene_df.empty:
            st.warning("No gene annotations were retrieved.")
            return

        st.success(
            f"Retrieved information for {len(gene_df)} genes."
        )

        st.subheader("Gene Annotations")

        for _, row in gene_df.iterrows():

            gene = row["Gene Symbol"]

            with st.expander(
                f"{gene} — {row['Gene Name']}"
            ):

                st.markdown(
                    f"**Gene Type:** {row['Gene Type']}"
                )

                st.markdown("**Summary:**")
                st.write(row["Summary"])

                st.divider()

                st.markdown("**Related Publications**")

                if st.button(
                    f"Search PubMed for {gene}",
                    key=f"{self.key}_pubmed_{gene}",
                ):

                    with st.spinner(
                        f"Searching PubMed for {gene}..."
                    ):

                        articles = cached_pubmed_search(
                            gene,
                            self.species,
                            5,
                        )

                        st.session_state[
                            self.pubmed_key
                        ][gene] = articles

                # Retrieve saved PubMed results
                articles = st.session_state[
                    self.pubmed_key
                ].get(gene)

                if articles is not None:

                    if not articles.empty:

                        st.success(
                            f"Found {len(articles)} articles."
                        )

                        st.dataframe(
                            articles,
                            use_container_width=True,
                            hide_index=True,
                        )

                    else:
                        st.info(
                            f"No PubMed articles found for {gene}."
                        )

        # Download annotations
        st.download_button(
            label="Download Annotated Genes",
            data=gene_df.to_csv(index=False),
            file_name="leading_edge_annotations.csv",
            mime="text/csv",
            key=f"{self.key}_download",
        )


def select_comparison(
    df,
    key_prefix,
    checkbox_label="My dataset contains multiple comparisons "
                   "to be analyzed separately",
):
    """
    Allow users to optionally subset a DataFrame
    based on a comparison column.

    Parameters
    ----------
    df : pandas.DataFrame
        Input dataset.

    key_prefix : str
        Unique Streamlit widget key prefix.

    checkbox_label : str
        Description displayed beside the checkbox.

    Returns
    -------
    pandas.DataFrame or None
        Filtered DataFrame, or None if no valid
        comparisons are available.
    """

    # Determine whether the dataset contains multiple comparisons
    multiple_comparisons = st.checkbox(
        checkbox_label,
        value=False,
        key=f"{key_prefix}_multiple_comparisons",
    )

    # If mult comparisons selected, display instructions
    if multiple_comparisons:
        st.write(
               "Comparison column example: a column that contains information such as: WT_vs_KO, " \
                " interaction_effect, etc. If there is no comparison" \
                " column, this feature cannot be used." \
                " Either split the csv file by each DE analysis or pathway analysis result and run individually, " \
                "or create a comparison column to subset the analyses."
                " Note that if your data has repeat analyses for additional subsets as is common with" \
                " single cell data, this selection should be a unique" \
                " comparison value. Example: if the data has WT_vs_KO comparisons in B cells, T cells, and macrophages," \
                " there must be a column with unique values to identify them ie: WT_vs_KO_Bcells, WT_vs_KO_Tcells, etc."
            )

    # If there are no multiple comparisons, return the full dataset
    if not multiple_comparisons:
        return df.copy()

    # Select the comparison column
    comparison_col = st.selectbox(
        "Select the comparison column:",
        df.columns,
        key=f"{key_prefix}_comparison_column",
    )

    # Retrieve available comparisons
    comparisons = sorted(
        df[comparison_col]
        .dropna()
        .unique()
        .tolist(),
        key=str,
    )

    # Check that comparisons are available
    if not comparisons:
        st.warning(
            "No comparisons were found in this column."
        )
        return None

    # Select the comparison to analyze
    selected_comparison = st.selectbox(
        "Select the comparison to analyse:",
        comparisons,
        key=f"{key_prefix}_selected_comparison",
    )

    # Subset the DataFrame
    selected_df = df.loc[
        df[comparison_col] == selected_comparison
    ].copy()

    # Display selected comparison information
    st.info(
        f"Selected comparison: {selected_comparison} "
        f"({len(selected_df)} rows)"
    )

    return selected_df


def annotate_gene(gene_symbol, lookup):
    """
    Retrieve and format gene annotation information.

    Parameters
    ----------
    gene_symbol : str
        Gene symbol to annotate.

    lookup : function
        Gene database lookup function.

    Returns
    -------
    dict or None
        Formatted gene annotation.
    """

    annotation = lookup(gene_symbol)

    if annotation is None or annotation.empty:
        return None

    return {
        "Gene Symbol": annotation["symbol"].iloc[0],
        "Gene Name": annotation["name"].iloc[0],
        "Gene Type": annotation["type_of_gene"].iloc[0],
        "Summary": annotation["summary"].iloc[0],
    }


# class for assembling and reporting database availability
class ParquetDatabase:

    def __init__(self, directory="."):
        self.directory = Path(directory)
        self.directory.mkdir(parents=True, exist_ok=True)

    def get_available_species(self):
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





st.image("logo.jpg")
st.header("Welcome to ID-Seq, the tool that helps to bridge differential expression data and biological interpretation.")

st.space(size = "small")

st.image("figure.jpg")

st.space(size = "small")

st.header("Ready to use ID-Seq?")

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
    "Options:",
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
    f"Date of last {species_select} database creation: "
    f"{date_of_db_creation}"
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
    st.header("Single Gene Lookup")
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


# Ortholog finder
elif which_tool == "Ortholog finder":
    st.header("Ortholog Finder")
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


# CSV loader tool.
elif which_tool == "CSV loader":
    st.header("CSV Loader")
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

        # Download annotated data.
        st.subheader("Save annotated data!")

        st.download_button(
            label="Download CSV",
            data=result.to_csv(index=False),
            file_name="gene_results.csv",
            mime="text/csv",
        )

        # Choose additional analysis.
        st.divider()
        st.subheader("Additional Analysis")


        analysis_choice = st.selectbox(
            "What would you like to do with your gene list?",
            [
                "-- Select an option --",
                "Run GSEA",
                "PubMed Lookup",
                "Generic Enrichment Network",
            ],
            key="csv_analysis_choice"
        )

        # OPTION 1: GSEA
        if analysis_choice == "Run GSEA":

            st.subheader("Running GSEA for Enriched Pathways")
        
            gsea_df = select_comparison(
                df=df,
                key_prefix="gsea",
                checkbox_label=(
                    "My dataset contains multiple differential "
                    "expression comparisons to be analyzed separately"
                ),
            )

            if gsea_df is None:
                st.stop()


            # Determine whether the dataframe contains multiple comparisons
            


            sort_col = st.selectbox(
                "Which column do you wish to sort genes with for GSEA?",
                ["-- Select a column --"] + list(gsea_df.columns),
                key="gsea_sort_column"
            )
            

            if sort_col == "-- Select a column --":

                st.info(
                    "Please select a column to sort genes on before running GSEA."
                )

            else:

                gsea = GSEAAnalyzer(species=species_select)

                try:

                    gsea.run(
                        result=gsea_df,
                        gene_col=gene_col,
                        sort_col=sort_col,
                    )

                except (ValueError, TypeError, KeyError, LookupError) as e:
                    st.error(f"Unable to run GSEA: {e}")
                    st.info("Please check your uploaded dataset and selected columns before trying again.")

                    st.stop()

                gsea_results = gsea.res2d.sort_values(
                    by="NES",
                    ascending=False,
                )

                st.dataframe(gsea_results)

                st.download_button(
                    label="Download GSEA Results",
                    data=gsea_results.to_csv(index=False),
                    file_name="gsea_results.csv",
                    mime="text/csv",
                )

                # Volcano plot.
                st.subheader("Displaying enriched pathways")

                fig = gsea.pathway_volcano()

                st.plotly_chart(
                    fig,
                    use_container_width=True,
                    key="pathway_volcano",
                )

                # Generate standalone HTML file
                volcano_html = fig.to_html(
                    full_html=True,
                    include_plotlyjs=True
                )

                # Download button
                st.download_button(
                    label="Download Volcano Plot (HTML)",
                    data=volcano_html,
                    file_name="pathway_volcano.html",
                    mime="text/html",
                    key="download_volcano_html"
                )

# Positive pathway network.
                st.subheader("Positively Enriched Pathway Network")

                pos = gsea.select_pos_pathways(cutoff=1.5)

                try:

                    net_pos = gsea.pathway_connection_graph(
                        sorted_results=pos,
                        height="750px",
                        width="100%",
                    )

                    # Generate HTML
                    pos_html = net_pos.generate_html()

                    # Display network
                    components.html(
                        pos_html,
                        height=800,
                        scrolling=False,
                    )

                    # Download network
                    st.download_button(
                        label="Download Positive Pathway Network (HTML)",
                        data=pos_html,
                        file_name="positive_pathway_network.html",
                        mime="text/html",
                        key="download_positive_network_html"
                    )

                except ValueError as e:

                    st.warning(f"Positive pathway network unavailable: {e}")

                # Negative pathway network.
                st.subheader("Negatively Enriched Pathway Network")

                neg = gsea.select_neg_pathways(cutoff=-1.5)

                try:
                    

                    net_neg = gsea.pathway_connection_graph(
                        sorted_results=neg,
                        height="750px",
                        width="100%",
                    )

                    # Generate HTML
                    neg_html = net_neg.generate_html()

                    # Display network
                    components.html(
                        neg_html,
                        height=800,
                        scrolling=False,
                    )

                    # Download network
                    st.download_button(
                        label="Download Negative Pathway Network (HTML)",
                        data=neg_html,
                        file_name="negative_pathway_network.html",
                        mime="text/html",
                        key="download_negative_network_html"
                    )

                except ValueError as e:
                    st.warning(f"Negative pathway network unavailable: {e}")

                st.subheader("Leading Edge Gene Explorer")
                # Create leading-edge analysis object
                explorer = LeadingEdgeExplorer(
                    results=gsea.res2d,
                    pathway_col="Term",
                    gene_col="Lead_genes",
                )

                # Display explorer
                ui = LeadingEdgeExplorerUI(
                    explorer=explorer,
                    lookup=lookup,
                    species=species_select,
                    key_prefix="gsea_leading_edge",
                )

                ui.render()

        elif analysis_choice == "PubMed Lookup":

            st.subheader("PubMed Article Lookup")

            st.write(
                "Search PubMed for research articles related to the genes "
                "in your uploaded CSV. Searches will be restricted to the "
                "species selected at the beginning of the application."
            )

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

            st.write(
                f"**Unique gene symbols found in CSV:** {total_genes}"
            )

            if total_genes == 0:

                st.warning("No gene symbols were found in the uploaded CSV.")

            else:

                num_genes = st.number_input(
                    "How many gene symbols would you like to search?",
                    min_value=1,
                    max_value=total_genes,
                    value=min(10, total_genes),
                    step=1,
                    key="csv_pubmed_gene_count"
                )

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

                    selected_genes = genes_to_search[:int(num_genes)]

                    all_articles = []
                    failed_genes = []

                    progress_bar = st.progress(0)
                    status_text = st.empty()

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

                    if all_articles:

                        pubmed_results = pd.concat(
                            all_articles,
                            ignore_index=True
                        )

                        st.success(
                            f"Found {len(pubmed_results)} articles "
                            f"for {len(selected_genes)} genes searched."
                        )

                        st.dataframe(
                            pubmed_results,
                            use_container_width=True
                        )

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


        elif analysis_choice == "Generic Enrichment Network":
            
            # GENERIC ENRICHMENT NETWORK
            st.subheader("Generic Enrichment Network")

            st.write(
                "Upload your own enrichment results and generate pathway "
                "networks using your own enrichment scores and leading-edge genes."
            )


            # 3. DATA PREVIEW
            st.subheader("Data Preview")

            st.dataframe(
                df.head(10),
                use_container_width=True,
            )

            # Determine whether the dataframe contains multiple comparisons
            
            network_df = select_comparison(
                df=df,
                key_prefix="network",
                checkbox_label=(
                    "My dataset contains multiple comparisons "
                    "to be analyzed separately"
                ),
            )

            if network_df is None:
                st.stop()

            


            # COLUMN SELECTION
            pathway_col = st.selectbox(
                "Which column contains your pathways?",
                network_df.columns,
                key="generic_pathway_col",
            )

            gene_col = st.selectbox(
                "Which column contains your leading-edge genes?",
                network_df.columns,
                key="generic_gene_col",
            )

            score_col = st.selectbox(
                "Which column contains your enrichment scores?",
                network_df.columns,
                key="generic_score_col",
            )



            # GENE DELIMITER
            delimiter_options = {
                "Semicolon (;)": ";",
                "Slash (/)": "/",
                "Comma (,)": ",",
                "Space": " ",
                "Pipe (|)": "|",
            }

            delimiter_label = st.selectbox(
                "How are your leading-edge genes separated?",
                list(delimiter_options.keys()),
                key="generic_delimiter",
            )

            delimiter = delimiter_options[delimiter_label]


            



            # NUMBER OF PATHWAYS
            max_pathways = st.number_input(
                "Maximum number of pathways per network:",
                min_value=1,
                max_value=100,
                value=15,
                step=1,
                key="generic_max_pathways",
            )



            # SESSION STATE
            if "generic_network" not in st.session_state:
                st.session_state["generic_network"] = None

            if "generic_network_settings" not in st.session_state:
                st.session_state["generic_network_settings"] = None

            if "generic_leading_edge_gene_df" not in st.session_state:
                st.session_state["generic_leading_edge_gene_df"] = None

            if "generic_leading_edge_pubmed" not in st.session_state:
                st.session_state["generic_leading_edge_pubmed"] = {}


            # Store current settings
            current_settings = (
                pathway_col,
                gene_col,
                score_col,
                delimiter,
                int(max_pathways),
            )

            # Clear old results if the user changes settings
            if (
                st.session_state["generic_network_settings"] is not None
                and st.session_state["generic_network_settings"] != current_settings
            ):

                st.session_state["generic_network"] = None
                st.session_state["generic_leading_edge_gene_df"] = None
                st.session_state["generic_leading_edge_pubmed"] = {}



            # GENERATE ENRICHMENT NETWORKS
            if st.button(
                "Generate Enrichment Networks",
                key="generate_generic_networks",
            ):

                try:

                    with st.spinner("Generating enrichment networks..."):

                        network = EnrichmentNetwork(
                            result_df=network_df,
                            pathway_col=pathway_col,
                            gene_col=gene_col,
                            score_col=score_col,
                            delimiter=delimiter,
                        )

                        # Save network in session state
                        st.session_state["generic_network"] = network

                        # Save settings used to generate the network
                        st.session_state["generic_network_settings"] = (
                            current_settings
                        )

                        # Clear previous leading-edge results
                        st.session_state[
                            "generic_leading_edge_gene_df"
                        ] = None

                        st.session_state[
                            "generic_leading_edge_pubmed"
                        ] = {}

                    st.success("Enrichment networks generated successfully!")

                except Exception as e:

                    st.error(f"Unable to generate networks: {e}")



            # RETRIEVE SAVED NETWORK

            network = st.session_state["generic_network"]



            # DISPLAY NETWORKS AND LEADING EDGE ANALYSIS


            if network is not None:

                st.divider()

                # Select positive and negative pathways
                pos, neg = network.select_extreme_pathways(
                    result_df=network.df,
                    sort_col=network.score_col,
                    n=int(max_pathways),
                )

                # Positive pathway network
                st.subheader("Positively Enriched Pathway Network")

                pos_net = network.pathway_connection_graph(
                    selected_results=pos,
                    height="750px",
                    width="100%",
                )

                components.html(
                    pos_net.generate_html(),
                    height=800,
                    scrolling=False,
                )

                # Negative pathway network
                st.subheader("Negatively Enriched Pathway Network")

                neg_net = network.pathway_connection_graph(
                    selected_results=neg,
                    height="750px",
                    width="100%",
                )

                components.html(
                    neg_net.generate_html(),
                    height=800,
                    scrolling=False,
                )



                # LEADING EDGE GENE EXPLORER
                st.divider()

                st.subheader("Leading Edge Gene Explorer")

                # Create leading-edge analysis object
                explorer = LeadingEdgeExplorer(
                    results=network.df,
                    pathway_col=network.pathway_col,
                    gene_col=network.gene_col,
                    delimiter=network.delimiter,
                )

                # Display explorer
                ui = LeadingEdgeExplorerUI(
                    explorer=explorer,
                    lookup=lookup,
                    species=species_select,
                    key_prefix="generic_leading_edge",
                )

                ui.render()


# PubMed Lookup tool
elif which_tool == "PubMed Lookup":
    st.header("PubMed Lookup")
    st.write("Welcome to the PubMed Lookup function.")

    st.subheader("Search PubMed for Gene-Related Publications")

    # Prompt the user to enter a gene symbol.
    gene_symbol = st.text_input(
        "Please enter the gene symbol:",
        key="standalone_pubmed_gene"
    )

    # Select the number of articles to retrieve.
    num_articles = st.number_input(
        "Number of PubMed articles to retrieve:",
        min_value=1,
        max_value=20,
        value=5,
        key="standalone_pubmed_number"
    )

    # Search PubMed when the button is clicked.
    if st.button("Search PubMed", key="standalone_pubmed_button"):

        if gene_symbol.strip():

            with st.spinner("Searching PubMed..."):

                try:
                    pubmed_results = cached_pubmed_search(
                        gene_symbol.strip(),
                        species_select,
                        int(num_articles)
                    )

                    if not pubmed_results.empty:

                        st.success(
                            f"Retrieved {len(pubmed_results)} articles."
                        )

                        st.dataframe(
                            pubmed_results,
                            use_container_width=True
                        )

                        st.download_button(
                            label="Download PubMed Results",
                            data=pubmed_results.to_csv(index=False),
                            file_name=f"{gene_symbol}_pubmed_results.csv",
                            mime="text/csv",
                            key="standalone_pubmed_download"
                        )

                    else:
                        st.info(
                            "No PubMed articles were found for this gene."
                        )

                except Exception as e:
                    st.error(f"PubMed lookup failed: {e}")

        else:
            st.warning("Please enter a gene symbol.")






















    
