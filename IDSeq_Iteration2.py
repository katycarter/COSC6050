import pandas as pd
import numpy as np
import mygene
import streamlit as st

from datetime import datetime
from pathlib import Path
from Bio import Entrez, Medline

mg = mygene.MyGeneInfo()




st.header("IDSeq")


# Prompt the user to select a species based on the available Parquet files.
# Set the path; currently not nested, but this may change in the future.
dir_path = Path(".")
parquet_files = list(dir_path.glob("*.parquet"))

# Get the filenames without their extensions.
parquet_files_names = [path.stem for path in parquet_files]

# Split the filenames into species (first component) and date (second component).
parquet_files_names_parts = [
    item.split("_") for item in parquet_files_names
]

# Extract the species from each filename.
parquet_species_available = [
    parts[0] for parts in parquet_files_names_parts
]

# Prompt the user to select a species.
species_select = st.selectbox(
    "Which species are you interested in?",
    parquet_species_available,
)


# We will need to move this logic around a bit, particularly when implementing
# database updates. Currently, we select the reference file before asking
# whether the user wants to update the database.
#
# Ideally, this logic should be reorganized so that the reference file is
# selected after the user decides whether to update it. It may also be useful
# to offer updates only after a certain amount of time has passed.

# Find the Parquet file corresponding to the selected species.
ref_path = list(Path(".").glob(f"{species_select}_*.parquet"))

# Import the matching Parquet file as the reference DataFrame.
ref = pd.DataFrame(pd.read_parquet(ref_path))


# Match the selected species to its database creation date.
match = next(
    parts
    for parts in parquet_files_names_parts
    if parts[0].casefold() == species_select.casefold()
)

# Extract the date portion of the filename.
date_of_db_creation = match[1]

# Display the database creation date and update prompt.
(
    "Date of last",
    species_select,
    "database creation:",
    date_of_db_creation,
    ", do you want to update? Warning, this can take a while...",
)


# Function for creating a Parquet database.
# This deletes the selected database file and generates a new one using
# the species_date filename format.
def parquet_builder():
    # Set the database file to delete.
    toDelete = Path(ref_path)

    # Delete the file; missing_ok=True prevents an error if it does not exist.
    toDelete.unlink(missing_ok=True)

    # Get today's date.
    todayDate = datetime.now()

    # Retrieve all genes for the selected species.
    # This query can take at least five minutes to complete.
    res = mg.query(
        "*",
        species=species_select,
        fields="symbol,name,summary,entrezgene,taxid,type_of_gene",
        fetch_all=True,
    )

    # Convert the results to a DataFrame.
    geneList = pd.DataFrame(res)

    # Create a lowercase symbol column for easier lookup.
    geneList["lowerSymbol"] = geneList["symbol"].str.casefold()

    # Assemble the Parquet filename.
    db_file_name = f"{species_select}_{todayDate.date()}"

    # Write the database to a Parquet file.
    geneList.to_parquet(db_file_name + ".parquet")


# Note: The function above is defined but never called.
# The logic for updating the database still needs to be implemented.


# Let the user select which tool to use.
currentTools = ["Single gene lookup", "CSV loader", "PubMed lookup"]

which_tool = st.selectbox(
    "Which tool do you want to use?",
    currentTools,
)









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

        else:
            # The gene symbol was not found.
            st.warning(
                f'No record of the gene: "{gene_symbol}", '
                "please try a different gene symbol."
            )


# CSV loader tool.
elif which_tool == "CSV loader":
    "Welcome to the CSV loader function."

    df = csv_uploader()

    if df is not None:
        # Prompt the user to select the gene symbol column.
        gene_col = st.selectbox(
            "Which column is the gene symbol column?",
            df.columns,
        )

        # Prompt the user to select the sorting column.
        sort_col = st.selectbox(
            "Which column do you wish to sort genes with?",
            df.columns,
        )

        # Sort the genes by the selected column in descending order.
        df_sorted = df.sort_values(
            by=sort_col,
            ascending=False,
        )

        # Display the first rows of the sorted DataFrame.
        (
            "Here are some rows from your sorted file, sorted by decreasing",
            sort_col,
            ":",
        )
        st.dataframe(df_sorted.head())

        # Extract gene symbols from the sorted DataFrame.
        # This may need to change if the input contains IDs rather than symbols.
        gene_symbols = df_sorted[gene_col]

        # Currently, this matches symbols directly without case normalization.
        # A case-insensitive lookup may be added in the future.
        result = pd.merge(
            df,
            ref,
            left_on=gene_col,
            right_on="symbol",
            how="inner",
        )

        result = result.sort_values(
            by=sort_col,
            ascending=False,
        )

        st.subheader("**Sample Output:**")
        st.dataframe(result.head())

        st.subheader("Save results!")

        st.download_button(
            label="Download CSV",
            data=result.to_csv(index=False),
            file_name="gene_results.csv",
            mime="text/csv",
        )
        st.subheader("PubMed Literature for Your Genes")

        include_pubmed = st.checkbox(
            "Retrieve PubMed articles for genes in this CSV"
        )

        if include_pubmed:
            max_genes = st.number_input(
                "Maximum number of genes to search",
                min_value=1,
                max_value=100,
                value=10,
            )

            max_articles_per_gene = st.slider(
                "Maximum articles per gene",
                min_value=1,
                max_value=10,
                value=3,
            )

            if st.button("Retrieve gene literature"):
                literature = []

                # Avoid searching the same gene more than once.
                unique_genes = (
                    df[gene_col]
                    .dropna()
                    .astype(str)
                    .str.strip()
                )
                unique_genes = unique_genes[
                    unique_genes != ""
                ].drop_duplicates()

                genes_to_search = unique_genes.head(
                    int(max_genes)
                )

                progress = st.progress(0)

                try:
                    for i, gene in enumerate(genes_to_search):
                        articles = pubmed_lookup(
                            gene,
                            int(max_articles_per_gene),
                        )

                        for article in articles:
                            literature.append({
                                "Gene Symbol": gene,
                                **article,
                            })

                        progress.progress(
                            (i + 1) / len(genes_to_search)
                        )

                    if literature:
                        literature_df = pd.DataFrame(literature)

                        st.success(
                            f"Retrieved {len(literature_df)} "
                            "article records."
                        )

                        st.dataframe(literature_df)

                        st.download_button(
                            label="Download gene literature CSV",
                            data=literature_df.to_csv(index=False),
                            file_name="gene_pubmed_results.csv",
                            mime="text/csv",
                            key="download_pubmed_csv",
                        )

                    else:
                        st.info(
                            "No articles were found for the selected genes."
                        )

                except Exception as exc:
                    st.error(
                        "An error occurred while retrieving literature."
                    )
                    st.caption(f"Error details: {exc}")

        
# PubMed lookup tool.
elif which_tool == "PubMed lookup":
    st.subheader("PubMed Literature Search")

    st.write(
        "Search PubMed for research articles related to a gene."
    )

    gene_symbol = st.text_input(
        "Enter a gene symbol:",
        key="pubmed_gene",
    )

    max_articles = st.slider(
        "Maximum number of articles:",
        min_value=1,
        max_value=20,
        value=5,
    )

    if st.button("Search PubMed"):
        if not gene_symbol.strip():
            st.warning("Please enter a gene symbol.")

        else:
            try:
                with st.spinner("Searching PubMed..."):
                    articles = pubmed_lookup(
                        gene_symbol,
                        max_articles,
                    )

                if articles:
                    st.success(
                        f"Found {len(articles)} articles "
                        f"for {gene_symbol}."
                    )

                    for article in articles:
                        with st.expander(article["Title"]):
                            st.write(
                                f"**Authors:** "
                                f"{article['Authors']}"
                            )
                            st.write(
                                f"**Journal:** "
                                f"{article['Journal']}"
                            )
                            st.write(
                                f"**Publication date:** "
                                f"{article['Publication Date']}"
                            )
                            st.write(
                                f"**PMID:** {article['PMID']}"
                            )

                            st.write("**Abstract:**")
                            st.write(article["Abstract"])

                            st.markdown(
                                f"[Read article on PubMed]"
                                f"({article['PubMed URL']})"
                            )

                    # Download article metadata as CSV.
                    articles_df = pd.DataFrame(articles)

                    st.download_button(
                        label="Download article results",
                        data=articles_df.to_csv(index=False),
                        file_name=(
                            f"{gene_symbol}_pubmed_results.csv"
                        ),
                        mime="text/csv",
                    )

                else:
                    st.info(
                        "No articles were found. Try another "
                        "gene symbol or a broader search."
                    )

            except Exception as exc:
                st.error(
                    "The PubMed search failed. Check your "
                    "internet connection and try again."
                )
                st.caption(f"Error details: {exc}")

