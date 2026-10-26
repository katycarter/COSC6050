# Updates made to IDSeq_Iteration1.py:
    # Combined lookup and csv functions so the user can perform both in the same run of the program.
    # Created an option for the user to update the parquet file.
    # Made a single gene lookup ortholog function.

import pandas as pd
import numpy as np
import mygene
import streamlit as st

from datetime import datetime
from pathlib import Path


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
    ". Press the button below if you'd like to update the file."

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

    # Note: This function is not called in this script.


# Function for updating a Parquet database.
# This is similar to the parquet_builder method above, except the existing Parquet file
# is only overwritten after fetch and write succeed.
# This overwrites the file that ref_path points to; it does not overwrite a file on the user's system.
def update_parquet():
    # Setting the existing parquet file as the target file to update
    toUpdate = Path(ref_path[0])
    temp = toUpdate.with_name(f"{toUpdate.stem}.tmp.parquet")
    
    # Retrieve all genes for the selected species.
    # This query can take at least five minutes to complete.
    try:
        res = mg.query(
            "*",
            species=species_select,
            fields="symbol,name,summary,entrezgene,taxid,type_of_gene",
            fetch_all=True,
        )

        # Convert the results to a DataFrame.
        geneList = pd.DataFrame(list(res))

        if geneList.empty:
            raise ValueError ("No genes were returned. The existing file is being kept.")

        # Create a lowercase symbol column for easier lookup.
        geneList["lowerSymbol"] = geneList["symbol"].str.casefold()

        # Write the database to temp, then replace the existing one.
        geneList.to_parquet(temp, index = False)
        temp.replace(toUpdate)

    finally:
        # Get rid of the temporary file if something failed.
        temp.unlink(missing_ok = True)


# Give the user the option to update the parquet file.
if st.button("Update database"):
    with st.spinner("You have chosen to update the parquet file. This may take several minutes."):
        update_parquet()
        ref = pd.DataFrame(pd.read_parquet(ref_path))
        st.success("The parquet file was successfully updated.")



# Let the user select which tool to use.
currentTools = ["Single gene lookup", "CSV loader", "Ortholog finder"]

which_tool = st.selectbox(
    "Which tool do you want to use first?",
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

# Ortholog finder function.
elif which_tool == "Ortholog finder":
    "Welcome to the Ortholog finder function."
    "Please enter the gene symbol for which you would like to find the known orthologs."
    o_gene_symbol = st.text_input("Gene symbol:", key = "o_gene_symbol")
        
    if o_gene_symbol: # Case in which the gene symbol is provided.
        o_result = mg.query(
            f"symbol:{o_gene_symbol}",
            species=species_select,
            fields="symbol,name,entrezgene,taxid,homologene",
            size=10,
        )

        hits = o_result.get("hits", [])

        if hits:

            st.dataframe(pd.DataFrame(hits))

        else:
            # The ortholog of that gene in the selected species was not found.
            st.warning(
                f'There are no orthologs found for {o_gene_symbol}.'
            )


# Prompting the user again to see whether they would like to use another tool.
which_tool_2 = st.selectbox(
    "Which tool do you want to use next?",
    currentTools,
    key = "which_tool_2"
)

# Single-gene lookup tool.
if which_tool_2 == "Single gene lookup":
    "Welcome to the single gene lookup function."
    "Please enter the gene symbol you would like to look up."

    gene_symbol_2 = st.text_input("Gene symbol:", key = "gene_symbol_2")

    if gene_symbol_2:  # Case in which the gene symbol is provided.
        # Extract the matching row from the database.
        gene_res_2 = lookup(gene_symbol_2)

        if not gene_res_2.empty:
            # gene symbol was found
            # Display the gene information.
            st.subheader("Gene name and Entrez ID:")

            st.write(
                f"The full gene name for **{gene_symbol_2}** is "
                f"**{gene_res_2['name'].iloc[0]}**."
            )
            st.write(
                f"**Entrez ID: {gene_res_2['entrezgene'].iloc[0]}**"
            )
            st.write(
                f"**Gene type: {gene_res_2['type_of_gene'].iloc[0]}**"
            )

            summary_2 = gene_res_2["summary"].iloc[0]

            if pd.notna(summary_2):
                # The gene was found and the summary contains a value.
                st.write(f"**Summary: {summary_2}**")
            else:
                # The gene was found, but the summary is missing.
                st.write("Sorry, no summary is available for that gene.")

        else:
            # The gene symbol was not found.
            st.warning(
                f'No record of the gene: "{gene_symbol_2}", '
                "please try a different gene symbol."
            )


# CSV loader tool.
elif which_tool_2 == "CSV loader":
    "Welcome to the CSV loader function."

    df_2 = csv_uploader()

    if df_2 is not None:
        # Prompt the user to select the gene symbol column.
        gene_col_2 = st.selectbox(
            "Which column is the gene symbol column?",
            df_2.columns,
            key = "gene_col_2"
        )

        # Prompt the user to select the sorting column.
        sort_col_2 = st.selectbox(
            "Which column do you wish to sort genes with?",
            df_2.columns,
            key = "sort_col_2"
        )

        # Sort the genes by the selected column in descending order.
        df_sorted_2 = df_2.sort_values(
            by=sort_col_2,
            ascending=False,
        )

        # Display the first rows of the sorted DataFrame.
        (
            "Here are some rows from your sorted file, sorted by decreasing",
            sort_col_2,
            ":",
        )
        st.dataframe(df_sorted_2.head())

        # Extract gene symbols from the sorted DataFrame.
        # This may need to change if the input contains IDs rather than symbols.
        gene_symbols_2 = df_sorted_2[gene_col_2]

        # Currently, this matches symbols directly without case normalization.
        # A case-insensitive lookup may be added in the future.
        result_2 = pd.merge(
            df_2,
            ref,
            left_on=gene_col_2,
            right_on="symbol",
            how="inner",
        )

        result_2 = result_2.sort_values(
            by=sort_col_2,
            ascending=False,
        )

        st.subheader("**Sample Output:**")
        st.dataframe(result_2.head())

        st.subheader("Save results!")

        st.download_button(
            label="Download CSV",
            data=result_2.to_csv(index=False),
            file_name="gene_results.csv",
            mime="text/csv",
        )

# Ortholog finder function.
elif which_tool_2 == "Ortholog finder":
    "Welcome to the Ortholog finder function."
    "Please enter the gene symbol for which you would like to find the known orthologs."
    o_gene_symbol_2 = st.text_input("Gene symbol:", key = "o_gene_symbol_2")
        
    if o_gene_symbol_2: # Case in which the gene symbol is provided.
        o_result_2 = mg.query(
            f"symbol:{o_gene_symbol_2}",
            species=species_select,
            fields="symbol,name,entrezgene,taxid,homologene",
            size=10,
        )

        hits_2 = o_result_2.get("hits", [])

        if hits_2:

            st.dataframe(pd.DataFrame(hits_2))

        else:
            # The ortholog of that gene in the selected species was not found.
            st.warning(
                f'There are no orthologs found for {o_gene_symbol_2}.'
            )

# Prompting the one more time to see whether they would like to use another tool.
which_tool_3 = st.selectbox(
    "Which tool do you want to use next?",
    currentTools,
    key = "which_tool_3"
)


# Single-gene lookup tool.
if which_tool_3 == "Single gene lookup":
    "Welcome to the single gene lookup function."
    "Please enter the gene symbol you would like to look up."

    gene_symbol_3 = st.text_input("Gene symbol:", key = "gene_symbol_3")

    if gene_symbol_3:  # Case in which the gene symbol is provided.
        # Extract the matching row from the database.
        gene_res_3 = lookup(gene_symbol_3)

        if not gene_res_3.empty:
            # gene symbol was found
            # Display the gene information.
            st.subheader("Gene name and Entrez ID:")

            st.write(
                f"The full gene name for **{gene_symbol_3}** is "
                f"**{gene_res_3['name'].iloc[0]}**."
            )
            st.write(
                f"**Entrez ID: {gene_res_3['entrezgene'].iloc[0]}**"
            )
            st.write(
                f"**Gene type: {gene_res_3['type_of_gene'].iloc[0]}**"
            )

            summary_3 = gene_res_3["summary"].iloc[0]

            if pd.notna(summary_3):
                # The gene was found and the summary contains a value.
                st.write(f"**Summary: {summary_3}**")
            else:
                # The gene was found, but the summary is missing.
                st.write("Sorry, no summary is available for that gene.")

        else:
            # The gene symbol was not found.
            st.warning(
                f'No record of the gene: "{gene_symbol_3}", '
                "please try a different gene symbol."
            )


# CSV loader tool.
elif which_tool_3 == "CSV loader":
    "Welcome to the CSV loader function."

    df_3 = csv_uploader()

    if df_3 is not None:
        # Prompt the user to select the gene symbol column.
        gene_col_3 = st.selectbox(
            "Which column is the gene symbol column?",
            df_3.columns,
            key = "gene_col_3"
        )

        # Prompt the user to select the sorting column.
        sort_col_3 = st.selectbox(
            "Which column do you wish to sort genes with?",
            df_3.columns,
            key = "sort_col_3"
        )

        # Sort the genes by the selected column in descending order.
        df_sorted_3 = df_3.sort_values(
            by=sort_col_3,
            ascending=False,
        )

        # Display the first rows of the sorted DataFrame.
        (
            "Here are some rows from your sorted file, sorted by decreasing",
            sort_col_3,
            ":",
        )
        st.dataframe(df_sorted_3.head())

        # Extract gene symbols from the sorted DataFrame.
        # This may need to change if the input contains IDs rather than symbols.
        gene_symbols = df_sorted_3[gene_col]

        # Currently, this matches symbols directly without case normalization.
        # A case-insensitive lookup may be added in the future.
        result_3 = pd.merge(
            df_3,
            ref,
            left_on=gene_col_3,
            right_on="symbol",
            how="inner",
        )

        result_3 = result_3.sort_values(
            by=sort_col_3,
            ascending=False,
        )

        st.subheader("**Sample Output:**")
        st.dataframe(result_3.head())

        st.subheader("Save results!")

        st.download_button(
            label="Download CSV",
            data=result_3.to_csv(index=False),
            file_name="gene_results.csv",
            mime="text/csv",
        )

# Ortholog finder function.
elif which_tool_3 == "Ortholog finder":
    "Welcome to the Ortholog finder function."
    "Please enter the gene symbol for which you would like to find the known orthologs."
    o_gene_symbol_3 = st.text_input("Gene symbol:", key = "o_gene_symbol_3")
        
    if o_gene_symbol_3: # Case in which the gene symbol is provided.
        o_result_3 = mg.query(
            f"symbol:{o_gene_symbol_3}",
            species=species_select,
            fields="symbol,name,entrezgene,taxid,homologene",
            size=10,
        )

        hits_3 = o_result_3.get("hits", [])

        if hits_3:

            st.dataframe(pd.DataFrame(hits_3))

        else:
            # The ortholog of that gene in the selected species was not found.
            st.warning(
                f'There are no orthologs found for {o_gene_symbol_3}.'
            )