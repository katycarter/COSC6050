import pandas as pd
import numpy as np
import mygene
mg = mygene.MyGeneInfo()
import streamlit as st
from pathlib import Path
from datetime import datetime

# note: must run streamlit from terminal with this command: streamlit run draft1.py
# Note: must save file before running again for changes to occur

# manual csv upload
# df = pd.read_csv("Mouse_DEG_list.csv")

# User CSV upload
upload_file = st.file_uploader(
    "Upload your CSV",
    type=["csv"])

if upload_file is not None:
    df = pd.read_csv(upload_file)
    st.success("CSV uploaded successfully")
    st.write(
        f"Your file contains {df.shape[0]} genes "
        f"and {df.shape[1]} columns.")
    st.write("Preview: ")
    st.dataframe(df.head())

    # select gene column
    gene_col = st.selectbox(
        "Which column contains the gene ID or gene symbol?",
        df.columns)
    st.write("Example values: ")
    st.dataframe(df[[gene_col]].head(10))

    # select species
    parquet_files = list(
        Path(".").glob("*.parquet"))
    species_avail = sorted(
        {path.stem.split("_")[0]
         for path in parquet_files})
    if len(species_avail) > 0:
        species = st.selectbox(
            "What species are these genes from?",
            species_avail)
        st.write(f"Selected species: {species}")
    else:
        st.warning("No gene databases found.")





        

# Prompt user for which species they want to lookup based on existing parquet files
# Set the path - currently not nested, we'll probably want to change this in the future
dir_path = Path(".")
# get the list of parquet files in the directory
parquet_files = list(dir_path.glob("*.parquet"))
# get the names without the extension
parquet_files_names = [path.stem for path in parquet_files]
# This will split the parquet file names into the species (first component) and the date assembled(second component)
parquet_files_names_parts = [item.split("_") for item in parquet_files_names]
# This will pull the first part of each component so we get just the species
parquet_species_available = [parquet_files_names_parts[part][0] for part in range(len(parquet_files_names_parts))]
# prompt the user for a species selection based on what is available from above
species_select = st.selectbox(
    "Which species is your data from?",
    parquet_species_available
)
# This does nothing, just reports back to show that it works
'You selected: ', species_select

# We will need to move this logic around a bit  - see below about updating database...
# based on the species selection from the user, find a match in parquet files
ref_path = list(Path(".").glob(f"{species_select}_*.parquet"))
# import the matching parquet file for reference
ref = pd.DataFrame(pd.read_parquet(ref_path))




# Update the database files
# Note that this function works, but the logic is not quite right. As is, we have already selected the reference file,
# Need to wrap the previous chunk and the update chunk below into a while true loop in order to not select the ref 
# file above, and rather select it after the user has chosen not to update (whether or not they have already updated once)
# might be nice to eventually make this only offer to update after x amount of days, rather than always offering

# match the selected species back to the date part so we can print when it was last created
match = next(
    part for part in parquet_files_names_parts
    if part[0].casefold() == species_select.casefold()
)
# select only the date portion of the seletion
date_of_db_creation = match[1]
# For now just post the prompts, will need to fill out streamlit selections later
"Date of last" , species_select,  "database creation:", date_of_db_creation
"Do you want to update? Warning, this can take a while..."

# function for creating parquet database
# this will delete the old file that has been selected by the user already and generate a new one with the species_date format
def parquet_builder():
    # set database to delete
    toDelete = Path(ref_path)
    # Deletes the file; missing_ok=True prevents an error if the file doesn't exist
    toDelete.unlink(missing_ok=True)
    # get today's date
    todayDate = datetime.now()

    # get ALL genes for the species selected, this will take a while to run!
    # seriously - this query takes about 5 minutes at minimum!
    res = mg.query(
        "*",
        species=species_select,
        fields="symbol,name,summary,entrezgene,taxid,type_of_gene",
        fetch_all=True,
    )
    # convert to a df
    geneList = pd.DataFrame(res)
    # create a lowersymbol column which has all lowercase letters from the gene symbol. This allows easier lookup
    geneList['lowerSymbol'] = geneList['symbol'].str.casefold()
    # assemble parquet filename
    db_file_name = f"{species}_{todayDate.date()}"
    # write parquet db to file
    geneList.to_parquet(db_file_name + ".parquet")
# Note that the above function is created but never called, will need to build the logic that implements it




# Insert logic here for selection of tool - CSV tool, or single gene lookup?
# Not sure about this structure, will probably need to create classes for csv loader and single gene lookup
currentTools = ["Single gene lookup", "CSV loader"]
which_tool = st.selectbox(
    "Which tool do you want to use?",
    currentTools
)
'You selected: ', which_tool



# Insert logic here for driving different tools - do we want to wrap read csv and single gene lookup into their own class?


# Insert logic here for User inputting gene symbols
# need to catch/try in case there is no match in the database
# take user input with .casefold() in order to set them to all lowercase. Make sure we are matching to the 'lowerSymbol' col
# This col is created so that the gene symbol is always lowercase for simpler lookup. see parquet_builder above.



# Insert logic here for matching the user input gene symbol or ID to the database selected
# Print the information from the selected database here
# wrap all this in while true so user can enter multiple genes in a row.


# Insert logic here for selection of the column that represents gene names
# Will it be an issue if the column is nameless (likely)?
# Note that this selection will only display the name, not the contents - so here we use head
# so the user can see what is actually in the cols
'Here are some rows from your provided file:'
st.dataframe(df.head())
gene_col = st.selectbox(
    "Which column is the gene symbol column?",
    df.columns
)
'You selected: ', gene_col

sort_col = st.selectbox(
    "Which column do you wish to sort genes with?",
    df.columns
)
'You selected: ', sort_col


# Sorting the genes according to the requested "sort_col"
df_sorted = df.sort_values(by = sort_col)

# Showing the user the head of the sorted dataframe
'Here are some rows from your sorted file, sorted by increasing', sort_col, ':'
st.dataframe(df_sorted.head())

# If the user chose the single gene lookup option, it will prompt them to type in which gene they'd like to look at
if which_tool == 'Single gene lookup':
    'Welcome to the single gene lookup function.'
    'Please enter the gene symbol you would like to look up.'
    gene_symbol = st.text_input('Gene symbol:')
    if gene_symbol:
        # Reports back to show it worked
        'You entered ', gene_symbol, 'for single gene lookup.'
        # Grabs the mygene information for this gene
        gene_res = mg.query(q = gene_symbol, species = species_select, fields = 'name,entrezgene', size = 1)
        # Extracting the first hit's gene name
        first_hit = gene_res['hits'][0]
        gene_name = first_hit.get('name', 'Unknown Name')
        gene_entrez = first_hit.get('entrezgene')
        # Displaying that information for the user
        st.subheader("Gene name and Entrez ID:")
        st.write(f'The gene name for **{gene_symbol}** is **{gene_name}**.')
        st.write(f'The Entrez ID for **{gene_symbol}** is **{gene_entrez}**.')
# Otherwise, the csv loader option will be started
elif which_tool == 'CSV loader':
    'Welcome to the CSV loader function.'
    # Extracting gene symbols from the user's sorted dataframe -- this may need to me modified if the user does not have gene symbols
    # in the df (maybe they are entrez ids)
    gene_symbols = df_sorted[gene_col]
    # Performing a batch query on those symbols and having the results exist as a dataframe (this takes a couple of min)
    df_res = mg.querymany(gene_symbols, scopes = 'symbol', fields = 'name, entrezgene', as_dataframe = True)
    # Displaying that information for the user in a table format
    st.subheader("Gene names and Entrez IDs for each gene:")
    st.table(df_res)
