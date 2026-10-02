import pandas as pd
import numpy as np
import mygene
mg = mygene.MyGeneInfo()
import streamlit as st
from pathlib import Path

# note: must run streamlit from terminal: streamlit run draft1.py
# Note: must save file before running again for changes to occur

# Eventually should get rid of this, bring it in manually for simplicity now:
df = pd.read_csv("Mouse_DEG_list.csv")

# Prompt user for which species they want to lookup
# this commented chunk can be used in the future to find parquet files and then we can list them here
# dir_path = Path(".")
# parquet_files = list(dir_path.glob("*.parquet"))
# parquet_files_names = [path.stem for path in parquet_files]

# for now just use set options:
parquet_files_names = ["Mouse", "Human"]
species_select = st.selectbox(
    "Which species is your data from?",
    parquet_files_names
)
'You selected: ', species_select

# Insert logic here where species_select is used to choose the correct parquet file
# Note that we'll want to change this with a glob of some kind to account for date in the 
# name of parquet assembly when that is working properly
#ref_file = pd.read_parquet(species_select + ".parquet")



# Put in an update logic here
# Save parquet files with a date in the name - will require glob to extract date above
# Should build a class for assembling the parquet files that can be called here
#class parquet_builder:
    # do we need def __init__ for this class?
    #def update(species_select, date?)
    # maybe first do a date check to compare todays date to the date given by the old parquet file?
    # genes should be a list of all known gene names for whatever species is being
    # Should ONLY be genes in the first col of this df when created
    # Unclear to my why multiple subsets required, but this does work - look into this
    #genes = pd.read_csv(species_select + "_genelist.csv", usecols=[0])
    #genes = genes.iloc[:,0]
    #new_parquet = mg.querymany(genes, 
    #                   scopes = 'symbol, entrezgene, ensembl.gene, name', 
    #                   fields=['name', 'entrezgene', 'ensembl.gene', 'summary'], 
    #                   species = species_select)

    # write new file with the date attached to the file name, and the species
    # delete old file?? - not sure how to implement this - maybe need a glob check?





# Insert logic here for selection of tool - CSV tool, or single gene lookup?
# Not sure about this structure...
currentTools = ["Single gene lookup", "CSV loader"]
which_tool = st.selectbox(
    "Which tool do you want to use?",
    currentTools
)
'You selected: ', which_tool

# Insert logic here for driving different tools - do we want to wrap read csv and single gene lookup into their own class?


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