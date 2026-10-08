import pandas as pd
import streamlit as st
from pathlib import Path

st.title("DEG Gene Annotation Tool")

# ---------------------------------
# 1. Upload CSV
# ---------------------------------

uploaded_file = st.file_uploader(
    "Upload your DEG CSV file",
    type=["csv"]
)

if uploaded_file is not None:

    df = pd.read_csv(uploaded_file)

    st.success("CSV uploaded successfully!")

    st.write(
        f"Your file contains {df.shape[0]} genes "
        f"and {df.shape[1]} columns."
    )

    st.write("Preview:")
    st.dataframe(df.head())

    # ---------------------------------
    # 2. Select gene column
    # ---------------------------------

    gene_col = st.selectbox(
        "Which column contains the gene ID or gene symbol?",
        df.columns
    )

    st.write("Example values:")
    st.dataframe(df[[gene_col]].head(10))

    # ---------------------------------
    # 3. Select species
    # ---------------------------------

    parquet_files = list(
        Path(".").glob("*.parquet")
    )

    species_available = sorted(
        {path.stem.split("_")[0]
         for path in parquet_files}
    )

    if len(species_available) > 0:

        species = st.selectbox(
            "What species are these genes from?",
            species_available
        )

        st.write(
            f"Selected species: {species}"
        )

    else:

        st.warning(
            "No gene databases were found."
        )
