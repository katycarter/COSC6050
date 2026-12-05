# COSC6050

# ID-Seq

ID-Seq is a tool that can be used to facilitate the interpretation of differential expression data.

## Instructions:

### Part 1: Download the following files into a single directory
1. IDSeq_Iteration4.py (python script)
2. config.toml (UI configuration tool that MUST be in the following directory within your parent directory to work: ".streamlit")
3. logo.jpg (ID-Seq logo)
4. figure.jpg (ID-Seq descriptive figure)
5. human_2026-10-04.parquet (Reference database for human data)
6. mouse_2026-10-04.parquet (Reference database for mouse data)
7. gseapy-env.yml (required environment)
8. mh.all.v2026.2.Mm.symbols.gmt (MsigDB database)
#### Optionally, for running an example of the tool for demo purposes:
8. Mouse_DEG_list.csv (example differential expression data)
9. 2FGSEAResult.csv (example Gene Set Enrichment Analysis results)

### Part 2: Running the tool
1. Open your terminal.
2. Import the gseapy-env.yml environment.
3. Use conda to activate that environment.
4. Run the tool by typing the following code into the terminal: **"streamlit run IDSeq_Iteration4.py"**
