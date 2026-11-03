elif which_tool == "Ortholog finder":
    "Welcome to the Ortholog finder function."
    "Please enter the gene symbol for which you would like to find the known orthologs."
    o_gene_symbol = st.text_input("Gene symbol:", key = "o_gene_symbol")
    
# Prompt the user to select the source and target species for the ortholog search.
    "Please specify the source and target species for your ortholog search."
    "Note: The scientific names for these species are: H. sapiens, M. muscularis, R. norvegicus, C. elegans, D. rerio, and D. melanogaster."
    ortholog_species = {"human", "mouse", "rat", "nematode", "zebrafish", "fruitfly"}

    source_species = st.selectbox(
        f"I would like to find an ortholog of {o_gene_symbol} **from**:",
         ortholog_species,
    )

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
        
        source_gene = mg.query(
            f"symbol:{o_gene_symbol}",
            species=source_species,
            fields="symbol,name,homologene",
            size=10,
        )

        source_hit = source_gene.get("hits", [])

        # If the source gene symbol is confirmed to be in the database as belonging to the source species
        # and an ortholog is found in the target species, the target gene name symbol will be displayed for the user.
        if source_hit:

            top_source_hit = source_hit[0]
            homologs = top_source_hit.get("homologene", {})
            list_of_genes = homologs.get("genes", [])
            target_gene = None

            # Searching and finding the gene that corresponds to the species the user chose.
            for taxid, entrez_id in list_of_genes:
                if taxid == target_taxonomy_id:
                    target_gene_symbol = mg.getgene(entrez_id, fields = "symbol")
                    target_gene = target_gene_symbol.get("symbol", [])
                else:
                    continue

            if target_gene == None:
                st.warning(
                f'There are no orthologs found for {o_gene_symbol} in {target_species}.'
            )

            st.write(
                f"The {target_species} gene that is an ortholog of **{o_gene_symbol}** in {source_species} is "
                f"**{target_gene}**."
            )

        else:
            # The ortholog of that gene in the selected species was not found.
            st.warning(
                f'There are no orthologs found for {o_gene_symbol} in {target_species}.'
            )