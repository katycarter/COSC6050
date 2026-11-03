elif which_tool == "Ortholog finder":
    "Welcome to the Ortholog finder function."
    # Prompt the user to enter the gene symbol.
    "Please enter the gene symbol for which you would like to find the known orthologs."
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