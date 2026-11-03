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
