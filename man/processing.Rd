\name{CleanData}
\alias{clean_data}
\title{clean the input DEG table}
\usage{
clean_table(x, gene_key = "X", logFC_key = "avg_log2FC", logFC_cutoff = 0.25,
pval_key = "p_val_adj", pval_cutoff = 0.05, db_gene_list)
}
\description{
Exact disease signatures from the input DEG table and convert gene names to ENTREZ IDs.
The output is a data.frame with the ENTREZ IDs and logFC of disease signatures.
}
