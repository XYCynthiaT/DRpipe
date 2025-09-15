# Some useful keyboard shortcuts for package authoring:
#
#   Install Package:           'Cmd + Shift + B'
#   Check Package:             'Cmd + Shift + E'
#   Test Package:              'Cmd + Shift + T'

#' Cleaning the input DEG table
#'
#'
#' @param x an DEG table contains gene names and logFC
#' @param gene_key is a character specifying the column name for genes
#' @param pval_key is a charater specifying the column name for p-values (optional)
#' @param pval_cutoff is a number specifying the cutoff for p-values (optional)
#' @param logFC_key is a character specifying the column name for logFC
#' @param logFC_cutoff is a number specifying the cutoff for logFC
#' @param db_gene_list is a vector containing the entrez ids of genes presenting in the perturbation database
#' @return a table with entrez gene ids (geneID) and logFC of disease DEGs
#' @author Xinyu Tang
#' @details The function can only process one table at a time
#' @export
#' @import dplyr
#' @import gprofiler2
#'
clean_table <- function(x, gene_key = "X", logFC_key = "avg_log2FC", logFC_cutoff = 0.25, pval_key = "p_val_adj", pval_cutoff = 0.05, db_gene_list){
    if (!is.character(logFC_key) || length(logFC_key) != 1) {
        stop("`logFC_key` must be a character string of length 1.", call. = FALSE)
    }
    if (!is.null(pval_key) && (!is.character(pval_key) || length(pval_key) != 1)) {
        stop("`pval_key` must be a character string of length 1.", call. = FALSE)
    }
    if (!is.character(gene_key) && !is.character(gene_key) || length(gene_key) != 1) {
        stop("`gene_key` must be a character string of length 1 or NULL.", call. = FALSE)
    }

    track <- vector("integer", 5)
    names(track) <- c("init", "padj", "logFC", "entrez", "cmap")
    track["init"] <- nrow(x)

    # filtering
    if(is.null(pval_key)){
        x <- x[,c(gene_key, logFC_key)] # three essential columns
    } else {
        x <- x[,c(gene_key, pval_key, logFC_key)] # three essential columns
        x <- x[which(x[[pval_key]] < pval_cutoff),]
    }
    track["padj"] <- nrow(x)
    x <- x[which(abs(x[[logFC_key]]) > logFC_cutoff),]
    track["logFC"] <- nrow(x)
    x <- x[order(x[[logFC_key]]),]
    colnames(x)[colnames(x)==gene_key] <- "GeneName"

    # find entrez ids
    entrez <- gconvert(x$GeneName, organism = "hsapiens", target = "ENTREZGENE_ACC", numeric_ns = "", mthreshold = 1, filter_na = FALSE)
    x$GeneID <- entrez$target
    x <- x[!is.na(x$GeneID),]
    track["entrez"] <- nrow(x)

    # overlapping with genes in DB
    x <- x[which(x$GeneID %in% db_gene_list),] # keep genes in cmap
    track["cmap"] <- nrow(x)

    # select essential columns
    x <- select(x, "GeneID", all_of(logFC_key))
    colnames(x) <- c("GeneID", "logFC")

    print(track)
    return(x)
}

#' The algorithm to calculate reversal score between the input signature and
#' the drug profile.
#'
#' @param sig_up is a data.frame of entrez ids for up-regulated genes
#' @param sig_down is a data.frame of entrez ids for down-regulated genes
#' @param drug_signature has the same stucture, but for genes in the perturbation DB
#' @param scale is a boolean variable to scale the reversal score to -1 to 0
#' @return a reversal score
#' @author Marina Sirota, Tomiko Oskotsky, Xinyu Tang
#'
cmap_score <- function(sig_up, sig_down, drug_signature, scale=FALSE) {
    num_genes <- nrow(drug_signature)
    ks_up <- 0
    ks_down <- 0
    connectivity_score <- 0

    drug_signature[,"rank"] <- rank(drug_signature[,"rank"])

    up_tags_rank <- merge(drug_signature, sig_up, by.x = "ids", by.y = 1)
    down_tags_rank <- merge(drug_signature, sig_down, by.x = "ids", by.y = 1)

    up_tags_position <- sort(up_tags_rank$rank)
    down_tags_position <- sort(down_tags_rank$rank)

    num_tags_up <- length(up_tags_position)
    num_tags_down <- length(down_tags_position)

    #
    if(num_tags_up > 1) {
        a_up <- 0
        b_up <- 0

        a_up <- max(sapply(1:num_tags_up,function(j) {
            j/num_tags_up - up_tags_position[j]/num_genes
        }))
        b_up <- max(sapply(1:num_tags_up,function(j) {
            up_tags_position[j]/num_genes - (j-1)/num_tags_up
        }))

        if(a_up > b_up) {
            ks_up <- a_up
        } else {
            ks_up <- -b_up
        }
    }else{
        ks_up <- 0
    }

    if (num_tags_down > 1){

        a_down <- 0
        b_down <- 0

        a_down <- max(sapply(1:num_tags_down,function(j) {
            j/num_tags_down - down_tags_position[j]/num_genes
        }))
        b_down <- max(sapply(1:num_tags_down,function(j) {
            down_tags_position[j]/num_genes - (j-1)/num_tags_down
        }))

        if(a_down > b_down) {
            ks_down <- a_down
        } else {
            ks_down <- -b_down
        }
    }else{
        ks_down <- 0
    }

    if (ks_up == 0 & ks_down != 0){ #only down gene inputed
        connectivity_score <- -ks_down
    }else if (ks_up !=0 & ks_down == 0){ #only up gene inputed
        connectivity_score <- ks_up
    }else if (sum(sign(c(ks_down,ks_up))) == 0) {
        connectivity_score <- ks_up - ks_down # different signs
    }

    if(scale){
        return(-connectivity_score/min(connectivity_score, na.rm = T))
    } else {
        return(connectivity_score)
    }
}

#' The function to calculate the distribution of scores using random genes
#' (same number of up- and down-regulated genes) against random drugs
#'
#' @param cmap_signatures is a matrix with gene entrez ids and ranks for each experiments.
#' @param N_PERMUTATIONS is an integer for the number of permutations. Default is 1e5
#' @param seed is an integer to set seed. Default is 123
#' @param n_up is an integer for the number of upregulated DEGs in the disease
#' @param n_down is an integer for the number of downregulated DEGs in the disease
#' @return rand_cmap_scores is a vector of reversal scores calculated based on randomly selected genes
#' @author Xinyu Tang
#' @import pbapply
#' @export
random_score <- function(cmap_signatures, n_up, n_down, N_PERMUTATIONS = 1e5, seed = 123){
    set.seed(seed)
    # the first column is gene entrez ids
    rand_cmap_scores <- pbsapply(sample(2:ncol(cmap_signatures), N_PERMUTATIONS, replace=T),function(exp_id) {
        cmap_exp_signature <- subset(cmap_signatures,select = c(1, exp_id))
        colnames(cmap_exp_signature) <- c("ids","rank")
        random_input_signature_genes <- sample(cmap_signatures$V1, (n_up + n_down))
        rand_dz_gene_up <- data.frame(GeneID=random_input_signature_genes[1:n_up])
        rand_dz_gene_down <- data.frame(GeneID=random_input_signature_genes[(n_up+1):length(random_input_signature_genes)])
        cmap_score(rand_dz_gene_up, rand_dz_gene_down, cmap_exp_signature)
    },simplify=F)
    return(unlist(rand_cmap_scores))
}

#' The function to compute reversal score for each drug profile in CMap
#'
#' @param cmap_signatures is a matrix from the perturbation DB with gene entrez ids and ranks from experiments
#' @param dz_genes_up is a vector of entrez ids for up-regulated DEGs in the disease
#' @param dz_genes_down is a vector of entrez ids for down-regulated DEGs in the disease
#' @return dz_cmap_scores is a vector of reversal scores for all experiments in the perturbation DB
#' @author Xinyu Tang
#' @import pbapply
#' @export

query_score <- function(cmap_signatures, dz_genes_up, dz_genes_down){
    dz_genes_up <- data.frame(GeneID = dz_genes_up)
    dz_genes_down <- data.frame(GeneID = dz_genes_down)
    dz_cmap_scores <- pbsapply(2:ncol(cmap_signatures), function(exp_id) {
        cmap_exp_signature <- subset(cmap_signatures,select = c(1, exp_id))
        colnames(cmap_exp_signature) <- c("ids","rank")
        cmap_score(dz_genes_up, dz_genes_down, cmap_exp_signature)
    })
    return(dz_cmap_scores)
}

#' The function to generate the output table, including reversal scores, p-val, q-val and other information
#'
#' @param rand_cmap_scores is a vector of reversal scores calculated based on random genes
#' @param dz_cmap_scores is a vector of reversal scores calculated based on disease DEGs
#' @param subset_comparison_id is a string noting the query dataset
#' @return a data.frame of experiment ids, reversal scores, p-val, q-val, and other information
#' @import qvalue
#' @author Xinyu Tang
#' @export

query <- function(rand_cmap_scores, dz_cmap_scores, subset_comparison_id){
    # Frequency-based p-value using absolute scores from sampling distribution to approximate two-tailed p-value
    print("COMPUTING p-values")
    p_values <- sapply(dz_cmap_scores, function(score) {
        sum(abs(rand_cmap_scores) >= abs(score)) / length(rand_cmap_scores)
    })
    print("COMPUTING q-values")
    q_values <- qvalue(p_values)$qvalues

    subset_comparison_id <- subset_comparison_id
    analysis_id <- "cmap"

    drugs <- data.frame(exp_id = seq(1:length(dz_cmap_scores)), cmap_score = dz_cmap_scores,
                        p = p_values, q = q_values,
                        subset_comparison_id, analysis_id)
    return(drugs)
}
