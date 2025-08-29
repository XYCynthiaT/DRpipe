# plot the distribution fo reversal scores
#' @param drug_list a list of drug hits
#' @param width is the width of the output figure
#' @param height is the height of the output figure
#' @param res is the resolution
#' @param save is the filename of the JPEG image file
#' @param path is the path to save the JPEG image file
#' @author Xinyu Tang
#' @details The function plot the histograms for multiple datasets
#' @export
#'
pl_hist_revsc <- function(drug_list, width = 1200, height = 1500, res = 300, save = "dist_rev_score.jpg", path=dir.out.img){
    row <- ceiling(length(drug_list)/2)
    jpeg(paste0(path, save), width = width, height = height, res = res)
    par(mfrow = c(row, 2))
    par(mar=c(3.1,4.1,3.1,2.1)) # b, l, t, r
    for (cell in names(drug_list)) {
        hist(drug_list[[cell]]$cmap_score, breaks = 10, main = cell, xlab = "CMap Score")
    }
    dev.off()
}

# filter out valid instances
#' @param x is a data.frame of all drug hits from the processing step.
#' @param cmap_exp is a data.frame includes experiment info.
#' @return a table with valid drug instances
#' @import dplyr
valid_instance <- function(x, cmap_exp){
    title <- x$subset_comparison_id[1]
    # join tables
    x <- merge(x, cmap_exp, by.x="exp_id", by.y="id")
    # filter by q and cmap scores
    x <- subset(x, q < 0.05 & cmap_score < 0)
    print(paste0(title, ": # instances including duplicates: ", nrow(x)))
    # retain the most negative score
    x <- x %>%
        group_by(name) %>%
        dplyr::slice(which.min(cmap_score))
    print(paste0(title, ": # instances excluding duplicates: ", nrow(x)))
    # order by cmap scores
    x <- x[order(x$cmap_score), ]
    return(x)
}

#' Convert Vxxx in the cmap matrix to drug names
#'
#' @param cmap_sig is a matrix of cmap signatures without gene id or any other information columns
#' @param cmap_exp is a data.frame with id, drug names, and other information
h_drug_names <- function(cmap_sig, cmap_exp = cmap_experiments_valid){
    if(!is.null(dim(cmap_sig))){
        old_id <- colnames(cmap_sig)
        new_id <- strtoi(sub(".", "", old_id)) - 1
        rownames(cmap_experiments_valid) <- cmap_experiments_valid$id
        drug_names <- cmap_experiments_valid[as.character(new_id), "name"]
        colnames(cmap_sig) <- drug_names
        return(cmap_sig)
    } else {
        stop("`logFC_key` must be a character string of length 1.", call. = FALSE)
        print("The cmap matrix is empty.")
    }
}

#' Make heatmaps
#'
#' @param x is a data.frame with exp_id, cmap_score, and other information
#' @return a matrix with gene entrez ids, dz signatures and drug signatures
#' @export
prepare_heatmap <- function(x, dz_sig, cmap_sig = cmap_signatures){
    # Extract exp_id and convert to index in cmap matrix
    cmap_idx <- x$exp_id + 1

    #get candidate drug signatures
    drug_sig <- cmap_signatures[,c(1, cmap_idx)]#the first column is the gene id

    #prepare data for heatmap visualization
    if(!is.null(dim(drug_sig))){
        drug_dz_sig <- merge(dz_sig, drug_sig, by.x = "GeneID", by.y="V1")
        colnames(drug_dz_sig)[2] <- "value"
        drug_dz_sig <- drug_dz_sig[order(drug_dz_sig$value),]

        #Convert disease and drug values to ranks from 1:numgenes
        #Higher rank corresponds to more overexpressed, so we need to reverse order of disease sig
        drug_dz_sig[, 2] <- -drug_dz_sig[, 2]
        for (i in 2:ncol(drug_dz_sig)){
            drug_dz_sig[,i] <- rank(drug_dz_sig[,i] )
        }
        # convert Vxxx to drug names
        temp <- h_drug_names(drug_dz_sig[, c(-1, -2), drop = FALSE])
        drug_dz_sig <- cbind(drug_dz_sig[,1:2], temp)
        return(drug_dz_sig)
    } else {
        return(NULL)
    }
}

# plot the reversal heatmap for each comparison
#'
#' @param x is a data.frame with exp_id, cmap_score, and other information. It's the first part of the results from processing
#' @param cmap_sig is a data.frame with gene entrez ids and gene ranks from the database
#' @param dz_sig is a data.frame with gene entrez ids and logFCs from the disease. It's the second part of the results from processing
#' @param dataset is the name of the comparison.
pl_heatmap <- function(x, dz_sig, cmap_sig = cmap_signatures, dataset, width = 12, height = 10, units = "in", res = 300, save = "heatmap_cmap_hits.jpg", path=dir.out.img){
    drug_dz_sig <- prepare_heatmap(x, dz_sig, cmap_sig)
    if(!is.null(drug_dz_sig)){
        drug_dz_sig <- drug_dz_sig[,-1]
        jpeg(paste0(path, dataset, "_", save), width = width, height = height, units = units, res = res)
        layout(matrix(1))
        par(mar=c(6, 4, 1, 0.5))
        colPal <- redblue(100)
        image(t(drug_dz_sig), col= colPal,   axes=F, srt=45)
        axis(1,  at=seq(0,1,length.out= ncol( drug_dz_sig ) ), labels= F)
        axis(2,  at=seq(0,1,length.out= nrow (drug_dz_sig) ), labels= F)
        text(x = seq(0,1,length.out=ncol( drug_dz_sig ) ), c(-0.015),
             labels = c(dataset, colnames(drug_dz_sig)[-1]), srt = 45, pos=2, offset=-0.2, xpd = TRUE, cex=0.7,
             col = "black")
        dev.off()
    }
}

# prepare the data.frame for the heatmap showing drug overlap
#'
#' @param x is a data.frame integrating drug instances from all comparisons
#' @param at_least2 is a boolean value. If TRUE, the functions returns drugs occurs in at least 2 comparisons. Default: FALSE
#' @import reshape2
#'
prepare_overlap <- function(x, at_least2=FALSE){
    df <- data.frame(
        name = x$name,
        source = x$subset_comparison_id,
        value = x$cmap_score/min(x$cmap_score)
    )
    df <- dcast(df, name ~ source, value.var = "value")
    # replace NA with 0
    df[is.na(df)] <- 0
    # column "name" to rownames
    rownames(df) <- df[,"name"]
    # retain drugs appeared in at least 2 comparisons
    if(at_least2){
        overlap <- apply(df, 1, function(r){sum(as.numeric(r[-1])!=0)>1})
        df <- df[overlap,]
    }
    return(df)
}

# plot the heatmap showing drug overlap
#'
#' @param x is a data.frame integrating drug instances from all comparisons
#' @param at_least2 is a boolean value. If TRUE, the functions returns drugs occurs in at least 2 comparisons. Default: FALSE
#' @import pheatmap
#' @export
#'
pl_overlap <- function(x, at_least2=FALSE, width = 12, height = 3.5, units = "in", res = 600, save = "combined_PE_hits_heatmap.jpg", path=dir.out.img){
    x <- prepare_overlap(x, at_least2 = at_least2)
    if(nrow(x) != 0){
        jpeg(paste0(path, save), width = width, height = height, units = units, res = res)
        pheatmap(t(x[,c(2:ncol(x))]), color = colorRampPalette(c("grey", "red3"))(100), border_color = "grey60",
                 # labels_row = names(tabs),
                 angle_col = "90", angle_row = c("30"),
                 fontsize_row = 16, fontsize_col = 12, cluster_rows = FALSE,
                 legend = FALSE)
        dev.off()
    }
}

# Prepare the input for the upset plot
#'
#' @param x is an integrated drug instance table from all comparison
#' @return a list for the input of the upset plot
#' @export
#' @import dplyr
prepare_upset_drug <- function(x){
    comparisons <- unique(x$subset_comparison_id)
    drugs.list <- lapply(comparisons, function(comparison){
        x[x$subset_comparison_id == comparison,] %>%
            pull(name)
    })
    names(drugs.list) <- comparisons
    return(drugs.list)
}
# Plot upset plot
#'
#'
#' @param x is a list with elements in each groups
#' @import dplyr
#' @import UpSetR
#' @import grid
#'
pl_upset <- function(x, title = "", width = 6, height = 3, units = "in", res = 600, save = "upset.jpg", path=dir.out.img){
    jpeg(paste0(path, save), width = width, height = height, units = units, res = res)
    p <- upset(fromList(x), nsets = 10, order.by = "freq")
    print(p)
    grid.text(title, x = 0.65, y = 0.95, gp = gpar(fontsize = 12))
    dev.off()
}

#' Find the cmap scores for designated drugs from pre-filtered drug tables
#'
#' @param x is a list of data.frame with drug info before filtering
#' @param drug_names is a vector of specific drugs
#' @return a table with drug names and their cmap scores in all comparisons
#' @import dplyr
#' @import tibble
#'
get_cmap_score <- function(x, drugs){
    hit <- do.call("rbind", x) %>%
        filter(name %in% drugs)
    df <- data.frame(
        name = hit$name,
        exp_id = hit$exp_id,
        source = hit$subset_comparison_id,
        value = hit$cmap_score
    ) %>%
        group_by(name, source) %>%
        dplyr::slice(which.min(value)) %>%
        pivot_wider(id_cols = "name", names_from = "source", values_from = "value") %>%
        as.data.frame() %>%
        column_to_rownames("name")
    return(df)
}

#' Find the q-values for designated drugs from pre-filtered drug tables
#'
#' @param x is a list of data.frame with drug info before filtering
#' @param drug_names is a vector of specific drugs
#' @return a table with drug names and their q-values in all comparisons
#' @import dplyr
#' @import tibble
#'
get_qval <- function(x, drugs){
    hit <- do.call("rbind", x) %>%
        filter(name %in% drugs)
    df <- data.frame(
        name = hit$name,
        exp_id = hit$exp_id,
        source = hit$subset_comparison_id,
        value = hit$cmap_score,
        q = hit$q
    ) %>%
        group_by(name, source) %>%
        dplyr::slice(which.min(value)) %>%
        pivot_wider(id_cols = "name", names_from = "source", values_from = "q") %>%
        as.data.frame() %>%
        column_to_rownames("name")
    return(df)
}

# remove any drugs with any postive CMap scores
#'
#' @param x is a data.frame with drug names and their cmap scores in all comparisons
remove_pos <- function(x){
    pos.sc <- apply(x, 1, function(r){any(r>0)})
    x <- x[!pos.sc,]
    return(x)
}

# Plot a heatmap to show the cmap scores across all comparisons
#'
#' @param cmap_score is a data.frame with drugs and their cmap scores
#' @param qval is a data.frame with drugs and their qvalues
pl_cmap_score <- function(cmap_score, qval, annot_col_col, annot_col,
                          cluster_cols = FALSE, cluster_rows = TRUE,
                          path = dir.out, save = "combined_hits_sig_heatmap.jpg",
                          width = 8, height = 12, units = "in", res = 900){
    qval_sig <- ifelse(qval < 0.05, "*", "")

    rg <- max(abs(cmap_score))
    if(max(cmap_score)>0){
        breaks <- seq(-rg, rg, length.out = 100)
        color <- c("blue3", "white", "red3")
    } else {
        breaks <- seq(-rg, 0, length.out = 100)
        color <- c("blue3", "white")
    }

    p <- pheatmap(cmap_score, color = colorRampPalette(color)(100),
                  breaks = breaks,
                  border_color = "grey60",
                  labels_col = substr(annot_col$Cell, 1, 3),
                  # show_colnames = FALSE,
                  display_numbers = qval_sig, number_color = "red",
                  annotation_col = annot_col,
                  annotation_colors = annot_col_col,
                  angle_col = "90", angle_row = c("30"),
                  fontsize_row = 10, fontsize_col = 12,
                  cluster_cols = cluster_cols, cluster_rows = cluster_rows,
                  legend = TRUE)
    jpeg(paste0(path, save), width = width, height = height, units = units, res = res)
    grid::grid.newpage()
    grid::grid.draw(p$gtable)
    dev.off()
}

# Get the row order on the summary heatmap
get_order <- function(cmap_score){
    p <- pheatmap(cmap_score, color = colorRampPalette(c("blue3", "white", "red3"))(100),
                  border_color = "grey60",
                  angle_col = "90", angle_row = c("30"),
                  fontsize_row = 10, fontsize_col = 12,
                  cluster_cols = FALSE, cluster_rows = TRUE,
                  legend = TRUE)
    return(p$tree_row$order)
}

# Save the cmap scores, q-values, and drug information to an excel file
#'
#' @include workflow/results_analysis_helper.R
#' @export
#' @import xlsx
save_fin_table <- function(cmap_score, qval, drug_info, path = dir.out, sheet = "All", save = "combined_hits_sig_heatmap.xlsx"){

    drugInfo <- left_join(data.frame(name = rownames(cmap_score)[get_order(cmap_score)]), drugInfo)
    cmap_score_info <- cbind(cmap_score[drugInfo$name,], drugInfo)
    qval_info <- qval[drugInfo$name,]

    save_xlsx(cmap_score_info, paste0(path, save), sheetname = sheet,
              highlight_col = "white", font_col = "red", isBold = FALSE, row_start = 2, col_start = 2, filter = qval_info<0.05)

}
