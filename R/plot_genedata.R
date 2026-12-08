#' Plot the genes belonging to top significant pathways
#' whose gene expression is more than that of background genes
#'
#' `plot_genedata` Plot the genes belonging to top significant pathways
#' whose expression is more than that of background genes for all the samples
#' genes counts are normalized counts using deseq2
#'
#' The heatmap and scatterplot PDFs are drawn by [gage::geneData()]. Their page
#' size and margins are scaled to the number of genes and samples and to the
#' length of the gene and sample labels, so that labels are not cut off.
#'
#' @param gene_data obj returned by differential analysis function
#' @param gage.out result of gage analysis for logFC data
#' @param gset gene set of interest
#' @param outdir directory to store the heatmaps
#' @param compare : GAGE parameter
#' @param mref reference index for gene/cpd data
#' @param msamp sample index for gene/cpd data
#' @param q_cutoff q val  to select pathways
#' @import gage
#' @import utils
#' @import pathview
#' @return nothing returned
#'

plot_genedata <- function(gene_data, gage.out, gset, outdir, mref, msamp,
                          compare, q_cutoff) {
    plot_direction(gene_data, gage.out$gage.out$greater, gset, outdir,
                   mref, msamp, compare, q_cutoff, "greater")
    if (!is.null(gage.out$gage.out$less)) {
        plot_direction(gene_data, gage.out$gage.out$less, gset, outdir,
                       mref, msamp, compare, q_cutoff, "less")
    }
    invisible(NULL)
}

#' Heatmaps of essential genes for the top gene sets in one direction
#'
#' Internal helper for [plot_genedata()].
#'
#' @param gene_data normalized count matrix (genes x samples)
#' @param tab GAGE result table (`greater` or `less`)
#' @param gset gene sets
#' @param outdir output directory
#' @param mref,msamp reference and sample column indices
#' @param compare GAGE compare parameter
#' @param q_cutoff q-value cutoff
#' @param direction "greater" or "less", used in file names
#' @return nothing returned
#' @keywords internal
plot_direction <- function(gene_data, tab, gset, outdir, mref, msamp,
                           compare, q_cutoff, direction) {
    sel <- tab[, "q.val"] < q_cutoff & !is.na(tab[, "q.val"])
    if (sum(sel) == 0) sel <- seq_len(min(6, nrow(tab)))
    top_ids <- na.omit(rownames(tab)[sel][1:6])
    gs      <- unique(unlist(gset[top_ids]))
    essData <- essGene(gs, gene_data, ref = mref, samp = msamp,
                       compare = compare)
    
    for (id in top_ids) {
        genes_in_term <- unique(unlist(gset[id]))
        if (sum(genes_in_term %in% rownames(gene_data)) < 3) {
            message("Skipping ", id, " - not enough genes (less than 3) found.")
            next
        }
        n_genes <- sum(rownames(essData) %in% genes_in_term)
        if (n_genes < 2) {
            message("Skipping ", id, " - fewer than 2 essential genes.")
            next
        }
        lay <- heatmap_layout(rownames(essData)[rownames(essData) %in% genes_in_term],
                              colnames(gene_data)[c(mref, msamp)])
        outname <- file.path(outdir, paste0(gsub(" |:|/", "_", id), "_", direction))
        # scatterplot and text table at gage's default 7 x 7 in page
        geneData(genes = genes_in_term, exprs = essData, ref = mref,
                 samp = msamp, outname = outname, txt = TRUE, heatmap = FALSE,
                 scatterplot = TRUE)
        # heatmap on a page sized to the genes, samples and label lengths
        geneData(genes = genes_in_term, exprs = essData, ref = mref,
                 samp = msamp, outname = outname, txt = FALSE, heatmap = TRUE,
                 limit = 3, scatterplot = FALSE,
                 pdf.size = lay$pdf.size,
                 margins = lay$margins, cexRow = lay$cexRow,
                 cexCol = lay$cexCol, lhei = lay$lhei, lwid = lay$lwid)
    }
    invisible(NULL)
}

#' Page size, margins and label sizes for a gene heatmap
#'
#' Internal helper for [plot_genedata()]. Grows the PDF with the number of
#' rows and columns and sets the margins from the longest row and column
#' labels, so that labels fit inside the page.
#'
#' @param row_labels gene labels (heatmap rows)
#' @param col_labels sample labels (heatmap columns)
#' @return list with `pdf.size`, `margins`, `cexRow`, `cexCol`, `lhei`, `lwid`
#' @keywords internal
heatmap_layout <- function(row_labels, col_labels) {
    n_row  <- length(row_labels)
    n_col  <- length(col_labels)
    cexRow <- if (n_row > 80) 0.5 else if (n_row > 40) 0.7 else 0.9
    cexCol <- if (n_col > 30) 0.7 else 0.9
    # margins are in lines of text; one character is about 0.45 lines at cex 1
    bottom <- max(5, ceiling(max(nchar(col_labels)) * 0.45 * cexCol) + 2)
    right  <- max(5, ceiling(max(nchar(row_labels)) * 0.45 * cexRow) + 2)
    # inches: about 0.15 in per row and 0.35 in per column, plus room for
    # dendrograms, colour key and margins (1 line is about 0.2 in)
    height <- min(49, max(7, 0.15 * n_row * cexRow / 0.9 + 0.2 * bottom + 3))
    width  <- min(49, max(7, 0.35 * n_col + 0.2 * right + 3))
    # keep the dendrogram/colour-key band at about 1.6 in, however tall or
    # wide the page is (heatmap2's default gives it a fixed 1/5 of the page)
    list(pdf.size = c(width, height), margins = c(bottom, right),
         cexRow = cexRow, cexCol = cexCol,
         lhei = c(1.6, height - 1.6), lwid = c(1.6, width - 1.6))
}
