#' PCA and heatmap of significant genes, shared by the DESeq2 and edgeR paths
#'
#' Selects genes with adjusted p-value < padj_cut and |log2FC| > lfc_cut,
#' draws a PCA (top npca genes by adjusted p-value) and a row-scaled heatmap
#' (top nheatmap genes by log2FC) from a transformed expression matrix:
#' VST for DESeq2, logCPM for edgeR.
#'
#' @param de_res data.frame of DE results, gene IDs as row names
#' @param expr_mat transformed expression matrix (genes x samples), same gene IDs
#' @param grp group factor, one value per column of expr_mat
#' @param out.dir directory for the TIFF files
#' @param npca number of genes for PCA
#' @param nheatmap number of genes for heatmap
#' @param lfc_col column of de_res with log2 fold changes
#' @param padj_col column of de_res with adjusted p-values
#' @param label suffix for file names and messages, e.g. "vst" or "logCPM"
#' @param padj_cut adjusted p-value cutoff
#' @param lfc_cut absolute log2 fold-change cutoff
#' @importFrom stats prcomp na.omit
#' @importFrom ComplexHeatmap pheatmap
#' @import ggplot2
#' @return expr_mat, invisibly
plot_de_pca_heatmap <- function(de_res, expr_mat, grp, out.dir, npca, nheatmap,
                                lfc_col, padj_col, label,
                                padj_cut = 0.05, lfc_cut = 2) {
    df <- as.data.frame(de_res)
    df <- df[!is.na(df[[padj_col]]) & !is.na(df[[lfc_col]]), , drop = FALSE]
    df.top <- df[df[[padj_col]] < padj_cut & abs(df[[lfc_col]]) > lfc_cut, , drop = FALSE]
    df.top <- df.top[rownames(df.top) %in% rownames(expr_mat), , drop = FALSE]
    n_sig <- nrow(df.top)
    message("total number of differentially expressed gene, ", padj_col, "<", padj_cut,
            " and |log2FC|>", lfc_cut, " is  ", n_sig)
    
    # ---- PCA -------------------------------------------------------------
    if (n_sig >= npca) {
        message("Enough significant genes (", n_sig, ") for PCA; using top ", npca,
                " by ", padj_col, " (", label, ")")
        pca_genes <- rownames(df.top[order(df.top[[padj_col]]), , drop = FALSE])[seq_len(npca)]
        pc <- prcomp(t(expr_mat[pca_genes, , drop = FALSE]))   # same as DESeq2::plotPCA
        pv <- round(100 * pc$sdev^2 / sum(pc$sdev^2))
        pdat <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = grp,
                           name = colnames(expr_mat))
        tiff(file.path(out.dir, paste0("PCA_", label, ".tiff"), fsep = .Platform$file.sep),
             units = "in", width = 15, height = 15, res = 300)
        g <- ggplot(pdat, aes(PC1, PC2, color = group)) +
            geom_point(size = 3) +
            xlab(paste0("PC1: ", pv[1], "% variance")) +
            ylab(paste0("PC2: ", pv[2], "% variance")) +
            coord_fixed() +
            theme(axis.text.x = element_text(size = 14),
                  axis.title.x = element_text(size = 20),
                  axis.text.y = element_text(size = 14),
                  axis.title.y = element_text(size = 20))
        print(g)
        dev.off()
    } else {
        message("Skipping PCA plot: only ", n_sig, " significant gene(s) found (",
                padj_col, "<", padj_cut, ", |log2FC|>", lfc_cut,
                "), which is fewer than npca = ", npca,
                ". Increase sample size/power, or lower npca, to enable PCA.")
    }
    
    # ---- heatmap ------------------------------------------------------------
    df.top <- df.top[order(df.top[[lfc_col]], decreasing = TRUE), , drop = FALSE]
    if (nrow(df.top) >= nheatmap) {
        mat <- expr_mat[rownames(df.top)[seq_len(nheatmap)], , drop = FALSE]
        message("Also plotting heatmap of ", label, " of top ", nheatmap,
                " genes with |log2FC| > ", lfc_cut, " and ", padj_col, " < ", padj_cut)
        tiff(file.path(out.dir, paste0("heatmap_", label, ".tiff"), fsep = .Platform$file.sep),
             units = "in", width = 15, height = 15, res = 300)
        g <- pheatmap(as.matrix(mat), scale = "row", cluster_rows = FALSE,
                      show_rownames = TRUE, cluster_cols = FALSE, fontsize = 15,
                      heatmap_legend_param = list(column_names_rot = 45))
        print(g)
        dev.off()
    } else {
        message("Skipping heatmap")
    }
    invisible(expr_mat)
}

#' DESeq2 wrapper: VST, then the shared PCA/heatmap plots
#' (same name, arguments, output files and return value as before)
#' @param deseq2_res result of DESeq2 results()
#' @param dds DESeqDataSet after DESeq()
#' @param deseq2.dir output directory
#' @param npca number of genes to use for PCA
#' @param nheatmap number of genes for heatmap
#' @importFrom DESeq2 vst varianceStabilizingTransformation
#' @importFrom SummarizedExperiment assay
#' @return VST matrix
plotdeseqheatmap <- function(deseq2_res, dds, deseq2.dir, npca, nheatmap) {
    dds$grp.idx <- as.factor(dds$grp.idx)
    message("Principle Component Analysis using VST from DESeq2")
    vsd <- tryCatch(vst(dds, blind = TRUE), error = function(e) {
        message("transformation using varianceStabilizingTransformation")
        varianceStabilizingTransformation(dds, blind = TRUE)
    })
    vsd_matrix <- assay(vsd)
    plot_de_pca_heatmap(as.data.frame(deseq2_res), vsd_matrix, dds$grp.idx,
                        deseq2.dir, npca, nheatmap,
                        lfc_col = "log2FoldChange", padj_col = "padj", label = "vst")
    message("plot return function vsd_matrix")
    return(vsd_matrix)
}