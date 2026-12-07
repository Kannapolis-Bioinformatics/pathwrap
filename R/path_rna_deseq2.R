#' Run DESeq2 for differential gene expression analysis and plot volcano,
#' PCA and heatmap
#'
#' run_deseq2 takes counts, the sample design and the output directory, and
#' performs the standard DESeq2 analysis (median-of-ratios normalization,
#' dispersion estimation, Wald test). It supports the same unpaired and paired
#' designs as run_edgeR() through formula_object and coldat.
#' Outputs: result tables (original IDs and Entrez IDs), normalized counts,
#' a volcano plot with gene symbols, and PCA / heatmap of VST values.
#' It returns the (unshrunken) log2 fold changes, named by Entrez ID, used by GAGE.
#'
#' @param cnts gene counts as data.frame, genes in rows, samples in columns
#' @param outdir directory to store results of deseq2
#' @param entity scientific name of organism
#' @param formula_object design formula, e.g. ~grp.idx or ~newSampleName+grp.idx
#' @param coldat DataFrame of sample information, sample names as row names
#' @param npca number of genes to use for pca
#' @param nheatmap number of genes for heatmap
#' @import EnhancedVolcano
#' @importFrom DESeq2 DESeqDataSetFromMatrix DESeq results counts
#' @importFrom stringr str_remove
#' @import pathview
#' @import gage
#' @return list with logfoldchange, normalized_count and keggorgcode
#' @export
run_deseq2 <- function(cnts, outdir, entity, formula_object, coldat,
                       npca, nheatmap) {
    
    deseq2.dir <- file.path(outdir, "differential_analysis", "DESeq2")
    if (!dir.exists(deseq2.dir)) dir.create(deseq2.dir, recursive = TRUE)
    kegg.gs.species <- kegg.gsets(entity)
    orgcode <- kegg.species.code(entity)
    volcanoplotfilepath <- file.path(deseq2.dir, "Volcano_deseq2.tiff",
                                     fsep = .Platform$file.sep)
    entrez_file <- file.path(deseq2.dir, "DESEQ2_logfoldchange_entrez.txt",
                             fsep = .Platform$file.sep)
    norm_file <- file.path(deseq2.dir, "normalized_count.txt",
                           fsep = .Platform$file.sep)
    
    if (!file.exists(volcanoplotfilepath)) {
        # ---- DESeq2 standard pipeline -------------------------------------
        dds <- DESeqDataSetFromMatrix(round(as.matrix(cnts)), colData = coldat,
                                      design = formula_object)
        dds <- DESeq(dds)
        # explicit contrast: compared group ("sample") vs reference
        deseq2_res <- as.data.frame(results(dds, contrast = c("grp.idx", "sample", "reference")))
        
        norm_counts <- counts(dds, normalized = TRUE)     # median-of-ratios
        write.table(norm_counts, file = norm_file, col.names = TRUE,
                    row.names = TRUE, quote = FALSE)
        
        deseq2_res_ord <- deseq2_res[order(deseq2_res$pvalue), ]
        write.table(deseq2_res_ord,
                    file.path(deseq2.dir, "DESEQ2_logfoldchange.txt",
                              fsep = .Platform$file.sep),
                    sep = "\t", col.names = NA, row.names = TRUE, quote = FALSE)
        
        # ---- gene IDs -> Entrez (for GAGE/KEGG) and symbols (for plot) ----
        data(bods, package = "gage", envir = environment())
        data(korg, package = "pathview", envir = environment())
        ids <- str_remove(rownames(deseq2_res), "\\.[0-9]+$")
        org_kegg <- unname(korg[korg[, 4] == entity, 3])
        org_bods <- unname(bods[bods[, 3] == org_kegg, 2])
        if (sum(ids %in% unlist(unname(kegg.gs.species$kg.sets))) < 10) {
            twoletter <- paste0(toupper(substr(org_kegg, 1, 1)),
                                substr(org_kegg, 2, 2))
            entrezid <- id2eg(ids = ids, category = "ENSEMBL", org = twoletter)
            entrez <- ifelse(is.na(entrezid[, 2]) | entrezid[, 2] == "",
                             ids, entrezid[, 2])
        } else {
            entrez <- ids
        }
        genesymbols <- eg2id(eg = entrez, category = c("ENTREZID", "SYMBOL"),
                             org = org_bods, unique.map = TRUE, na.rm = TRUE,
                             keep.order = TRUE)
        labstoplot <- genesymbols[, 2]
        
        exp.fc <- deseq2_res$log2FoldChange
        names(exp.fc) <- entrez
        # id column instead of row names: several IDs can map to one Entrez ID
        write.table(data.frame(id = entrez, original_id = rownames(deseq2_res),
                               symbol = labstoplot, deseq2_res,
                               check.names = FALSE),
                    entrez_file, sep = "\t", row.names = FALSE, quote = FALSE)
        
        tiff(volcanoplotfilepath, units = "in", width = 15, height = 15, res = 300)
        print(EnhancedVolcano::EnhancedVolcano(deseq2_res, x = "log2FoldChange",
                                               y = "pvalue", lab = labstoplot))
        dev.off()
        
        # PCA + heatmap on VST values (shared code with edgeR, see plot_de_pca_heatmap.R)
        plotdeseqheatmap(deseq2_res, dds, deseq2.dir, npca, nheatmap)
    } else {
        exp_table <- read.table(entrez_file, header = TRUE, sep = "\t",
                                quote = "", comment.char = "",
                                stringsAsFactors = FALSE)
        exp.fc <- exp_table$log2FoldChange
        names(exp.fc) <- exp_table$id
        norm_counts <- data.matrix(read.table(norm_file, header = TRUE,
                                              row.names = 1, quote = ""))
    }
    
    return(list("logfoldchange" = exp.fc, "normalized_count" = norm_counts,
                "keggorgcode" = orgcode))
}