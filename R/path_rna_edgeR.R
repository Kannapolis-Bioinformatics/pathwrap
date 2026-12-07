#' Run edgeR for differential gene expression analysis and plot volcano,
#' PCA and heatmap, mirroring run_deseq2()
#'
#' run_edgeR takes counts, the sample design and the output directory, and
#' performs an edgeR quasi-likelihood analysis (TMM normalization with
#' normLibSizes, glmQLFit, glmQLFTest). It supports the same unpaired and
#' paired designs as run_deseq2() through formula_object and coldat.
#' Outputs: result tables (original IDs and Entrez IDs), TMM-normalized
#' counts, a volcano plot with gene symbols, and PCA / heatmap of logCPM.
#' It returns the log2 fold changes (named by Entrez ID) used by GAGE.
#'
#' @param cnts gene counts as data.frame, genes in rows, samples in columns
#'   (by default already zero-filtered by run_differerntial_gene_analysis)
#' @param outdir directory to store results
#' @param entity scientific name of organism
#' @param formula_object design formula, e.g. ~grp.idx or ~newSampleName+grp.idx
#' @param coldat data frame / DataFrame of sample information (same as DESeq2)
#' @param npca number of genes to use for PCA
#' @param nheatmap number of genes for heatmap
#' @param filter_by_expr if TRUE, apply edgeR::filterByExpr() before
#'   normalization (use when pathwrap's zero filter is turned off)
#' @importFrom edgeR DGEList filterByExpr normLibSizes glmQLFit glmQLFTest topTags cpm
#' @importFrom stats model.matrix prcomp
#' @importFrom stringr str_remove
#' @importFrom ComplexHeatmap pheatmap
#' @import ggplot2
#' @import pathview
#' @import gage
#' @return list with logfoldchange, normalized_count and keggorgcode
#' @export
run_edgeR <- function(cnts, outdir, entity, formula_object, coldat,
                      npca, nheatmap, filter_by_expr = FALSE) {
    
    edger.dir <- file.path(outdir, "differential_analysis", "edgeR")
    if (!dir.exists(edger.dir)) dir.create(edger.dir, recursive = TRUE)
    kegg.gs.species <- kegg.gsets(entity)
    orgcode <- kegg.species.code(entity)
    volcanoplotfilepath <- file.path(edger.dir, "Volcano_edgeR.tiff",
                                     fsep = .Platform$file.sep)
    entrez_file <- file.path(edger.dir, "EDGER_logfoldchange_entrez.txt",
                             fsep = .Platform$file.sep)
    norm_file <- file.path(edger.dir, "normalized_count.txt",
                           fsep = .Platform$file.sep)
    
    if (!file.exists(volcanoplotfilepath)) {
        # ---- design: same formula and sample table as DESeq2 ------------
        cd <- as.data.frame(coldat)
        cd[] <- lapply(cd, function(x) factor(x))   # all design columns are factors
        design <- model.matrix(formula_object, data = cd)
        coef_idx <- ncol(design)   # grp.idx is the last term: sample vs reference
        
        # ---- edgeR quasi-likelihood pipeline ---------------------------
        # edgeR >= 4 quasi-likelihood pipeline (User's Guide): TMM -> glmQLFit -> glmQLFTest.
        # glmQLFit(legacy = FALSE), the default since edgeR 4.2, estimates the
        # dispersions itself, so estimateDisp() is not needed here.
        dgel <- DGEList(counts = as.matrix(cnts), group = cd$grp.idx)
        if (filter_by_expr) {
            # edgeR's own expression filter (used when pathwrap's zero filter is off)
            keep <- filterByExpr(dgel, design = design)
            message("edgeR filterByExpr: keeping ", sum(keep), " of ", length(keep), " genes")
            dgel <- dgel[keep, , keep.lib.sizes = FALSE]    # recompute library sizes
        }
        dgel <- normLibSizes(dgel)                          # TMM (formerly calcNormFactors)
        fit  <- glmQLFit(dgel, design, robust = TRUE, legacy = FALSE)   # edgeR 4 QL method
        qlf  <- glmQLFTest(fit, coef = coef_idx)
        edger_res <- topTags(qlf, n = Inf, sort.by = "none")$table   # logFC, logCPM, F, PValue, FDR
        message("edgeR tested coefficient: ", colnames(design)[coef_idx])
        
        # TMM-normalized counts on the count scale (comparable to DESeq2's)
        eff_lib <- dgel$samples$lib.size * dgel$samples$norm.factors
        norm_counts <- sweep(dgel$counts, 2, eff_lib / mean(eff_lib), "/")
        write.table(norm_counts, file = norm_file, col.names = TRUE,
                    row.names = TRUE, quote = FALSE)
        
        edger_res_ord <- edger_res[order(edger_res$PValue), ]
        write.table(edger_res_ord,
                    file.path(edger.dir, "EDGER_logfoldchange.txt",
                              fsep = .Platform$file.sep),
                    sep = "\t", col.names = NA, row.names = TRUE, quote = FALSE)
        
        # ---- gene IDs -> Entrez (for GAGE/KEGG) and symbols (for plot) --
        data(bods, package = "gage", envir = environment())
        data(korg, package = "pathview", envir = environment())
        ids <- str_remove(rownames(edger_res), "\\.[0-9]+$")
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
        
        exp.fc <- edger_res$logFC
        names(exp.fc) <- entrez
        write.table(data.frame(id = entrez, original_id = rownames(edger_res),
                               symbol = labstoplot, edger_res,
                               check.names = FALSE),
                    entrez_file, sep = "\t", row.names = FALSE, quote = FALSE)
        
        tiff(volcanoplotfilepath, units = "in", width = 15, height = 15, res = 300)
        print(EnhancedVolcano::EnhancedVolcano(edger_res, x = "logFC",
                                               y = "PValue", lab = labstoplot))
        dev.off()
        
        plot_de_pca_heatmap(edger_res, cpm(dgel, log = TRUE, prior.count = 2),
                            cd$grp.idx, edger.dir, npca, nheatmap,
                            lfc_col = "logFC", padj_col = "FDR", label = "logCPM")
    } else {
        exp_table <- read.table(entrez_file, header = TRUE, sep = "\t",
                                quote = "", comment.char = "",
                                stringsAsFactors = FALSE)
        exp.fc <- exp_table$logFC
        names(exp.fc) <- exp_table$id
        norm_counts <- data.matrix(read.table(norm_file, header = TRUE,
                                              row.names = 1, quote = ""))
    }
    
    return(list("logfoldchange" = exp.fc, "normalized_count" = norm_counts,
                "keggorgcode" = orgcode))
}