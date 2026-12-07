#' Prepare to run standard DESeq2 or edgeR for differential gene expression analysis and plot
#' volcano plots
#'
#'Builds the sample table and design formula once and passes the same
#'design to either tool, so unpaired and paired comparisons are handled
#'identically by DESeq2 and edgeR. 
#'
#' @param cnts :counts of gene as data.frame or filename of count of gene,one count per sample per gene , sample in row
#' @param outdir : directory to store results of deseq2
#' @param entity : scientific name of organism to convert gene to symbol
#' @param gcompare : if the experiment is paired or unpaired
#' @param npca number of genes to use for pca
#' @param nheatmap number of genes for heatmap
#' @param phenofile_res returned object from process_phenofile
#' @param diff.tool either DeSeq2 or edgeR
#' @import EnhancedVolcano EnhancedVolcano
#' @importFrom DESeq2 DESeqDataSetFromMatrix
#' @import DESeq2
#' @importFrom SummarizedExperiment assay
#' @importFrom S4Vectors DataFrame
#' @importFrom ComplexHeatmap pheatmap
#' @import pathview
#' @import gage
#' @return fold change values
#' @export 

run_differerntial_gene_analysis <- function(cnts, phenofile_res, outdir, entity,
                                            gcompare, npca, nheatmap, diff.tool = "DeSeq2"){
    diff.tool <- match.arg(tolower(diff.tool), c("deseq2", "edger"))
    
    if(!inherits(cnts, "data.frame")){
        if (file.exists(cnts)){
            cnts <- read.table(cnts,header = TRUE, sep = "\t" )
        } else{
            message("make sure cnts is of class data.frame or path to existing gene count file")
        }
    }
    #this helps to avoid few small counts from causing large fold change
    cnts[cnts == 0] <- NA 
    cnts <- as.data.frame(na.omit(cnts))    
    
    #find the two group
    #phenofile_res <- process_phenofile(phenofile)
    coldata <- phenofile_res$coldata
    cnts <- cnts[, coldata$SampleName]
    #SampleName <- phenofile_res$SampleName
    #filenames <- phenofile_res$FileName
    #paired_info <- as.factor(as.character(phenofile_res$paired_info))
    
    if (!all(coldata$SampleName == colnames(cnts))) {
        stop("make sure pheno file has only the samples analysed")
    }
    lev <- levels(as.factor(coldata$Class))
    if (length(lev) != 2L) {
        stop("coldata$Class must have exactly 2 levels; found: ", 
             paste(lev, collapse = ", "))
    }
    grp.idx <- ifelse(coldata$Class == lev[1], "reference",
                      ifelse(coldata$Class == lev[2], "sample", NA_character_))
    
    # if (all(coldata$SampleName == colnames(cnts))) { # if this then proceed
    #     ref <- which(coldata$Class == levels(as.factor(coldata$Class))[1])
    #     samp <- which(coldata$Class == levels(as.factor(coldata$Class))[2])
    #     grp.idx <- NULL
    #     grp.idx[ref] <- "reference"
    #     grp.idx[samp] <- "sample"
    # } else {
    #     message("make sure pheno file have only samples analysed")
    # }
    if (gcompare == "paired") {
        pinfo <- as.character(phenofile_res$paired_info)
        if (length(pinfo) != ncol(cnts) || anyNA(pinfo) || any(pinfo == "")) {
            stop("Paired mode: PairedInfo must have one non-empty value per sample (",
                 ncol(cnts), " samples, ", sum(!is.na(pinfo) & pinfo != ""), " values found).")
        }
        tab <- table(pinfo, grp.idx)
        bad <- rownames(tab)[tab[, "reference"] < 1 | tab[, "sample"] < 1]
        if (length(bad)) {
            stop("Paired mode: each pair needs at least one sample in each group. ",
                 "Incomplete pairs: ", paste(bad, collapse = ", "))
        }
        coldat <- DataFrame(
            newSampleName = factor(pinfo),
            grp.idx = factor(grp.idx, levels = c("reference", "sample")),
            row.names = colnames(cnts))
        formula_object <- ~ newSampleName + grp.idx
    } else {
        coldat <- DataFrame(
            grp.idx = factor(grp.idx, levels = c("reference", "sample")),
            row.names = colnames(cnts))
        formula_object <- ~ grp.idx
    }


    if (diff.tool == "deseq2"){
        gene_data <- run_deseq2(cnts, 
                        outdir, entity,  formula_object,coldat, npca=npca, nheatmap=nheatmap ) 
    } else {
        gene_data <- run_edgeR(cnts, 
                                outdir, entity,  formula_object,coldat, npca=npca, nheatmap=nheatmap ) 
    }

return(gene_data)
}
