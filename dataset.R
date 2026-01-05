
library(tidyverse)
library(SingleCellExperiment)
source("yao21.R")


load_data = function(technology = "scSS", region = "RSP", subclass = NULL, neighborhood=NULL) {
    result = load_yao21(technology, region, yao21_common_genes())
    keep_cell = result$class_label == "Glutamatergic"
    if (!is.null(subclass)) {
        keep_cell = keep_cell & result$subclass_label %in% subclass
    }
    if (!is.null(neighborhood)) {
        keep_cell = keep_cell & result$neighborhood_label %in% neighborhood
    }
    result = result[, keep_cell]
    if (technology == "scSS") {
        cpm(result) = convert_to_cpm(counts(result))
    } else {
        cpm(result) = convert_to_cpm(counts(result), 1e4)
    }
    gc()
    return(result)
}

convert_to_cpm = function(M, scale_factor = 1e6) {
    normalization_factor = Matrix::colSums(M) / scale_factor
    if (is(M, "dgCMatrix")) {
        M@x = M@x / rep.int(normalization_factor, diff(M@p))
        return(M)
    } else {
        return(scale(M, center = FALSE, scale = normalization_factor))
    }
}

load_barseq = function() {
    sce = readRDS("barseq/test_panel_201215.rds")
    rownames(sce) = convert_gene_names(rownames(sce))
    cpm(sce) = convert_to_cpm(counts(sce))
    sce$is_glutamatergic = (counts(sce)["Slc17a7",] > counts(sce)["Gad1",]) & (counts(sce)["Slc17a7",] > 5)
    slice_2 = sce[,as.integer(colnames(sce)) >= 100000 & sce$is_glutamatergic]
    return(slice_2)
}

convert_gene_names = function(genes) {
    to_convert = c("Tafa1" = "Fam19a1", "Tafa2" = "Fam19a2")
    needs_conversion = genes %in% names(to_convert)
    genes[needs_conversion] = to_convert[genes[needs_conversion]]
    return(genes)
}

it_neighborhood = function(genes) {
    c("L2_3_IT","L4_5_6_IT_Car3")
}

pt_neighborhood = function() {
    c("PT")
}

ct_subclass = function() {
    c("L6 CT CTX")
}