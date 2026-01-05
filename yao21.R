
library(tidyverse)
library(SingleCellExperiment)

YAO21_DIR = "~/data/brain/yao21/"


yao21_datasets = function() {
    data.frame(technology = yao21_technologies()) %>%
        group_by(technology) %>%
        summarize(brain_region = yao21_brain_regions(technology)) %>%
        transpose()
}

yao21_technologies = function() {
    c("scSS", "scC")
}

yao21_brain_regions = function(technology = "scSS") {
    if (technology == "scSS") {
        yao21_ss_brain_regions()
    } else if (technology == "scC") {
        yao21_c_brain_regions()
    } else {
        stop("Unknown technology: ", technology, ".")
    }
}

yao21_ss_brain_regions = function() {
    scan(file.path(YAO21_DIR, "scSS_regions.txt"), what = "string")
}

yao21_c_brain_regions = function() {
    scan(file.path(YAO21_DIR, "scC_regions.txt"), what = "string")
}

load_yao21= function(technology, region, gene_set=NULL) {
    filename = paste0(technology, "_", make.names(region), ".rds")
    result = readRDS(file.path(YAO21_DIR, filename))
    if (!is.null(gene_set)) {
        result = result[gene_set,]
    }
    if (technology == "scSS") {
        counts(result) = assay(result, "exons") + assay(result, "introns")
        assays(result)[c("exons", "introns")] = NULL
    }
    gc()
    return(result)
}

yao21_common_genes = function() {
    scan(file.path(YAO21_DIR, "common_genes.txt"), "string")
}