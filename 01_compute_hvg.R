
library(MetaNeighbor)
source("dataset.R")


main = function() {
    make_glu_hvgs()
    make_it_hvgs()
    make_pt_hvgs()
    make_ct_hvgs()
}

make_glu_hvgs = function() {
    output_dir = "glu/hvg"
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    make_hvgs(output_dir)
    make_meta_hvgs(output_dir)
}

make_it_hvgs = function() {
    output_dir = "IT/hvg"
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    make_hvgs(output_dir, neighborhood=it_neighborhood())
    make_meta_hvgs(output_dir)
}

make_pt_hvgs = function() {
    output_dir = "PT/hvg"
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    make_hvgs(output_dir, neighborhood=pt_neighborhood())
    make_meta_hvgs(output_dir)
}

make_ct_hvgs = function() {
    output_dir = "CT/hvg"
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    make_hvgs(output_dir, subclass=ct_subclass())
    make_meta_hvgs(output_dir)
}

make_hvgs = function(output_dir, subclass = NULL, neighborhood=NULL) {
    for (d in yao21_datasets()) {
        dataset = load_data(d$technology, d$brain_region, subclass = subclass, neighborhood=neighborhood)
        if (ncol(dataset) >= 50) {
            hvg = MetaNeighbor::variableGenes(dataset, i = "cpm", dataset$study_id)
            write(hvg, file.path(output_dir, filename(d$technology, d$brain_region)))
        }
    }
}

filename = function(tech, roi) {
    paste0(tech, "_", make.names(roi), ".txt")
}

make_meta_hvgs = function(output_dir, min_n_genes=300) {
    hvg = c()
    for (d in yao21_datasets()) {
        my_file = file.path(output_dir, filename(d$technology, d$brain_region))
        if (file.exists(my_file)) {
            hvg = c(hvg, scan(my_file, "string"))
        }
    }
    hvg = factor(hvg)
    recurrence = tabulate(hvg)
    min_recurrence = max(recurrence)
    while (sum(recurrence >= min_recurrence) < min_n_genes) {
        min_recurrence = min_recurrence-1
    }
    result = levels(hvg)[recurrence >= min_recurrence]
    write(result, file.path(output_dir, "hvg.txt"))
}

if (sys.nframe() == 0) {
    main()
}