
library(tidyverse)
library(MetaNeighbor)
source("dataset.R")


main = function() {
    all_levels = c("neighborhood_label", "subclass_label", "cluster_label")
    make_model("glu/hvg", "glu/mn_models", all_levels)
    make_model("IT/hvg", "IT/mn_models", all_levels, neighborhood=it_neighborhood())
    make_model("PT/hvg", "PT/mn_models", c("subclass_label", "cluster_label"), neighborhood=pt_neighborhood())
    make_model("CT/hvg", "CT/mn_models", "cluster_label", subclass=ct_subclass())
}

make_model = function(hvg_dir, output_dir, level, subclass=NULL, neighborhood=NULL) {
    hvg = scan(file.path(hvg_dir,"hvg.txt"), "string")
    dir.create(output_dir, showWarnings = FALSE,recursive=TRUE)
    pretrain_mn(output_dir, hvg, level, subclass, neighborhood)
    make_meta_mn(output_dir, level)
}

pretrain_mn = function(output_dir, hvg, level, subclass, neighborhood) {
    for (d in yao21_datasets()) {
        dataset = load_data(d$technology, d$brain_region, subclass=subclass, neighborhood=neighborhood)
        if (ncol(dataset) < 50) { next }
        dataset = dataset[hvg,]
        for (l in level) {
            subdata = dataset[, keep_cell(dataset[[l]])]
            if (ncol(subdata) < 20) { next }
            result = MetaNeighbor::trainModel(hvg, subdata, i = "cpm", subdata$study_id, subdata[[l]])
            write.table(result, filename(output_dir, d$technology, d$brain_region, l))
        }
    }
}

keep_cell = function(labels, min_cell=20) {
    labels = as.factor(labels)
    keep_ct = tabulate(labels)>=min_cell
    result = labels %in% levels(labels)[keep_ct]
    return(result)
}

filename = function(output_dir, tech, roi, suffix) {
    file.path(output_dir, paste0(tech, "_", make.names(roi), "_", suffix, ".txt"))
} 

make_meta_mn = function(output_dir, levels) {
    for (level in levels) {
        centroids = list()
        for (d in yao21_datasets()) {
            my_file = filename(output_dir, d$technology, d$brain_region, level)
            if (!file.exists(my_file)) { next }
            centroids[[length(centroids)+1]] = read.table(
                my_file, check.names = FALSE
            )
        }
        centroids = do.call(cbind, centroids)
        write.table(centroids, file.path(output_dir, paste0(level, ".txt")))
    }
}

if (sys.nframe() == 0) {
    main()
}