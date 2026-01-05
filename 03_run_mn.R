
library(tidyverse)
library(MetaNeighbor)
source("dataset.R")


main = function() {
    compute_replicability("glu/hvg", "glu/mn_models", "glu/mn_scores",
                          c("neighborhood_label", "subclass_label"))
    compute_replicability("IT/hvg", "IT/mn_models", "IT/mn_scores",
                          c("neighborhood_label", "subclass_label","cluster_label"),
                          neighborhood=it_neighborhood())
    compute_replicability("PT/hvg", "PT/mn_models", "PT/mn_scores",
                          c("subclass_label","cluster_label"),
                          neighborhood=pt_neighborhood())
    compute_replicability("CT/hvg", "CT/mn_models", "CT/mn_scores",
                          "cluster_label", subclass=ct_subclass())
}

compute_replicability = function(hvg_dir, input_dir, output_dir, level, subclass=NULL,neighborhood=NULL) {
    hvg = scan(file.path(hvg_dir,"hvg.txt"), "string")
    dir.create(output_dir, showWarnings = FALSE, recursive=TRUE)
    run_mn(input_dir, output_dir, hvg, level, subclass, neighborhood)
    aggregate_scores(output_dir, level)
}

run_mn = function(input_dir, output_dir, hvg, level, subclass, neighborhood) {
    for (d in yao21_datasets()) {
        dataset = load_data(d$technology, d$brain_region, subclass=subclass, neighborhood=neighborhood)
        if (ncol(dataset) < 20) { next }
        dataset = dataset[hvg,]
        for (l in level) {
            subdata = dataset[, keep_cell(dataset[[l]])]
            if (length(unique(subdata[[l]])) < 2) { next }
            mn_model = read.table(mn_model_file(l, input_dir), check.names=FALSE)
            result = MetaNeighbor::MetaNeighborUS(
                hvg, subdata, i = "cpm", subdata$study_id,
                subdata[[l]], trained_model=mn_model,
                one_vs_best = FALSE
            )
            write.table(result, filename(output_dir, d$technology, d$brain_region, l, "1vall"))
            result = MetaNeighbor::MetaNeighborUS(
                hvg, subdata, i = "cpm", subdata$study_id,
                subdata[[l]], trained_model=mn_model,
                one_vs_best = TRUE
            )
            write.table(result, filename(output_dir, d$technology, d$brain_region, l, "1vbest"))
        }
    }
}

keep_cell = function(labels, min_cell=20) {
    labels = as.factor(labels)
    keep_ct = tabulate(labels)>=min_cell
    result = labels %in% levels(labels)[keep_ct]
    return(result)
}

mn_model_file = function(level, mn_dir) {
    file.path(mn_dir, paste0(level, ".txt"))
} 

filename = function(output_dir, tech, roi, level, mode) {
    file.path(output_dir, paste0(tech, "_", make.names(roi), "_", level, "_", mode, ".txt"))
} 

aggregate_scores = function(output_dir, level) {
    for (l in level) {
        for (mode in c("1vall", "1vbest")) {
            scores = list()
            for (d in yao21_datasets()) {
                my_file = filename(output_dir, d$technology, d$brain_region, l, mode)
                if (!file.exists(my_file)) { next }
                scores[[length(scores)+1]] = read.table(my_file, check.names=FALSE)
            }
            scores = do.call(rbind, scores)
            common = intersect(rownames(scores), colnames(scores))
            scores = scores[common, common]
            write.table(scores, file.path(output_dir, paste0(l, "_", mode, ".txt")))
        }
    }
}

if (sys.nframe() == 0) {
    main()
}