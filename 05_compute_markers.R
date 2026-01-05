
library(MetaMarkers)
source("dataset.R")


main = function() {
    compute_markers("glu/subclass_markers")
    compute_markers("IT/subclass_markers", neighborhood=it_neighborhood())
    compute_markers("IT/supertype_markers", "supertype_label", "subclass_label", neighborhood=it_neighborhood())
    compute_markers("PT/supertype_markers", "supertype_label", "subclass_label", neighborhood=pt_neighborhood())
    compute_markers("IT/cluster_markers", "cluster_label", "subclass_label", neighborhood=it_neighborhood())
    compute_markers("PT/cluster_markers", "cluster_label", "subclass_label", neighborhood=pt_neighborhood())
    compute_markers("CT/cluster_markers", "cluster_label", "subclass_label", subclass=ct_subclass())
}

compute_markers = function(output_dir, label_slot="subclass_label", group_slot=NULL, subclass=NULL, neighborhood=NULL) {
    dir.create(output_dir, showWarnings = FALSE, recursive=TRUE)
    make_markers(output_dir, label_slot, group_slot, subclass, neighborhood)
    make_meta_markers(output_dir)
}

make_markers = function(output_dir, label_slot, group_slot, subclass, neighborhood) {
    for (d in yao21_datasets()) {
        dataset = load_data(d$technology, d$brain_region, subclass=subclass, neighborhood=neighborhood)
        if (ncol(dataset) < 50) { next }
        subdata = dataset[, keep_cell(dataset[[label_slot]])]
        labels = subdata[[label_slot]]
        if (length(unique(labels)) < 2) { next }
        if (is.null(group_slot)) {
            markers = MetaMarkers::compute_markers(cpm(subdata), labels)
        } else {
            group_labels = subdata[[group_slot]]
            markers = MetaMarkers::compute_markers(cpm(subdata), labels, group_labels)
        }
        MetaMarkers::export_markers(markers, filename(output_dir, d$technology, d$brain_region))
    }
}

keep_cell = function(labels, min_cell=20) {
    labels = as.factor(labels)
    keep_ct = tabulate(labels)>=min_cell
    result = labels %in% levels(labels)[keep_ct]
    return(result)
}

filename = function(output_dir, tech, roi) {
    file.path(output_dir, paste0(tech, "_", make.names(roi), ".txt"))
}

make_meta_markers = function(output_dir) {
    markers = list()
    for (d in yao21_datasets()) {
        my_file = paste0(filename(output_dir, d$technology, d$brain_region), ".gz")
        if (!file.exists(my_file)) { next }
        tryCatch(
            {
                markers[[paste0(d$technology, "_", d$brain_region)]] = MetaMarkers::read_markers(
                    my_file
                )
            },
            error = function(e) {
                message("Skipping ", filename(output_dir, d$technology, d$brain_region), " (no cell types).")
            }
        )
    }
    result = MetaMarkers::make_meta_markers(markers, detailed_stats = TRUE)
    MetaMarkers::export_meta_markers(result, dataset_names = names(markers),
                                     file.path(output_dir, "meta_markers.csv"))
}

if (sys.nframe() == 0) {
    main()
}