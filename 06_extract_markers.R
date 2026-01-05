
library(tidyverse)
library(MetaMarkers)
source("dataset.R")


main = function() {
    sce = load_data("scC","MOp")
    sce$label = sce$subclass_label
    extract_top_markers("glu/subclass_markers","glu/figs/subclass_markers.pdf", sce)
    extract_top_markers("IT/subclass_markers","IT/figs/subclass_markers.pdf", sce)

    sce$label = sce$supertype_label
    extract_top_markers("IT/supertype_markers","IT/figs/supertype_markers.pdf", sce)
    extract_top_markers("PT/supertype_markers","PT/figs/supertype_markers.pdf", sce)
    return()
    sce$label = sce$cluster_label
    extract_top_markers("IT/cluster_markers","IT/figs/cluster_markers.pdf",
                        sce[,sce$neighborhood_label%in%it_neighborhood()], TRUE)
    extract_top_markers("PT/cluster_markers","PT/figs/cluster_markers.pdf",
                        sce[,sce$neighborhood_label%in%pt_neighborhood()],
                        detection_threshold=0.8, auroc_threshold=0.7)
    extract_top_markers("CT/cluster_markers","CT/figs/cluster_markers.pdf",
                        sce[,sce$subclass_label%in%ct_subclass()],
                        detection_threshold=0.8, auroc_threshold=0.7)
}

extract_top_markers = function(marker_dir, fig_name, sce, ctx_only=FALSE,
                               auroc_threshold=0.8, fc_threshold=2, detection_threshold=0.9) {    
    markers = MetaMarkers::read_meta_markers(file.path(marker_dir,"meta_markers.csv.gz"))
    markers = markers %>%
        select(group, cell_type, gene, rank, recurrence, auroc, fold_change, detection=recall, expression, fold_change_detection)
    if (ctx_only) {
        markers = filter(markers, grepl("CTX",cell_type))
    }
    hq_markers = filter(markers, auroc>auroc_threshold & detection>detection_threshold & fold_change>fc_threshold)
    top_markers = hq_markers %>%
        group_by(cell_type) %>%
        slice_head(n=10)
    write_csv(top_markers, file.path(marker_dir, "top_markers.csv"))
    plot_top_markers(top_markers, sce, fig_name)
}

plot_top_markers = function(top_markers, sce, fig_name) {
    pdf(fig_name)
    for (ct in unique(top_markers$cell_type)) {
        my_genes = unique(top_markers$gene[top_markers$cell_type==ct])
        if (length(my_genes)==1) {
            my_genes = c(my_genes,"Slc17a7")
        }
        my_plot = MetaMarkers::plot_marker_expression(cpm(sce), my_genes, sce$label) + ggtitle(ct)
        print(my_plot)
    }
    dev.off()
}

if (sys.nframe() == 0) {
    main()
}