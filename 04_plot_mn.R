
library(tidyverse)
library(MetaNeighbor)


main = function() {
    make_plot("glu/mn_scores","glu/figs",c("neighborhood_label", "subclass_label"))
    make_plot("IT/mn_scores","IT/figs",c("neighborhood_label", "subclass_label", "cluster_label"))
    make_plot("PT/mn_scores","PT/figs",c("cluster_label"))
    make_plot("CT/mn_scores","CT/figs",c("cluster_label"))
}

make_plot = function(input_dir, output_dir, level) {
    dir.create(output_dir, showWarnings = FALSE, recursive=TRUE)
    plot_mn(level, input_dir, output_dir)
}

plot_mn = function(level, input_dir, output_dir) {
    dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
    for (l in level) {
        results = read_results(input_dir, l, "1vall")
        pdf(file.path(output_dir, glue::glue("mn_1vall_{l}.pdf")))
        MetaNeighbor::plotHeatmap(results, cex = 0.6)    
        dev.off()
        ggsave(file.path(output_dir, glue::glue("mn_boxplot_{l}.pdf")),
               plot_ct_replicability(results))
        ggsave(file.path(output_dir, glue::glue("mn_summary_{l}.pdf")),
               plot_ct_summary(results))

        results = read_results(input_dir, l, "1vbest")
        pdf(file.path(output_dir, glue::glue("mn_1vbest_{l}.pdf")))
        MetaNeighbor::plotHeatmap(results, cex = 0.6)    
        dev.off()

        mc = extractMetaClusters(results, threshold = 0.8)
        head(scoreMetaClusters(mc, results))
        g = makeClusterGraph(results, low_threshold = 0.8)
        pdf(file.path(output_dir, glue::glue("mn_graph_{l}.pdf")))
        plotClusterGraph(g, legend_cex = 0.5, size_factor = 2)
        dev.off()
    }
}

read_results = function(input_dir, level, mode) {
    results = as.matrix(read.table(
        file.path(input_dir, paste0(level, "_", mode, ".txt")),
        check.names = FALSE
    ))
}

plot_ct_replicability = function(aurocs) {
    to_plot = as_tibble(aurocs, rownames = "ct1") %>%
        pivot_longer(-ct1, names_to = "ct2", values_to = "auroc") %>%
        filter(ct1!=ct2) %>%
        mutate(ct1 = getCellType(ct1), ct2=getCellType(ct2)) %>%
        filter(ct1==ct2) %>%
        select(cell_type = ct1, auroc)
    n_points = count(to_plot, cell_type) %>%
        mutate(n = paste0("n=",n/2))
    n_size = 30 / nrow(n_points)
    to_plot %>%
        ggplot(aes(x = cell_type, y=auroc, fill=cell_type)) +
        geom_violin(scale="width", show.legend = FALSE) +
        theme_classic() +
        theme(axis.text.x = element_text(angle=45, hjust=1)) +
        geom_hline(yintercept = 0.9, linetype="dashed") +
        labs(x=NULL, y="Replicability (MetaNeighbor AUROC)") +
        geom_text(data=n_points, aes(label=n), y=0.91, size=n_size)
}

plot_ct_summary = function(aurocs) {
    to_plot = as_tibble(aurocs, rownames = "ct1") %>%
        pivot_longer(-ct1, names_to = "ct2", values_to = "auroc") %>%
        filter(ct1!=ct2) %>%
        mutate(ct1 = getCellType(ct1), ct2=getCellType(ct2)) %>%
        filter(ct1==ct2) %>%
        select(cell_type = ct1, auroc) %>%
        group_by(cell_type) %>%
        summarize(auroc=median(auroc), n_regions=ceiling(sqrt(n())))
    to_plot %>%
        ggplot(aes(x=n_regions, y=auroc, label=cell_type)) +
        ggrepel::geom_text_repel(size=10/sqrt(nrow(to_plot))) +
        theme_classic() +
        geom_hline(yintercept = 0.9, linetype="dashed") +
        labs(x="# brain regions", y="Replicability (MetaNeighbor AUROC)")
}

if (sys.nframe() == 0) {
    main()
}