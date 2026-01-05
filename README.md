In order, run:
 - 01_compute_hvg.R: compute HVGs for each dataset + meta-HVG.
 - 02_pretrain_mn.R: pre-train MetaNeighbor models + aggregate models across all datasets.
 - 03_run_mn.R: run pre-trained MetaNeighbor model on all datasets + aggregate results.
 - 04_plot_mn.R: plot summary of MetaNeighbor results.
 - 05_compute_markers.R: compute dataset markers + meta-markers.
 - 06_extract_panel.R: extract restricted marker panels (based on recurrence, AUROC, FC).
 
Utilitary scripts:
 - dataset.R, yao21.R: access to cortex dataset.