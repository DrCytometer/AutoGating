# Reproducibility with changing companion samples (Figure 4C)

One mouse spleen sample is analysed ten times, each time with four other samples, and both AutoGating (from marker names) and FlowSOM are trained again in every run. The data are 21 spleens stained with a regulatory T cell (Treg) panel: 14 Foxp3-YFP-Cre mice with Tregs and 7 scurfy mice without. The scripts were written for AutoGating 0.5.2; version 0.5.1 can place the CD3 gate wrongly in a panel without CD8.

Needed: the FCS files and the FlowJo workspace of the experiment (set the paths in `settings.R`), and the R packages AutoGating, AutoSpectral, flowCore, FlowSOM, data.table and igraph.

Run in this folder, in a UTF-8 locale:

1. `Rscript 1_select_cells.R` applies the drawn gates and draws up to 100,000 live single lymphocytes per sample
2. `Rscript 2_make_runs.R` chooses the companions and scales the cells for FlowSOM
3. `Rscript 3_autogating.R` and `Rscript 4_flowsom.R`; names of runs can be added (`007_01 007_02`) to divide the work
4. `Rscript 5_score.R` writes `reproducibility_pairs.csv` (cells changing group and, for the supplement, the adjusted Rand index of every pair of runs) and `reproducibility_tregs.csv`, which `../hpap_benchmark/figures_paper/fig4_clusters.R` draws

FlowSOM gets cells already cleaned with the drawn gates; AutoGating gets the same cells with the debris, doublets and dead cells around them. `gating_plan.R` holds the gating plan, which is written by hand because the panel has no CD8 marker.
