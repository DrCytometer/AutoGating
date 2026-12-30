# HPAP benchmark

AutoGating, FlowSOM and PhenoGraph are scored against the gates that were drawn in FlowJo, on the same cells of 296 blood, spleen and lymph node samples of HPAP. Three AutoGating models are reported:

| Model | How it is made | Review of single gates |
|---|---|---|
| names only | gates built from the marker names of the panel | none |
| converted | drawn FlowJo gates converted to calculated gates | none |
| reviewed | the converted model with the edits of `model/flowjo_review_edits.R` | yes |

## Files needed

Set the paths in `compare_config.R`, `model/convert_flowjo_model.R` and `model/time_training.R`. The scripts in `model/` are run from `hpap.dir`.

- `data.dir`: the HPAP FCS files, the FlowJo workspace with the drawn gates and the authors' tables (`Lineage_MasterV3.csv`, donor metadata)
- `hpap.dir`: the contents of `model/`, and `_train_subsample/` with 60,000 events of each of the 24 training samples (`hpap_training_experiment.csv`)
- `out.dir`: an empty folder for the results

R packages: AutoGating, FlowSOM, Rphenograph, AutoSpectral, edgeR, igraph, RANN, lme4, nlme, multcomp, WRS2, diptest, uwot, data.table, ggplot2, patchwork, scattermore, ragg and RColorBrewer. `09_spike_in.R` compiles `som_maps.c`, which needs a C compiler (Rtools on Windows).

## Order

Run every script from this folder with `Rscript <script>`, those of `figures_paper/` with `Rscript -e "source('compare_config.R'); source('figures_paper/<script>')"`.

1. Models: `model/build_hpap_model.R` and `model/train_hpap_model.R` (a model written by hand, used only to choose the scoring cells), then `model/convert_flowjo_model.R` (converted and reviewed model) and `model/time_training.R`
2. Cells and clusterings: `01_gate_events.R`, `01a_freeze_event_rows.R`, `01b_relabel_events.R`, `02_flowsom.R`, `03_phenograph.R`
3. Reviewed model: `04_score.R`, `07_statistics.R`, `04c_separation.R`, `11_retraining_stability.R`, `04b_knn_consistency.R`, `05_figures.R`, `08_power.R`, `09_spike_in.R`, `10_spike_counts.R`, `12_batch_shift.R`. `07a_published_tests.R` makes `hpap_published_tests.csv`.
4. Names-only model: `names_only_model.R`, then `donor_groups.R` (scores for training donors and other donors separately)
5. Figures of the reviewed model: `figures_paper/`, except `fig_models.R`
6. Names-only and converted model through the same steps, and the three models side by side: `run_automated_models.R`. The spike-in is made for the reviewed model only.
