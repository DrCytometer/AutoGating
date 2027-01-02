# HPAP benchmark

AutoGating, FlowSOM and PhenoGraph are scored against the gates that were drawn in FlowJo, on the same cells of 296 blood, spleen and lymph node samples of HPAP. Three AutoGating models are reported, the first two without any review of single gates. Clusterings are named from their own median markers, without the drawn gates.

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

R packages: AutoGating, FlowSOM, Rphenograph, AutoSpectral, igraph, clue, RANN, lme4, nlme, multcomp, WRS2, diptest, uwot, data.table, ggplot2, patchwork, scales, scattermore, ragg, png and RColorBrewer.

## Order

Run every script from this folder with `Rscript <script>`, those of `figures_paper/` with `Rscript -e "source('compare_config.R'); source('figures_paper/<script>')"`.

1. Models: `model/build_hpap_model.R` and `model/train_hpap_model.R` (a model written by hand, used only to choose the scoring cells), then `model/convert_flowjo_model.R` (converted and reviewed model) and `model/time_training.R`
2. Cells and clusterings: `01_gate_events.R`, `01a_freeze_event_rows.R`, `01b_relabel_events.R`, `02_flowsom.R`, `03_phenograph.R`
3. Reviewed model: `04_score.R`, `07_statistics.R`, `04c_separation.R`, `11_retraining_stability.R`, `04b_knn_consistency.R`, `05_figures.R`, `08_power.R`, `12_batch_shift.R`. `07a_published_tests.R` makes `hpap_published_tests.csv`.
4. Names-only model: `names_only_model.R`, then `donor_groups.R` (scores for training donors and other donors separately)
5. Names-only model with its activation states and converted model through the same steps, and the three models side by side: `run_automated_models.R`. It starts `train_automated_models.R`, `gate_samples.R`, `donor_groups.R` and `summary.R` itself. `names_only_states.R` makes `names_only_states.agmodel` and `activation_names_only.csv`, which are included.
6. Clusters named from their markers: `13_name_clusters.R` (the naming rule is in `naming_functions.R`), `14_one_to_one.R`, `15_cost_of_splitting.R` and `16_power_same_change.R`
7. `17_gating_time.R` (time to gate all samples one at a time) and `18_without_hpap_entries.R` (names-only model without the entries of the expected expression that come from HPAP)
8. `19_top_feature_ari.R`: adjusted Rand index between the strongest cluster or gate of each method and the cells that were changed in the simulation of `16_power_same_change.R`; it needs the results of steps 2 and 5
9. Figures and tables: `figures_paper/`

## Figures and tables

| In the paper | Script in `figures_paper/` | Needs |
|---|---|---|
| Figure 4 | `fig4_clusters.R` | 13, 15 and the output of `../reproducibility` (`reproducibility.dir`) |
| Supplementary Figure 1 | `figS1_statistics.R` | 07, 08 |
| Supplementary Figure 2 | `figS2_umap.R` | 05 |
| Supplementary Figure 3 | `figS3_reliability.R` | 04b, 04c |
| Supplementary Figure 4 | `figS4_batch_shift.R` | 12 |
| Supplementary Figure 5 | `figS5_power_same_change.R` | 16 |
| Supplementary Figure 6 | `figS6_power_own_population.R` | 15 |
| Supplementary results, "Which cells a method points to" | none; written by `19_top_feature_ari.R` | |
| Supplementary Table 3 | none; the edits are in `model/flowjo_review_edits.R` | |
| Supplementary Table 4 | `tableS4_pvalue_excess.R` | 07 |
| Supplementary Table 5 | none; written by `15_cost_of_splitting.R` | |
