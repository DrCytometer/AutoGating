Run in a folder that holds `data/` (the OMIP-102 full stains `omip102*.fcs`, the controls `fmo_<marker>.fcs`, `omip_panel.csv`, `omip_tf.csv`, `omip102_BP0823685_gates.wsp`) and an empty `out/`, with `AUTOGATING_DIR` set to the AutoGating 0.5.1 folder and a UTF-8 locale.

1. `Rscript 1_read_samples.R`
2. `Rscript 2_train_model.R 60000` (60,000 events of each donor)
3. `Rscript 3_gate_samples.R 60000 BP0823685 BP0323502 BP1022338 BTLA CCR4 CD1c CD25 CD38 CD86 CXCR3 ICOS KLRG1 PD1`
4. `Rscript 4_marker_gates.R`
5. `Rscript 5_collect_figure_data.R $AUTOGATING_DIR out out/fig_data.rds`
6. `Rscript 6_draw_figures_1_to_3.R $AUTOGATING_DIR out/fig_data.rds controls/control_data.rds figures`
7. `Rscript 7_threshold_stability.R` (ten random halves of the cells)

Before step 6, make the mouse controls in a folder `controls/` that holds `cd103/` and `cytokine/` (FCS files and FlowJo workspace of each) and the two panel files from `controls/`:

- `python3 controls/0_compensated_subset.py <workspace> <FCS folder> <out folder> 100000 <file name pattern>` for each experiment (random events, compensated)
- `Rscript 1_read.R cd103`, `Rscript 1_read.R cytokine`. The CD103 workspace holds 143 samples with identical scales; a copy cut down to one sample reads in seconds.
- `Rscript 2_train.R cd103 0`, `Rscript 2_train.R cytokine 0` (0 = all events)
- `Rscript 3_gate_unstimulated.R`, then `Rscript 4_collect.R`
