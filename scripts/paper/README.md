# Scripts of the paper

- `figures_1_to_3/`: gating of the OMIP-102 full stains and FMO controls from the marker names, the mouse CD103 knockout and unstimulated controls, and the drawing of Figures 1 to 3.
- `hpap_benchmark/`: AutoGating against the drawn FlowJo gates, FlowSOM and PhenoGraph on 296 samples of the Human Pancreas Analysis Program (HPAP): Figure 4 A, B and D, Supplementary Figures 1 to 6 and Supplementary Tables 4 and 5. It also draws Figure 4 as a whole.
- `reproducibility/`: AutoGating and FlowSOM on one mouse spleen sample that is analysed again and again with other samples (Figure 4C).

The FCS files are not part of this repository. Each folder has a README with the files that are needed and the order of the scripts. The results depend on the AutoGating version: Figures 1 to 3 and the HPAP benchmark were made with 0.5.1, the reproducibility test with 0.5.2.
