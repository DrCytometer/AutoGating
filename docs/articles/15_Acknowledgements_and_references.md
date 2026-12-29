# 15 Acknowledgements and References

## Acknowledgements

AutoGating is developed together with
[Honeychrome](https://github.com/salmansamson/honeychrome), with which
it shares the model format, the cell type database and the statistics.
Many of the statistical methods are those of
[limma](https://bioconductor.org/packages/limma/) and
[edgeR](https://bioconductor.org/packages/edgeR/).

The worked examples use the published data of OMIP-069 version 2 (Park
et al. 2024). The comparison with FMO controls and the FlowJo workspace
are from OMIP-102 (Konecny et al. 2024). We thank the authors for making
them available.

## Funding

- KU Leuven C1 program
- European Union’s Horizon 2020 research and innovation program under
  grant agreement No 874707 (EXIMIOUS)
- Wellcome Investigator Award, 222442/A/21/Z
- UKRI Proactive Vaccinology Award, MR/Y004450/1 (IMMPROVE)

## References

### Example data

- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A* 105:430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
- Park LM, Lannigan J, Jaimes MC (2020). OMIP-069: forty-color full
  spectrum flow cytometry panel for deep immunophenotyping of major cell
  subsets in human peripheral blood. *Cytometry A* 97:1044-1051.
  [doi:10.1002/cyto.a.24213](https://doi.org/10.1002/cyto.a.24213)
- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)

### Flow cytometry

- Burton OT, Laniewski N, Rogers SS, et al. (2025). AutoSpectral
  improves spectral flow cytometry accuracy through optimised spectral
  unmixing and autofluorescence-matching at the cellular level.
  *bioRxiv* (preprint).
  [doi:10.1101/2025.10.27.684855](https://doi.org/10.1101/2025.10.27.684855)
- Emmaneel A, Quintelier K, Sichien D, et al. (2022). PeacoQC:
  peak-based selection of high quality cytometry data. *Cytometry A*
  101:325-338.
  [doi:10.1002/cyto.a.24501](https://doi.org/10.1002/cyto.a.24501)
- Finak G, Frelinger J, Jiang W, et al. (2014). OpenCyto: an open source
  infrastructure for scalable, robust, reproducible, and automated,
  end-to-end flow cytometry data analysis. *PLoS Comput Biol*
  10:e1003806.
  [doi:10.1371/journal.pcbi.1003806](https://doi.org/10.1371/journal.pcbi.1003806)
- Hao Y, Hao S, Andersen-Nissen E, et al. (2021). Integrated analysis of
  multimodal single-cell data. *Cell* 184:3573-3587.
  [doi:10.1016/j.cell.2021.04.048](https://doi.org/10.1016/j.cell.2021.04.048)
- Liechti T, Weber LM, Ashhurst TM, et al. (2021). An updated guide for
  the perplexed: cytometry in the high-dimensional era. *Nat Immunol*
  22:1190-1197.
  [doi:10.1038/s41590-021-01006-z](https://doi.org/10.1038/s41590-021-01006-z)
- Malek M, Taghiyar MJ, Chong L, et al. (2015). flowDensity: reproducing
  manual gating of flow cytometry data by automated density-based cell
  population identification. *Bioinformatics* 31:606-607.
  [doi:10.1093/bioinformatics/btu677](https://doi.org/10.1093/bioinformatics/btu677)
- Monaco G, Chen H, Poidinger M, et al. (2016). flowAI: automatic and
  interactive anomaly discerning tools for flow cytometry data.
  *Bioinformatics* 32:2473-2480.
  [doi:10.1093/bioinformatics/btw191](https://doi.org/10.1093/bioinformatics/btw191)
- Parks DR, Roederer M, Moore WA (2006). A new “Logicle” display method
  avoids deceptive effects of logarithmic scaling for low signals and
  compensated data. *Cytometry A* 69:541-551.
  [doi:10.1002/cyto.a.20258](https://doi.org/10.1002/cyto.a.20258)
- Roca CP, Burton OT, Gergelits V, et al. (2021). AutoSpill is a
  principled framework that simplifies the analysis of multichromatic
  flow cytometry data. *Nat Commun* 12:2890.
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)
- Roederer M (2001). Spectral compensation for flow cytometry:
  visualization artifacts, limitations, and caveats. *Cytometry*
  45:194-205.
  [doi:10.1002/1097-0320(20011101)45:3\<194::AID-CYTO1163\>3.0.CO;2-C](https://doi.org/10.1002/1097-0320%2820011101%2945%3A3%3C194%3A%3AAID-CYTO1163%3E3.0.CO%3B2-C)
- Spidlen J, Moore W, ISAC Data Standards Task Force, Brinkman RR
  (2015). ISAC’s Gating-ML 2.0 data exchange standard for gating
  description. *Cytometry A* 87:683-687.
  [doi:10.1002/cyto.a.22690](https://doi.org/10.1002/cyto.a.22690)
- Van Gassen S, Gaudilliere B, Angst MS, Saeys Y, Aghaeepour N (2020).
  CytoNorm: a normalization algorithm for cytometry data. *Cytometry A*
  97:268-278.
  [doi:10.1002/cyto.a.23904](https://doi.org/10.1002/cyto.a.23904)

### Thresholds

- Ashman KM, Bird CM, Zepf SE (1994). Detecting bimodality in
  astronomical datasets. *Astron J* 108:2348.
  [doi:10.1086/117248](https://doi.org/10.1086/117248)
- Beaton AE, Tukey JW (1974). The fitting of power series, meaning
  polynomials, illustrated on band-spectroscopic data. *Technometrics*
  16:147-185.
  [doi:10.1080/00401706.1974.10489171](https://doi.org/10.1080/00401706.1974.10489171)
- Dempster AP, Laird NM, Rubin DB (1977). Maximum likelihood from
  incomplete data via the EM algorithm. *J R Stat Soc B* 39:1-38.
  [doi:10.1111/j.2517-6161.1977.tb01600.x](https://doi.org/10.1111/j.2517-6161.1977.tb01600.x)
- Otsu N (1979). A threshold selection method from gray-level
  histograms. *IEEE Trans Syst Man Cybern* 9:62-66.
  [doi:10.1109/TSMC.1979.4310076](https://doi.org/10.1109/TSMC.1979.4310076)
- Schwarz G (1978). Estimating the dimension of a model. *Ann Stat*
  6:461-464.
  [doi:10.1214/aos/1176344136](https://doi.org/10.1214/aos/1176344136)
- Venables WN, Ripley BD (2002). *Modern Applied Statistics with S*.
  Springer.
  [doi:10.1007/978-0-387-21706-2](https://doi.org/10.1007/978-0-387-21706-2)

### Statistics

- Benjamini Y, Bogomolov M (2014). Selective inference on multiple
  families of hypotheses. *J R Stat Soc B* 76:297-318.
  [doi:10.1111/rssb.12028](https://doi.org/10.1111/rssb.12028)
- Benjamini Y, Hochberg Y (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing. *J R Stat Soc
  B* 57:289-300.
  [doi:10.1111/j.2517-6161.1995.tb02031.x](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)
- Freedman D, Lane D (1983). A nonstochastic interpretation of reported
  significance levels. *J Bus Econ Stat* 1:292-298.
  [doi:10.1080/07350015.1983.10509354](https://doi.org/10.1080/07350015.1983.10509354)
- Hoffman GE, Schadt EE (2016). variancePartition: interpreting drivers
  of variation in complex gene expression studies. *BMC Bioinformatics*
  17:483.
  [doi:10.1186/s12859-016-1323-z](https://doi.org/10.1186/s12859-016-1323-z)
- Hubert L, Arabie P (1985). Comparing partitions. *J Classif*
  2:193-218.
  [doi:10.1007/BF01908075](https://doi.org/10.1007/BF01908075)
- Lun ATL, Chen Y, Smyth GK (2016). It’s DE-licious: a recipe for
  differential expression analyses of RNA-seq experiments using
  quasi-likelihood methods in edgeR. *Methods Mol Biol* 1418:391-416.
  [doi:10.1007/978-1-4939-3578-9_19](https://doi.org/10.1007/978-1-4939-3578-9_19)
- McCarthy DJ, Smyth GK (2009). Testing significance relative to a
  fold-change threshold is a TREAT. *Bioinformatics* 25:765-771.
  [doi:10.1093/bioinformatics/btp053](https://doi.org/10.1093/bioinformatics/btp053)
- Phipson B, Smyth GK (2010). Permutation P-values should never be zero:
  calculating exact P-values when permutations are randomly drawn. *Stat
  Appl Genet Mol Biol* 9:39.
  [doi:10.2202/1544-6115.1585](https://doi.org/10.2202/1544-6115.1585)
- Ritchie ME, Phipson B, Wu D, et al. (2015). limma powers differential
  expression analyses for RNA-sequencing and microarray studies.
  *Nucleic Acids Res* 43:e47.
  [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007)
- Robinson MD, McCarthy DJ, Smyth GK (2010). edgeR: a Bioconductor
  package for differential expression analysis of digital gene
  expression data. *Bioinformatics* 26:139-140.
  [doi:10.1093/bioinformatics/btp616](https://doi.org/10.1093/bioinformatics/btp616)
- Simes RJ (1986). An improved Bonferroni procedure for multiple tests
  of significance. *Biometrika* 73:751-754.
  [doi:10.1093/biomet/73.3.751](https://doi.org/10.1093/biomet/73.3.751)
- Smyth GK (2004). Linear models and empirical Bayes methods for
  assessing differential expression in microarray experiments. *Stat
  Appl Genet Mol Biol* 3:3.
  [doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027)
- Smyth GK, Michaud J, Scott HS (2005). Use of within-array replicate
  spots for assessing differential expression in microarray experiments.
  *Bioinformatics* 21:2067-2075.
  [doi:10.1093/bioinformatics/bti270](https://doi.org/10.1093/bioinformatics/bti270)
- Stram DO, Lee JW (1994). Variance components testing in the
  longitudinal mixed effects model. *Biometrics* 50:1171-1177.
  [doi:10.2307/2533455](https://doi.org/10.2307/2533455)
- Subramanian A, Tamayo P, Mootha VK, et al. (2005). Gene set enrichment
  analysis: a knowledge-based approach for interpreting genome-wide
  expression profiles. *PNAS* 102:15545-15550.
  [doi:10.1073/pnas.0506580102](https://doi.org/10.1073/pnas.0506580102)
- Wu D, Smyth GK (2012). Camera: a competitive gene set test accounting
  for inter-gene correlation. *Nucleic Acids Res* 40:e133.
  [doi:10.1093/nar/gks461](https://doi.org/10.1093/nar/gks461)

### Prediction

- Breiman L (2001). Random forests. *Machine Learning* 45:5-32.
  [doi:10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324)
- Friedman J, Hastie T, Tibshirani R (2010). Regularization paths for
  generalized linear models via coordinate descent. *J Stat Softw*
  33(1).
  [doi:10.18637/jss.v033.i01](https://doi.org/10.18637/jss.v033.i01)
- Wright MN, Ziegler A (2017). ranger: a fast implementation of random
  forests for high dimensional data in C++ and R. *J Stat Softw* 77(1).
  [doi:10.18637/jss.v077.i01](https://doi.org/10.18637/jss.v077.i01)
- Zou H, Hastie T (2005). Regularization and variable selection via the
  elastic net. *J R Stat Soc B* 67:301-320.
  [doi:10.1111/j.1467-9868.2005.00503.x](https://doi.org/10.1111/j.1467-9868.2005.00503.x)

The sources of the immune state library are listed line by line in the
library itself: `enrichment.library()$citation`.
