# 13 Exploring and Reporting

These tools look at all populations of a sample together. They are good
for finding batch effects and for getting ideas. They do not replace the
tests in [Comparing
Groups](https://drcytometer.github.io/AutoGating/articles/09_Comparing_groups.md).

The figures use the simulated cohort described there.

## Prepare the features

A **feature** is one measured value per sample, such as the percentage
of NK cells. They come from the result of the statistics:

\
`population`` ``<-`` ``gating``$``population.table`\
`labels``     ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`` ``population``$``label``[`` ``!`[`duplicated`](https://rdrr.io/r/base/duplicated.html)`(`` ``population``$``key`` ``)`` ``]``, `[`unique`](https://rdrr.io/r/base/unique.html)`(`` ``population``$``key`` ``)`` ``)`\
\
`features``   ``<-`` `[`sample.features`](https://drcytometer.github.io/AutoGating/reference/sample.features.md)`(`` ``stats``, ``labels``, ``"frequencies"``, log.frequencies ``=`` ``TRUE`` ``)`\
`group``      ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`` ``samples``$``group``, ``samples``$``sample`` ``)`\
`age``        ``<-`` `[`setNames`](https://rdrr.io/r/stats/setNames.html)`(`` ``samples``$``age``, ``samples``$``sample`` ``)`

In the app this is done for you on the Explore page.

## Map of the samples

\
`map`` ``<-`` `[`sample.pca`](https://drcytometer.github.io/AutoGating/reference/sample.pca.md)`(`` ``stats``, ``labels`` ``)`

![The same map coloured by group (left) and by batch (right). Samples
close together have similar populations. The arrows point to samples
with more of that population.](figures/Explore/pca.png)

The same map coloured by group (left) and by batch (right). Samples
close together have similar populations. The arrows point to samples
with more of that population.

Principal component analysis (PCA) finds the two directions in which the
samples differ most.

**Make this figure first, and colour it by batch.** Here the gates were
trained in each batch, and neither colour separates cleanly. The batch
still explains 17% of PC1 and 25% of PC2. When one model is used on both
batches, the batch becomes the largest difference between the samples.
That is what the picture of the Explore page in [The AutoGating
App](https://drcytometer.github.io/AutoGating/articles/01_AutoGating_App.md)
shows. In a study with all patients in one batch, it would look like a
clear effect of the disease.

If the batch dominates:

- keep it as a covariate in every test,
- look at which arrows point along the batch direction, and check these
  gates in both batches.

## Which populations separate two groups?

\
`prediction`` ``<-`` `[`group.prediction`](https://drcytometer.github.io/AutoGating/reference/group.prediction.md)`(`` ``features``, ``group``, positive ``=`` ``"patient"``, negative ``=`` ``"control"`` ``)`\
`prediction``$``performance`

Two kinds of model learn to tell the groups apart. A **lasso** keeps a
few features and gives each a weight. A **random forest** combines many
decision trees. Each model is tested only on samples it has not seen,
and the split is repeated five times.

| Model         | AUC  | Balanced accuracy |
|---------------|------|-------------------|
| Lasso         | 0.88 | 0.84              |
| Random forest | 0.93 | 0.88              |

The **AUC** is the chance that a random patient gets a higher score than
a random control: 0.5 is guessing and 1 is perfect.

![Features used by the two models. Among the first are CD39 and PD-1 on
CD8 effector memory cells, both of which we
planted.](figures/Explore/prediction_importance.png)

Features used by the two models. Among the first are CD39 and PD-1 on
CD8 effector memory cells, both of which we planted.

![How well the groups are told apart with 1, 2, 3 … features. Two
features come within 5% of the best
result.](figures/Explore/prediction_panel.png)

How well the groups are told apart with 1, 2, 3 … features. Two features
come within 5% of the best result.

The last figure helps when you want a small panel for a later study.

You need at least 10 samples per group, and 30 are recommended.
Remember:

- A feature that is not used can still be different. When two features
  carry the same information, the lasso often keeps one.
- The accuracy holds for samples like these. **It must be tested in a
  new cohort** before it means anything for patients.
- With several samples per person, give `individual`, so that one person
  is never in both the training and the test set.

## Predicting a number: the immune age

\
`ageing`` ``<-`` `[`immune.age.model`](https://drcytometer.github.io/AutoGating/reference/immune.age.model.md)`(`` ``features``, ``age``, groups ``=`` ``group``, group ``=`` ``"control"`` ``)`\
`ageing``$``performance`

The model learns to predict age from the populations of the controls. It
is then applied to the patients. The **gap** is the predicted minus the
actual age. A positive gap means that the immune cells look older than
the person is.

![Predicted against actual age. Filled: controls, each predicted by a
model that had not seen it. Open:
patients.](figures/Explore/age_predicted.png)

Predicted against actual age. Filled: controls, each predicted by a
model that had not seen it. Open: patients.

![Gap between predicted and actual age in both
groups.](figures/Explore/age_gap.png)

Gap between predicted and actual age in both groups.

The mean error is 5 years, against 15 when always guessing the mean age
(p = 0.01, from 100 shuffles of the ages). The patients show no clear
gap, and none was planted.

At least 20 samples are needed and 40 are recommended. Any number can be
used in place of age. Models of age are pulled towards the middle: the
young are predicted too old, and the old too young. The gap is corrected
for this.

## A report to share

\
[`write.result.report`](https://drcytometer.github.io/AutoGating/reference/write.result.report.md)`(`\
`    ``"report.html"``, ``gating``,`\
`    sample.qc    ``=`` ``quality``,`\
`    statistics   ``=`` ``stats``,`\
`    pca          ``=`` ``map``,`\
`    prediction   ``=`` ``prediction``,`\
`    age.model    ``=`` ``ageing``,`\
`    enrichment   ``=`` ``enriched``,`\
`    coherence    ``=`` ``coherence`\
`)`

This writes one HTML file with sample quality, gates, statistics, chosen
populations and the figures of the other steps. It opens in any browser
without R, and can be printed to PDF. In the app it is on the Export
page. To show single populations in detail, tick **Include in the
report** on the Populations page.

For a paper, also keep:

- the model (`.agmodel`), which holds every gate, threshold and scale,
- the script `run_autogating.R` that the app writes into each run
  folder,
- the version of the package: `packageVersion( "AutoGating" )`.

## References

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
