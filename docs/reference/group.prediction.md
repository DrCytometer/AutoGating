# Group Prediction

Nested cross-validation of two models that predict a sample's group from
its features, with both groups weighted alike:

- Lasso:

  logistic regression that keeps few features; its penalty is chosen by
  an inner cross-validation.

- Random forest:

  `trees` decision trees; their depth is chosen on the samples each tree
  was not grown on.

Performance is the area under the ROC curve (AUC: the chance that a
sample of `positive` scores above one of `negative`; 0.5 is guessing)
and the balanced accuracy (mean share of each group classified
correctly). A third model uses only the few features that differ most in
the training samples, to find how small a panel does nearly as well.

## Usage

``` r
group.prediction(
  features,
  groups,
  positive,
  negative,
  individual = NULL,
  models = c("lasso", "forest"),
  folds = 5L,
  repeats = 5L,
  inner.folds = 3L,
  seed = 42L,
  progress = NULL
)
```

## Arguments

- features:

  Result of
  [`sample.features`](https://drcytometer.github.io/AutoGating/reference/sample.features.md).

- groups:

  Group of each sample, named by sample.

- positive, negative:

  The two groups.

- individual:

  Individual of each sample (named by sample); given, the samples of one
  individual stay together in every split.

- models:

  Any of "lasso" and "forest".

- folds, repeats, inner.folds:

  Outer folds, repeats of the outer split and inner folds.

- seed:

  Random seed.

- progress:

  Function of a fraction and a text, or `NULL`.

## Value

List with performance (model, AUC, AUC.sd, balanced.accuracy,
balanced.accuracy.sd), roc (model, false.positive, true.positive),
importance (feature, label, key, direction, lasso.selection: share of
the fits that keep the feature, lasso.coefficient, forest.importance,
forest.importance.sd), panel (n.features, AUC, AUC.sd) and summary
(positive, negative, n, n.features, minimal.panel: smallest panel with
95% of the best AUC, folds, repeats, individuals, note).

## Details

Features that separate two groups
