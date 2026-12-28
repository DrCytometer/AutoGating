# Immune Age Model

How well the features predict a numeric variable, such as age, which
features carry the prediction, and the gap of each sample: the predicted
minus the actual value. A sample placed older than it is may be ahead
for its age.

The model is an elastic net, a linear regression whose penalty keeps few
features but shares weight among correlated ones. The predictions of
such a model are pulled towards the middle, so the plain gap follows the
variable; the corrected gap has that trend removed, as estimated within
the training samples (de Lange and Cole 2020), and only it should be
compared between samples or groups. The whole procedure is repeated with
the variable shuffled among individuals to learn what chance gives.

## Usage

``` r
immune.age.model(
  features,
  target,
  groups = NULL,
  group = NULL,
  individual = NULL,
  folds = 5L,
  repeats = 5L,
  inner.folds = 3L,
  permutations = sample.analysis.defaults$age.permutations,
  seed = 42L,
  progress = NULL
)
```

## Arguments

- features:

  Result of
  [`sample.features`](https://drcytometer.github.io/AutoGating/reference/sample.features.md).

- target:

  The variable, named by sample.

- groups:

  Group of each sample, named by sample.

- group:

  In-model group: with `groups`, only its samples are used to train and
  test; those of other groups are predicted by a final model.

- individual:

  Individual of each sample (named by sample); given, the samples of one
  individual stay together in every split.

- folds, repeats, inner.folds:

  Outer folds, repeats of the outer split and inner folds.

- permutations:

  Repeats with the variable shuffled.

- seed:

  Random seed.

- progress:

  Function of a fraction and a text, or `NULL`.

## Value

List with performance (mean.error: mean absolute error, R2, correlation:
rank correlation, each with .sd over the repeats, mean.error.baseline of
always predicting the mean, P.Value: chance of an error as small),
predictions (sample, group, actual, predicted, predicted.sd, gap,
corrected.gap, cross.validated), by.group, importance (feature, label,
key, selection, coefficient, direction), chance and summary.

## Details

Predict a number from the immune profile

## References

de Lange AG, Cole JH (2020). Commentary: Correction procedures in
brain-age prediction. NeuroImage Clin 26:102229.
