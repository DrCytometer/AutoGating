# Camera Scores

CAMERA (Wu and Smyth 2012): the signed z-scores of a set against those
of all other features, with the variance inflated for the mean
correlation between the residuals of the set's features (not below
zero).

## Usage

``` r
set.camera.scores(y, x, t, df, sets)
```

## Arguments

- y:

  Matrix features x samples.

- x:

  Design matrix.

- t, df:

  Moderated t statistics and their degrees of freedom.

- sets:

  See
  [`enrichment.scores`](https://drcytometer.github.io/AutoGating/reference/enrichment.scores.md).

## Value

Data frame with camera.t, camera.cor and camera.P.Value.

## Details

Competitive test of sets of features
