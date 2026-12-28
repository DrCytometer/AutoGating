# Prediction Figures

Figures of a group prediction

## Usage

``` r
prediction.figures(prediction, n.features = 20L)
```

## Arguments

- prediction:

  Result of
  [`group.prediction`](https://drcytometer.github.io/AutoGating/reference/group.prediction.md).

- n.features:

  Features shown.

## Value

List of ggplot2 objects: roc, importance and panel.
