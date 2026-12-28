# Immune Age Figures

Figures of an immune age model

## Usage

``` r
age.model.figures(
  model,
  variable = "age",
  unit = "",
  group.levels = NULL,
  n.features = 20L
)
```

## Arguments

- model:

  Result of
  [`immune.age.model`](https://drcytometer.github.io/AutoGating/reference/immune.age.model.md).

- variable, unit:

  Name and unit of the variable.

- group.levels:

  Order of the groups.

- n.features:

  Features shown.

## Value

List of ggplot2 objects: predicted (predicted against actual value), gap
(corrected gap of each group), chance and features.
