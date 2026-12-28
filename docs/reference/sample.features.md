# Sample Features

Features of each sample

## Usage

``` r
sample.features(
  statistics,
  labels,
  sources = "frequencies",
  log.frequencies = FALSE
)
```

## Arguments

- statistics:

  Result of
  [`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
  or
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md).

- labels:

  Labels of the populations, named by key.

- sources:

  Any of "frequencies", "counts" and "markers".

- log.frequencies:

  Take log2 of the frequencies (% + 0.01).

## Value

Matrix samples x features with an attribute meta (feature, label, key,
source), without features that are missing or constant.
