# Sample PCA

Principal component analysis of the samples: each feature is scaled to
mean 0 and standard deviation 1 (missing values at the mean) and the two
directions along which the samples differ most are kept. The loadings,
the correlation of each feature with the two directions, are reduced to
the longest.

## Usage

``` r
sample.pca(statistics, labels, sources = "frequencies", n.loadings = 10L)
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

- n.loadings:

  Number of loadings kept.

## Value

List with scores (sample, PC1, PC2), loadings (feature, label, key, PC1,
PC2), explained (share of the variance of each) and sources.

## Details

Map of the samples by their populations
