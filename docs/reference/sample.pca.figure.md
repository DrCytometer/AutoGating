# Sample PCA Figure

Map of the samples

## Usage

``` r
sample.pca.figure(pca, colour, group.levels = NULL, title = NULL)
```

## Arguments

- pca:

  Result of
  [`sample.pca`](https://drcytometer.github.io/AutoGating/reference/sample.pca.md).

- colour:

  Group or numeric value of each sample, named by sample.

- group.levels:

  Order of the groups.

- title:

  Title of the colour legend.

## Value

A ggplot2 object whose data hold sample, PC1 and PC2.
