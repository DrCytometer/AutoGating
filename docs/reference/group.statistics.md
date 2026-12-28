# Group Statistics

For a model of the groups alone, the moderated statistics of one group
against the first for many labellings at once, from the groups' sums.

## Usage

``` r
group.statistics(y, codes, k, statistic = "signed.log10p")
```

## Arguments

- y:

  Matrix features x samples; `NA` where not measured.

- codes:

  Matrix samples x labellings of group codes, 0 for the baseline.

- k:

  Code of the group read out.

- statistic:

  See
  [`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md).

## Value

As
[`moderate.statistics`](https://drcytometer.github.io/AutoGating/reference/moderate.statistics.md),
one column per labelling.

## Details

Statistics for many labellings of the samples
