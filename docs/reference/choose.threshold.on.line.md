# Choose Threshold on Line

Choose a threshold from the parent and those above

## Usage

``` r
choose.threshold.on.line(antigen, line, daughters, table)
```

## Arguments

- antigen:

  Antigen of the channel.

- line:

  Named character vector: the parent population and those above it,
  nearest first, population key to cell type (`NA` when not recognised).

- daughters:

  Cell types of the gate's populations above the threshold.

- table:

  Expression table.

## Value

As
[`choose.threshold`](https://drcytometer.github.io/AutoGating/reference/choose.threshold.md).
