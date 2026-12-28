# Choose Threshold

Choose how one threshold is calculated

## Usage

``` r
choose.threshold(antigen, line, daughters, table, others = character(0))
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

- others:

  Named character vector like `line`: the T, B and NK cells that are not
  on it.

## Value

List with `algorithm`; `components` and `cut` of a mixture;
`population`, the key of the population the threshold is calculated on,
`NULL` for the parent; and `reason`.
