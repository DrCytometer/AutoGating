# Related Covariates

A trend with age may really be one of batch or sample quality when these
follow age. Numeric columns are compared by Pearson's correlation, the
others by the square root of the share of the variable's variance that
lies between their categories.

## Usage

``` r
related.variables(time, columns)
```

## Arguments

- time:

  Value of the variable for each sample.

- columns:

  `data.frame` of other variables, or `NULL`.

## Value

`data.frame` with name, value (0 unrelated, 1 or -1 fixed by the other)
and related (at least 0.5 in size).

## Details

How closely the variable follows other variables
