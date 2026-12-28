# Marker Expression

The expression table that
[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)
uses; its columns are described in the header of `marker_expression.R`.

## Usage

``` r
marker.expression(
  file = system.file("extdata", "marker_expression.csv", package = "AutoGating"),
  species = "human"
)
```

## Arguments

- file:

  CSV file; by default the table shipped with the package.

- species:

  "human" or "mouse". A table without a species column counts for both.

## Value

Data frame, one row per cell type and marker.

## Details

Expected marker expression by cell type
