# Lives Here

Events that a population of one tissue can hold

## Usage

``` r
lives.here(lives.in, tissue = NULL)
```

## Arguments

- lives.in:

  Tissue of the population, or `NULL` for one found anywhere.

- tissue:

  Tissues of the events as in
  [`sample.tissue`](https://drcytometer.github.io/AutoGating/reference/sample.tissue.md),
  one value for all or one per event; `NULL` or "" when not known.

## Value

Logical vector as long as `tissue` (`TRUE` without it). Events of
unknown tissue count as possible.
