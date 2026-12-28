# Gate Calculation Context

New calculation context

## Usage

``` r
gate.context(axis.limits = NULL, transforms = NULL)
```

## Arguments

- axis.limits:

  Named list channel -\> `c(lo, hi)` display limits, used to draw
  threshold rectangles (missing channels use the data range).

- transforms:

  Named list channel -\> transform parameters (see
  [`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md)),
  needed for threshold factors.

## Value

Environment with `axis.limits`, `transforms` and `notes`.
