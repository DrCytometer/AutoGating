# Same Transform

Test whether two channel transforms are the same

## Usage

``` r
same.transform(a, b, tol = 1e-09)
```

## Arguments

- a, b:

  Transform parameter lists (see
  [`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md)).

- tol:

  Relative tolerance for numeric parameters.

## Value

`TRUE` when every parameter matches (display limits are ignored);
`FALSE` when either list is empty.
