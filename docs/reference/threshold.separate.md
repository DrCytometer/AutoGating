# Separate Threshold

Threshold between two populations, or below other cells

## Usage

``` r
threshold.separate(x, other = NULL)
```

## Arguments

- x:

  Values of the cells that hold a dim population (CD45 of CD11b+ cells).

- other:

  Values of the other cells of the gate, or `NULL`.

## Value

The crossing of two components of `x` where they are separate
(`ag.resident$dim`). Else all of `x` may be dim or none, and the
threshold is the lower edge of `other` (`ag.resident$below`), or of `x`
where there are too few.
