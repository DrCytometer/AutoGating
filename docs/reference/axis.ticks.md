# Axis Ticks

Decade ticks for logicle and log transforms, evenly spaced ticks in raw
units for linear transforms and the identity; see the file header of
`gate_figures.R`.

## Usage

``` r
axis.ticks(params, limits, forward, inverse, min.gap = 0.05)
```

## Arguments

- params:

  Transform parameters of the channel (`NULL` or empty for the
  identity).

- limits:

  Display limits `c(lo, hi)`.

- forward, inverse:

  Raw to display and display to raw functions.

- min.gap:

  Smallest distance between labelled decades, as a fraction of the axis.

## Value

List with `breaks` (display units), `labels` (character or expression
vector, one per break) and `minor` (display units).

## Details

Axis ticks of a channel
