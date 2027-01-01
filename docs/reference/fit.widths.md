# Fit Widths

Fit the logicle widths of some channels on some events

## Usage

``` r
fit.widths(fcs.setup, rows, chans, headroom, rule, zero.position)
```

## Arguments

- fcs.setup:

  Setup from
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- rows:

  Row indices of the events.

- chans:

  Logicle channels to fit.

- headroom:

  Passed to
  [`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md).

- rule:

  `"percentile"` (default), the rule of
  [`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md),
  or `"robust"`.

- zero.position:

  Place of zero on the display (0 to 1, for example 0.2), or `NULL`
  (default) to keep M. Needs `rule = "robust"`.

## Value

The setup with those channels rescaled.
