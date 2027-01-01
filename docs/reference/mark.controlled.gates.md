# Mark Controlled Gates

Mark gates whose thresholds come from a control

## Usage

``` r
mark.controlled.gates(model, fcs.setup, gates, fraction)
```

## Arguments

- model:

  Gating model with trained boundaries.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- gates:

  Names of the gates.

- fraction:

  Share of the control's cells above the threshold.

## Value

The model with the choice stored in the gates, without the boundaries of
these gates and of those that depend on them.
