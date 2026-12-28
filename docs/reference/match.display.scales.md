# Match Display Scales

Matches the parameters of a scale file to the fluorescence channels
([`align.flowjo.parameters`](https://drcytometer.github.io/AutoGating/reference/align.flowjo.parameters.md)).
A channel matched by several parameters takes the compensated or unmixed
one, then the better match. Matches on the closest name only are not
used.

## Usage

``` r
match.display.scales(scales, exp)
```

## Arguments

- scales:

  Scales (see
  [`read.display.scales`](https://drcytometer.github.io/AutoGating/reference/read.display.scales.md)).

- exp:

  Experiment channels (see `fj.experiment`).

## Value

`data.frame` with channel and parameter (`NA` without a scale), one row
per fluorescence channel.

## Details

Match display scales to the channels of an experiment
