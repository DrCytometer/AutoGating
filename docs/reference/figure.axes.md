# Figure Axes

Title, display limits and ticks of every channel, from the panel type
and transform of each channel (see the file header of `gate_figures.R`).
A fluorescence axis starts below `expr.min` when more than 0.5% of the
events lie below it.

## Usage

``` r
figure.axes(fcs.setup, ap, data = fcs.setup$fcs.expr.data)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object (`figure.limits`).

- data:

  Event matrix, for the range of the time channel.

## Value

Named list channel -\> list(title, kind, limits, breaks, labels, minor);
`kind` is "scatter", "time" or "fluorescence".

## Details

Axes of the gate figures
