# Read Display Scales

Reads the logarithmic and biexponential display scales of the
fluorescence parameters from a FlowJo workspace (`.wsp`, `.wspt`) or a
SpectroFlo experiment or worksheet (`.Expt`, `.WTML`).

A FlowJo workspace has one set of scales per sample. Its biexponential
scales are logicles without the extra negative decades some of them have
([`flowjo.biex.to.logicle`](https://drcytometer.github.io/AutoGating/reference/flowjo.biex.to.logicle.md));
arcsinh, hyperlog and linear scales are not taken.

A SpectroFlo file has one scale per plot axis. A parameter takes the
median width of the plots its gates are drawn on; without gates, that of
the axis ranges set for the tubes, then of the plots whose range was set
by hand.

## Usage

``` r
read.display.scales(path, source = NULL)
```

## Arguments

- path:

  Path to the file.

- source:

  Name of the FlowJo group or sample whose scales are read, or a gating
  source of
  [`read.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/read.flowjo.workspace.md).
  Default: the group with the most populations, else the sample with the
  most; a group has the scales of its first sample.

## Value

List with `path`, `source` (name), `labels` (parameter -\> label),
`affixes` (matrix prefixes and suffixes, or `NULL`), `transforms`
(parameter -\> transform parameters, see
[`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md))
and `shortened` (parameters whose extra negative decades are left out).

## Details

Read the display scales of a FlowJo or SpectroFlo file

## See also

[`import.transform`](https://drcytometer.github.io/AutoGating/reference/import.transform.md)
