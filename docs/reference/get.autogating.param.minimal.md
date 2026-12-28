# Universal Minimal Autogating Defaults

Internal constructor that returns a named list of cytometer-agnostic
defaults: the singlet scatter pair, gate-numbering width, figure
settings, transformation defaults and figure axis limits. Every
cytometer-specific parameter function receives this list as its starting
point and overrides the fields that differ for that instrument.

## Usage

``` r
get.autogating.param.minimal()
```

## Value

A named list with the following top-level elements (among others):

- `singlet.scatter.parameter`:

  Character vector `c(area, height)` of forward scatter, used to
  recognise the singlet gate of an imported FlowJo workspace. `NULL`
  until overridden.

- `transform.defaults`:

  Named list with elements `fluorescence` and `scatter`, each a
  Gating-ML transform parameter list (see
  [`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md)).

- `figure.limits`:

  Raw-unit axis limits of gate figures: `scatter.min`/`scatter.max` for
  channels of panel type "scatter", `expr.min`/`expr.max` for
  fluorescence.

- `figure.*`:

  Size, resolution, point and label sizes of gate figures (see
  [`gate.figure`](https://drcytometer.github.io/AutoGating/reference/gate.figure.md)).

- `time.qc.param`:

  Settings of
  [`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md).

- `sample.qc.param`:

  Settings of
  [`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md).

## Details

Build the universal minimal autogating parameter defaults
