# Normalise Model

Fills the defaults Honeychrome fills (empty populations, parameters and
statistics parents, a "root" parent, per-gate application modes),
repairs statistics parents ending in "/", replaces "/" in gate and
population names
([`replace.name.slashes`](https://drcytometer.github.io/AutoGating/reference/replace.name.slashes.md)),
checks the hierarchy for cycles, simplifies the outlines of shapes as
drawn
([`simplify.templates`](https://drcytometer.github.io/AutoGating/reference/simplify.templates.md))
and names untrained gates.

## Usage

``` r
normalize.agmodel(model, version)
```

## Arguments

- model:

  Gating model.

- version:

  Format version of the file.

## Value

List with `model` and `messages`.

## Details

Validate and complete a model read from a file
