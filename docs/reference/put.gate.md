# Put Gate

Adds `gate.def`, or replaces the gate `old.name`. A renamed gate or
population is renamed wherever it is referred to: children's parents,
replicate origins and sources, statistics parents, the application mode
and the trained boundary. Populations are matched to the old ones by
region. The gate's trained boundary is kept when only names changed, and
dropped otherwise (so that it is calculated again).

## Usage

``` r
put.gate(model, gate.def, old.name = NULL, mode = NULL)
```

## Arguments

- model:

  Gating model.

- gate.def:

  Gate definition.

- old.name:

  Name of the gate replaced, or `NULL` to add.

- mode:

  Application mode ("fixed" or "recalculate"), or `NULL` to keep the
  current one.

## Value

The model.

## Details

Add or replace a gate in a model
