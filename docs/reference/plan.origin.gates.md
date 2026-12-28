# Plan Origin Gates

Adds the populations of
[`origin.populations`](https://drcytometer.github.io/AutoGating/reference/origin.populations.md)
below the last clean-up population of the plan and below each of its
cell types.

## Usage

``` r
plan.origin.gates(plan, channel.map, panel = NULL, species = "mouse")
```

## Arguments

- plan:

  Gating plan.

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

- species:

  Species of the cell types, "human" or "mouse".

## Value

The plan, unchanged when the panel has none of these markers.

## Details

Add genotype and injected antibody gates to a plan
