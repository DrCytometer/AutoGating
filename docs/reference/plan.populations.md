# Plan Populations

The populations, and every population they are gated from, with their
definitions in the cell type database.

## Usage

``` r
plan.populations(
  populations,
  channel.map,
  panel = NULL,
  species = "human",
  origin.gates = species == "mouse"
)
```

## Arguments

- populations:

  Cell types of the database, by name or alias (see
  [`gateable.populations`](https://drcytometer.github.io/AutoGating/reference/gateable.populations.md)).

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

- origin.gates:

  Add gates on the genotype (CD45.1, CD45.2) and on injected CD45, where
  they are stained, below every population of a mouse panel (see the
  header of `genotype_gates.R`).

## Value

Gating plan (see the header of `gating_plan.R`).

## Details

Gating plan for chosen populations

## See also

[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
