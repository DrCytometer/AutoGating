# Plan Add Populations

Add cell types to a gating plan

## Usage

``` r
plan.add.populations(
  plan,
  populations,
  channel.map,
  panel = NULL,
  species = "human"
)
```

## Arguments

- plan:

  Gating plan, or `NULL`.

- populations:

  Cell types of the database.

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

- species:

  Species of the samples: "human" or "mouse".

## Value

The plan with the populations and those they are gated from; populations
already in it are left as they are.
