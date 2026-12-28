# Plan Hierarchy

Works out what each population is from its name and the populations
above it: a cell type of the database, by name or alias; markers with
signs ("CD38+", "CD14+CD11b+"); or "non-X", the rest of the parent after
its population X. The hierarchy is kept as given. When a cell type is
gated from a population further up than in the database, the signs of
the populations between are added, except the optional ones. When the
panel has a viability dye and no population is named for it, a gate on
viable cells is added below the scatter gates.

Names that are not understood are kept with `gate_markers = NA` and a
note. Fill them in, or remove them, before building the model.

## Usage

``` r
plan.hierarchy(hierarchy, channel.map, panel = NULL, species = "human")
```

## Arguments

- hierarchy:

  List of character vectors, the names from the top to each population;
  or a character vector of such paths joined by " \> ".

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

Gating plan.

## Details

Gating plan from the names of a hierarchy

## See also

[`plan.flowjo.hierarchy`](https://drcytometer.github.io/AutoGating/reference/plan.flowjo.hierarchy.md),
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
