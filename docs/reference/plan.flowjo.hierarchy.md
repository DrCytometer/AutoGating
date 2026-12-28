# Plan FlowJo Hierarchy

Reads the population names and their hierarchy from a workspace, not the
gates. With `keep.hierarchy = FALSE` only the cell types named in it are
taken, and gated as in the database
([`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)).
To convert the gates as drawn, use
[`import.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md).

## Usage

``` r
plan.flowjo.hierarchy(
  path,
  channel.map,
  panel = NULL,
  source = NULL,
  keep.hierarchy = TRUE,
  species = "human"
)
```

## Arguments

- path:

  Workspace path.

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

- source:

  Name of the group or sample; default as
  [`import.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md).

- keep.hierarchy:

  Keep the workspace's hierarchy.

- species:

  Species of the cell types, "human" or "mouse".

## Value

Gating plan.

## Details

Gating plan from the names in a FlowJo workspace
