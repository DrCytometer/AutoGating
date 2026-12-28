# FlowJo Gate Definitions

Converts the importable populations of a gating source into gate
definitions (rules in the file header of `flowjo_import.R`).

## Usage

``` r
fj.build.gate.definitions(
  source,
  mapping,
  exp,
  merge.siblings = TRUE,
  existing.names = character(0),
  workspace.name = ""
)
```

## Arguments

- source:

  Gating source of a parsed workspace.

- mapping:

  Named character vector FlowJo parameter -\> channel (`NA`: none);
  populations using an unmapped parameter are dropped.

- exp:

  Experiment channels (`fj.experiment`).

- merge.siblings:

  Merge sibling gates drawn on the same channels.

- existing.names:

  Gate names already in use.

- workspace.name:

  Recorded in each gate's `source`.

## Value

List with gate.definitions, plan (`fj.plan.import`), notes (gate -\>
character) and populations (FlowJo population key -\> "gate/pop").

## Details

Convert a FlowJo gating source to gate definitions
