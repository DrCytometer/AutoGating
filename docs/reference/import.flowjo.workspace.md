# Import FlowJo Workspace

Reads a FlowJo workspace or template, matches the parameters its gates
use to the panel (`align.flowjo.parameters`) and converts the gates into
gate definitions whose shapes as drawn are applied as they are
(algorithm "imported"), in the transforms of the data. Convert them to
trainable gates with
[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md),
then train with
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md).
Gates on time are skipped (the gates below them start from their
parent). Choices, dropped populations and skipped gates are reported
with [`message()`](https://rdrr.io/r/base/message.html); the import
stops when no gate is left.

## Usage

``` r
import.flowjo.workspace(
  path,
  fcs.setup,
  ap,
  source = NULL,
  mapping = NULL,
  merge.siblings = TRUE
)
```

## Arguments

- path:

  Workspace path.

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
  (panel and transforms).

- ap:

  Autogating parameter object (singlet scatter pair).

- source:

  Name of the group or sample to import; default the group with the most
  populations, else the sample with the most.

- mapping:

  Optional named character vector FlowJo parameter -\> antigen
  overriding the proposed match (`NA` drops a parameter).

- merge.siblings:

  Merge sibling gates drawn on the same channels.

## Value

List with gate.definitions, mapping (`data.frame` of the proposed and
final matches), dropped (messages about dropped populations and skipped
gates), notes (gate -\> character) and populations (FlowJo population
-\> "gate/pop").

## Details

Import the gates of a FlowJo workspace

## See also

[`read.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/read.flowjo.workspace.md),
[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md)
