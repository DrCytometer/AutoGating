# Build Gating Model

Makes the gates of a gating plan (the header of `gating_plan.R`
describes how) and chooses their algorithms from the expected expression
([`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)).
Train the model with
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md).

## Usage

``` r
build.gating.model(
  plan,
  channel.map,
  panel = NULL,
  table = marker.expression(species = species),
  species = "human",
  sample = c("default", "whole blood")
)
```

## Arguments

- plan:

  Gating plan from
  [`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md),
  [`plan.hierarchy`](https://drcytometer.github.io/AutoGating/reference/plan.hierarchy.md)
  or
  [`plan.flowjo.hierarchy`](https://drcytometer.github.io/AutoGating/reference/plan.flowjo.hierarchy.md),
  edited if needed.

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

- table:

  Expression table.

- species:

  Species of the plan, "human" or "mouse"; kept in the model as
  `metadata$species`.

- sample:

  "whole blood" draws the scatter gate of human cells for granulocytes
  too, which may be smaller than T cells
  ([`calc.landmark.cells`](https://drcytometer.github.io/AutoGating/reference/calc.landmark.cells.md)).
  In other samples that would let debris in.

## Value

Gating model
([`new.agmodel`](https://drcytometer.github.io/AutoGating/reference/new.agmodel.md))
with, as attributes, `plan`, the plan with the `gate` column (key of
each population in the model, `NA` when it was not built) and the notes
completed, and `reason`, why each threshold has its algorithm.

## Details

Gating model from a plan

## Examples

``` r
if (FALSE) { # \dontrun{
markers <- fcs.setup$fcs.marker
gateable.populations( markers, fcs.setup$fcs.panel )
plan <- plan.populations( c( "CD4 Treg", "CD8 Tconv EM", "Plasmablast" ),
                          markers, fcs.setup$fcs.panel )
model <- build.gating.model( plan, markers, fcs.setup$fcs.panel )
model <- define.gates( fcs.setup, ap, model )
} # }
```
