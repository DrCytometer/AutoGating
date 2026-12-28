# Plan FlowJo Import

A population is dropped when its gate type is not supported (Boolean
gates, gates selecting the outside of a shape, incomplete shapes) or a
parameter it uses maps to no channel; every population below it is
dropped with it. A gate on time (a parameter mapped to a time channel,
or an unmapped parameter named "Time") is skipped instead: AutoGating
does not gate on time, so the populations below it are imported and
start from its parent.

## Usage

``` r
fj.plan.import(source, mapping, time = character(0))
```

## Arguments

- source:

  Gating source.

- mapping:

  Named character vector FlowJo parameter -\> channel (`NA`: none).

- time:

  Time channels of the experiment.

## Value

List with `keep` (population keys), `dropped` and `skipped` (named
character vectors key -\> reason).

## Details

Populations a FlowJo source can import
