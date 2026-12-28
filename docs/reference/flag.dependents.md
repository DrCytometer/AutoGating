# Flag Dependent Gates

A gate is only as good as the gates it takes its cells or its threshold
from. Every gate without a flag of its own that lies below a gate
flagged "unstable" or "few events", or uses a threshold or reference
population of one, is flagged "upstream", with the name of the flagged
gate.

## Usage

``` r
flag.dependents(model)
```

## Arguments

- model:

  Gating model after
  [`record.training`](https://drcytometer.github.io/AutoGating/reference/record.training.md)
  and
  [`record.stability`](https://drcytometer.github.io/AutoGating/reference/record.stability.md).

## Value

The model.

## Details

Flag the gates that depend on a flagged gate
