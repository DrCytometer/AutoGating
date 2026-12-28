# Gate Table

Gates of a model as a table

## Usage

``` r
gate.table(model, result = NULL)
```

## Arguments

- model:

  Gating model.

- result:

  Gating result on the events shown, or `NULL`.

## Value

`data.frame` with number, gate, type, parent, channels, algorithm
("manual" for a manual threshold), populations (with \\ parent), mode
and status, in hierarchy order.
