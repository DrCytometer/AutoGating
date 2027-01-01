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
("manual" for a manual threshold, "control" for one taken from a
control), populations (with \\ parent), tail.fraction (as text: the tail
fraction of each threshold that depends on one, marked "own" where the
gate sets it), mode and status, in hierarchy order.
