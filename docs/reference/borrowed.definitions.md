# Borrowed Definitions

Definitions with the thresholds borrowed in training

## Usage

``` r
borrowed.definitions(gate.defs, gate.status)
```

## Arguments

- gate.defs:

  List of gate definitions.

- gate.status:

  Status of each gate in the training summary.

## Value

The definitions, with the tail thresholds that training calculated on a
larger population
([`borrow.thresholds`](https://drcytometer.github.io/AutoGating/reference/borrow.thresholds.md))
set to that population.
