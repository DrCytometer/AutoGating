# Ordered Gate Definitions

Orders the gates so every gate follows the gates it depends on (see
[`gate.dependencies`](https://drcytometer.github.io/AutoGating/reference/gate.dependencies.md));
ties are broken by `gate.number` then name. Stops on a cycle.

## Usage

``` r
ordered.gate.defs(gate.defs)
```

## Arguments

- gate.defs:

  List of gate definitions.

## Value

Reordered list.

## Details

Gate definitions in dependency order
