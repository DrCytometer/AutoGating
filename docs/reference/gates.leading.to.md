# Gates Leading To

Gates needed to reach one gate

## Usage

``` r
gates.leading.to(gate.defs, name)
```

## Arguments

- gate.defs:

  List of gate definitions.

- name:

  Name of a gate.

## Value

The gate definitions of `name` and of every gate it depends on
([`gate.dependencies`](https://drcytometer.github.io/AutoGating/reference/gate.dependencies.md)).
