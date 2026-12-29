# Independent Populations

Populations that do not depend on a gate

## Usage

``` r
independent.populations(keys, gate.def, gate.defs)
```

## Arguments

- keys:

  Character vector of population keys.

- gate.def:

  Gate definition.

- gate.defs:

  List of gate definitions of the hierarchy.

## Value

Those of `keys` whose gate, and every gate it depends on, is not
`gate.def`.
