# Parse Population Key

Gate and population names should not contain `"/"` (see
[`safe.name`](https://drcytometer.github.io/AutoGating/reference/safe.name.md)),
but models saved before that rule may. With `gates`, each `"/"` is tried
from the left and the first split whose gate is one of them is used,
preferring one whose population that gate has when `gates` is a named
list of gate definitions. Without `gates`, or when no split names one of
them, the key is split at its first `"/"`.

## Usage

``` r
parse.population.key(key, gates = NULL)
```

## Arguments

- key:

  Character `"gate/pop"`.

- gates:

  Gate names (character), or a named list of gate definitions, or
  `NULL`.

## Value

Character vector `c(gate, pop)`.

## Details

Gate and population of a population key
