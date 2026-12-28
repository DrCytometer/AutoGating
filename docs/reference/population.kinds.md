# Population Kinds

Kind of every population

## Usage

``` r
population.kinds(gate.defs)
```

## Arguments

- gate.defs:

  List of gate definitions.

## Value

Data frame in hierarchy order with key, population, label, parent (key,
or "root"), depth, kind (see the header of `enrichment_library.R`) and,
for positivity populations, marker and channel; row names are the keys.
