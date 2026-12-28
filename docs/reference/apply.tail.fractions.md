# Apply Tail Fractions

Give a gate the tail fraction of its populations

## Usage

``` r
apply.tail.fractions(gate.def, types, species = "human")
```

## Arguments

- gate.def:

  Gate definition.

- types:

  Named character vector, population key to cell type, of the
  populations that the plan asks for.

- species:

  "human" or "mouse".

## Value

The gate definition, with `gate.param$tail.fraction` where one of its
populations is listed in `ag.tail.fractions`.
