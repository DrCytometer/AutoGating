# Other Lymphocytes

T, B and NK cells gated beside a gate's parent

## Usage

``` r
other.lymphocytes(gate.def, gate.defs, types, line)
```

## Arguments

- gate.def:

  Gate definition, with its populations named.

- gate.defs:

  List of the model's gate definitions.

- types:

  Named character vector, population key to cell type, of the
  populations of the model and of `gate.def`
  ([`population.cell.types`](https://drcytometer.github.io/AutoGating/reference/population.cell.types.md)).

- line:

  Result of
  [`parent.line`](https://drcytometer.github.io/AutoGating/reference/parent.line.md).

## Value

Named character vector, population key to cell type: the T, B and NK
cells of the model that are not on `line` and do not depend on this
gate. Empty when none of the three is on `line`.
