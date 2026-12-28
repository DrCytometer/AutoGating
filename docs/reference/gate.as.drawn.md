# Gate as Drawn

The gate with the shapes it was drawn or imported with
(`template.original`), its gate type and channels as before
[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md).
Populations keep their present names.

## Usage

``` r
gate.as.drawn(gate.def)
```

## Arguments

- gate.def:

  Gate definition.

## Value

Gate definition with algorithm "imported", or `NULL` when the gate was
not drawn.

## Details

Put a converted gate back to its drawn shapes
