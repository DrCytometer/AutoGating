# Gate from Form

Builds a gate definition from the fields described in the file header of
`gate_editing.R`. Fields of `old` the form does not show (number,
statistics parents, drawn shapes, other parameters, population flags)
are kept, except that an axis switched to the mixture algorithm from
another starts from the default mixture (2 components, outer cut), as
does an axis switched to a threshold replicated from another population.

## Usage

``` r
gate.from.form(v, old = NULL)
```

## Arguments

- v:

  Named list of form fields.

- old:

  Gate definition being edited, or `NULL`.

## Value

Gate definition.

## Details

Gate definition from form fields
