# Give a Bright Outline

Ask for the ellipse of a bright population

## Usage

``` r
give.bright.outline(gate.def, types, channel.map)
```

## Arguments

- gate.def:

  Gate definition.

- types:

  Named character vector, population key to cell type.

- channel.map:

  Named list channel -\> marker name.

## Value

The definition, with `gate.param$outline = "bright"` and
`gate.param$outline.bright` (the axis of the second marker) when it is a
gate on the two markers of a population in `ag.bright.outline`.
