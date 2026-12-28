# FlowJo Corner Layout

A shape in the form of an L covers three quadrants (cells positive for
either of two markers, drawn around the double negatives); its extent
alone does not show that.

## Usage

``` r
fj.corner.layout(piece)
```

## Arguments

- piece:

  Piece drawn on two threshold channels.

## Value

Layout (see `fj.layout.at`) with a region of three quadrants, or `NULL`
when they do not reproduce the shape within `fj.layout$corner.cost` of
the cells it covers, or the corner left out is smaller than
`fj.layout$min.cover` of the extent on an axis.

## Details

Layout of a shape drawn around a corner
