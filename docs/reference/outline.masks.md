# Outline Masks

Apply the outlines of a tissue

## Usage

``` r
outline.masks(masks, boundary, x, y, tissue)
```

## Arguments

- masks:

  Named list of logical vectors
  ([`population.masks`](https://drcytometer.github.io/AutoGating/reference/population.masks.md)).

- boundary:

  Boundary entries.

- x, y:

  Values of the events on the channels of the gate.

- tissue:

  Tissue of each event, or one for all.

## Value

The masks; events of a tissue with an outline are inside where the
outline holds them. An outline for all tissues (`ag.every.tissue`) holds
for the events of tissues without one of their own.
