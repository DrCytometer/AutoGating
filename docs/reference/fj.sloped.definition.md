# Sloped Definition

Sloped thresholds on gates with two markers

## Usage

``` r
fj.sloped.definition(definition, type = NA_character_)
```

## Arguments

- definition:

  Gate definition.

- type:

  Cell type of the parent, or of the nearest recognised population.

## Value

The definition with the shape "sloped" on every threshold axis drawn
against another marker, where no shape is set
([`give.slopes`](https://drcytometer.github.io/AutoGating/reference/give.slopes.md));
a gate in `ag.split.markers` gets a split boundary.
