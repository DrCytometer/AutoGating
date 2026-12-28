# Write Population Figure

Save a population figure

## Usage

``` r
write.population.figure(
  figure,
  file,
  width = 4.2 * (length(figure$biplots) + 1),
  height = 4.6,
  resolution = 150
)
```

## Arguments

- figure:

  An `ag.population.figure` object.

- file:

  File to write; its extension chooses the format: png, pdf or svg.

- width, height:

  Inches.

- resolution:

  Dots per inch (png).

## Value

`file`, invisibly.

## See also

[`population.figure`](https://drcytometer.github.io/AutoGating/reference/population.figure.md)
