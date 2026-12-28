# FlowJo Experiment Channels

Channels are the panel antigens (the data's column names); each has its
dye (\$PnN), its type and its display transform. The singlet pair is the
forward-scatter area and height (or width) channels.

## Usage

``` r
fj.experiment(panel, transforms = list(), singlet.pair = NULL)
```

## Arguments

- panel:

  Panel `data.frame` (`dye`, `antigen`, `type`).

- transforms:

  Named list antigen -\> transform parameters.

- singlet.pair:

  Character `c(area, height)` of dyes or antigens, e.g.
  `ap$singlet.scatter.parameter`.

## Value

List with channels, dyes, fluorescence, scatter, time, transforms and
singlet.pair.

## Details

The experiment side of a FlowJo import
