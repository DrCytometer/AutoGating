# FlowJo Piece

One FlowJo population on the display scale

## Usage

``` r
fj.piece(pop, source, mapping, exp)
```

## Arguments

- pop:

  FlowJo population.

- source:

  Gating source.

- mapping:

  FlowJo parameter -\> channel.

- exp:

  Experiment channels.

## Value

List with pop, channels, shape (template entry without population
fields), extent (per channel c(lo, hi), NA open-ended), signs (per
channel "+", "-", or NA for both channels of a shape drawn on two
scatter channels), notes and singlets.
