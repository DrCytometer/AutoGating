# Give Landmarks

Give a landmark gate the channels of its landmarks

## Usage

``` r
give.landmarks(gate.def, channel.map, panel = NULL, species = "human")
```

## Arguments

- gate.def:

  Gate definition.

- channel.map:

  Named list channel -\> marker name.

- panel:

  Panel table
  ([`stained.channels`](https://drcytometer.github.io/AutoGating/reference/stained.channels.md)),
  or `NULL`.

- species:

  "human" or "mouse".

## Value

The definition; with algorithm "landmarks" and no landmarks yet,
`gate.param$landmarks` is set to those of the panel.
