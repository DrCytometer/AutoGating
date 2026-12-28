# Landmark Channels

Landmark channels of a panel

## Usage

``` r
landmark.channels(stained, species = "human")
```

## Arguments

- stained:

  Stained channels
  ([`stained.channels`](https://drcytometer.github.io/AutoGating/reference/stained.channels.md)).

- species:

  "human" or "mouse".

## Value

List with `markers` (named list marker -\> channel) for human,
`lymphoid` and `myeloid` (the same, first choice first) for mouse;
`viability` and `cd45` (channel, where stained). `NULL` unless CD3 and
CD14 (human) or a marker of each list (mouse) are stained.
