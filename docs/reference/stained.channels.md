# Stained Channels

Channels of the stained markers

## Usage

``` r
stained.channels(channel.map, panel = NULL)
```

## Arguments

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

## Value

Named character vector, plain marker name to channel.
