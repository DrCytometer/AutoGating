# Viability Channels

Channels whose fluorophore is a viability dye in AutoSpectral's
fluorophore database (`is.viability`), matched by name and synonyms, and
channels named Viability, Live/Dead or the like. With a panel, each
antigen is looked up by its dye as well.

## Usage

``` r
viability.channels(channels, panel = NULL)
```

## Arguments

- channels:

  Character vector of channel (antigen) names.

- panel:

  Optional panel `data.frame` with `dye` and `antigen`.

## Value

Character vector, a subset of `channels`.

## Details

Viability dye channels
