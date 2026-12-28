# Detect Species

Scores how human or mouse the stained markers are.

## Usage

``` r
detect.species(
  channel.map,
  panel = NULL,
  table = utils::read.csv(system.file("extdata", "species_markers.csv", package =
    "AutoGating"), stringsAsFactors = FALSE)
)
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

- table:

  Marker weights: a data frame with `marker`, `species` and `weight`.

## Value

List: `species` ("human", "mouse", or `NA` when the markers do not
decide), `score` (-1 mouse to 1 human, `NA` without a marker that
tells), and `human` and `mouse`, the markers that count for each, those
of most weight first.

## Details

Species that a marker list belongs to

## Examples

``` r
detect.species( c( "CD3", "CD4", "NK1.1", "F4/80" ) )$species
```
