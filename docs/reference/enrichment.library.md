# Enrichment Library

Reads an immune state library: lists of features (the abundance of a
cell type, or a marker on it) that move together when an immune state is
gained. The library that comes with the package is shared with
Honeychrome and is a draft: its rows carry citations but have not been
reviewed.

Rows are left out, with a message, when a required field is missing or
not recognised, when their marker is not in AutoSpectral's marker
database, or when they repeat an earlier row.

## Usage

``` r
enrichment.library(
  species = "human",
  file = system.file("extdata", "immune_state_library.csv", package = "AutoGating")
)
```

## Arguments

- species:

  "human" or "mouse"; rows for the other species are left out.

- file:

  CSV with at least the columns `immune_state`, `cell_type`,
  `feature_kind` ("Abund" or "Marker"), `marker` and `direction` ("UP"
  or "DOWN"); a `species` may be "human", "mouse", "both" or empty.

## Value

Data frame with the library's columns, cell types and markers under
their database names.

## Details

Immune state library

## See also

[`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)

## Examples

``` r
unique( enrichment.library( "mouse" )$immune_state )
```
