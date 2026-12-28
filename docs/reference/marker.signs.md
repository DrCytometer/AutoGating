# Marker Signs

Definition of a population from its markers

## Usage

``` r
marker.signs(positive = NULL, negative = NULL, high = NULL, dim = NULL)
```

## Arguments

- positive, negative:

  Markers above and below their threshold.

- high:

  Markers of the brighter part of the positive cells.

- dim:

  Markers below that brighter part.

## Value

Definition as in the plan's `gate_markers`, e.g. `"CD45RA-;CCR7+"`.
