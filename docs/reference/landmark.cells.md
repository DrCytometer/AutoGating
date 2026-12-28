# Landmark Cells

Events on scale on both scatter channels that are viable, CD45+ and
positive for a landmark marker, each cut by
[`threshold.mixture`](https://drcytometer.github.io/AutoGating/reference/threshold.mixture.md)
on the events left by the one before. Events positive for both the
lymphoid and the myeloid landmark
([`landmark.roles`](https://drcytometer.github.io/AutoGating/reference/landmark.roles.md))
are left out, and NK and monocyte landmarks (CD16, CD56) are taken from
the CD3- cells.

## Usage

``` r
landmark.cells(data, scatter, channels, transforms = NULL)
```

## Arguments

- data:

  Numeric matrix of events on the display scale.

- scatter:

  The two scatter channels.

- channels:

  Channels from
  [`landmark.channels`](https://drcytometer.github.io/AutoGating/reference/landmark.channels.md).

- transforms:

  Named list channel -\> transform parameters.

## Value

List with `on.scale`, `viable` and `live` (viable and CD45+), all
logical vectors, `landmarks` (named list of logical vectors) and
`roles`.

## Details

Landmark cells among ungated events
