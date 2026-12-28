# Landmark Debris Cut

T cells have one size, so a second peak of smaller ones on forward
scatter (looked for at the side scatter of T cells) is dying cells,
provided that dead cells are much more frequent at that size than at
full size (`ag.landmark$small.dead`). The cut is the lowest density
between the two peaks.

In mouse tissues the small cells may outnumber the others, and large
autofluorescent cells may be left among the T cells, so the T cells' own
peak is the one with the least side scatter. The small ones are always
cut off.

## Usage

``` r
landmark.debris.cut(forward, side, cells, mouse = FALSE)
```

## Arguments

- forward, side:

  Scatter values of all events.

- cells:

  Landmark cells
  ([`landmark.cells`](https://drcytometer.github.io/AutoGating/reference/landmark.cells.md)).

- mouse:

  Whether the cells are from a mouse.

## Value

The cut on forward scatter, or `NULL` when none is needed.

## Details

Debris cut from the size of T cells
