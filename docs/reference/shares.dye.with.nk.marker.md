# Shares Dye With NK Marker

Whether a cell type is gated on the dye of a natural killer cell marker

## Usage

``` r
shares.dye.with.nk.marker(type, db, stained)
```

## Arguments

- type:

  Cell type.

- db:

  Gating rows.

- stained:

  Stained channels.

## Value

`TRUE` when a positive marker of `type` is on the channel of a marker
that most natural killer cells are expected to carry.
