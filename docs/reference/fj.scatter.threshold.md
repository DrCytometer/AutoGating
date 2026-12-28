# Scatter Threshold

For each scatter axis, the shares of the parent's events within the
shape's band on the other axis that its lower and upper edges leave out.
The shape stays a cell gate (`NULL`) when its lower edge on the debris
axis lies below the density peak there and leaves out more than
`fj.review$separates.min` (a debris cut), unless its lower edge on the
other axis leaves out more, and more than `fj.review$mostly.positive`:
the cells high there (monocytes on side scatter) take a threshold on
that axis. Otherwise each axis takes the side of its edge leaving out
more, when that is more than `fj.review$separates.min`: both axes make a
2dsep gate, one a 1dsep gate drawn against the other.

## Usage

``` r
fj.scatter.threshold(gate.def, parent, d, peak)
```

## Arguments

- gate.def:

  Free gate definition with one drawn shape.

- parent:

  Parent events.

- d:

  Debris axis (1 or 2).

- peak:

  Density peak on the debris axis.

## Value

Threshold gate definition (still "imported", proposal rule "fraction"),
or `NULL`.

## Details

A single scatter shape as a threshold gate
