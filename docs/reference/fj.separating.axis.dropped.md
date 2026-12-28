# Separating Axis Dropped

For each axis, the largest share, over the gate's drawn shapes, of the
parent's events within a shape's band on the other axis that the shape's
edges on this axis leave out. An axis whose share is at most
`fj.review$separates.min` separates nothing. For a gate with one shape
only the side its region uses counts, unless both sides together leave
out more than `fj.review$separates.both`. When neither axis separates, a
scatter axis beside a marker is dropped (a viability gate on a sample
with few dead cells), else the one leaving out fewer events. An axis is
not judged when a shape's band holds fewer than 20 events.

## Usage

``` r
fj.separating.axis.dropped(gate.def, parent)
```

## Arguments

- gate.def:

  2dsep gate definition with drawn shapes.

- parent:

  Parent events.

## Value

"x", "y" or `NULL`.

## Details

Axis of a drawn 2dsep gate that separates nothing
