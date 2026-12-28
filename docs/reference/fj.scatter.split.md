# FlowJo Scatter Split

Two scatter shapes lying apart along one parameter

## Usage

``` r
fj.scatter.split(cls)
```

## Arguments

- cls:

  Pieces drawn only on the same two scatter channels.

## Value

For two pieces whose extents on one channel overlap by less than
`fj.layout$scatter.overlap` of the shorter extent (on both: the channel
with the wider gap), the layout of a 1dsep gate on that channel: the
upper shape above, the lower below. Otherwise `NULL`.
