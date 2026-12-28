# Print Gate Figure

Draws a figure made by
[`gate.figure`](https://drcytometer.github.io/AutoGating/reference/gate.figure.md)
on the current device with base graphics. Events are rasterised onto the
device pixels of the plot region in order of increasing density, so each
pixel shows the densest event drawn on it; a point covers the pixels
within half its size of its centre. The device is left with the plot
region's coordinates, so locations on the figure (e.g. clicks) read in
display units.

## Usage

``` r
# S3 method for class 'ag.gate.figure'
print(x, ...)
```

## Arguments

- x:

  An `ag.gate.figure` object.

- ...:

  Ignored.

## Value

`x`, invisibly.

## Details

Draw a gate figure
