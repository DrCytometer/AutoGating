# Event Density

Binned two-dimensional kernel density estimate: events are counted on an
`n` by `n` grid over the plot and the counts smoothed with a Gaussian
kernel on each axis (standard deviation the normal-reference bandwidth
of [`bandwidth.nrd`](https://rdrr.io/pkg/MASS/man/bandwidth.nrd.html) /
4, as [`kde2d`](https://rdrr.io/pkg/MASS/man/kde2d.html), times
`bandwidth.factor`); each event takes the density interpolated between
the four nearest cell centres.

## Usage

``` r
event.density(x, y, lim.x, lim.y, n = 128L, bandwidth.factor = 1)
```

## Arguments

- x, y:

  Event coordinates (inside the limits).

- lim.x, lim.y:

  Plot limits.

- n:

  Grid points per axis.

- bandwidth.factor:

  Multiplies the bandwidth.

## Value

Numeric vector of densities (arbitrary units).

## Details

Density of each event in a scatter plot
