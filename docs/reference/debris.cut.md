# Debris Cut

Forward-scatter value separating debris and dead cells from the cells,
before any threshold factor. Off-scale events and a saturated pile are
left out
([`saturation.cut`](https://drcytometer.github.io/AutoGating/reference/saturation.cut.md))
and the rest quantile-trimmed; the density used below leaves out the top
1\\ events would otherwise stretch its grid). Then, in order:

1.  the density minimum between the two highest density peaks, when it
    is a dip (density at most `debris.valley.max`, default 0.5, of the
    lower peak) with at least half of the events above it (debris and
    cells as two peaks, e.g. adipose tissue);

2.  else the gate's `debris.algorithm` (default "mixture") on the values
    cropped to the `axis.lo`/`axis.hi` window, with the gate's own
    parameters, when the density at the cut is at most
    `debris.max.density` (default 0.5) of the highest density above it
    (the cells' peak, whether or not debris is the tallest peak
    overall). The mixture is fitted on log10 scatter, where debris, dead
    cells and live cells are each close to a normal distribution (on a
    linear axis the cells' long right tail takes a component of its
    own), with `mixture.components` components (default 3) cut at
    `mixture.cut` (default "upper", between the two highest): debris and
    dead cells below, live cells above;

3.  else the lower point where the density falls to `edge.density`
    (default 0.002) of its peak: there is no debris population to
    separate (e.g. spleen after singlet gating).

## Usage

``` r
debris.cut(x, gate.param = list())
```

## Arguments

- x:

  Forward-scatter values.

- gate.param:

  Gate parameters.

## Value

Numeric cut.

## Details

Debris cut of a cells gate
