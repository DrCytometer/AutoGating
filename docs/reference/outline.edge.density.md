# Outline Edge Density

Other cells reach a bright population from below in the second marker.
In that half of the ellipse, the cells between 0.7 and 1 of the way from
the centre to the edge are compared with those further in, each per
area.

## Usage

``` r
outline.edge.density(xy, centre, cov, bright = 2L)
```

## Arguments

- xy:

  Matrix with the values of both markers.

- centre, cov:

  Mean and covariance of the population.

- bright:

  Column of the second marker.

## Value

Density at the edge divided by the density in the centre: well below 1
for a population that lies apart, about 1 or more where there is none.
The edge is that of an ellipse holding 95\\ of the gate.

## Details

Density at the lower edge of an ellipse
