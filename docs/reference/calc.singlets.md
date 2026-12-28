# Singlet Gate Boundary

A trapezoid around the main diagonal of the area and height (or width)
channels. The line runs through the origin, with the slope a robust
(Huber M-estimator, [`rlm`](https://rdrr.io/pkg/MASS/man/rlm.html))
estimate of the height-to-area ratio: a single particle's pulse height
is proportional to its area, from debris to the largest cells, while a
line with an intercept, fitted to the cells, misses the small events.
The spread about it grows with the signal, so the residuals are taken
relative to the area value and the half-width at area \\(x\\) is
`width.sd` SDs times \\(x\\). The SD comes from the residuals above the
line only (the singlet side; doublets lie below it): the median positive
relative residual divided by \\(\Phi^{-1}(0.75)\\), the half-normal
median, so doublets do not widen the band.

The band runs between the lowest and highest points where the area
channel's density is at least `edge.density` (default 0.002) of its
peak, ending just below a saturated pile on the area channel. The gate
removes doublets only: debris and dead cells on the diagonal stay in it,
for the scatter gates to separate. Saturated events and events at or
below zero on the area channel are left out of the fit.

The `"singlets_mixture"` algorithm instead takes the band from the
populations on the height-to-area ratio
([`singlet.ratio.band`](https://drcytometer.github.io/AutoGating/reference/singlet.ratio.band.md)),
so populations with different ratios (neutrophils and lymphocytes) are
not mistaken for spread, and runs it from the lowest event to the
saturation cut or the top of the axis. It needs debris removed upstream
(a `"not_debris"` gate).

## Usage

``` r
calc.singlets(data, gate.def, ctx)
```

## Arguments

- data:

  Matrix of the parent population's events (transformed), columns named
  by channel.

- gate.def:

  Gate definition (effective definition for replicate gates, see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- ctx:

  Calculation context
  ([`gate.context`](https://drcytometer.github.io/AutoGating/reference/gate.context.md)).

## Value

Named list with one boundary entry.

## Details

Singlet gate
