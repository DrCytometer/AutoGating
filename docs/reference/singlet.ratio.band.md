# Singlet Ratio Band

A Gaussian mixture (1 to `ag.defaults$singlet.max.components`
components, chosen by BIC) is fitted to \\(\log\_{10}(height / area)\\)
(a seeded subsample of at most `ag.defaults$scatter.fit.events`). The
singlet populations are the heaviest component and any other holding at
least `ag.defaults$singlet.min.weight` of the events whose ratio is
within a factor `ag.defaults$singlet.ratio.step` of it; doublets, with
about twice the area at the same height, sit near half the ratio and are
left out. The band runs from the lowest singlet component's mean minus
`width.sd` of its SDs to the highest one's mean plus `width.sd` SDs, so
each population's own spread sets the width rather than the distance
between populations.

## Usage

``` r
singlet.ratio.band(area, height, width.sd = 3, seed = 0L)
```

## Arguments

- area, height:

  Numeric vectors of the area and height channels.

- width.sd:

  Half-width of each population, in its SDs.

- seed:

  Seed of the subsample (the caller's random stream is restored).

## Value

`c(lowest, highest)` height-to-area ratio of the singlets (`c(0.5, 1.2)`
with fewer than 50 usable events).

## Details

Height-to-area ratio band of the singlets
