# Not-Debris Cut

Cut on \\(s = \log\_{10}(FSC) + \log\_{10}(SSC)\\) between the debris
and the cells. A Gaussian mixture (2 to
`ag.defaults$not.debris.max.components` components, chosen by BIC) is
fitted to \\(s\\) (a seeded subsample of at most
`ag.defaults$scatter.fit.events`). The main cell component is the
heaviest of all but the lowest one; every component whose mean lies at
least `gap` below it is debris. The cut is the lowest point above the
debris means and below the main mean where the debris components'
posterior falls below 0.5.

With `majority = TRUE` the corner population is the large majority and
the cells a minority above it: the corner component is the heaviest, the
cell components are those whose mean lies at least `gap` above it, and
the cut is the lowest point above the means of all other components (the
corner and any between it and the cells) and below the lowest cell mean
where the cell components' posterior reaches 0.5.

On a scatter plot the cut is the curve forward \\(\times\\) side =
constant, which follows the edge of the debris corner, so cells low on
forward scatter but higher on side scatter stay above it.

## Usage

``` r
not.debris.cut(s, gap = ag.defaults$debris.gap, seed = 0L, majority = FALSE)
```

## Arguments

- s:

  Numeric vector of summed log10 scatter values.

- gap:

  Smallest distance (log10 units) of a debris component's mean below the
  main cell component's (with `majority`, of a cell component's mean
  above the corner component's).

- seed:

  Seed of the subsample (the caller's random stream is restored).

- majority:

  Logical: the corner population is the heaviest component.

## Value

Numeric cut, or `NULL` when there is no debris population (with
`majority`, no cell population).

## Details

Cut between debris and cells on summed log scatter
