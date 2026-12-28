# Population Reach

How far a population reaches past a threshold

## Usage

``` r
population.reach(v, settings = ag.backgate)
```

## Arguments

- v:

  Distance of the population's events from the threshold, negative on
  the side that the gate keeps. The events are found without the gate's
  marker.

- settings:

  Settings, as `ag.backgate`.

## Value

`NULL` with too few events inside the gate, else a list: `bound` (far
edge, as a distance from the threshold), `lost` (fraction of the
population beyond the threshold) and `n` (events inside the gate).
