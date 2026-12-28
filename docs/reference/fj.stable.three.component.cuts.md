# Stable Three Component Cuts

The third component of a mixture can settle on a different part of a
marker's distribution when the number of events changes. A cut is kept
only when the fitted sample and all events of the parent (half of the
sample when it holds them all) place it within `fj.review$distinct.edge`
of each other.

## Usage

``` r
fj.stable.three.component.cuts(cut, sample, all)
```

## Arguments

- cut:

  Cuts to check: "lower", "upper" or both.

- sample, all:

  Values of the sampled and of all parent events.

## Value

The cuts that stay in place.

## Details

Three-component cuts that do not depend on the events drawn
