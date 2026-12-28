# Bimodality Delta BIC

BIC of a one-component minus a two-component Gaussian mixture on the
quantile-trimmed values (a seeded subsample of at most `max.events`).
Large positive values favour two populations.

## Usage

``` r
bimodality.delta.bic(x, max.events = 5000L, trim = 0.001, seed = 0L)
```

## Arguments

- x:

  Numeric vector.

- max.events:

  Largest number of events fitted.

- trim:

  Quantile trim.

- seed:

  Seed of the subsample (the caller's random stream is restored).

## Value

Numeric \\(\Delta\\)BIC.

## Details

Evidence for two populations rather than one
