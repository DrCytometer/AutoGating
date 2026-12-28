# Ashman's D

Ashman's D of a 2-component Gaussian mixture on `x`: the distance
between the two means over the components' pooled spread, \\(D =
\sqrt{2} \|\mu_1 - \mu_2\| / \sqrt{\sigma_1^2 + \sigma_2^2}\\). Two
populations are cleanly separated when D is at least 2. Unlike
\\(\Delta\\)BIC it does not grow with the number of events, so a skewed
single population does not pass for two on a large sample.

## Usage

``` r
bimodality.ashman.d(x, max.events = 5000L, trim = 0.001, seed = 0L)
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

Numeric D (0 for fewer than 50 events).

## Details

Separation of a two-population fit
