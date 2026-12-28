# Negative Spread

Standard deviation of the negative population, taken as symmetric about
`peak`, from the events below the peak alone. The 2\\ quantiles of their
distances from the peak are regressed through the origin on those of a
half-normal distribution, by M-estimation with bisquare weights
([`MASS::rlm`](https://rdrr.io/pkg/MASS/man/rlm.html)), so neither the
lowest events nor a departure from the normal shape in part of the range
decides the result.

## Usage

``` r
negative.spread(x, peak)
```

## Arguments

- x:

  Numeric vector.

- peak:

  Peak of the negative population.

## Value

Numeric.

## Details

Spread of the negative population
