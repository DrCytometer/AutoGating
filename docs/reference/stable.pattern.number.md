# Stable Pattern Number

Number of shape patterns that subsamples reproduce

## Usage

``` r
stable.pattern.number(test, values, time, args, seed = 0L)
```

## Arguments

- test:

  Result of
  [`trend.test`](https://drcytometer.github.io/AutoGating/reference/trend.test.md)
  on all samples.

- values, time, args:

  What it was made from; `args` the other arguments of
  [`trend.test`](https://drcytometer.github.io/AutoGating/reference/trend.test.md).

- seed:

  Seed of the subsamples.

## Value

Number of patterns.
