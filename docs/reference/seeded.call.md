# Seeded Call

Sets the seed, calls `f` and restores the caller's random number stream,
so that subsamples are reproducible without changing the random numbers
drawn elsewhere in the session.

## Usage

``` r
seeded.call(seed, f)
```

## Arguments

- seed:

  Integer seed.

- f:

  Function of no arguments.

## Value

The value of `f()`.

## Details

Call a function with a fixed random seed
