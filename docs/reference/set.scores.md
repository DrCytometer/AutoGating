# Set Scores

Running sums from the ranks of a set's features

## Usage

``` r
set.scores(x, above, outside)
```

## Arguments

- x:

  Matrix rankings x features of the set, their signed statistics.

- above:

  Matrix as `x`: features outside the set that rank above each.

- outside:

  Number of features outside the set.

## Value

List with es, order (features by rank, as `x`) and peak (rank within the
set where the running sum is furthest from zero).
