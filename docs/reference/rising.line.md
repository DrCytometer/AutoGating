# Rising Line

Weighted least-squares fit that nowhere decreases (isotonic regression).
Spillover and autofluorescence only add signal, so the negatives of one
marker do not reach higher where the cells carry less of the other.

## Usage

``` r
rising.line(y, size)
```

## Arguments

- y:

  Values in the order of the other channel.

- size:

  Number of events behind each value.

## Value

Numeric vector as long as `y`.

## Details

Line that never falls
