# Backgating Move

Move of one threshold that suits the populations below it

## Usage

``` r
backgate.move(rows, distance, events, parent, settings = ag.backgate)
```

## Arguments

- rows:

  Rows of one threshold
  ([`backgate.checks`](https://drcytometer.github.io/AutoGating/reference/backgate.checks.md)).

- distance:

  Distance of every event from the threshold.

- events:

  Function: population key -\> logical vector of its events, found
  without the threshold's marker.

- parent:

  Logical vector of the parent's events, found the same way.

- settings:

  Settings, as `ag.backgate`.

## Value

Change of the threshold; 0 when it cuts into no population.
