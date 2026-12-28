# Traced Line

Edge of the negatives traced along the other channel

## Usage

``` r
traced.line(
  v,
  cond,
  limit,
  edge,
  params,
  min.events,
  rising = FALSE,
  highest = Inf
)
```

## Arguments

- v:

  Separation channel values of all events.

- cond:

  Other channel values.

- limit:

  Upper limit of the negatives at each event (`Inf` to take all events
  as negatives).

- edge:

  Function of the negatives' values in a slice, giving its edge or
  `NULL`.

- params, min.events:

  As in
  [`fit.sloped.threshold`](https://drcytometer.github.io/AutoGating/reference/fit.sloped.threshold.md);
  a slice with fewer than `min.events` negatives is joined to the next.

- rising:

  Whether the line may not fall. Below the negatives' median it then
  takes the lowest edge between a slice and the median, since a higher
  edge at the low end is made by positives (Tregs, FoxP3+ with little
  CD127), and above it the closest line that never falls
  ([`rising.line`](https://drcytometer.github.io/AutoGating/reference/rising.line.md)).

- highest:

  Values up to here are not counted as positives of a slice (slices
  above the negatives' median with mostly positives are left out).

## Value

List with `c` (middles of the slices), `t` (the smoothed edge there) and
`width` (of the main body on the other channel), or with `note`, why
there is no line.
