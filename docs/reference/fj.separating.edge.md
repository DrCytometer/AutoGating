# Separating Edge

Separating edge of a drawn shape

## Usage

``` r
fj.separating.edge(coords, k, sign)
```

## Arguments

- coords:

  Closed polygon (n x 2 matrix).

- k:

  Column of the separation channel.

- sign:

  `"+"` (a population above the threshold: the lowest crossing) or `"-"`
  (the highest).

## Value

List with `c` (rows across the middle 80\\ extent on the other column)
and `edge` (the edge's position at each).
