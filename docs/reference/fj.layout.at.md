# Layout at a Pair

Layout of some shapes at one pair of grid thresholds

## Usage

``` r
fj.layout.at(grid, costs, s, members)
```

## Arguments

- grid:

  Result of `fj.layout.grid`.

- costs:

  Result of `fj.layout.costs`.

- s:

  Pair (column of `costs$code`).

- members:

  Shapes (rows of `costs$code`).

## Value

List with gate.type ("2dsep"), sep, regions and thresholds (x, y;
display units).
