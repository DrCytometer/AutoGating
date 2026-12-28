# State Sets

A feature matched by several rows of a state counts once; one that they
want in opposite directions is left out.

## Usage

``` r
state.sets(matches, min.set.size)
```

## Arguments

- matches:

  Table of
  [`match.library`](https://drcytometer.github.io/AutoGating/reference/match.library.md).

- min.set.size:

  Fewest features of a state that is tested.

## Value

Named list with, for each state, sign (named by feature), rows (rows of
the library), testable and note.

## Details

Feature sets of the immune states
