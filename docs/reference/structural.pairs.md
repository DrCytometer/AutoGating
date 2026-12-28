# Structural Pairs

Abundances of a population and one it is gated from; one population as
two kinds of feature; shares or abundances of populations of one gate,
which are forced apart; and positivity for one marker in the same or
nested populations.

## Usage

``` r
structural.pairs(meta, kinds)
```

## Arguments

- meta:

  Features (type, key, parent, marker).

- kinds:

  Table of
  [`population.kinds`](https://drcytometer.github.io/AutoGating/reference/population.kinds.md).

## Value

Logical matrix features x features.

## Details

Pairs of features that the gate tree makes correlate
