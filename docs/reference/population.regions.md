# Population Regions

Regions come from the boundary entries or population definitions when
set; otherwise they are inferred: a 1dsep population takes the side the
others leave free, else population order decides (first below, the rest
above); 2dsep populations follow DN, X+, Y+, DP order; polygon gates are
"inside" (a free gate's population set to "outside" stays so).

## Usage

``` r
population.regions(gate.def, boundary = NULL)
```

## Arguments

- gate.def:

  Gate definition.

- boundary:

  Optional named list of boundary entries.

## Value

Named character vector population -\> region.

## Details

Region of each population of a gate
