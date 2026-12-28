# Expected Levels

Number of brightness levels that the expression table gives for a marker
among the cell types a population divides into: levels at least
`fj.review$level.gap` apart count separately, so CD56 has three on
leukocytes (negative, CD56dim and CD56bright NK) and two on T cells.
Cell types that are themselves mixed for the marker (between
`fj.review$level.mixed` and 100 minus that percent positive) are left
out. A population that carries the marker itself has lost most of its
negative cells, but not all, so the population above it counts. Without
a recognised population it is all leukocytes.

## Usage

``` r
fj.expected.levels(type, antigen, table, db)
```

## Arguments

- type:

  Result of `fj.nearest.type`.

- antigen:

  Marker.

- table:

  Expression table.

- db:

  Gating rows of the cell type database.

## Value

Integer; 2 when the table does not say.

## Details

Levels of a marker expected on a population
