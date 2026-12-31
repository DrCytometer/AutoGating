# Check Gates Against Lower Populations

For every threshold and every population below the gate, the population
is found again without the threshold's marker, and compared with the
threshold
([`population.reach`](https://drcytometer.github.io/AutoGating/reference/population.reach.md)).
A population counts when a marker other than the threshold's, at or
below the gate, is positive on it. Where it is, or lies below, a cell
type told only by a missing marker, that marker must be positive on this
cell type already.

## Usage

``` r
backgate.checks(
  gate.defs,
  result,
  data,
  gates = NULL,
  settings = ag.backgate,
  tissue = NULL
)
```

## Arguments

- gate.defs:

  Gate definitions.

- result:

  Result of
  [`train.boundaries`](https://drcytometer.github.io/AutoGating/reference/train.boundaries.md).

- data:

  Event matrix.

- gates:

  Names of the gates to check.

- settings:

  Settings, as `ag.backgate`.

- tissue:

  Tissue of each event (see
  [`run.gating`](https://drcytometer.github.io/AutoGating/reference/run.gating.md)).

## Value

`NULL`, or a data frame with one row per threshold and population:
`gate`, `axis`, `channel`, `population`, `side`, `events`, `lost`,
`bound`, `foreign` (most of the cells lie beyond the threshold, so they
are another population with the same markers) and `move`, the change of
the threshold that the populations ask for.

## Details

Populations checked against the gates above them
