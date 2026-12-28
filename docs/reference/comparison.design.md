# Comparison Design

Samples and groups of the comparisons

## Usage

``` r
comparison.design(
  gating,
  sample.table,
  group.column = "group",
  group.order = NULL,
  contrast.mode = "reference",
  reference = NULL,
  pairing.column = NULL,
  pairing.mode = "auto",
  covariates = character(0)
)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- sample.table:

  `data.frame`, or path to a CSV, with a `sample` column and the group,
  pairing and covariate columns.

- group.column:

  Column holding each sample's group; samples with an empty group are
  left out.

- group.order:

  Group order (the first qualifying group is the baseline); groups not
  listed follow in sorted order.

- contrast.mode:

  "reference" (every group against `reference`, one fit) or "pairwise"
  (every pair, each on its own samples).

- reference:

  Baseline group of "reference" mode.

- pairing.column:

  Optional column naming each sample's individual.

- pairing.mode:

  "auto", "fixed" or "random" (see the file header).

- covariates:

  Covariate columns adjusted for.

## Value

List with samples, group (of each sample), group.levels, contrasts (list
of c(baseline, other)), contrast.mode, pairing, block and pairing.mode
([`resolve.pairing`](https://drcytometer.github.io/AutoGating/reference/resolve.pairing.md)),
covariates and notes.
