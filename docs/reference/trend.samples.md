# Trend Samples

Samples of a trend

## Usage

``` r
trend.samples(
  gating,
  sample.table,
  variable,
  group.column = NULL,
  groups = NULL,
  pairing.column = NULL,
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

- variable:

  Numeric column of the sample table.

- group.column:

  Column holding each sample's group, adjusted for; `NULL` for no
  groups.

- groups:

  Groups included (default all).

- pairing.column:

  Optional column naming each sample's individual.

- covariates:

  Covariate columns adjusted for.

## Value

List with table (rows of the sample table of the gated samples with a
group), group ("all" without groups), time and pairing (`NULL` without a
pairing column).
