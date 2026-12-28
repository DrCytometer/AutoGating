# Apply Significance

P-values, FDR and significance of a results table

## Usage

``` r
apply.significance(
  res,
  pval.threshold,
  fc.threshold,
  fdr.scope = "global",
  use.treat = TRUE,
  population.first = FALSE
)
```

## Arguments

- res:

  Results with logFC, SE, df.total, comparison.

- pval.threshold:

  FDR level.

- fc.threshold:

  Smallest \|logFC\| of interest (TREAT threshold).

- fdr.scope:

  "global" or "per.comparison".

- use.treat:

  TREAT p-values for \|logFC\| above the threshold; else ordinary
  p-values with the threshold as a filter.

- population.first:

  Stage-wise FDR with populations as families (tables with a population
  column).

## Value

`res` with threshold, P.Value, adj.P.Val (per comparison),
adj.P.Val.global, the stage-wise columns when used, and significant.
