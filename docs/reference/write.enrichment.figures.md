# Write Enrichment Figures

Write the figures of the enrichment

## Usage

``` r
write.enrichment.figures(enrichment, dir, fdr.threshold = 0.05)
```

## Arguments

- enrichment:

  Result of
  [`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md).

- dir:

  Folder the PNG files are written to: the dot plot, and the running sum
  and members of each state below the FDR threshold.

- fdr.threshold:

  FDR threshold.

## Value

Character vector of the files, invisibly.
