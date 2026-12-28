# Stage-wise Adjustment

Families are screened by their Simes p-value with Benjamini-Hochberg
across families; within each of the R selected families (of C testable)
Benjamini-Hochberg values are multiplied by C/R (Benjamini and Bogomolov
2014), so they are compared with the FDR level directly. Hypotheses in
unselected families get 1.

## Usage

``` r
stagewise.adjust(p, family, alpha)
```

## Arguments

- p:

  P-values.

- family:

  Family of each.

- alpha:

  FDR level.

## Value

List with family.p, family.adj and adjusted.

## Details

Stage-wise FDR over families of hypotheses
