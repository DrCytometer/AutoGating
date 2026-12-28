# Log2 Odds

\\(\log_2((n + p) / (d - n + p))\\) with the prior count \\(p\\) the
same share of every sample's denominator (see the file header of
`differential_statistics.R`), or half an event with
`share.prior = FALSE`.

## Usage

``` r
population.log2.odds(counts, denominators, share.prior = TRUE)
```

## Arguments

- counts, denominators:

  Matrices samples x populations.

- share.prior:

  Logical.

## Value

Matrix of log2 odds; `NA` where the denominator is missing or not
positive.

## Details

Log2 odds of populations within their denominators
