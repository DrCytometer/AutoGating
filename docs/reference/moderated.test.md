# Moderated Test

Moderated test of every feature for every contrast

## Usage

``` r
moderated.test(
  values,
  group,
  contrasts,
  mode,
  pairing = NULL,
  block = NULL,
  covariates = NULL
)
```

## Arguments

- values:

  Matrix samples x features.

- group:

  Group of each sample.

- contrasts:

  List of c(baseline, other).

- mode:

  "reference" (one fit) or "pairwise" (each pair on its own samples).

- pairing, block, covariates:

  See `moderated.fit`.

## Value

Stacked results (before significance) with attribute notes.
