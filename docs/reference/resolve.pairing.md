# Resolve Pairing

How the pairing variable enters the model

## Usage

``` r
resolve.pairing(group, pairing, mode = "auto")
```

## Arguments

- group:

  Group of each sample.

- pairing:

  Individual of each sample, or `NULL`.

- mode:

  "auto", "fixed" or "random".

## Value

List with pairing (fixed term), block (random effect) and mode.
