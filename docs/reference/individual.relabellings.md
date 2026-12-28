# Individual Relabellings

Labellings that move individuals as a whole

## Usage

``` r
individual.relabellings(codes, block, compared, n)
```

## Arguments

- codes:

  Group code of each sample.

- block:

  Individual of each sample; each is in one group.

- compared:

  Which samples are of the two groups compared.

- n:

  Most labellings; 0 to only count them.

## Value

List with codes (samples x labellings, the observed one left out) and
total (the number of distinct labellings, the observed one included);
every other labelling when there are no more than `n`, else `n` at
random.
