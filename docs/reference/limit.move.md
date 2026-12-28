# Limit Backgating Move

Where a single marker divides two named populations (alpha-beta and
gamma-delta T cells by TCRgd), no other marker shows which of them the
cells beyond the threshold belong to. The threshold may then take at
most the fraction `settings$foreign` of the cells beyond the place its
algorithm found.

## Usage

``` r
limit.move(move, distance, shift, settings = ag.backgate)
```

## Arguments

- move:

  Move asked for
  ([`backgate.move`](https://drcytometer.github.io/AutoGating/reference/backgate.move.md)).

- distance:

  Distance of the parent's events from the present threshold.

- shift:

  Move the present threshold already carries.

- settings:

  Settings, as `ag.backgate`.

## Value

The move, or the largest one allowed in its direction.

## Details

Limit a move between two populations told apart by one marker
