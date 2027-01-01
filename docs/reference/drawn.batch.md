# Drawn Batch

Events pooled over batches with gates of their own cannot be drawn with
one boundary. The figure then shows one batch: the largest of the run
that has any of the samples, so that the figures of several groups show
the same one where they can.

## Usage

``` r
drawn.batch(gating, samples)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- samples:

  Samples to pool.

## Value

`NULL` for a run with one model, else a list with batch and samples
(those of that batch).

## Details

Batch whose gates a pooled figure shows
