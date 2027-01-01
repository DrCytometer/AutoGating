# Sample QC

For each sample gated by
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md):
the fraction removed by time QC
([`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md);
0 when time QC was off), the fraction of viable cells (the viable
population over its parent), and the usable fraction, (1 - removed) x
viable. Flags:

- `time.qc`:

  more than `ap$time.qc.param$flag.removed` removed;

- `time.qc.review`:

  the signal still shifts and a second cut is proposed
  ([`review.time.qc`](https://drcytometer.github.io/AutoGating/reference/review.time.qc.md));

- `viability`:

  fewer than `ap$sample.qc.param$flag.viable` viable;

- `<measure>.outlier`:

  with at least `ap$sample.qc.param$min.samples` samples, more than
  `ap$sample.qc.param$outlier.mad` MADs from the cohort median, on the
  bad side (more removed, fewer viable, less usable).

The table is written to `ap$sample.qc.filename` in `ap$statistics.dir`.

## Usage

``` r
sample.qc(gating, ap, panel = NULL, viable = NULL)
```

## Arguments

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- ap:

  Autogating parameter object.

- panel:

  Optional panel, to recognise the viability dye (see
  [`anchor.population`](https://drcytometer.github.io/AutoGating/reference/anchor.population.md)).

- viable:

  Key `"gate/population"` of the viable population; default the anchor
  population when its gate is on a viability dye.

## Value

`data.frame`, one row per sample: sample, n.events (in the file), n.kept
(after time QC), fraction.removed, viable (population key), n.viable,
n.viable.parent, fraction.viable, fraction.usable and flag (flags joined
by ";", `NA` when none).

## Details

Sample QC from time QC and viability
