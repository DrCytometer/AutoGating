# Gate Stability

Splits the training donors into two halves up to `n.splits` times,
calculates every gate on each half, and compares the cells that the two
versions select among the events the gate is calculated on (see the
header of `gate_stability.R`). Donors come from the `donor` column of
the experiment file; without it every sample counts as a donor, which
makes gates look more stable than they are when donors gave several
samples.

Thresholds that are set by hand or copied from another gate are not
listed: a copied threshold is as stable as its source.

High overlap shows that a gate does not depend on which donors it was
trained on. It does not show that the threshold is in the right place,
nor that it holds for batches missing from the training samples.

## Usage

``` r
gate.stability(
  model,
  ts,
  n.splits = 10L,
  min.overlap = 0.5,
  max.events = 50000L
)
```

## Arguments

- model:

  Gating model with trained boundaries.

- ts:

  Training set
  ([`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)).

- n.splits:

  Largest number of splits (six donors have 10).

- min.overlap:

  Gates with a lower overlap in any split are flagged.

- max.events:

  Largest number of events of a population a gate is calculated and
  compared on (a seeded subsample).

## Value

`data.frame` with one row per distinct calculated threshold or polygon
gate, least stable first: gate (the first one using it), n.gates (gates
sharing the threshold, listed in the attribute `"gates"`, one character
vector per row), axis (`"x"`, `"y"` or `"shape"`), channel, algorithm,
calculated.on (population), n.events, n.splits (splits in which both
halves could be calculated), overlap (median over the splits),
overlap.worst, and flag (`"unstable"`, `"too few events"` when a half
could not be calculated, or `NA`). No rows when there are fewer than two
donors.

## Details

Stability of the gates between donors

## See also

[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`training.set`](https://drcytometer.github.io/AutoGating/reference/training.set.md)
