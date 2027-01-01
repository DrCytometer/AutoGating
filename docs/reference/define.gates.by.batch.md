# Define Gates by Batch

Calculates every gate once for each batch of the experiment file
(`batch` column), on the pooled training samples of that batch, as
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
does for all batches together. Give the result to
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md):
each sample is gated with the gates of its batch.
[`compare.batch.gates`](https://drcytometer.github.io/AutoGating/reference/compare.batch.gates.md)
lists how far each threshold moved between the batches.

A gate that has to be the same in every batch, because a batch holds too
few of its cells or one group of samples only, can keep the boundary of
`model`: name it in `keep`.

The training figures are written to `ap$figure.dir/training/<batch>`.
The model of one batch is saved with
[`write.agmodel`](https://drcytometer.github.io/AutoGating/reference/write.agmodel.md)
like any other.

## Usage

``` r
define.gates.by.batch(
  fcs.setup,
  ap,
  model = NULL,
  batches = NULL,
  keep = list()
)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object returned by
  [`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md).

- model:

  Gating model with the gates to train; by default the one named in
  `ap`. Its boundaries are needed for the gates in `keep` only.

- batches:

  Batches to train, by default all in the experiment file.

- keep:

  Gates that keep the boundary of `model`: a character vector for every
  batch, or a list of them named by batch.

## Value

List of gating models named by batch.

## Details

Train the gates of each batch

## See also

[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`compare.batch.gates`](https://drcytometer.github.io/AutoGating/reference/compare.batch.gates.md),
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)

## Examples

``` r
if (FALSE) { # \dontrun{
shared  <- define.gates( fcs.setup, ap )
models  <- define.gates.by.batch( fcs.setup, ap, shared )
compare.batch.gates( models )
# The Treg gate of batch 2 stays that of all batches together.
models  <- define.gates.by.batch( fcs.setup, ap, shared, keep = list( batch2 = "Treg" ) )
gating  <- run.autogating( fcs.setup, models, ap )
} # }
```
