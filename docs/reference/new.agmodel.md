# New Gating Model

Builds a format-2 gating model (see
[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md))
with every gate applied with its stored boundary ("fixed") by default.

## Usage

``` r
new.agmodel(
  gate.definitions,
  trained.boundaries = list(),
  transforms = list(),
  channel.map = NULL,
  training.summary = list(),
  metadata = list(),
  application = list()
)
```

## Arguments

- gate.definitions:

  List of gate definitions.

- trained.boundaries:

  Named list gate -\> population -\> boundary entry.

- transforms:

  Named list channel -\> transform parameters of the boundaries.

- channel.map:

  Named list channel -\> antigen; by default each channel maps to
  itself.

- training.summary:

  Named list (JSON key names) describing the training data.

- metadata:

  Named list (JSON key names).

- application:

  Named list overriding the default application settings
  (`mode.per.gate`, `default.mode`, `drift.limit`, `drift.action`,
  `tail.fraction`).

## Value

Gating model.

## Details

Assemble a gating model
