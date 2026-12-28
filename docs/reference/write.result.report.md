# Write Result Report

One HTML file with the figures and tables of a run and of the analyses
made on it. Sections without results are left out.

## Usage

``` r
write.result.report(
  file,
  gating,
  sample.qc = NULL,
  statistics = NULL,
  populations = character(0),
  pca = NULL,
  prediction = NULL,
  age.model = NULL,
  age.variable = "age",
  age.unit = "",
  enrichment = NULL,
  coherence = NULL,
  sections = report.sections,
  title = "AutoGating report",
  dir = NULL,
  progress = NULL
)
```

## Arguments

- file:

  HTML file to write.

- gating:

  Result of
  [`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

- sample.qc:

  Result of
  [`sample.qc`](https://drcytometer.github.io/AutoGating/reference/sample.qc.md),
  or `NULL`.

- statistics:

  Result of
  [`differential.statistics`](https://drcytometer.github.io/AutoGating/reference/differential.statistics.md)
  or
  [`trend.statistics`](https://drcytometer.github.io/AutoGating/reference/trend.statistics.md),
  or `NULL`.

- populations:

  Keys of the populations drawn in the Populations section.

- pca:

  [`sample.pca`](https://drcytometer.github.io/AutoGating/reference/sample.pca.md)
  drawn as a figure, or `NULL`.

- prediction:

  Result of
  [`group.prediction`](https://drcytometer.github.io/AutoGating/reference/group.prediction.md),
  or `NULL`.

- age.model:

  Result of
  [`immune.age.model`](https://drcytometer.github.io/AutoGating/reference/immune.age.model.md),
  or `NULL`.

- age.variable, age.unit:

  Name and unit of the number it predicts.

- enrichment:

  Result of
  [`immune.state.enrichment`](https://drcytometer.github.io/AutoGating/reference/immune.state.enrichment.md)
  or
  [`trend.enrichment`](https://drcytometer.github.io/AutoGating/reference/trend.enrichment.md),
  or `NULL`.

- coherence:

  Result of
  [`state.coherence`](https://drcytometer.github.io/AutoGating/reference/state.coherence.md),
  or `NULL`.

- sections:

  Sections included, from Samples, Gates, Statistics, Populations,
  Explore and Enrichment.

- title:

  Title of the report.

- dir:

  Statistics directory of the run (default: where the run wrote it), for
  the events of the gate figures.

- progress:

  Function of a fraction and a text, or `NULL`.

## Value

`file`, invisibly.

## Details

Write a report of a run
