# Create Experiment Manifest CSV

Scaffolds the `fcs_experiment.csv` file required by the AutoGating
pipeline. For each row of `metadata`, the function searches `fcs.dir`
for an FCS filename that contains the sample identifier
(case-insensitive partial match), then writes a CSV with columns
`filename`, `sample`, `gate.calculation`, and, if a `condition.col` is
specified, `Group`; `donor`, `batch` and `control` are added when their
columns are given.

The resulting file is written to `filename` and returned invisibly as a
data frame so the caller can inspect it before proceeding.

## Usage

``` r
create.experiment.file(
  metadata,
  fcs.dir,
  filename = "fcs_experiment.csv",
  sample.col = "Sample",
  condition.col = NULL,
  donor.col = NULL,
  batch.col = NULL,
  control.col = NULL
)
```

## Arguments

- metadata:

  data.frame. Sample metadata table. Must contain at least a column of
  sample identifiers (named by `sample.col`).

- fcs.dir:

  Character scalar. Path to the directory containing FCS files. Passed
  to [`list.files`](https://rdrr.io/r/base/list.files.html).

- filename:

  Character scalar. Output CSV filename (including path if needed).
  Default `"fcs_experiment.csv"`.

- sample.col:

  Character scalar. Name of the column in `metadata` that holds sample
  identifiers used for filename matching. Default `"Sample"`.

- condition.col:

  Character scalar or `NULL`. Name of the column in `metadata` to write
  as the `Group` column in the output. `NULL` omits this column. Default
  `NULL`.

- donor.col, batch.col:

  Character scalar or `NULL`. Names of the columns in `metadata` with
  the donor each sample came from and the batch it was acquired in,
  written as `donor` and `batch`. Donors are used by
  [`gate.stability`](https://drcytometer.github.io/AutoGating/reference/gate.stability.md).
  `NULL` omits the column. Default `NULL`.

- control.col:

  Character scalar or `NULL`. Name of the column in `metadata` with the
  markers a control is negative for, separated by ";" and empty for the
  other samples, written as `control` (see
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Controls get `gate.calculation = FALSE`. Default `NULL`.

## Value

The experiment manifest data frame (invisibly), with columns:

- `filename`:

  Character. FCS filename (relative to `fcs.dir`), or `NA` if no match
  was found.

- `sample`:

  Character. Sample identifier from `metadata[[sample.col]]`.

- `gate.calculation`:

  Logical. `TRUE` for all rows but the controls.

- `Group`:

  Character (only present when `condition.col` is not `NULL`). Condition
  / group label from `metadata[[condition.col]]`.

- `donor`, `batch`, `control`:

  Character (only present when `donor.col` / `batch.col` / `control.col`
  is not `NULL`).

## Details

Create an experiment manifest CSV from a metadata table and FCS
directory

The match between sample identifiers and FCS filenames is performed by
[`grep`](https://rdrr.io/r/base/grep.html) with `ignore.case = TRUE`. If
a sample identifier matches more than one file, the first match is used
and a warning is issued. If no match is found, `NA` is stored in the
`filename` column and a warning is issued; these rows should be
corrected before running the pipeline.

All samples but the controls are initialised with
`gate.calculation = TRUE`. Set individual rows to `FALSE` in the saved
CSV to leave those samples out of the pooled training events of
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md);
every sample is still gated by
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md).

## See also

[`create.panel.file`](https://drcytometer.github.io/AutoGating/reference/create.panel.file.md),
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
