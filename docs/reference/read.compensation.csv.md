# Read Compensation Matrix CSV

Reads a square compensation matrix from a CSV file, subsets and reorders
its rows and columns to match the lineage and activation antigens in the
panel (ordered by dye name), and assigns antigen names to both row and
column names. The first column of the CSV (typically row labels) is
discarded.

The CSV holds the *spillover* matrix, as exported by FlowJo or BD
FACSDiva: rows are fluorochromes, columns are detectors, the diagonal is
1, and entry \\((i, j)\\) is the fraction of fluorochrome \\(i\\)'s
signal detected in detector \\(j\\).
[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
compensates with \\(X S^{-1}\\).

## Usage

``` r
read.compensation.csv(
  compensation.filepath,
  fcs.panel,
  fcs.panel.lineage.idx,
  fcs.panel.activation.idx
)
```

## Arguments

- compensation.filepath:

  Character. Path to the compensation CSV file. The CSV must contain a
  column for each dye listed in the panel for the lineage and activation
  channels (column names are matched after applying
  [`make.names`](https://rdrr.io/r/base/make.names.html)).

- fcs.panel:

  `data.frame`. Panel definition with at least columns `dye` and
  `antigen`.

- fcs.panel.lineage.idx:

  Integer vector. Row indices into `fcs.panel` identifying lineage
  channels.

- fcs.panel.activation.idx:

  Integer vector. Row indices into `fcs.panel` identifying activation
  channels.

## Value

Numeric matrix. Square compensation matrix with antigen names as both
row and column names, ordered to match the panel.

## Details

Load and reorder a compensation matrix from a CSV file

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
