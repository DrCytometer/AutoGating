# Load Gate Definitions from File

Loads a gate definition list from either an R source file or an RDS
file. For R source files, the file is sourced into a fresh environment
and the single variable it defines is returned. If the file defines more
than one variable, an error is raised. If `filepath` is `NULL`, an empty
list is returned.

## Usage

``` r
load.gate.definitions(filepath)
```

## Arguments

- filepath:

  Character scalar or `NULL`. Path to the gate definition file.
  Extension determines loading method: `".rds"` uses
  [`readRDS`](https://rdrr.io/r/base/readRDS.html); any other extension
  uses [`source`](https://rdrr.io/r/base/source.html).

## Value

A list containing the gate definitions (population or activation), or an
empty list if `filepath` is `NULL`.

## Details

Load a gate definition list from an R file or RDS file

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md),
[`convert.gate.definitions`](https://drcytometer.github.io/AutoGating/reference/convert.gate.definitions.md),
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)
