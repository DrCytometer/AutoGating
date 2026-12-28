# Read FlowJo Workspace

Parses a FlowJo 10 workspace (`.wsp`) or workspace template (`.wspt`):
every group with gates and every sample becomes a gating source, with
its parameter labels and FlowJo display transforms. The structure is
described in the file header of `flowjo_workspace.R`.

## Usage

``` r
read.flowjo.workspace(path)
```

## Arguments

- path:

  Path to the workspace.

## Value

Parsed workspace (named list).

## Details

Read a FlowJo workspace

## See also

[`import.flowjo.workspace`](https://drcytometer.github.io/AutoGating/reference/import.flowjo.workspace.md)
