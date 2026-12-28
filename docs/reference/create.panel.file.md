# Create Panel Definition CSV

Reads the channel metadata from a single FCS file and writes a
three-column panel CSV (`dye`, `antigen`, `type`) to disk. The resulting
file is intended as a starting scaffold: review and edit the `antigen`
and `type` columns before using it with the AutoGating pipeline.

The function:

1.  Reads the FCS keywords with
    [`readFCS`](https://rdrr.io/pkg/AutoSpectral/man/readFCS.html).

2.  Removes autofluorescence channels: descriptions `AF` or `AF Index`,
    or containing `Autofluorescence` (e.g. Honeychrome's
    `Autofluorescence Abundance` and `Autofluorescence Index`).

3.  Fills missing marker descriptions (`NA`) with the channel name so
    that every row has a non-empty `antigen` value.

4.  Assigns a default `type` based on channel name: `"time"` for
    channels matching `time` (case-insensitive), `"scatter"` for FSC/SSC
    channels, and `"lineage"` for all others. Activation channels must
    be relabelled manually.

## Usage

``` r
create.panel.file(fcs.file, filename = "panel_file")
```

## Arguments

- fcs.file:

  Character scalar. Path to the FCS file to read.

- filename:

  Character scalar. Base name (without extension) of the output CSV
  file. The `".csv"` extension is appended automatically. Default
  `"panel_file"`.

## Value

The panel data frame (invisibly), with columns:

- `dye`:

  Character. FCS channel name (e.g. `"BV421-A"`).

- `antigen`:

  Character. Marker description from the FCS parameter block, or the
  channel name when the description is absent.

- `type`:

  Character. Default channel type: one of `"scatter"`, `"time"`, or
  `"lineage"`. Channels intended as activation markers must be changed
  to `"activation"` manually.

## Details

Create a panel definition CSV from a single FCS file

## See also

[`create.experiment.file`](https://drcytometer.github.io/AutoGating/reference/create.experiment.file.md),
[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
