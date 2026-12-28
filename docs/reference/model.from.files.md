# Model from Files

The `.agmodel` file `ap$model.filename`, else the R gate files
`ap$population.gates.filename` and `ap$activation.gates.filename`
converted by
[`convert.gate.definitions`](https://drcytometer.github.io/AutoGating/reference/convert.gate.definitions.md)
(its messages are shown).

## Usage

``` r
model.from.files(ap, panel)
```

## Arguments

- ap:

  Autogating parameter object.

- panel:

  Panel `data.frame`, for the channel names of an `.agmodel`.

## Value

Gating model; stops when neither is set.

## Details

Gating model from the files named in the parameters
