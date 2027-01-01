# Stacked Markers

A panel can have several markers on one fluorophore when the cells they
are on tell them apart, such as CD4 on T cells and IgM on B cells. Their
antigen names all of them, with a sign between: "CD4_IgM". This function
reads such names, whichever sign is used, and returns the channel map
that
[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md),
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md),
[`detect.species`](https://drcytometer.github.io/AutoGating/reference/detect.species.md)
and the other functions that work from marker names expect.

[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)
calls it with `ap$stacked.separator` and returns the result as
`fcs.setup$fcs.channel.map`.

Names of single markers that contain the sign stay whole: "PD-1" and
"HLA-DR" with "-", "F4/80" with "/". They are those of the expression
and species tables of the package.

## Usage

``` r
stacked.markers(antigens, separator = "_")
```

## Arguments

- antigens:

  Antigens of the panel, which are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)),
  or a named vector or list, channel to antigen.

- separator:

  The sign written between the markers of a channel that carries
  several.

## Value

Named character vector, channel to antigen, with the markers of a
channel that carries several joined by "\_".

## Details

Channels with the markers they carry

## See also

[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md),
[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)

## Examples

``` r
stacked.markers( c( "CD3", "CD4/IgM", "F4/80" ), separator = "/" )
```
