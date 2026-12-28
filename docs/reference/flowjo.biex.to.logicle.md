# FlowJo Biex to Logicle Parameters

Converts FlowJo-style biex settings (the arguments of
[`biexp.transform`](https://rdrr.io/pkg/AutoSpectral/man/biexp.transform.html))
to Gating-ML logicle parameters: T = `max.range`, M = `pos`, A = `neg`
and W = \\(\log\_{10}(-\mathrm{width}) / 2\\), on the 0 to 1 display
scale instead of `length` channels.

## Usage

``` r
flowjo.biex.to.logicle(max.range, pos, neg, width)
```

## Arguments

- max.range, pos, neg, width:

  FlowJo biex settings (as in the legacy transformation CSV).

## Value

Named list of logicle transform parameters.

## Details

Convert FlowJo biexponential settings to Gating-ML logicle parameters
