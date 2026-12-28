# Remap Model

Converts the trained boundaries and the shapes as drawn of a gating
model (see
[`read.agmodel`](https://drcytometer.github.io/AutoGating/reference/read.agmodel.md))
from the model's own transforms to `dst.params`, the transforms of the
data it will be applied to, as Honeychrome does when a model is opened
in another experiment. The returned model's `transforms` describe the
converted boundaries.

## Usage

``` r
remap.model(model, dst.params)
```

## Arguments

- model:

  Gating model.

- dst.params:

  Named list channel -\> transform parameters.

## Value

List with `model` and `messages` (character).

## Details

Convert a model's boundaries to other channel transforms
