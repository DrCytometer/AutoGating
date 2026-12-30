# Set Tail Fraction

Sets the fraction of the negative population that a tail threshold
leaves above it, for every gate of the model at once. A smaller fraction
is stricter: 0.0001 (0.01\\ and 0.001 (0.1\\ cells.

The fraction applies to `tail`, `robust_tail`, `positive_tail` and
`blend` thresholds and to sloped ones. Straight mixture, Otsu and
density valley thresholds do not use it. A gate with its own
`gate.param$tail.fraction` keeps that value; among these are some gates
of
[`build.gating.model`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md),
such as those of human regulatory T cells and NK cells (0.01).
[`gate.tail.fractions`](https://drcytometer.github.io/AutoGating/reference/gate.tail.fractions.md)
shows the value of each gate.

A change removes the stored boundaries of all gates, because the cells
of a gate depend on the gates above it. Train the model again with
[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md).

## Usage

``` r
set.tail.fraction(model, tail.fraction)
```

## Arguments

- model:

  Gating model.

- tail.fraction:

  Number above 0 and at most 0.5.

## Value

The model, with the fraction in `application$tail.fraction`. It is saved
in the `.agmodel` file.

## Details

Set how strict the tail thresholds of a model are

## See also

[`gate.tail.fractions`](https://drcytometer.github.io/AutoGating/reference/gate.tail.fractions.md),
[`threshold.robust.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.robust.tail.md)

## Examples

``` r
model <- new.agmodel( list( list(
    gate.name = "CD3", gate.type = "1dsep", gate.marker.x = "CD3", algorithm = "robust_tail",
    populations = list( T = list( label = "T", region = "above" ) ) ) ) )
model <- set.tail.fraction( model, 0.01 )
gate.tail.fractions( model )
```
