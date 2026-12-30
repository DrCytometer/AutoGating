# Gate Tail Fractions

Tail fraction of each threshold of a model

## Usage

``` r
gate.tail.fractions(model)
```

## Arguments

- model:

  Gating model.

## Value

`data.frame` with one row per threshold, in hierarchy order: gate, axis,
channel, algorithm, tail.fraction, source (`"gate"` for a value of the
gate's own, `"model"` for the one all other gates share) and used,
`FALSE` where the threshold does not depend on the tail fraction (a
straight mixture threshold, one set by hand or copied from another
gate). For a trained gate, `used` describes the threshold as it was
calculated, which can be a tail where the cells did not suit the
algorithm chosen
([`population.shape`](https://drcytometer.github.io/AutoGating/reference/population.shape.md)).

## See also

[`set.tail.fraction`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md)
