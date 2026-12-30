# Axis Tail Fraction

Tail fraction of one threshold

## Usage

``` r
axis.tail.fraction(gate.def, axis, default = ag.defaults$tail.fraction)
```

## Arguments

- gate.def:

  Gate definition.

- axis:

  `"x"` or `"y"`.

- default:

  Tail fraction of a gate without one of its own.

## Value

The tail fraction; `default` may be `NULL` to ask whether the gate has
its own.
