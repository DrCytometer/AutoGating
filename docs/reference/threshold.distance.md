# Threshold Distance

Distance of events from a threshold

## Usage

``` r
threshold.distance(gate.def, boundary, axis, data)
```

## Arguments

- gate.def:

  Threshold gate definition.

- boundary:

  Boundary entries of the gate.

- axis:

  `"x"` or `"y"`.

- data:

  Event matrix.

## Value

Numeric vector, positive above the threshold; a sloped threshold is
taken at each event's value on the other channel.
