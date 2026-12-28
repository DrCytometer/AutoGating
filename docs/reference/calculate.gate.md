# Calculate Gate

Calculate a gate's boundary

## Usage

``` r
calculate.gate(data, gate.def, ctx = gate.context(), trained = NULL)
```

## Arguments

- data:

  Matrix of the parent population's events (transformed), columns named
  by channel.

- gate.def:

  Gate definition (effective definition for replicate gates, see
  [`effective.gate.def`](https://drcytometer.github.io/AutoGating/reference/effective.gate.def.md)).

- ctx:

  Calculation context
  ([`gate.context`](https://drcytometer.github.io/AutoGating/reference/gate.context.md)).

- trained:

  Boundaries calculated earlier in the same run; replicate gates copy
  their origin's boundary from here.

## Value

Named list of boundary entries, empty when the gate cannot be calculated
(missing channels, too few events, no origin boundary).
