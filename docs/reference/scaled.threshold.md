# Scaled Threshold

Threshold multiplied by the gate's threshold factor

## Usage

``` r
scaled.threshold(ctx, t, gate.param, suffix, channel)
```

## Arguments

- ctx:

  Calculation context.

- t:

  Threshold.

- gate.param:

  Gate parameters.

- suffix:

  `""`, `".x"` or `".y"`.

- channel:

  Channel name.

## Value

Numeric threshold; a note is added to `ctx` when the factor cannot be
applied.
