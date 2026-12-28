# Drop Gate

Remove a gate and its descendants

## Usage

``` r
drop.gate(model, name)
```

## Arguments

- model:

  Gating model.

- name:

  Gate name.

## Value

List with `model`, `removed` (gate names) and `broken` (remaining gates
that replicate a removed gate's threshold or population).
