# Upgrade Gate Definitions

Converts population and activation gate lists written for earlier
versions of AutoGating (positional population names, `"*"` fillers,
`join`, `origin.gate`, `sep.axis` numbers, `list(gate, popul)`
statistics parents, a root "all" gate) to gate definitions of the
current model, which Honeychrome reads as well. The rules are listed in
the file header of `convert_gate_definitions.R`.

## Usage

``` r
convert.gate.definitions(population.gates, activation.gates = list())
```

## Arguments

- population.gates:

  List of population gate definitions.

- activation.gates:

  List of activation entries (optional).

## Value

List with `gate.definitions` and `messages` (a character vector
describing choices made and settings dropped).

## Details

Convert earlier-format gate definitions

## See also

[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md),
[`load.gate.definitions`](https://drcytometer.github.io/AutoGating/reference/load.gate.definitions.md)
