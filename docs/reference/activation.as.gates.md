# Activation Entries as Gates

Each marker of an activation entry becomes a 1dsep gate named
`<parent.gate>.<parent.popul>.<marker>` with the marker's positive
population "pos" above the threshold. Entries with an empty `gate.type`
or no markers are display-only and skipped.

## Usage

``` r
activation.as.gates(activation.gates, start.number = 0L)
```

## Arguments

- activation.gates:

  List of activation entries.

- start.number:

  Added to `popul.number` to number the gates after the population
  gates.

## Value

List of earlier-format gate definitions.

## Details

Activation gate entries as earlier-format gates
