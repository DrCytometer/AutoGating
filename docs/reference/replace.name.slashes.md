# Replace Name Slashes

Replaces `"/"` by a division slash
([`safe.name`](https://drcytometer.github.io/AutoGating/reference/safe.name.md))
in every gate name, population name and population label, with every
reference to them: parents, replicate origins and sources, statistics
parents, the shapes as drawn, import records, shared names, trained
boundaries, per-gate application modes and gate fingerprints. Nothing
changes when a new name would equal another gate's name or another
population of the same gate.

## Usage

``` r
replace.name.slashes(model)
```

## Arguments

- model:

  Gating model.

## Value

List with `model` and `changed` (names, as they were, of the gates whose
name or populations changed).

## Details

Replace slashes in gate and population names
