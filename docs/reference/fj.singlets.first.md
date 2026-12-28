# FlowJo Singlets First

The gates on the path from the top to the singlet gate are placed
directly below it, in their original order, and the singlet gate's own
daughters move to the last of them; the recorded parent counts of the
moved gates are cleared.

## Usage

``` r
fj.singlets.first(gate.defs, forward.area = NULL)
```

## Arguments

- gate.defs:

  Gate definitions.

- forward.area:

  Forward-scatter area channel, or `NULL`.

## Value

List with gate.defs, moved (names, singlet gate first) and below (gate
and population the singlet gate's daughters now sit in).

## Details

Move the first singlet gate to the top of the hierarchy
