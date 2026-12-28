# Check a Singlet Gate

Check the lower edge of a singlet gate with the populations below it

## Usage

``` r
ratio.checks(gate.def, boundary, data, keys, events, settings = ag.backgate)
```

## Arguments

- gate.def, boundary:

  Singlet gate definition and its boundary entries.

- data:

  Event matrix.

- keys:

  Keys of the populations below the gate that are positive for a marker.

- events:

  Function of a key: the events of that population, found without the
  singlet gate.

- settings:

  Settings, as `ag.backgate`.

## Value

Rows as in
[`backgate.checks`](https://drcytometer.github.io/AutoGating/reference/backgate.checks.md),
with axis `"ratio"` and `move` in log10 units, at most 0; `NULL` when no
population is large enough.
