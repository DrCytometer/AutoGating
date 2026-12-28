# Slope Along Side Scatter

Large and granular cells take up more of a viability dye than small
ones, so a straight threshold that leaves out small dead cells also
leaves out living monocytes and granulocytes. The threshold follows the
upper edge of the living cells along side scatter instead.

## Usage

``` r
slope.along.scatter(gate.def, side.scatter)
```

## Arguments

- gate.def:

  Definition of a gate on one marker.

- side.scatter:

  Names of the side scatter area channels.

## Value

The definition with the first of these channels as the second one and a
sloped threshold; unchanged without such a channel, or when the gate
already has a second channel or a shape.

## Details

Let a viability threshold rise with side scatter
