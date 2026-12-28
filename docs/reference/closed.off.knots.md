# Closed-off Knots

Adds one knot just above the top knot on the other channel (by a
millionth of the knots' range) at `top` + `ag.slope$close.margin` x
`span` on the separation channel, past every event, so nothing above the
top knot is positive and the boundary turns horizontal there (as a gate
drawn under a diagonal stream does) instead of running on beside the
stream's brightest, most variable end.

## Usage

``` r
closed.off.knots(knots, top, span)
```

## Arguments

- knots:

  Knots.

- top:

  Upper limit of the separation channel.

- span:

  Axis span of the separation channel.

## Value

Knots.

## Details

Close a rare-population boundary above its top knot
