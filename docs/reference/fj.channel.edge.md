# Channel Edge

Drawn edge of a threshold gate on one channel

## Usage

``` r
fj.channel.edge(gate.def, channel)
```

## Arguments

- gate.def:

  Threshold gate definition with drawn shapes.

- channel:

  Channel.

## Value

Median over the populations wholly on one side of the channel's
threshold of their drawn edge (lower edge on the positive side, upper
edge on the negative side), or `NULL`.
