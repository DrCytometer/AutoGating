# FlowJo Axis

Raw and display conversions of one gate axis

## Usage

``` r
fj.axis(fj.param, channel, source, exp)
```

## Arguments

- fj.param:

  FlowJo parameter.

- channel:

  Experiment channel it maps to.

- source:

  Gating source.

- exp:

  Experiment channels.

## Value

List with fj (FlowJo display transform or `NULL`), to.display (raw -\>
display), linear and zero (raw zero in display units).
