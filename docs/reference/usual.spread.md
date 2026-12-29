# Usual Spread

Median, over the fluorescence channels that the gates use, of the spread
of the anchor's negative cells. Calculated once per anchor and kept in
`ctx`.

## Usage

``` r
usual.spread(ctx, data, events, key, by.name)
```

## Arguments

- ctx:

  Calculation context, with the transforms.

- data:

  Event matrix the hierarchy is run on.

- events:

  Rows of the anchor.

- key:

  Population key of the anchor.

- by.name:

  Named list of gate definitions.

## Value

Numeric, `NA` without a transformed channel.

## Details

Usual spread of the negative cells
