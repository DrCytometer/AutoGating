# Review Time QC

When the signal jumps through much of an acquisition,
[`qc.time`](https://drcytometer.github.io/AutoGating/reference/qc.time.md)
takes the jumps as usual for that sample and keeps them. This function
checks every sample, draws those in which many events are still shifted,
and asks for each whether the proposed second cut should be made.
Nothing is removed without a yes.

Give the approved samples to the parameters, then set up and gate again:

    review <- review.time.qc( fcs.setup, ap )
    ap$time.qc.second.cut <- review$sample[ review$approved 
    fcs.setup <- setup.autogating( ap )

Without a person to ask, look at the figures and name the samples in
`ap$time.qc.second.cut` by hand.

## Usage

``` r
review.time.qc(fcs.setup, ap, ask = interactive())
```

## Arguments

- fcs.setup:

  List returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- ap:

  Autogating parameter object.

- ask:

  Logical. Show each figure and ask. Default: in an interactive session.

## Value

`data.frame`, one row per sample to review: sample, fraction.removed (by
the first cut), fraction.proposed (by the second, in addition),
proposed.channel, approved (`NA` when not asked) and figure (PNG file,
in the folder `time_qc_review` of `ap$statistics.dir`).

## Details

Review the second cuts proposed by time QC
