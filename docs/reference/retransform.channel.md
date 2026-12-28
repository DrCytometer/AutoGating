# Retransform Channel

Puts the channel's events back in raw units with the current inverse
transform and transforms them with the new parameters; the forward,
inverse and parameter lists in `fcs.setup$ap` are updated. Boundaries of
a model on the channel are converted with
[`remap.model`](https://drcytometer.github.io/AutoGating/reference/remap.model.md).

## Usage

``` r
retransform.channel(fcs.setup, channel, params)
```

## Arguments

- fcs.setup:

  Named list returned by
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

- channel:

  Channel (antigen) name.

- params:

  Transform parameters (see
  [`make.transform`](https://drcytometer.github.io/AutoGating/reference/make.transform.md)).

## Value

The updated `fcs.setup`.

## Details

Change the transform of one channel
