# Control Channels

Channels of the markers a control is negative for

## Usage

``` r
control.channels(text, channel.map, dye = NULL)
```

## Arguments

- text:

  Entry of the `control` column: marker names separated by ";", with or
  without "FMO" before or after them.

- channel.map:

  Named vector, channel to the markers it carries, joined by "\_".

- dye:

  Dye of each channel, named by channel, or `NULL`.

## Value

Channel names; stops for a name that is not in the panel.
