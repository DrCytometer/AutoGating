# Split Label

Markers of one antigen label

## Usage

``` r
# S3 method for class 'label'
split(
  label,
  separator = ag.stacked.separator,
  names = names.with.punctuation()
)
```

## Arguments

- label:

  Antigen of a channel.

- separator:

  Sign between the markers.

- names:

  Marker names kept whole when they contain the separator
  ([`names.with.punctuation`](https://drcytometer.github.io/AutoGating/reference/names.with.punctuation.md)).

## Value

Character vector of markers. With "-", "GATA-3-CD23" is GATA-3 and CD23.
