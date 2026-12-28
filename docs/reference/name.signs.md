# Name to Signs

Marker signs in a population name

## Usage

``` r
name.signs(name, markers)
```

## Arguments

- name:

  Population name, such as "CD14+CD11b+" or "HLA-DR+ CD38hi".

- markers:

  Marker names that may occur.

## Value

List with `signs` (as
[`parse.signs`](https://drcytometer.github.io/AutoGating/reference/parse.signs.md))
and `rest`, the part of the name that is not a marker with a sign.
