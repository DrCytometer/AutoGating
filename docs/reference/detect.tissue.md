# Detect Tissue

Tissues named in file or sample names

## Usage

``` r
detect.tissue(names)
```

## Arguments

- names:

  Character vector of file, sample or group names.

## Value

Named list, tissue (as in `ag.tissue.words`) to the `names` that carry
one of its words; empty when none does.

## Examples

``` r
names( detect.tissue( c( "Brain_mouse_001.fcs", "Spleen 2.fcs" ) ) )
```
