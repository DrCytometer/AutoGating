# Combination Words

Words for the two sides of a combined population

## Usage

``` r
combination.words(key, by.name)
```

## Arguments

- key:

  Population key.

- by.name:

  Named list of gate definitions.

## Value

Character vector with names `inside` and `outside`: the marker with "+"
and "-" for the cells above one threshold, else the label of the
population and the label after "not".
