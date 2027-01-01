# Add Combinations

Chooses populations whose combinations
[`run.autogating`](https://drcytometer.github.io/AutoGating/reference/run.autogating.md)
counts in every sample, such as the positive cells of several cytokines
or inhibitory receptors on the same T cells. The populations come from
different gates below the same parent population. Two to eight can be
combined; `k` populations give `2^k` combinations, so the cells of each
become few with more than four or five.

The counts are in the `combinations` table of the result. Compare them
between groups with
[`combination.statistics`](https://drcytometer.github.io/AutoGating/reference/combination.statistics.md)
and draw them with
[`combination.figure`](https://drcytometer.github.io/AutoGating/reference/combination.figure.md).

## Usage

``` r
add.combinations(model, populations, name = NULL)
```

## Arguments

- model:

  Gating model, or a list of models named by batch.

- populations:

  Population keys (`"gate/population"`); none (`character(0)`) takes the
  combinations called `name` away.

- name:

  Name of these combinations, by default the label of the parent
  population. Combinations of that name already in the model are
  replaced.

## Value

`model` with the choice in `metadata$combinations`.

## Details

Count the combinations of several markers

## See also

[`combination.statistics`](https://drcytometer.github.io/AutoGating/reference/combination.statistics.md),
[`combination.figure`](https://drcytometer.github.io/AutoGating/reference/combination.figure.md)

## Examples

``` r
if (FALSE) { # \dontrun{
model  <- add.combinations( model, c( "IFNg (CD4)/IFNg+", "IL-2 (CD4)/IL-2+", "TNF (CD4)/TNF+" ) )
gating <- run.autogating( fcs.setup, model, ap )
gating$combinations
} # }
```
