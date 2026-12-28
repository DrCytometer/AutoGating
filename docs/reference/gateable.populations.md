# Gateable Populations

The cell types of the database that can be gated with the stained
markers, for a list to choose from.

## Usage

``` r
gateable.populations(
  channel.map,
  panel = NULL,
  species = "human",
  tissue = NULL
)
```

## Arguments

- channel.map:

  Named list or vector, channel to antigen, or an unnamed vector of
  antigens that are also the channel names (as in
  [`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)).
  Antigens sharing a dye are joined by "\_".

- panel:

  Optional panel, to recognise a viability dye
  ([`viability.channels`](https://drcytometer.github.io/AutoGating/reference/viability.channels.md)).

- species:

  Species of the cell types, "human" or "mouse".

- tissue:

  Tissues of the samples, such as those
  [`detect.tissue`](https://drcytometer.github.io/AutoGating/reference/detect.tissue.md)
  finds in the file names, or "Tissue" for one of unknown kind. Cell
  types that live in one tissue are left out unless it is given, and
  human macrophages unless a tissue other than blood is.

## Value

Data frame with `cell_type`, `parent` (the population it would be gated
from) and `gate_markers`.

## Details

Populations that a panel can gate

## See also

[`plan.populations`](https://drcytometer.github.io/AutoGating/reference/plan.populations.md)
