# Apply Marker Rules

Give a gate the rules of its markers

## Usage

``` r
apply.marker.rules(
  gate.def,
  line,
  channel.map,
  reason = character(0),
  species = "human",
  types = character(0)
)
```

## Arguments

- gate.def:

  Gate definition.

- line:

  Cell types of the parent and the populations above it
  ([`parent.line`](https://drcytometer.github.io/AutoGating/reference/parent.line.md)).

- channel.map:

  Named list channel -\> marker name.

- reason:

  Named character vector axis -\> reason for its algorithm.

- species:

  "human" or "mouse".

- types:

  Named character vector, population key to cell type, of the model's
  populations.

## Value

List: `gate.def` with the settings of the first rule in
`ag.marker.rules` that fits each threshold, and `reason`.
