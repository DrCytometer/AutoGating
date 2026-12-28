# Borrow Thresholds

Calculates a tail threshold (`tail`, `robust_tail`) on a population
above the gate's parent, with the same settings, when the parent cannot
show where the negative cells are:

- The parent has fewer than `borrow.below` events. The threshold then
  varies from one set of donors to the next, and the nearest population
  above with at least `ag.defaults$borrow.source.events` events is used.

- `robust_tail` only: the positive cells are the larger part (CD69 on
  memory T cells in tissue), so that their peak is taken for the
  negative one. This is so when the peak lies more than
  `ag.defaults$peak.shift` above that of a population above, although at
  least `ag.defaults$peak.negatives` of the parent's cells lie below
  that lower peak; a population that is brighter as a whole, by its
  autofluorescence, has no such cells. The nearest such population of
  `borrow.source.events` events is used.

Blend, mixture, valley and Otsu thresholds, and thresholds that are
fixed, copied or already calculated on a reference population, are left
as they are.

## Usage

``` r
borrow.thresholds(
  gate.def,
  by.name,
  n.parent,
  n.events,
  borrow.below,
  values = NULL
)
```

## Arguments

- gate.def:

  Effective gate definition.

- by.name:

  Named list of gate definitions.

- n.parent:

  Number of events of the parent.

- n.events:

  Function of a gate name and a population name giving the number of
  events of that population.

- borrow.below:

  Smallest parent whose own events are used; 0 never borrows.

- values:

  Function of a channel and, for a population above, its gate and
  population name (none for the parent) giving its values, or `NULL` not
  to compare the peaks.

## Value

List with `gate.def`; `axes`, the axes concerned (`character(0)` when
there is nothing to borrow); `population`, the key of the source, `NULL`
when no population above is large enough (the definition is then
unchanged); and `reason`, `"few"` or `"peak"`.

## Details

Borrow thresholds from a larger population
