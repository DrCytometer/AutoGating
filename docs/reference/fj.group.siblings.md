# FlowJo Sibling Groups

Siblings drawn on the same channels (a piece drawn with the axes the
other way round is transposed to match the first) are grouped: on two
threshold channels by their drawn edges
([`fj.edge.groups`](https://drcytometer.github.io/AutoGating/reference/fj.edge.groups.md));
on one channel into gates whose populations take different sides; two
scatter-only shapes lying apart along one channel into one 1dsep gate
([`fj.scatter.split`](https://drcytometer.github.io/AutoGating/reference/fj.scatter.split.md)).
Singlet shapes, other scatter-only shapes and, without `merge`, every
piece stay on their own. Groups come in the order of their first piece.

## Usage

``` r
fj.group.siblings(pieces, merge)
```

## Arguments

- pieces:

  List of pieces with one parent.

- merge:

  Merge siblings drawn on the same channels.

## Value

List of groups (lists of pieces; see `fj.plan.gate` for their layout
attribute).

## Details

Group sibling pieces into gates
