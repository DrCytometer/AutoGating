# Plan Add Own

Add a population of one's own to a gating plan

## Usage

``` r
plan.add.own(plan, name, parent, gate.markers)
```

## Arguments

- plan:

  Gating plan, or `NULL`.

- name:

  Population name.

- parent:

  Path of the population it is gated from, "" for all events.

- gate.markers:

  Definition
  ([`marker.signs`](https://drcytometer.github.io/AutoGating/reference/marker.signs.md)).

## Value

The plan with the population.
