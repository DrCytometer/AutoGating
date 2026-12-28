# Replicate Sources

For each axis of a threshold gate whose algorithm is `"replicate"`, its
source from `gate.param$replicate.x` / `replicate.y`:
`list(gate = name)` copies another gate's threshold on the same channel;
`list(population = "gate/pop", algorithm = a)` calculates it with
algorithm `a` on the events of that (reference) population.

## Usage

``` r
replicate.sources(gate.def)
```

## Arguments

- gate.def:

  Gate definition.

## Value

Named list axis -\> source list, or `NULL` for a missing source.

## Details

Replicated threshold sources of a gate
