# FlowJo Layout Costs

For every pair of thresholds on the grid (x between columns, y between
rows), each shape's region is the set of quadrants it covers by at least
`fj.layout$min.cover` of the quadrant, whatever the other shapes cover.
Its cost is the cells it covers outside its region plus
`fj.layout$undrawn.weight` times the cells of its region it does not
cover; its conflict is the cells it covers outside its region plus the
cells of its region that only other shapes cover (empty cells, as in a
gap between shapes, are no conflict).

## Usage

``` r
fj.layout.costs(grid)
```

## Arguments

- grid:

  Result of `fj.layout.grid`.

## Value

List with i, j (grid index of the x and y threshold of each pair), cost,
conflict and code (shapes x pairs: the cost, the conflict, and the
region as a bit mask over `ag.quadrant.regions`, 0 for none).

## Details

Regions and costs of every pair of grid thresholds
