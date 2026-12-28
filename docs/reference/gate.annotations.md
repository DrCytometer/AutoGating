# Gate Annotations

Thresholds become lines across the plot (a sloped threshold a path along
its curve); polygons and drawn shapes become outlines. Each population
label shows its share of the parent: threshold populations are labelled
in the outer corner of their region (for three quadrants, the corner
opposite the missing one), polygon populations above their outline
(below it when the outline reaches the top of the plot). A free gate's
polygon is drawn once; a population with region "outside" is labelled in
a plot corner the polygon leaves out. Outlines that replace the
thresholds in some tissues
([`add.tissue.outlines`](https://drcytometer.github.io/AutoGating/reference/add.tissue.outlines.md))
are drawn with the name of the tissue where several are shown.

## Usage

``` r
gate.annotations(gate.def, boundary, chans, lim.x, lim.y = NULL, tissue = NULL)
```

## Arguments

- gate.def:

  Effective gate definition.

- boundary:

  Boundary entries as applied (with `fraction`).

- chans:

  Channels drawn
  ([`figure.channels`](https://drcytometer.github.io/AutoGating/reference/figure.channels.md)).

- lim.x, lim.y:

  Plot limits (`lim.y` `NULL` for a histogram).

- tissue:

  Tissues of the events drawn
  ([`sample.tissue`](https://drcytometer.github.io/AutoGating/reference/sample.tissue.md)),
  or `NULL` when not known.

## Value

List with `lines` (`data.frame` axis, at), `paths` (`data.frame` x, y,
group) and `labels` (`data.frame` x, y, text, hjust, vjust).

## Details

Lines, outlines and labels of a gate figure
