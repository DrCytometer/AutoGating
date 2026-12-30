# 05 Gate Types

This page shows each type of gate on real cells, when to use it and what
to adjust. All examples are version 2 of OMIP-069 (Park et al. 2024),
three samples of two donors pooled, with gates made from the marker
names alone. How a threshold is calculated is on the next page,
[Threshold
Algorithms](https://drcytometer.github.io/AutoGating/articles/06_Threshold_algorithms.md).

| Type | Makes | Typical use |
|----|----|----|
| `free` | A region on the scatter plot | Cells against debris |
| `singlets` | A band along the diagonal | Single cells |
| `1dsep` | One threshold | Viability, CD45, an activation marker |
| `2dsep` | Two thresholds, four quadrants | CD4 against CD8, naive and memory cells |
| `replicate` | A copy of another gate | The same gate on another parent |
| any, `imported` | A shape as drawn | Shapes that thresholds cannot make |

## Cells

``` r
gate.type = "free", algorithm = "landmarks"
```

![Cells gate from landmarks. The outline follows the T cells, monocytes
and NK cells of the sample.](figures/Gates/cells.png)

Cells gate from landmarks. The outline follows the T cells, monocytes
and NK cells of the sample.

The gate first finds viable cells with a clear lineage marker (CD3, CD4,
CD14, CD16, CD56) without looking at scatter. It then draws an outline
around where those cells lie on forward and side scatter. Monocytes are
not lost, and debris stays out even when there is much of it. This is
the same idea as the landmark gating of AutoSpectral.

| Algorithm | Use it when |
|----|----|
| `landmarks` | CD3 and CD14 are stained (human), or a lymphoid and a myeloid marker (mouse). The default. |
| `cells` | There are no landmarks. A rectangle from the debris cut to where the cells end. |
| `not_debris` | Only the debris corner should go. Cells of any size stay. |
| `lymphocytes` | A limit on side scatter is needed below a T-cell gate, as in mouse tissue. |

**Check** that monocytes, which lie high on side scatter, are inside.
For whole blood, use the whole blood setting.

## Single cells

``` r
gate.type = "singlets", algorithm = "singlets_mixture"
```

![Singlet gate. Doublets have more area for the same height and fall
below the band.](figures/Gates/singlets.png)

Singlet gate. Doublets have more area for the same height and fall below
the band.

A single cell has a height that follows its area. The gate is a band
around that line. `singlets_mixture` allows for lymphocytes and larger
cells lying at slightly different ratios, and needs the debris removed
first. `singlets` fits one line, and its width is set with `width.sd` (3
by default).

**Adjust** `width.sd` upwards if real cells are cut off along the edge.
A second singlet gate on side scatter can be added below the first.

## One threshold

\
`gate.type`` ``=`` ``"1dsep"`

![Left: viability, with the threshold on the x axis following side
scatter. Right: CD45, shown as a
histogram.](figures/Gates/one_threshold.png)

Left: viability, with the threshold on the x axis following side
scatter. Right: CD45, shown as a histogram.

One marker divides the cells into a population below and one above. You
can keep either or both. With a second channel in `gate.marker.y` the
gate is shown as a plot, without it as a histogram. The second channel
changes only the picture, unless the boundary is sloped (see below).

**Use it** for viability, CD45, and every activation marker that you
want as a percentage of positive cells.

**Dead cells first.** A viability threshold that looks right for
lymphocytes can be too strict for monocytes, which often have a brighter
background in this channel. Look at them, not only at the lymphocytes.

## Two thresholds

\
`gate.type`` ``=`` ``"2dsep"`

![Four common two-marker gates with mixture thresholds. The curves on
the edges show the density of each marker. Only the CD27 threshold is of
another kind: a tail, calculated on NK cells and
copied.](figures/Gates/quadrants_mixture.png)

Four common two-marker gates with mixture thresholds. The curves on the
edges show the density of each marker. Only the CD27 threshold is of
another kind: a tail, calculated on NK cells and copied.

Two markers give four quadrants. Each axis has its own algorithm and
settings, so a clear marker can be combined with a dim one:

![A different algorithm on each axis. Left: CD14 with a tail and CD16
with a mixture. Middle: CD14 with a tail and CD56 with a blend. Right:
the regulatory T-cell gate, with a blend for both
markers.](figures/Gates/quadrants_mixed.png)

A different algorithm on each axis. Left: CD14 with a tail and CD16 with
a mixture. Middle: CD14 with a tail and CD56 with a blend. Right: the
regulatory T-cell gate, with a blend for both markers.

Quadrants can be joined. `"x+y-|x+y+"` is everything positive for x.
Three quadrants make an L, for example “CD16+ or CD56+” for a first step
to NK cells.

### Sloped boundaries

Look again at the threshold for CD3 against CD19, or for CD56 against
CD16. The line rises to the right. Very bright cells spread more in
other channels, so a straight line that is right for the CD19- cells
could count some CD19+ cells as CD3+. With `boundary.shape.y = "sloped"`
the threshold is calculated separately along the other axis and joined
into a curve.

Sloped is the default for lineage gates. Use a straight boundary where
the slope would follow real biology and not spread. CD38 against CD24
and CD21 against CD27 on B cells are straight by default for that
reason.

### One threshold after the other

![CCR7 is set on the CD45RA- cells, where both CCR7 populations can be
seen, and then used for all cells.](figures/Gates/sequential.png)

CCR7 is set on the CD45RA- cells, where both CCR7 populations can be
seen, and then used for all cells.

Sometimes a marker can only be cut in part of the plot. Nearly all
CD45RA+ CD4 T cells are CCR7+, so they hide the valley between CCR7- and
CCR7+. With `within.x = "-"` the x threshold is calculated only on the
cells below the y threshold.

## The same gate somewhere else

\
`gate.type`` ``=`` ``"replicate"``                         ``# copy a whole gate`\
`gate.param``$``replicate.x`` ``=`` `[`list`](https://rdrr.io/r/base/list.html)`(`` ``...`` ``)``            ``# copy one threshold`

![Two copied thresholds (blue). Left pair: CD28 is calculated on all
leukocytes and copied to conventional CD4 T cells. Right pair: CD95 is
calculated on CD4 T cells and copied to regulatory T cells. The dashed
red lines are what the smaller populations would have given on their
own.](figures/Gates/replicate.png)

Two copied thresholds (blue). Left pair: CD28 is calculated on all
leukocytes and copied to conventional CD4 T cells. Right pair: CD95 is
calculated on CD4 T cells and copied to regulatory T cells. The dashed
red lines are what the smaller populations would have given on their
own.

Copy a threshold when:

- the population is too small to calculate its own (fewer than about
  1,000 cells);
- the population has almost no negative cells, or almost no positive
  ones;
- you want the same definition of “positive” in several populations, so
  that their percentages can be compared.

In the figure, nearly all conventional CD4 T cells carry CD28, so they
have no negative cells to calculate on. Their own mixture threshold
(dashed) cuts through the peak and calls 49% positive, where the copied
one gives 98%. The CD95 threshold of the regulatory T cells would only
move a little (78% against 83%), but with the copy “CD95+” means the
same on all CD4 T cells.

**Copy from a population with a similar background.** B cells and
monocytes are more autofluorescent than T cells. In OMIP-102 (Konecny et
al. 2024), a BTLA threshold from NK cells left 6.2% of the B cells of a
control without the BTLA antibody above it.

## Ellipses

![Plasmablasts on CD27 and CD38. The ellipse is found by a mixture on
the CD27+ B cells.](figures/Gates/ellipse.png)

Plasmablasts on CD27 and CD38. The ellipse is found by a mixture on the
CD27+ B cells.

A few populations form an island that two thresholds describe badly.
Human plasmablasts, and CD45low macrophages in mouse tissue, are found
with an ellipse where they stand apart, and by thresholds where they do
not. This is decided once for the whole training set. The model stores
both, so programs that do not know the ellipse use the thresholds.

## Shapes as drawn

Any imported or drawn shape can be used without changing it (algorithm
`imported`). It is then the same on every sample, like a gate in FlowJo.
Keep a shape when no calculated gate reproduces it. It will not adapt
when you train the model on a new batch, so check it on each one.

## Settings that apply to most gates

On a two-marker gate add the axis to the name of a setting, for example
`tail.fraction.x` or `axis.lo.y`.

| Setting | Effect |
|----|----|
| `threshold.factor` | Multiplies the threshold in raw intensity. 1.2 is a little stricter, 0.8 a little looser. |
| `tail.fraction` | Strictness of a tail threshold, 0.0001 by default. 0.01 keeps more dim cells. [`set.tail.fraction()`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md) sets it for the whole model. |
| `axis.lo`, `axis.hi` | Part of the axis searched for the threshold. |
| `mixture.components` | 2 or 3 populations in a mixture. |
| `within.x`, `within.y` | Calculate this threshold only on cells positive (`+`) or negative (`-`) for the other marker. |
| `fixed.threshold.x`, `fixed.threshold.y` | A value set by hand, for example by clicking on the figure in the app. |

Change a setting and train again. Prefer this to a threshold set by
hand: a setting still adapts to a new batch, a fixed value does not.

## References

- Konecny AJ, Mage PL, Tyznik AJ, Prlic M, Mair F (2024). OMIP-102:
  50-color phenotyping of the human immune system with in-depth
  assessment of T cells and dendritic cells. *Cytometry A* 105:430-436.
  [doi:10.1002/cyto.a.24841](https://doi.org/10.1002/cyto.a.24841)
- Park LM, Lannigan J, Low Q, Jaimes MC, Bonilla DL (2024). OMIP-069
  version 2: Update to the 40-color full spectrum flow cytometry panel
  for deep immunophenotyping of major cell subsets in human peripheral
  blood. *Cytometry A* 105:791-799.
  [doi:10.1002/cyto.a.24898](https://doi.org/10.1002/cyto.a.24898)
