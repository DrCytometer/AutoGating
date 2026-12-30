# 06 Threshold Algorithms

Nearly every gate on a marker does one of two things. It separates two
populations, or it cuts a tail of positive cells off a negative
population. AutoGating has an algorithm for each, and one that moves
between them.

![The same three markers cut by each algorithm. Where two populations
are clear (left), all of them land between the peaks. Where the positive
cells form a tail (middle), they lie close together. Where almost all
cells are positive (right), the mixture and Otsu cut through the middle
of the positive cells, the tails and the blend leave few or none
positive, and only the positive tail and the density minimum find the
lower edge.](figures/Algorithms/compare.png)

The same three markers cut by each algorithm. Where two populations are
clear (left), all of them land between the peaks. Where the positive
cells form a tail (middle), they lie close together. Where almost all
cells are positive (right), the mixture and Otsu cut through the middle
of the positive cells, the tails and the blend leave few or none
positive, and only the positive tail and the density minimum find the
lower edge.

## Which one to use

| The marker looks like | Use | Example |
|----|----|----|
| Two clear peaks | `mixture` | CD3, CD4, CD8, CD19, CD161 |
| Negative peak with a tail, few positive cells | `robust_tail` | CD25, ICOS, PD-1 on T cells |
| Something between, or you are not sure | `blend` | The starting choice for a new gate |
| Almost all cells positive | `positive_tail`, or copy the threshold from another population | CD45, CD127 on T cells |
| Bright cells beyond an already positive population | `mixture` with 3 components, cut `upper` | CD38 on plasmablasts, TCRgd |
| You want to match an older analysis | `tail`, `kde_min`, `otsu` |  |

[`recommend.algorithm()`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md),
or the Recommend button in the app, makes this choice from the share of
positive cells that is known for the marker and the cell type, and gives
its reason:

\
`chosen`` ``<-`` `[`recommend.algorithm`](https://drcytometer.github.io/AutoGating/reference/recommend.algorithm.md)`(`` ``gate``, ``model``$``gate.definitions``, ``model``$``channel.map`` ``)`\
`chosen``$``reason`\
`#> "PD1 expected 6.7% positive on CD8"`

It relies on a table of expected values. Markers that behave differently
in your samples, for example in a disease or a tissue, may need another
choice.

**MAIT cells** are an exception. They vary a lot between donors, so a
threshold calculated on them would move with the donors in the training.
Activation gates on MAIT cells therefore copy the threshold of the same
marker on conventional CD4 T cells (CD4 Tconv). If there is no such
gate, the threshold is calculated on the CD4 Tconv cells, or on the
population above when the model does not have them.

## Mixture

![Mixture thresholds. Dashed lines: the two fitted populations. Blue:
the threshold, where they cross. From well separated (left) to strongly
overlapping (right).](figures/Algorithms/mixture.png)

Mixture thresholds. Dashed lines: the two fitted populations. Blue: the
threshold, where they cross. From well separated (left) to strongly
overlapping (right).

Two bell curves are fitted to the cells, and the threshold is placed
where they cross. At that point a cell is as likely to belong to one as
to the other, so the number of misplaced cells is as small as it can be
under the model.

**Works well** even when there is no visible dip between the populations
(CXCR3 in the figure).

**Goes wrong** when there is really one population. Two curves are then
fitted to one peak, and the threshold ends up in the middle of it. Use a
tail there.

## Tail and robust tail

![Tail thresholds on T cells of one OMIP-102 donor. Red: the negative
population, mirrored about its peak. Grey: the FMO control, used only as
a check. Lines: thresholds that let through 5%, 1% and 0.1% of the
mirrored negatives. The middle column shows how many control cells
really lie above each threshold.](figures/Algorithms/tail.png)

Tail thresholds on T cells of one OMIP-102 donor. Red: the negative
population, mirrored about its peak. Grey: the FMO control, used only as
a check. Lines: thresholds that let through 5%, 1% and 0.1% of the
mirrored negatives. The middle column shows how many control cells
really lie above each threshold.

The positive cells hide the upper side of the negative population but
not its lower side. Negative cells are about symmetric on the logicle
scale, so the lower side shows what the upper side must be. The
threshold goes where only a small fraction of the negatives would be
expected above it.

- `tail` mirrors the cells themselves. At the default fraction of 0.0001
  it depends on the few lowest events, so it is sensitive to outliers.
- `robust_tail` uses the whole lower side to measure the width. It is
  steadier, and is the one to use for a new gate.

The tail fraction sets the strictness: the share of the negatives
allowed above the threshold. The default is 0.0001 (0.01%). Use a larger
one, such as 0.001, 0.01 or 0.05, if dim positive cells are being lost.
One setting covers the whole model:

\
`model`` ``<-`` `[`set.tail.fraction`](https://drcytometer.github.io/AutoGating/reference/set.tail.fraction.md)`(`` ``model``, ``0.01`` ``)`\
`model`` ``<-`` `[`define.gates`](https://drcytometer.github.io/AutoGating/reference/define.gates.md)`(`` ``fcs.setup``, ``ap``, ``model`` ``)`\
\
[`gate.tail.fractions`](https://drcytometer.github.io/AutoGating/reference/gate.tail.fractions.md)`(`` ``model`` ``)``    ``# the value of each threshold, and whether it is used`

In the app it is **Tail strictness** on the Train page, and the gate
list shows the value of each gate. The setting also moves blend and
sloped thresholds, which are partly tails. Straight mixture thresholds
and the scatter gates do not depend on it.

A gate can have a value of its own, `gate.param$tail.fraction`, which
goes before that of the model.
[`build.gating.model()`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
gives 0.01 to the gates of human regulatory T cells, conventional CD8 T
cells and NK cells, whose cells are often dim, and to the second cuts
that clean up rare populations. The app marks such values “own”.

The setting is saved with the model. Honeychrome applies the trained
thresholds, but uses its own default if it calculates the gates again.

**Goes wrong** when the negative peak is not the negative peak. If
almost all cells are positive, the “tail” is drawn from the positive
cells. AutoGating checks for this with the expected values and takes the
threshold from a population that has negative cells.

## Positive tail

The robust tail turned around: the lower edge of a positive population.
Use it for a marker that nearly all cells carry, such as CD45 on blood
cells.

## Blend

The blend is a weighted average of the robust tail and the mixture. When
the two populations are far apart it is the mixture. When they are not,
it is the tail. The change is gradual, so a small difference between
batches does not make the threshold jump from one method to the other.

## Density minimum and Otsu

`kde_min` takes the lowest point between the two highest peaks. It
matches what the eye does, but moves with small bumps in the density. If
there is one peak it uses a 1% tail. `otsu` divides the cells into the
two groups with the least variation inside each. It is pulled towards
the larger group, so it is a poor choice for rare populations.

## When the cells do not look as expected

[`build.gating.model()`](https://drcytometer.github.io/AutoGating/reference/build.gating.model.md)
picks a method for each marker from its expected expression. A weak
stain, activated cells or an unusual tissue can make that the wrong one,
so AutoGating also looks at the cells when it trains the gates. It asks
three questions:

1.  **Are most cells positive?** The main peak is compared with that of
    the anchor (the cells left by the last clean-up gate) and with zero.
    If it lies well above, the cells show no negatives of their own, and
    the threshold is calculated on the anchor. The anchor can be
    positive too, as in expanded T cells. The threshold is then placed
    where negative cells around zero would end, if that is lower.
2.  **Are there two populations?** The cells above the mixture threshold
    are compared with the mirror image of the cells far below the peak.
    If more than half of them have no counterpart there, they are
    positive cells, and the mixture or blend is used (or the tail, where
    that lies lower already).
3.  **Is it nearly negative?** If the mirror image accounts for most of
    them, the mixture has only divided the negative cells in two. The
    robust tail is used, or a dip in the density if there is one below
    it. Where two peaks are expected and there are clearly more cells on
    the upper side of the peak than on the lower, the mixture stays. In
    a gate with two markers that keeps only one side of the second, such
    as CD127+HLA-DR-, the cells on that side must be nearly negative
    too, because the cells that the second marker removes can hide a
    small positive group.

If the peak lies only a little above zero, or a mostly positive
population has a smaller, brighter group beside it, the answer is not
clear and the expected method is kept. The gate’s status says when a
method was changed. An algorithm or a threshold that you set yourself is
never changed. You can ask for the answer directly with
[`population.shape()`](https://drcytometer.github.io/AutoGating/reference/population.shape.md).

## How well do they agree with controls?

![Left: percentage positive by the calculated gate against the
percentage above the 99.5th percentile of the FMO control, for 43 pairs
of marker and population. Right: how many control cells lie above each
gate.](figures/Algorithms/fmo_check.png)

Left: percentage positive by the calculated gate against the percentage
above the 99.5th percentile of the FMO control, for 43 pairs of marker
and population. Right: how many control cells lie above each gate.

We checked 43 gates of the OMIP-102 model against its FMO controls. The
controls set no threshold. **29 of the 43 gates let through at most 0.5%
of the control cells, and 35 at most 1%.** The gates were usually a
little stricter than the control would suggest, with a median difference
of 1.4 percentage points.

Some were wrong, and it is useful to know which:

- **KLRG1 on NK cells** (58% positive, 39% by the control), **CD86 on
  dendritic cells** (40%, 26%) and **PD-1 on regulatory T cells** (33%,
  23%) were too low.
- **B cells** had two gates that let through more than 5% of the control
  cells: **BTLA**, copied from NK cells, which have less background, and
  **CD86**, where few cells are positive.
- **CD38 on B cells** was too strict (15%, 49%). The mixture found only
  the brighter cells.
- **ICOS on T cells** was too strict. The whole stained population lay
  slightly above the control, so the tail could not see the dim cells.

This is a check and not an independent validation: the controls came
from a donor who was also used for training, and the rules for choosing
a method, including the ones above, were developed on these data. **If
you have FMO controls for the markers that matter to your question, use
them to check the gates.** Calculate the threshold on the full stains
and look at how many control cells pass it.

## Next

- The formulas are in [How the Maths
  Works](https://drcytometer.github.io/AutoGating/articles/14_How_the_maths_works.md).
- To see how much a threshold depends on the donors, see [Checking the
  Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.md).
