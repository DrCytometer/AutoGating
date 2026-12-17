# AutoGating 0.4.1

## New

* Free gates can have a population with region "outside": the events of
  the gate outside its polygon, alongside (or instead of) the "inside"
  population. It is labelled in a plot corner the polygon leaves out.
* `not_debris` gate parameter `debris.majority` (default FALSE): the corner
  population is the heaviest mixture component and the cells kept are the
  components at least `debris.gap` above it (e.g. CD15+ granulocytes above
  PBMC on SSC-A x CD15, with the monocytes on the PBMC side). With no such
  component the "inside" population is empty.

## Changed

* FlowJo conversion, regions: each imported shape takes every quadrant it
  covers, whatever its siblings cover, so populations of one gate may
  overlap (a single-marker gate keeps its double positives; an L-shaped
  gate takes the three quadrants around another). The layout grid is
  clipped to the display range, so open rectangle sides no longer dilute
  the cover of drawn polygons.
* FlowJo conversion, grouping: sibling shapes on the same two channels are
  grouped into gates by their drawn edges (`fj.edge.groups`) instead of
  greedily in workspace order; a shape whose edge lies elsewhere (a
  brighter subset beside a positive gate) gets a gate of its own.
* FlowJo conversion, scatter shapes: two scatter-only siblings lying apart
  along one channel become one 1dsep gate on that channel; a single scatter
  shape stays a "cells" gate only when its lower forward-scatter edge cuts
  off debris, otherwise it becomes a threshold gate on the edges that leave
  out events.
* Conversion algorithms: tail and a 2-component mixture are scored on every
  threshold axis (tail is no longer dropped on axes that look bimodal);
  tail is the default and an axis takes a mixture only when it agrees with
  the drawn shapes at least 0.05 better. A 3-component mixture (lower or
  upper cut) is a candidate on axes where sibling gates draw two distinct
  edges. Without a fit, bimodality is judged by Ashman's D (at least 2) of
  a 2-component fit (`bimodality.ashman.d`), which does not grow with the
  number of events, instead of ΔBIC above 10.
* `convert.imported.gates()` proposals report, per axis, the agreement with
  tail and with the best mixture, and in `repeats` the gate above whose
  thresholds a gate repeats (drawn on the same channels with the same
  edges).
* Sloped boundaries with algorithm "mixture" are shifted to cross the
  straight mixture threshold at the negatives' median on the other channel,
  instead of sitting where a tail threshold would.

# AutoGating 0.4.0

## New

* Sloped threshold boundaries on 1dsep and 2dsep gates (traced from the
  negatives' lower edge and mirrored), with rare-population negatives.
* "not_debris" scatter gate (a curve forward x side scatter = constant
  cutting off the debris corner) and "singlets_mixture" singlet band, as in
  Honeychrome.
* Faster gate figures.

# AutoGating 0.3.0

A rewrite on the model of Honeychrome Automated Gating.

## New

* Gating models are read and written as Honeychrome `.agmodel` files
  (`read.agmodel()`, `write.agmodel()`); models move between R and
  Honeychrome.
* Gate engine as in Honeychrome: singlets band, cells rectangle, 1dsep and
  2dsep thresholds (populations are open-ended regions, quadrants can be
  joined), free polygons, replicate gates and replicated thresholds;
  threshold algorithms mixture (one-dimensional Gaussian mixture, no
  mclust), tail, kde_min, otsu; `recommend.algorithm()`.
* Training on an equal-sized subsample of each training sample, and
  per-sample application with fixed or recalculated boundaries and drift
  flags (`define.gates()`, `run.autogating()`, `run.gating()`), in parallel
  with `worker.n`.
* FlowJo workspace import (`read.flowjo.workspace()`,
  `import.flowjo.workspace()`) and data-driven conversion of drawn gates to
  calculated gates (`convert.imported.gates()`).
* Differential statistics on log2 odds within the parent and on marker
  medians, with limma (`differential.statistics()`), and their figures
  (`write.differential.figures()`).
* Gate figures from the gating result (`gate.figure()`,
  `write.gate.figures()`), with axes from the panel type and transform.
* The AutoGating app (`autogating.app()`): load an experiment and a model,
  change transforms, edit the gate hierarchy with live figures, save and run.
* `write.transformation.csv()`.
* Vignette on the ST1 example.

## Changed

* FCS files are read with `AutoSpectral::readFCS()`; flowCore, flowStats,
  flowWorkspace, Biobase, modeest, fields and sp are no longer used.
* All channels are on the Gating-ML 0 to 1 display scale (logicle via
  `AutoSpectral::biexp.transform()`); the time channel is taken from the
  panel type and kept in raw units.
* Earlier R gate lists are converted on load (`convert.gate.definitions()`).
* Population counts, medians and gate status are written as tidy CSV files;
  missing populations are `NA`, not 0.
* Parameters: `figure.dir`, `figure.training` (default `TRUE`) and
  `figure.samples` (default `FALSE`) replace `figure.dir.basename`; settings
  no longer read by the package (gate and plotting defaults, data ranges,
  sentinel strings) are removed.
* Random subsamples no longer change the session's random number stream.

## Fixed

* Activation medians reported the first sample's events for every sample.
* Threshold gates ended at the training range, losing events in brighter
  samples.
* Statistics parents `"*"` and `NULL`, three-quadrant joins, replicate
  gates whose origin has an ignored population, and activation markers on
  the parent's axis.
* FlowJo conversion: sides of positive and scatter gates, 2dsep gates, the
  separating axis, channel matching with matrix prefixes, nested activation
  gates; Boolean (NOT, AND, OR) gates are reported and left out instead of
  being given an algorithm that does not exist.
* Mixture, Otsu and density-minimum thresholds.
* Scatter axes on Aurora and ID7000, and axis labels on the Aurora.

## Removed

* `calculate_differential_abundance.R`, the old plotting functions, the old
  Shiny prototype and the optional AutoSpectralRcpp density estimate.
