# AutoGating 0.5.4

## New

* Macrophages of mouse lung, liver, gut, brain and skin. 22 mouse cell types are added, such as
  interstitial, monocyte-derived and resident Kupffer macrophages, Ly6C low monocytes and the TIM-4
  and CD4 subsets of the gut. Each is offered only in its own tissue.
* Presets for a tissue, each a set of populations from a published strategy: lung macrophages, lung
  infection and repair, liver macrophages, fatty liver and fibrosis, gut monocytes to macrophages,
  long-lived gut macrophages, microglia and border macrophages, disease-associated microglia, dermis
  and epidermis. In the app, pick one or more on the Setup page; the general preset of each tissue
  named in the files is already picked. `tissue.presets()` lists them with their source and the
  populations that your panel cannot gate.
* Expected expression of 24 markers on mouse macrophages, monocytes, granulocytes and dendritic
  cells, from two public data sets of lung, liver and gut.

* The best macrophage marker of your mouse panel leads the macrophage gate. With two or more of CD64,
  F4/80 and CD206, training compares them on the cells that are not T cells, B cells or neutrophils,
  in each tissue. Hartigan's dip test finds which one divides the cells best into two groups. Of
  markers that do it about equally well, the one with more positive cells leads. The second marker is
  CD64 or F4/80 where one is left, and divides the cells further only where it also shows two groups.
  Without a clear winner the gate needs both CD64 and F4/80, or starts from the one of them that is
  stained. A message names the marker and tells when another one is better in a single tissue.
  To let each tissue have its own, give the tissue as batch and start `define.gates.by.batch()` from
  the model before training. The choice stays when you train the gates again. New dependency: the `diptest` package.
* The mouse macrophage gate can differ between tissues. Where the gate of all tissues misses more
  than half of the cells that carry the best macrophage marker of one tissue, that tissue gets its own
  leading marker and its own two cuts, such as CD64 in the lung. This needs the tissue in the file
  names, at least 200 cells to compare and a marker that divides them clearly.
  All samples of a tissue share them. Other tissues keep the gate of all tissues together, and all other
  gates stay the same in every tissue. A message lists the tissues. `compare.batch.gates()` lists the
  cuts of all tissues together only.
* Mouse macrophages are gated after T cells, B cells and neutrophils are removed. Microglia with some
  background on CD3 or CD19 can be lost from the macrophages, and are found in their own gate.
  A panel without markers of T and B cells skips that removal.
* Mouse eosinophils are kept out of the macrophages where Siglec F is stained. Siglec F+ cells stay
  only if they carry CD64, as alveolar macrophages do. Gut macrophages must be Siglec F-.
* Human transitional B cells are gated with a diagonal cut on CD24 and CD38, in gates built from
  marker names with Naïve B cell in the same plan. The cut is the upper edge of the naive B cells
  (IgD+CD27-) along their own slope, calculated on the samples in which at least 2% of the B cells are
  switched memory (IgD-CD27+). Foetal and cord blood samples are gated with the cut of the adult ones,
  as nearly all their naive B cells are transitional. Without an adult sample the gate has its two
  straight thresholds, with a note. The shape is that of openCyto.
* CD103 and CD11b subsets of gut dendritic cells, and a preset with them: gut macrophages and
  dendritic cells.
* `set.boundary.correction()` takes B cells with dim CD19 out of the dendritic cells, in human and mouse.
  Each cell near the CD19 threshold is compared with clear B cells and clear dendritic cells on the
  other lineage markers (linear discriminant analysis), and is moved if it looks like a B cell.
  Doublets stay, and no threshold changes. T cells with dim CD3 are taken out of the innate lymphoid
  cells in the same way. It is off by default. In the app, tick "Correct cells near the CD19
  and CD3 thresholds" on the Train page. `boundary.correction.table()` lists the markers that were
  compared and how many cells moved. The correction is saved in the model file. Honeychrome does not
  apply it.
* Explore cells without a name, off by default. Set `discovery = TRUE` in `get.autogating.param()`, or tick
  the box on the Run page. Basic cell types without a gated subset, and the cells in no named
  population, are divided by the markers that show two clear groups in most samples. Each condition
  is explored by itself, and all samples are then counted with the same cuts. Results are on the
  Results page, in the report and in three tables. This is exploratory: groups are defined by
  their markers, not by cell type. New functions: `discover.populations()`, `discovery.statistics()`,
  `discovery.figure()` and `discovery.split.figure()`.

## Changed

* `convert.imported.gates()` keeps a gate as drawn when calculated thresholds would lose one of its
  small populations, or agree little with the whole gate. A nearly empty gate no longer takes the
  cells beside it. A message names these gates, and the proposals give the reason. They do not
  follow a shift between batches. `keep.as.drawn = FALSE` converts every gate, as before.
* Resident T cells and resident memory T cells (TRM) are two populations. Resident cells of the mouse
  are CD44+CD69+, for CD4 Tconv, CD4 Treg and CD8 T cells. TRM are their CD103+ part, for CD4 Tconv
  and CD8, common in barrier tissues and after infection. On human panels resident cells are CD69+.
  Before, both were called TRM, and the CD69+CD103+ cells were gated in one step. Without CD103, a
  panel offers the resident cells only.
* The expected expression of mouse CD4 TRM, measured on CD44+CD69+ cells, is now that of CD4 Tconv
  resident. That of CD8 TRM is left out, as most of the cells it was measured on were CD44-.
* Gates from marker names cover more panels. A panel with only a T cell or only a B cell marker,
  or with a dump channel (Dump, Lin, Lineage), now offers NK cells, monocytes, dendritic cells and
  innate lymphoid cells. Innate lymphoid cells need a T cell marker or a dump channel, and human
  dendritic cells a B cell marker or a dump channel.
* Human ILC1, ILC2 and ILC3 are gated from the innate lymphoid cells, by T-bet, GATA-3 and RORgT or
  by CD117 and CRTH2 (CD294). Mouse innate lymphoid cells are found by CD127 with CD25 where CD90
  is not stained.
* Mouse macrophages are gated from all leukocytes, and neutrophils and macrophages are taken out
  before monocytes and dendritic cells. CD64, F4/80, Ly6C, Ly6G and the markers of macrophage
  subsets are cut above the cells that carry a little of them, and backgating leaves these
  thresholds in place. Expect other numbers of these cells than before.
  In mouse panels with CD64 or F4/80, the leukocytes are gated without the dump channel, which
  would leave out macrophages, as they are autofluorescent.
* Mouse neutrophils and monocytes are found with Gr-1 where Ly6G is not stained. The Gr-1 cut keeps
  the intermediate cells, Ly6C high monocytes, out of the neutrophils.
* Mouse NK cells are gated on CD3-CD19- cells low in CD64, or in F4/80 without CD64, because
  macrophages bind the NK1.1 antibody. Where Siglec F is stained, eosinophils are kept out of NK
  cells and monocytes, and Siglec F is cut below the eosinophils.
* Mouse plasmacytoid dendritic cells are gated before the other dendritic cells, as the cells bright
  in PDCA-1 or Siglec H. Many of them carry too little CD11c or MHC class II for the dendritic cell
  gate, and were lost. CD11c is not used, as it varies on them. Without PDCA-1 and Siglec H
  they are the CD11c+B220+ cells, also Ly6C+ where that is stained.
* Human dendritic cells are gated after B cells with little CD19 are taken out by IgD, IgM or both,
  as stained. Plasmacytoid dendritic cells are found by CD123 and CD303 where both
  are stained, as conventional ones carry some CD123. Conventional type 1 cells are cut for CD141
  at the robust tail of the CD14+ monocytes. Expect other numbers of these cells than before.
* Human granulocytes are parted from NK cells and dendritic cells at the robust tail of the T cells in
  CD15, which lack it. The mixture used before could fall among the NK cells, and changed with the
  cells drawn for training. It is still used where the model has no T cells, and for CD66b.
* Human eosinophils found by CD15 or CD66b without CD16 are also gated as CD14-, where CD14 is stained.
  Monocytes carry a little CD15 and were counted as eosinophils too. Neutrophils are gated as before, as
  many of them carry some CD14.
* Backgating no longer raises the CD19 threshold of human panels, which had let B cells with little
  CD19 into the dendritic cells. It can still lower it.
* Backgating no longer raises the CD14 threshold of human panels either. Monocytes share the other markers
  of conventional dendritic cells, and could pull it up until most of them were gated as dendritic cells.
* A sloped threshold is lowered beside the cells negative for both markers to the tail of their main peak. It
  was measured from a small peak of dimmer cells where there was one, and could then fall into the negative
  cells: the CD16 threshold of human monocytes did so in some samples.
* CD56 of human dendritic cells is cut at the robust tail of the B cells, which lack it, where the cut made
  on the dendritic cells themselves falls below the middle of the B cells. Models trained on few samples
  could lose nearly all dendritic cells there.
* Neutrophils, which carry CD16, are taken out of the human CD14+CD16+ and CD16 monocytes by a cut on
  CD15, at the robust tail of the CD14+CD16- monocytes, or on CD66b. Panels with neither marker are gated
  as before.
* Backgating checks the singlet gate of human panels with CD14+ and CD16+ monocytes and with CD66b+
  or CD15+ granulocytes. The gate is widened when one of them loses 3 percentage points more of its
  cells than the lymphocytes do. Before, a loss 10 points above the median cell type was needed.
* Invariant natural killer T cells of human panels (TCR Va24) are cut at the gap below them, looked
  for beyond the edge of the other T cells. The threshold before let in many of those.

## Fixed

* A gate for the cells on both sides of one threshold, such as CD4 Tconv and CD4 Treg on Foxp3,
  keeps its mixture where the cells have more background than all others but still fall into two
  groups. They were taken for mostly positive cells before, and nearly all CD4 T cells became Treg
  in panels with a high Foxp3 background. Train such models again.
* Parts of a cell type, such as the PD-1+ cells among central memory T cells, no longer move the
  gates above them. With such populations in the plan, CCR7 could be cut so low or so high that
  hardly any effector memory, or naive, T cells were left, mostly in models trained on few samples.
  The gates of the cell types are now the same with and without them. Build and train such models
  again.
* CD38 on human T cells has one threshold for all CD4 and CD8 T cells, a mixture on the central and
  effector memory CD4 T cells. CD8 T cells took it from naive CD8 T cells before. Many of these carry
  CD38, and in some donors the threshold lay above nearly all T cells. This needs the memory CD4 T
  cells among the populations of the model. Build and train such models again.
* HLA-DR on T cells is cut at the 99.5th percentile of the naive T cells at most. Where the
  background was wide, the robust tail of the naive cells could lie above all T cells. Build and
  train such models again.
* The viability gate no longer runs past a small population of dead cells. In samples with a few
  percent of dead cells the threshold could fall beyond them, and dead cells counted among the
  populations below could move it further up. It now stops at the low point between the living and
  the dead cells, for human and mouse models. Build and train such models again.
* Converting a FlowJo gate that leans and dips below zero, such as CD19+CD20+ B cells, no longer
  selects the cells on the other side. The side came from the lowest corner of the shape. Where
  the shape reaches zero or below, it now comes from the cells inside it. Gates converted before
  stay as they are: convert them again to correct them.
* A marker name with a slash is read in a population name: "F4/80+" works like "F480+", also right
  after another marker ("CD11b+F4/80-").

# AutoGating 0.5.3

## New

* Gates can be trained in each batch in one run. `define.gates.by.batch()` calculates every gate
  once per batch of the experiment file (`batch` column), and `run.autogating()` gates each sample
  with the gates of its batch. `compare.batch.gates()` lists how far each threshold moved. A gate
  named in `keep` stays that of all batches. In the app: the Batches card on the Train page.
* FMO and unstimulated files can be marked in the experiment file (`control` column, with the
  markers they are negative for). They take no part in the training or the results.
  `check.controls()` and every run count their cells above each gate and flag a high background.
  `thresholds.from.controls()` sets the threshold of the gates you name from the control.
* Combinations of markers, such as IFNg, IL-2 and TNF on CD8 T cells, can be counted in every
  sample: `add.combinations()`, `combination.statistics()` and `combination.figure()`.
* `auto.transform()` now fits the scales on gated cells. It calculates the scatter gates, fits
  the viability dye on the cells they leave, calculates the viability gate, and fits every other
  channel on the viable cells. Before, every event was used unless you passed `events`, and dead
  cells and debris far below zero squashed some channels. A message names the population used.
  Give `model` to use the gates of your own model, or `events = TRUE` for the old behaviour.
  Scales, and thresholds trained on them, differ from those of earlier versions.
* A channel named Viability or Live/Dead counts as the viability dye when the name of the dye is
  not known, so the viable cells are found as the anchor population in such panels too.
* `auto.transform( rule = "robust" )` takes the width of each scale from the negative cells nearest
  zero, so dead cells and debris among the events no longer squash a channel. With
  `zero.position = 0.2`, zero also sits at the same place on every channel, which makes scales from
  different instruments comparable. The default rule is unchanged.
* Time QC points out samples in which the signal jumps through much of the file, which it keeps
  because the jumps look usual for that file. `review.time.qc()` draws them with a proposed
  second cut and asks about each one. Only the cuts you approve, listed in
  `ap$time.qc.second.cut`, are made. `sample.qc()` flags the samples as `time.qc.review`.
  In the app, the review is on the Data page.
* The sign between the markers of a channel that carries several can be chosen. "_" (CD4_IgM)
  stays the default. In a script, set `stacked.separator = "/"` in `get.autogating.param()`
  and give `fcs.setup$fcs.channel.map` to the functions that work from marker names. In the
  app, it is **Stacked markers written with** on the Setup page. `stacked.markers()` reads a list
  of antigens. Names that contain the sign, such as PD-1 and F4/80, stay whole.
* CD44 against CD62L on mouse T cells has a rule of its own in gates built from marker names.
  CD62L is cut first, and CD44 is then calculated on the CD62L+ cells: the upper edge of the
  naive cells where nearly all are naive (lymphoid organs of young mice), and the crossing of two
  components where many are central or virtual memory cells (old mice, CD8 T cells). With too few
  CD62L+ cells it is the blend of all cells, with a note. CD4 and CD8 T cells have their own
  thresholds, and the gates below them, such as Tregs, copy these. Use it in your own gates with
  `mixture.cut.x = "naive"` and `within.x = "+"`; the calculation is `threshold.naive()`.
  Models built before keep their thresholds until they are built again.
* Activation markers on T cells, such as PD-1, ICOS and CD69, take their thresholds from naive T
  cells in gates built from marker names, for mouse and human panels. Naive cells are largely
  negative for them. Their robust tail is calculated once for CD4 and once for CD8 and copied to
  every subset (central and effector memory, resident, regulatory), so subsets can be compared
  directly. Where naive cells carry the marker themselves (CD103 on mouse CD8 T cells), the
  threshold of the other lineage is used. With fewer than 100 naive cells, as in gut alone,
  thresholds are calculated as before, with a note. This needs the naive cells among the populations
  of the model. Markers that naive cells carry (CD127, CD27, CD28), markers with a rule of their own
  and manual thresholds are left as they were. Train batches with a different background separately,
  with `define.gates.by.batch()`. Models built before keep their thresholds until they are built
  again.
* New algorithm `upper_edge` for a population that hardly carries a marker and is the source for the
  threshold of others. The calculation is `threshold.upper.edge()`.

## Changed

* The Cells gate of mouse panels without a myeloid marker is drawn from landmarks too. The viable
  cells without a lymphocyte marker stand in for the myeloid cells. It was a rectangle before.
* The axes of gate figures start at the lower end of each channel's scale, or a little below it
  where many events lie there. They started at a fixed raw value before, which stretched
  channels with a narrow scale.
* Thresholds of gates on two markers now bend where they stayed straight before. A sloped threshold
  followed the edge of the negative cells, and fell back to a straight line where the cells
  positive for the other marker showed none, as with CD4 and CD8. It now follows the gap between
  the populations there: the path with the fewest cells near the straight threshold, which it
  matches in height on average. CD44 and CD62L always follow the gap; CD44 stays as calculated on
  the CD62L+ side and bends on the other. In your own gates, use
  `slope.negatives = "gap"`; the calculation is `least.density.path()`. Gates built before keep their
  setting, but those with `slope.negatives = "auto"` bend when they are trained again.
* Each side of the other marker has a cut of its own, except in CD44 and CD62L gates. Both markers
  are first cut on all cells. Beside the cells negative for the other marker there is no spillover
  spread, so the threshold there is the tail of the cells negative for both, such as the CD4- CD8- T
  cells. A curve joins it to the higher threshold on the positive side. Where
  backgating moves such a threshold up, the lower side moves first.
* The Cells gate of human panels without CD3 or CD14 is drawn from landmarks too, with the lymphocyte
  markers there are. Without CD14, the viable cells without any marker stand in for the
  monocytes. Only panels without a lymphocyte marker get a rectangle now. The gating plan says
  so, and training names every Cells gate that became a rectangle, with the reason.
* The licence is now the GNU Affero General Public License, version 3 or later, the same as that of
  AutoSpectral, which the package uses. Versions up to 0.5.2 stay under the MIT licence.
* Three thresholds of gates built from marker names. Models built before keep their
  thresholds until they are built again.
    * A threshold borrowed from other lymphocytes is compared with the cells it divides. If
      they form two groups and the threshold lies above the middle of the brighter one, it is
      calculated on the cells themselves. This happened to CD27 on B cells, borrowed from NK
      cells, and left almost no memory B cells.
    * Human basophils are gated after NK cells are taken out when CD123 shares a dye with an
      NK cell marker, such as T-bet. Their CD123 threshold comes from dendritic cells, where
      plasmacytoid cells are the bright group.
    * Human cDC1 are the few cells brightest for CD141: the threshold is the dip below them,
      where there is one.

## Fixed

* `remap.model()` no longer stops with an error at a sloped threshold whose last points lie far
  beyond the scale.
* Marker rules that name no population to calculate on (CD123, TCRgd in mice) no longer take
  one whose cell type was not recognised.
* Time QC (`ap$time.qc`) no longer removes most of a steady acquisition when the cytometer
  records time in coarse steps, such as 10 ms. Rounding of the time stamps was taken for an
  uneven flow. Differences in flow rate that two steps of the clock explain are now ignored.

# AutoGating 0.5.2

## New

* `citation( "AutoGating" )` gives the reference for the package. GitHub and Zenodo read the
  same details from `CITATION.cff`.
* The scripts of the paper are in `scripts/paper`: Figures 1 to 3, the HPAP benchmark and the
  reproducibility test on mouse spleens.

## Changed

* Backgating no longer moves a gate for cells told only by a missing marker. In a panel
  without CD8, CD8 T cells can be named as the CD4- T cells (`gate_markers` "CD4-" in a gating
  plan). Found again without CD3, these also include B cells, and the CD3 threshold could move
  down to take them in. Such a cell type, and the populations below it, now count for a gate
  above it only if a marker between the two is positive on them. Models built before keep the
  old behaviour until they are built again.

# AutoGating 0.5.1

## New

* One setting for how strict the tail thresholds of a whole model are:
  `set.tail.fraction()`, and "Tail strictness" on the Train page of the app, with 0.01%
  (the default, as before), 0.1%, 1% and 5%. Gates with a tail fraction of their own keep it.
  `gate.tail.fractions()` and the gate lists of the app show the value each gate uses. The
  setting is saved in the `.agmodel` file.
* The variance table of the app's Results page is now called "ANOVA: what explains the
  variation" and is beside "Counts too".
* A documentation website, with a guide to the app, worked examples of each gate type,
  advice on training samples and batches, the statistics, and a page on the maths.
* `define.gates()` and the app flag a gate as "one-sided" when less than 0.1% of its parent's
  cells lie on one side of a calculated threshold, which can mean that the threshold missed
  its population. The gate itself is not changed.
* `sample.features()` is exported: it makes the features that `group.prediction()` and
  `immune.age.model()` take.
* Thresholds are borrowed between T, B and NK cells. Where a threshold on one of them
  would have been calculated on a larger population above it, or no negative cells were
  expected at all, it is now taken from the one of the other two with the fewest cells
  expected to be positive. BTLA on T and B cells is one case: it is cut on NK cells.
* Activation marker thresholds on MAIT cells come from the CD4 Tconv cells. MAIT cells vary
  much between donors, so a threshold calculated on them moved with the donors in the
  training data. A gate with one marker now copies the gate for the same marker on CD4 Tconv,
  or is calculated on those cells when they have no such gate. Without CD4 Tconv cells in the
  model, the population above is used. Thresholds that were already taken from a larger
  population stay as they are.
* The cells can overrule the expected expression. When a gate is trained, AutoGating checks
  whether the population is mostly positive, has two parts or is nearly negative for the
  marker, and changes a threshold method that does not fit: the anchor's tail, the blend or
  the robust tail. IL-4 on CD8 T cells is one case: the mixture had divided the negative
  cells. In a gate that keeps one side of a second marker, the cells on that side are checked
  as well. `population.shape()` gives the answer for any population. Thresholds and
  algorithms set by hand are not changed.
* `marker.expression()` has percentages for 55 more human markers, among them BTLA, CD2,
  CD40 and TIM-3, from antibodies counted by sequencing (BD AbSeq and CITE-seq). They are
  used only for markers without flow cytometry data. Estimates under 10% count as unknown.
* `marker.expression()` has percentages on T, B and NK cells from a LEGENDScreen data set
  (Amir et al. 2019) for 22 more human markers, among them CD7, CD11a, CD18 and CD44, and
  uses them instead of CITE-seq for 29 others. They too are used only for markers without
  flow cytometry data.
* CD39 is expected on most B cells and monocytes, and CCR6 on most B cells, as in public
  CITE-seq and AbSeq data. The flow cytometry panels behind the table had shown them on few
  cells, so the CD39 threshold on monocytes could end above all of them.

## Faster

* Converting a FlowJo workspace and training a model are two to four times faster than
  before, with identical results. The densities, mixtures and spreads that are asked for
  again on the same cells are stored instead of calculated again.
* Making gates for a panel with no channel named as viability no longer takes many minutes.
  The search for a viability dye among the channels is done once per name.

## Fixes

* The app fits the scale of each channel to its events when it loads an experiment
  (`auto.transform()`), unless a transformation CSV is given. Before, every channel had the same
  linear width, which was too wide for many of them. Transforms has a button that fits
  the scales again.
* Figures show the whole negative population of channels with widely spread negative cells,
  such as CD3 and CD16 in OMIP-069. The cells below the axis were piled up on its left edge.
* `write.population.figure()` and Save image in the app write pdf and svg files on a Mac
  without XQuartz too. Svg files are now made with the svglite package.
* Two populations with the same label, such as PD1+ on two cell types, are no longer drawn
  as one bar in the figures of the prediction and the age model.
* The legend of the enrichment dot plot is no longer cut off when few immune states are
  tested, nor that of the effect map when few results are significant.
* CD56bright NK cells are cut level on the CD16- side, at the mixture threshold between CD56dim
  and CD56bright cells. The line used to fall towards low CD16, down to the threshold that
  parts NK cells from CD56- cells, and took in dim cells there. It still rises over the CD16+ cells.
* CXCR5 and PD-1 thresholds of human Tfh and Tfr cells come from the blend on the CD4 Tconv
  cells. CXCR5 was cut at the background of NK cells and PD-1 by a tail, both above nearly
  all positive cells of a blood sample. Models made before have to be built again for both changes.

# AutoGating 0.5.0

## New

* Human plasmablasts are gated with an ellipse on CD27 and CD38 where they lie apart
  from the other B cells, and by the two thresholds elsewhere. A mixture on the CD27+
  B cells gives the ellipse; it is used when at least 40% of the cells inside belong to
  the population and the cells are less dense at its lower edge than in its centre
  (`ag.bright.outline`). This is decided once, on all training samples together. CD20 is still cut where it is stained; without it,
  the second cut on CD38 is left out for the ellipse. The ellipse is stored in the model
  (`outlines`, tissue "all") and holds for every tissue, blood included.
* Mouse panels in `build.gating.model( species = "mouse" )`:
  * The Cells gate is drawn from landmarks: a lymphoid marker (CD4, else CD3, CD19,
    B220 or CD8) and a myeloid one (CD11b, else Gr-1, Ly6G, Ly6C or F4/80). Small dying
    T cells are always left out, at the dip in forward scatter below the T cells of full size.
  * CD45 is cut by a mixture, or below all cells where hardly any is negative, as in
    spleen, lymph node and blood.
  * CD45.1 and CD45.2 separate the genotypes: a gate on one marker, or on both where both
    are stained. The threshold is set once, on all leukocytes, and copied to every cell type,
    where it is the last gate.
  * Injected CD45 (also named ivCD45 or injCD45) is gated in the same way, by a mixture
    of three components of which only the uppermost is positive.
  * T cells are gated in two steps: by CD3 and CD19, and then by a limit on side scatter
    (algorithm "lymphocytes"), four spreads above the peak of the T cells. It keeps large
    autofluorescent cells of tissues such as lung and skin out of the T cells.
  * Macrophages of tissues, which carry less CD45 than other leukocytes, are kept in the
    CD45 gate: its threshold is lower for cells positive for CD11b (else CD64 or F4/80).
    They are offered as "CD45low macrophage" with any panel that has these markers.
  * Where these cells form a population of their own (brain, liver, skin), they are gated
    with an ellipse on CD11b and CD45 instead of the two thresholds. Its shape is held near
    a common one and its centre is found in each tissue; other tissues keep the thresholds.
    `ag.outline$width` (0.98), or `gate.param$outline.width` of a gate, sets how wide it
    is. A model stores one ellipse per tissue (`outlines` in the boundary entries); models
    without them are read and applied as before, and programs that do not know them use the
    thresholds, which are stored as well.
  * TCRgd on T cells is cut by a mixture of three components, above the two lower ones,
    which keeps dim alpha-beta T cells out of the gamma-delta T cells.
* Cell types that live in one tissue are offered for samples of that tissue only:
  `gateable.populations( tissue = "Brain" )`. Microglia, border-associated macrophages (BAM),
  disease-associated microglia (DAM), oligodendrocytes, astrocytes and sinusoidal
  endothelial cells of the liver (LSEC) have gating definitions for this
  (`inst/extdata/tissue_cell_types.csv`), as have human Langerhans cells. Human macrophages
  are offered for any tissue but blood. `detect.tissue()` reads the tissues from file names;
  the app takes them from there, and they can be changed on the Setup page.
  With several tissues in one model, such a population is left out of the samples whose
  names mention other tissues (`run.gating( tissue = )`), and the thresholds of its gate are
  calculated on the samples of its tissue.
* `detect.species()` scores a marker list from mouse (-1) to human (1). The app sets the
  species from it when an experiment is opened and shows the markers that decided; the
  species can still be changed, and the choice is kept for the same markers.
* `build.gating.model()` for human panels cuts gamma-delta T cells by a blend of tail and
  mixture instead of the tail alone, which lost them where TCRgd is dim, and places the
  tail closer to the negative cells (`tail.fraction` 0.01) in the gates of regulatory T
  cells, conventional CD8 T cells and natural killer cells (`ag.tail.fractions`).
* Backgating of a threshold on one marker that divides two named populations takes at most
  half of the cells beyond it, since no other marker shows whose cells they are.
* `backgate()` checks each gate with the populations found below it. A population
  is found again without the marker of the gate, which shows whether it runs on
  past the threshold; a threshold that cuts into a population is moved to the far
  edge of that population, but not into other cells, and the gates are trained and
  checked again. The moves are kept in the model (`gate.param` `threshold.shift.x`,
  `threshold.shift.y`) and added whenever the gate is calculated. Models from
  `build.gating.model()` are trained this way by `define.gates()` and in the app;
  set `metadata$backgating` to `FALSE` to train without. Models made from drawn
  gates are trained as before.
* Human CD45 is cut by a mixture where a viability gate lies above it, since debris and
  erythrocytes can outnumber the leukocytes.
* Human panels with CD15 or CD66b separate granulocytes (population "Non-granulocyte")
  before natural killer cells, dendritic cells, innate lymphoid cells, basophils and stem
  cells are gated. Monocytes, which are dim in CD15, are gated beside this step.
* Human plasmablasts are gated in two steps: CD27+ CD38+ B cells, and among them the
  cells without CD20 or, where CD20 is not stained, the brighter ones in CD38.
* Human stem cells and innate lymphoid cells get a second, lower cut on lineage markers
  first, at the upper end of cells that lack the marker (`clean` in `gate_markers`): CD3
  for both, CD14 and CD11c for stem cells. Stem cells are then the brighter CD34+ cells.
* Backgating returns a threshold to its own place where it would have to move by the
  largest allowed distance. The clean-up gates (viability, CD45) move by half of that
  at most (`ag.backgate$max.clean.up`) and stay there.
  It also returns there when it is pulled clearly one way and then clearly the other
  (`ag.backgate$both.ways`).
* Backgating checks the singlet gate too. When a cell type found by its markers loses clearly
  more cells there than the others (`ag.backgate$lost.singlets`), as monocytes can, the lower
  edge of the gate moves down, but not as far as the doublets.
* The viability threshold of human models from `build.gating.model()` follows the living cells along side
  scatter (SSC-A), because large and granular cells take up more of the dye. Without SSC-A
  it is straight.
* `build.gating.model()` has rules for single markers (`ag.marker.rules`): CCR7 on
  the CD45RA- (or CD45RO+) T cells, between its two lowest levels on CD4; CD45RA on CD8
  T cells between its two lowest levels; CD123 at the gap below basophils and
  plasmacytoid dendritic cells; CD1c with the negative cells of all dendritic cells;
  CD56 of NK cells and ILCs with the negative cells of all non-T non-B cells. Its
  singlet gate is `singlets_mixture`, which keeps large monocytes.
* The first gate of `build.gating.model()` is drawn from landmarks when CD3 and CD14
  are stained (algorithm "landmarks" of a gate on forward against side scatter).
  Viable, CD45+ cells positive for CD3, CD4, CD14, CD16 or CD56 are found without a scatter
  gate, and the gate is the outline of where they lie, so monocytes stay in and debris
  stays out. A second peak of small CD3+ cells is left out where dead cells are much
  more frequent at that size. New outline gates in the app start with it too.
* `build.gating.model( sample = "whole blood" )`, also a choice on the app's Setup page, draws
  the Cells gate of human samples for granulocytes too: CD16+ cells are kept when they are
  smaller than T cells, and granulocytes without a landmark marker get an outline of their own.

* The app has a new layout and eleven pages: Data, Transforms, Setup,
  Hierarchy, Train, Run, Results, Populations, Explore, Enrichment and Export. Setup makes gates in four ways: Auto
  (every population the panel can gate, and your own), Draw (polygons, rectangles and
  quadrants), Convert (a FlowJo workspace) and Load (an `.agmodel` file, with its
  channels matched to the panel). Drawn and imported gates are shown beside the
  calculated gate proposed for each. Data starts from a folder of FCS files, Run
  gates every sample in a separate R process that goes on when the app is closed,
  and Results shows the tables and compares groups. The app now also needs shinyjs,
  callr and ps, and no longer bslib.
* `drawn.gates()` turns drawn polygons, rectangles and quadrants into gate
  definitions, joining shapes that are sides or quadrants of one gate.
* `gate.stability()`: how far each gate moves when it is trained on other
  donors, as the overlap of the cells selected by gates trained on two halves
  of the training donors. `define.gates()` runs it after training
  (`stability.splits` in `get.autogating.param()`, 0 to skip), names the gates
  that depend on the donors and flags them "unstable" in the training summary.
* Two threshold algorithms. `robust_tail` takes the width of the negative
  population from all of its lower side by robust regression, so outliers
  hardly move it. `blend` is a weighted mean of `robust_tail` and a 2-component
  mixture, nearer to the mixture the better its components separate; new
  gates start with it. Existing gates keep their algorithm, and `tail` is
  unchanged.
* `positive_tail`, the lower edge of the positive population, for a marker that
  nearly all cells carry. `recommend.algorithm()` chooses it from 90% expected
  positive cells, and `convert.imported.gates()` (new argument `species`) no
  longer uses `tail` where most cells of the parent are expected to be positive.
* `convert.imported.gates()` places more thresholds where they were drawn. A marker
  that most of the parent carries is replicated from a population above that has
  negative cells, also in gates with two markers. CCR7 on CD4 T
  cells is calculated on the CD45RA- cells (`gate.param` `within.x`, `within.y`: one
  threshold on the cells on one side of the other). A 3-component mixture is
  tried on markers with three levels in the expression table (CD56, CD16) or with two
  different edges drawn on the population or below it. Gates on two markers get
  sloped thresholds unless straight ones fit the drawn gate clearly better. A
  marker positive on under 10% of the parent takes `tail` or `blend`. `robust_tail`
  replaces `tail` where outliers below the negatives push `tail` far up, unless
  `tail` fits the drawn gate clearly better. A shape drawn around the
  double negatives keeps its three quadrants, a marker that a gate does not use is
  left out, and monocytes drawn on scatter become a mixture on side scatter.
* The Treg gate, FOXP3 against CD127, gets a boundary calculated on the CD127- and
  the CD127+ cells separately (`gate.param` `slope.negatives = "split"`): a mixture on
  the CD127- cells and the robust tail of the CD127+ cells, joined by a line that
  falls gently towards the FOXP3 background one level up on the CD127- side and
  levels off on the CD127+ side. So do CD56 against CD16 on NK cells, CD3 against
  CD27 on B cells, and CD123 against CD45 (with `blend` for the mixture, and without
  a threshold on CD45). `convert.imported.gates()` and `build.gating.model()`
  use it for these pairs of markers. In the app it is "Each side of the other marker" in
  the gate editor, for any gate with two markers. IL-7R and IL-7Ra are read as CD127.
* Every other gate on two markers now gets the same kind of sloped boundary by default
  (`slope.negatives = "auto"`), in `build.gating.model()` and
  `convert.imported.gates()`. A threshold stays straight where the cells positive for
  the other marker do not show the negatives (two markers of the same cells, such as
  CD19 and CD20), where the negatives reach no higher there, and for IgD against
  CD27, CD38 against CD24 and CD21 against CD27. In the app it is "Each side, where both show the negatives".
* In these gates, the threshold of a marker that most cells of the parent carry (CD127
  on CD4 T cells) is taken from the populations above, which have more negative cells.
  It is calculated on all viable leukocytes, a mixture with two components, and pulled
  towards the negatives of each population on the way down, by their number. It is used
  only where no more of the gated cells lie on it than on the threshold calculated from
  the population itself, and no population of its own lies between the two. Mixtures with
  three components (CD45RA on CD8 T cells) keep their own threshold. The message of the
  gate in the training summary says when it was used.
* A threshold switched to "replicate" in the gate editor starts from a mixture with two
  components.
* Human NK cells are gated in two steps when CD161 and CD16 are stained: CD161 against
  CD56, keeping the cells positive for either, then CD16 against CD56, which leaves the
  CD16- CD56- cells (ILCs) out. CD16+ cells without CD56 and CD161 stay out of the NK gate,
  and NK cells with little CD56 stay in. Without CD161 the gate is CD56+ CD14-, as before.
* A split boundary no longer has a step at the other marker's zero when the cells
  below the split lie at zero themselves (CD56 against CD16).
* `import.transform()` puts the events on the display scales stored in a FlowJo
  workspace (`.wsp`, `.wspt`) or a SpectroFlo experiment or worksheet (`.Expt`,
  `.WTML`); `read.display.scales()` reads them. The file can also be given as
  `transformation.filename`. In the app, the Transforms page takes the scales of
  such a file, and Convert uses those of the workspace unless told not to.
* `recommend.algorithm()` chooses the algorithm of each threshold, and the
  population it is calculated on, from the expected expression of the marker
  instead of from a mixture fit to the data. It takes the model's gate
  definitions and channel map and returns the changed definition with the
  reasons. `marker.expression()` is the table behind it: percentage positive,
  density peaks and brightness by cell type and marker, from human blood, spleen
  and lymph node panels. `population.cell.types()` shows which populations of a
  model are recognised by name. In the app, "Recommend algorithm" fills in the
  form.
* Gating models without drawn gates. `gateable.populations()` lists the cell
  types that a panel can gate, `plan.populations()` makes a gating plan for the
  chosen ones and every population they are gated from, and
  `build.gating.model()` turns the plan into gates with their algorithms.
  `plan.hierarchy()` makes the plan from population names in a hierarchy of your
  own and `plan.flowjo.hierarchy()` from the names in a FlowJo workspace. A plan
  is a data frame that can be edited; names that are not understood stay in it
  with a note. In the app, use Auto on the Setup page, or Convert with "The names
  and their hierarchy" for a FlowJo workspace.
* `immune.state.enrichment()`: which immune states, such as CD8 T-cell exhaustion,
  differ between groups of samples. It is Honeychrome's Flow Set Enrichment
  Analysis: gene set enrichment analysis with lists of cell types and markers in
  place of gene sets, tested by permuting the sample labels. It needs 30 samples
  in the two groups compared and 10 in each. `enrichment.library()` holds the
  states for human and for mouse, a draft shared with Honeychrome, and reads your
  own; `match.immune.states()` shows what each row is matched to. In the app, use
  the Enrichment page.
* Populations page in the app: choose a population from the list, or click it in a
  results table, volcano plot or effect map, and see where it is gated in the pooled
  events of each group, its frequency in every sample as violin plots with the test
  result, and the medians of its markers. The figures save as PNG, PDF or SVG.
  Runs keep up to 20,000 events of each sample for this (`display.events` in
  `get.autogating.param()`, 0 for none); gate the samples again to see the biplots
  of an older run.
* `trend.statistics()`: how frequencies, counts and marker medians change with a
  number such as age or time, as a straight line or a smooth curve, over all samples
  or for each group, with a test of whether the groups change differently.
  Populations that change alike can be put into patterns.
* `differential.statistics()` can also compare cell counts relative to an anchor
  population (`run.counts`), with limma or with edgeR's quasi-likelihood test, set
  the smallest difference that matters, and list how much of the variation between
  samples each known factor accounts for (`run.variance`).
* `trend.enrichment()`: which immune states follow a number.
* `state.coherence()`: whether the features of an immune state rise and fall
  together across samples, whether that differs between groups, and which states are
  correlated.
* `sample.pca()`, `group.prediction()` and `immune.age.model()`: a map of the samples
  by principal components, how well the populations predict the group (lasso and
  random forest, tested on samples held out) with the shortest list of populations
  that does so, and an age predicted from the populations. In the app, use the
  Explore page.
* `write.result.report()`: the results of a run in one HTML file, which prints to
  PDF. In the app, use the Export page.
* Mouse as well as human: these functions take `species = "mouse"`. The cell type
  database has gating definitions for both, and `marker.expression()` has mouse
  levels for T cell markers from blood, spleen and lymph nodes. In the
  app, choose the species at the top of Auto on the Setup page.
* The gate editor sets the number of populations in a mixture and its cut.
* Tail thresholds of populations with fewer than 1,000 pooled training events
  (`borrow.below` in `get.autogating.param()`, 0 to switch off) are calculated
  on the nearest population above them with at least 10,000 events. The gating
  status names the population used. A gate without such a population above it is
  trained on its own events and flagged "few events". A `robust_tail` threshold
  is also taken from a population above when most of the parent's cells are
  positive, so that their peak would be taken for the negative one.
* Gates that take their cells or their threshold from a gate flagged "unstable"
  or "few events" are flagged "upstream", with the name of the flagged gate.
* The experiment file can have `donor` and `batch` columns
  (`create.experiment.file( ..., donor.col, batch.col )`).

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
* Sloped thresholds are traced differently: in each slice of the other marker, the
  robust tail of the negatives there, instead of the mirror image of their lower
  edge about one peak. The line now rises where the negatives shift up as a whole
  (FoxP3 along CD127) and never falls towards the bright end of the other marker.
  Models with sloped thresholds have to be trained again to use it.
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
