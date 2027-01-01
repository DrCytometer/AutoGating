# 03 Input Files and Scales

AutoGating needs three things: the FCS files, a list of the channels
(the panel) and a list of the samples (the experiment file). Two more
are optional: a compensation matrix and a file with display scales. In
the app you fill in the same tables on the Data page.

## FCS files

The files must be **compensated or unmixed**.

- **Spectral data**: unmix first, in
  [AutoSpectral](https://drcytometer.github.io/AutoSpectral/),
  Honeychrome or the instrument software. Export unmixed FCS files.
- **Conventional data**: either export compensated files, or give the
  spillover matrix as `compensation.filename`. The CSV has one row per
  fluorochrome and one column per detector, with 1 on the diagonal, as
  FlowJo and FACSDiva export it.
  [AutoSpill](https://doi.org/10.1038/s41467-021-23126-8) (Roca et
  al. 2021) is a good way to calculate one.

No gating method can repair poor unmixing. If a population leans or fans
out against a marker it should not express, look at the single-colour
controls first.

## The panel

[`create.panel.file()`](https://drcytometer.github.io/AutoGating/reference/create.panel.file.md)
drafts the panel from one FCS file:

\
[`create.panel.file`](https://drcytometer.github.io/AutoGating/reference/create.panel.file.md)`(`` ``"fcs/S01.fcs"``, filename ``=`` ``"panel"`` ``)`

It is a CSV with three columns:

| Column    | Contents                                        | Example    |
|-----------|-------------------------------------------------|------------|
| `dye`     | The channel name in the FCS file                | `BUV496-A` |
| `antigen` | The marker, used for gating and in every result | `CD3`      |
| `type`    | `scatter`, `time`, `lineage` or `activation`    | `lineage`  |

Check the draft before you use it:

- **Give each marker a name that is recognised.** Making gates from
  population names depends on it. Common spellings work (`HLADR`,
  `HLA-DR`), but a channel without a marker name does not.
- **Name every marker of a channel that carries several**, such as CD4
  on T cells and IgM on B cells: `CD4_IgM`. If you write another sign
  between them, set it: `stacked.separator = "/"` in
  [`get.autogating.param()`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)
  for `CD4/IgM`, or **Stacked markers written with** on the Setup page
  of the app. Names with the sign inside them, such as `F4/80` or
  `PD-1`, stay whole. In a script, give `fcs.setup$fcs.channel.map` to
  the functions that make gates from names.
- **Name the viability dye** with a word such as `Live_Dead` or
  `Viability`, or leave the name of the dye.
- **Remove channels you do not gate**, such as an event number or
  autofluorescence.
- **Keep FSC-A, FSC-H and SSC-A.** The singlet gate uses the area and
  height of the forward scatter.

`lineage` and `activation` are treated the same way in gating. Both are
shown on a logicle axis and reported as medians. Scatter channels get a
linear axis.

## The experiment file

\
[`create.experiment.file`](https://drcytometer.github.io/AutoGating/reference/create.experiment.file.md)`(`` ``metadata``, fcs.dir ``=`` ``"fcs"``, filename ``=`` ``"experiment.csv"``,`\
`                        sample.col ``=`` ``"Sample"``, donor.col ``=`` ``"Donor"``, batch.col ``=`` ``"Batch"`` ``)`

| Column | Needed | Contents |
|----|----|----|
| `filename` | yes | File name, relative to `data.dir` |
| `sample` | yes | Unique sample name |
| `gate.calculation` | yes | `TRUE` for samples used to train the gates. If none is marked, all are used. |
| `donor` | recommended | The person or animal the sample came from |
| `batch` | recommended | Staining or acquisition batch. [`define.gates.by.batch()`](https://drcytometer.github.io/AutoGating/reference/define.gates.by.batch.md) trains the gates once in each |
| `control` | optional | For FMO and unstimulated files: the markers the file is negative for, separated by `;`. Empty for all other samples |

Fill in `donor` whenever a donor gave more than one sample. The
stability test divides the training samples by donor. If it does not
know that two samples are from the same person, the gates look more
stable than they are.

A file with an entry in `control` takes no part in the training or the
results. It is used to check the gates on the markers named there
([Checking the
Gates](https://drcytometer.github.io/AutoGating/articles/08_Checking_the_gates.md)):

    filename,sample,gate.calculation,donor,batch,control
    S01.fcs,S01,TRUE,D1,batch1,
    FMO_CD39.fcs,FMO CD39,FALSE,D1,batch1,CD39
    unstimulated.fcs,Unstimulated,FALSE,D1,batch1,IFNg;IL-2;TNF

Leave `control` empty for unstimulated samples that you want to
**compare** with stimulated ones. They are then ordinary samples of
another group.

## Display scales

Thresholds are calculated on the scale you see in the plots, not on the
raw numbers. The scale is the logicle, which is close to linear around
zero and logarithmic for bright cells (Parks et al. 2006). Its most
important setting is the width of the linear part. If it is too narrow,
the negative cells split into two false peaks. If it is too wide, dim
positive cells disappear into the negative ones. Both mislead the
threshold calculation.

There are three ways to set the scales. We recommend them in this order:

1.  **Take them from a file that someone has looked at**: a FlowJo
    workspace, or a SpectroFlo experiment or worksheet.
2.  **Fit them to the data** with
    [`auto.transform()`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md).
    It gates on scatter first, scales the viability dye, gates the
    viable cells and fits every other channel on them, because dead
    cells and debris spread far below zero and make the linear part too
    wide. The app does this when it loads an experiment without a
    transformation CSV.
3.  **Set them by hand** on the Transforms page of the app, where you
    see the effect on any population.

\
`fcs.setup`` ``<-`` `[`import.transform`](https://drcytometer.github.io/AutoGating/reference/import.transform.md)`(`` ``fcs.setup``, ``"template.wsp"`` ``)`\
`fcs.setup`` ``<-`` `[`auto.transform`](https://drcytometer.github.io/AutoGating/reference/auto.transform.md)`(`` ``fcs.setup``, channels ``=`` `[`c`](https://rdrr.io/r/base/c.html)`(`` ``"CD25"``, ``"CD127"`` ``)`` ``)`

![The Transforms page of the app shows each channel on its current
scale, here with the scales read from the SpectroFlo experiment that
comes with OMIP-069 version 2.](figures/App/transforms.png)

The Transforms page of the app shows each channel on its current scale,
here with the scales read from the SpectroFlo experiment that comes with
OMIP-069 version 2.

A channel has the wrong scale when:

- the negative cells form two peaks on either side of zero (the linear
  part is too narrow);
- many cells pile up on the left edge of the plot;
- a population you know is there looks like a shoulder of the negative
  cells.

If you change a scale after training, the thresholds are converted so
that they stay at the same raw intensity. Train again to calculate them
on the new scale.

### Instruments with other ranges

Some instruments write numbers far above the usual top of 262,144. If a
scatter plot looks empty, all cells sit on one edge, or training stops
at the first gates with “too few events to calculate”, set the top of
the scale and of the figures:

\
`ap``$``transform.defaults``$``scatter``$``scale.t``      ``<-`` ``2e7`\
`ap``$``transform.defaults``$``fluorescence``$``scale.t`` ``<-`` ``1e6`\
`ap``$``figure.limits`` ``<-`` `[`list`](https://rdrr.io/r/base/list.html)`(`` scatter.min ``=`` ``0``, scatter.max ``=`` ``2e7``, expr.min ``=`` ``-``2000``, expr.max ``=`` ``1e6`` ``)`

Do this before
[`setup.autogating()`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md).

Sometimes the channels differ among themselves. In the OMIP-102 files,
recorded on a BD FACSDiscover S8, the forward scatter area goes up to 20
million and its height only to 20,000. One value cannot fit both, and
the singlet gate then fails. List such channels in a small file,
`transformation.csv`:

    dye,scale.t
    FSC-A,2e7
    FSC-H,20000
    FSC-W,4096
    SSC (Violet)-H,65536
    SSC (Violet)-W,4096

and name it in the parameters. Channels that are not listed keep the
values set above:

\
`ap`` ``<-`` `[`get.autogating.param`](https://drcytometer.github.io/AutoGating/reference/get.autogating.param.md)`(`\
`    cytometer               ``=`` ``"symphony"``,`\
`    data.dir                ``=`` ``"fcs"``,`\
`    panel.filename          ``=`` ``"panel.csv"``,`\
`    experiment.filename     ``=`` ``"experiment.csv"``,`\
`    transformation.filename ``=`` ``"transformation.csv"`\
`)`

To find the right values, look at the largest value of each scatter
channel in FlowJo.

## Removing disturbed events

With `time.qc = TRUE`, events recorded during a clog, a bubble or a jump
in signal are removed from each sample before gating. The method follows
the ideas of PeacoQC (Emmaneel et al. 2022) and flowAI (Monaco et
al. 2016) in a simplified form. A slow, lasting change in the flow rate
is accepted. Leave it off if you have already cleaned the files.

When the signal jumps through much of a file, the jumps look usual for
that file and are kept.
[`review.time.qc()`](https://drcytometer.github.io/AutoGating/reference/review.time.qc.md)
draws these samples with a proposed second cut and asks about each one.
Only the cuts you approve are made. In the app, the review is on the
Data page. In a script:

\
`review`` ``<-`` `[`review.time.qc`](https://drcytometer.github.io/AutoGating/reference/review.time.qc.md)`(`` ``fcs.setup``, ``ap`` ``)`\
`ap``$``time.qc.second.cut`` ``<-`` ``review``$``sample``[`` ``review``$``approved`` `[`%in%`](https://rdrr.io/r/base/match.html)` ``TRUE`` ``]`\
`fcs.setup`` ``<-`` `[`setup.autogating`](https://drcytometer.github.io/AutoGating/reference/setup.autogating.md)`(`` ``ap`` ``)`

## References

- Emmaneel A, et al. (2022). PeacoQC: Peak-based selection of high
  quality cytometry data. *Cytometry A* 101:325-338.
  [doi:10.1002/cyto.a.24501](https://doi.org/10.1002/cyto.a.24501)
- Monaco G, et al. (2016). flowAI: automatic and interactive anomaly
  discerning tools for flow cytometry data. *Bioinformatics*
  32:2473-2480.
  [doi:10.1093/bioinformatics/btw191](https://doi.org/10.1093/bioinformatics/btw191)
- Parks DR, Roederer M, Moore WA (2006). A new “Logicle” display method
  avoids deceptive effects of logarithmic scaling for low signals and
  compensated data. *Cytometry A* 69:541-551.
  [doi:10.1002/cyto.a.20258](https://doi.org/10.1002/cyto.a.20258)
- Roca CP, et al. (2021). AutoSpill is a principled framework that
  simplifies the analysis of multichromatic flow cytometry data. *Nature
  Communications* 12:2890.
  [doi:10.1038/s41467-021-23126-8](https://doi.org/10.1038/s41467-021-23126-8)
