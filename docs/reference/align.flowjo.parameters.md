# Align FlowJo Parameters

Proposes a panel channel (antigen) for each FlowJo parameter, in this
order:

1.  the same name after removing the matrix prefix (e.g. `"Comp-"`),
    against the panel dyes and antigens ("name");

2.  the same fluorophore on an area parameter ("fluorophore"); the
    FlowJo \$PnS label is checked against the channel's antigen and a
    disagreement is reported ("fluorophore_label_differs");

3.  the \$PnS label against the antigens, marker by marker for combined
    labels such as `"CD4_IgM"` ("antigen");

4.  the closest dye name ("fuzzy").

Fluorescence height and width parameters are not matched. Matches other
than "name" and "fluorophore" should be checked.

## Usage

``` r
align.flowjo.parameters(params, labels, exp, affixes = NULL)
```

## Arguments

- params:

  FlowJo parameter names.

- labels:

  Named character vector \$PnN -\> \$PnS.

- exp:

  Experiment channels (see `fj.experiment`).

- affixes:

  Matrix prefixes and suffixes of the workspace.

## Value

`data.frame` with parameter, channel (antigen or `NA`), method, note and
label.

## Details

Match FlowJo parameters to the experiment's channels
