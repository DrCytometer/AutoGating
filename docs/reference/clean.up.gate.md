# Clean-up Gate

The first cuts on lineage markers lie between the negative and the
positive cells, so dim T cells or monocytes remain among the cells that
lack them. They are few beside the common cell types but outnumber
innate lymphoid cells and stem cells. Here each marker is cut at the
upper end of the cells that certainly lack it (`ag.clean.up.reference`),
or of the negative cells of the parent when the model does not gate
those.

## Usage

``` r
clean.up.gate(gate.def, types, channel.map)
```

## Arguments

- gate.def:

  Gate definition.

- types:

  Named character vector, population key to cell type.

- channel.map:

  Named list channel -\> marker name.

## Value

The gate definition.

## Details

Second, lower cut on markers that a rare cell type lacks
