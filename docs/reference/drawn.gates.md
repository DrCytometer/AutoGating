# Drawn Gates

Turns polygons, rectangles and quadrants drawn on plots of the training
events into gate definitions that apply the shapes as drawn. Convert
them to trainable gates with
[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md).

## Usage

``` r
drawn.gates(
  shapes,
  gate.defs,
  panel,
  transforms = list(),
  singlet.pair = NULL,
  merge.siblings = TRUE
)
```

## Arguments

- shapes:

  List of shapes (see the header of `drawn_gates.R`).

- gate.defs:

  Gate definitions of the model the gates are added to.

- panel:

  Panel `data.frame` (dye, antigen, type).

- transforms:

  Named list channel -\> transform parameters.

- singlet.pair:

  Forward scatter area and height channels, to recognise a singlet gate.

- merge.siblings:

  Combine rectangles and polygons that form one gate.

## Value

List of gate definitions, numbered after those of `gate.defs` and with
names not used there.

## Details

Gate definitions from drawn shapes

## See also

[`convert.imported.gates`](https://drcytometer.github.io/AutoGating/reference/convert.imported.gates.md)
