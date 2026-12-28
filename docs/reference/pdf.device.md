# PDF Device

Opens the first device that works on this computer: that of macOS, that
of the cairo library, or else the one built into R, which has no letters
outside the encoding of the session's language. The first two are
missing on some systems; cairo needs XQuartz on macOS.

## Usage

``` r
pdf.device(file, width, height)
```

## Arguments

- file:

  File to write.

- width, height:

  Inches.

## Value

Called for its side effect.

## Details

Open a pdf file to draw in
