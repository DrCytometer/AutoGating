# Parks-Moore Logicle Width

Logicle width basis for one channel after Parks, Roederer & Moore,
Cytometry A 2006 (Eq. 6): \\(W = (M - \log\_{10}(T / (k \|r\|))) / 2\\),
with \\(r\\) from
[`negative.reference`](https://drcytometer.github.io/AutoGating/reference/negative.reference.md)
(one vector of events per sample), \\(k\\) the headroom, \\(T\\) the top
of scale and \\(M\\) the channel's logicle M. Clamped to \\(\[0,
M/2\]\\). The same rule as Honeychrome's auto-transform
(`parks_moore_w`).

## Usage

``` r
parks.moore.w(x, top, decades, headroom = ag.defaults$auto.w.headroom)
```

## Arguments

- x:

  List of numeric vectors of raw (compensated) values, one per sample; a
  numeric vector is one sample.

- top:

  Top of scale \\(T\\) in raw units.

- decades:

  Logicle \\(M\\).

- headroom:

  \\(k\\) (default `ag.defaults$auto.w.headroom`, 2).

## Value

Numeric W, or `NULL` when the channel has no negative population to set
W from.

## Details

Logicle width from the negative events
