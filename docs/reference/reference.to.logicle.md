# Reference to Logicle

W for a fixed M by the equation of
[`parks.moore.w`](https://drcytometer.github.io/AutoGating/reference/parks.moore.w.md),
or, with `zero.position`, both W and M such that zero sits at that place
on the display: \\(M = \log\_{10}(T / (k r)) / (1 - 2 z)\\) and \\(W = z
M\\).

## Usage

``` r
reference.to.logicle(r, p, headroom, zero.position = NULL)
```

## Arguments

- r:

  Magnitude of the negative reference.

- p:

  Transform parameters of the channel (logicle).

- headroom:

  \\(k\\).

- zero.position:

  \\(z\\), or `NULL` to keep M.

## Value

`p` with the new `logicle.w`, and `logicle.m` with `zero.position`.

## Details

Logicle parameters from a negative reference
