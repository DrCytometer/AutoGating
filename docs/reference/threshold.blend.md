# Blend Threshold

\\(w \cdot mixture + (1 - w) \cdot robust\\ tail\\). The weight of the
2-component mixture threshold rises with the separation of its
components (Ashman's D): \\(w = 1 / (1 + e^{-(D - D_0) / s})\\), with
\\(D_0\\) `ag.defaults$blend.separation` (1.25) and \\(s\\)
`ag.defaults$blend.width` (0.25). It is 0 when a component holds less
than `ag.defaults$blend.min.weight` (5\\ populations are thus divided by
the mixture and a rare or absent positive population by the tail,
without a jump between the two.

## Usage

``` r
threshold.blend(x, tail.fraction = ag.defaults$tail.fraction)
```

## Arguments

- x:

  Numeric vector.

- tail.fraction:

  As in
  [`threshold.robust.tail`](https://drcytometer.github.io/AutoGating/reference/threshold.robust.tail.md).

## Value

Numeric threshold.

## Details

Blend of the robust tail and mixture thresholds
