# Apply Model Alignment

Apply a channel match to a model

## Usage

``` r
apply.model.alignment(model, match, panel)
```

## Arguments

- model:

  Gating model read without a panel.

- match:

  Named character vector, model channel -\> antigen of the panel; `NA`
  removes the gates on the channel and those below them.

- panel:

  Panel `data.frame` (dye, antigen, type).

## Value

List with the `model`, its channels named by the panel's antigens,
`removed` (gates) and `broken` (remaining gates that take their
threshold from a removed one).
