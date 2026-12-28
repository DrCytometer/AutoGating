# Training Scale

Fill and scale features by the training samples

## Usage

``` r
training.scale(train, test)
```

## Arguments

- train, test:

  Matrices samples x features.

## Value

List with train and test: missing values at the training median, then
mean 0 and standard deviation 1 in the training samples.
