# z-score the rows or columns of a matrix

Missing values are left out of the mean and standard deviation and stay
missing. A row (column) with the same value everywhere has no z-score:
it is set to 0, with a message.

## Usage

``` r
zscore_matrix(m, by)
```

## Arguments

- m:

  A numeric matrix

- by:

  "row" or "column"

## Value

The matrix of z-scores
