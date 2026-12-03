# Values of a table column with their groups, in long form

The table counterpart of
[`distribution_data()`](https://j-y26.github.io/bioToolkit/reference/distribution_data.md),
for
[`plot_violin`](https://j-y26.github.io/bioToolkit/reference/plot_violin.md):
one "feature" (the \`value\` column), rows in place of cells.

## Usage

``` r
table_distribution_data(data, value, group.by, split.by)
```

## Arguments

- data:

  A data frame

- value, group.by, split.by:

  As in
  [`plot_violin`](https://j-y26.github.io/bioToolkit/reference/plot_violin.md)

## Value

As
[`distribution_data()`](https://j-y26.github.io/bioToolkit/reference/distribution_data.md),
plus \`keep\` (rows of \`data\` drawn)
