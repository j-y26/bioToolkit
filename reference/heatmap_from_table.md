# Heatmap input from a long table

Heatmap input from a long table

## Usage

``` r
heatmap_from_table(
  data,
  value,
  feature.col,
  group.by,
  split.by,
  marks,
  column.data
)
```

## Arguments

- data:

  A data frame, one row per feature and column

- value, feature.col, group.by, split.by, marks, column.data:

  As in
  [`plot_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_heatmap.md)

## Value

As
[`heatmap_from_matrix()`](https://j-y26.github.io/bioToolkit/reference/heatmap_from_matrix.md):
the columns are the groups, or the split and group combinations present,
in split then group level order
