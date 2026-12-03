# Heatmap input from a matrix

Heatmap input from a matrix

## Usage

``` r
heatmap_from_matrix(data, column.data, group.by, split.by, marks)
```

## Arguments

- data:

  A numeric matrix with row and column names

- column.data, group.by, split.by, marks:

  As in
  [`plot_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_heatmap.md)

## Value

A list with \`values\` (the matrix), \`columns\` (one row per column
drawn, in order: \`id\`, \`label\`, and \`group\` / \`split\` factors
when given), \`group_levels\` (all levels of \`group.by\`, for the
colours) and \`marks\` (a character matrix, or NULL)
