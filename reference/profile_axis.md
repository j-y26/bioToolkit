# Labels of the bin axis of profiles

Labels of the bin axis of profiles

## Usage

``` r
profile_axis(layout, point.labels)
```

## Arguments

- layout:

  Layout from
  [`profile_matrices()`](https://j-y26.github.io/bioToolkit/reference/profile_matrices.md)

- point.labels:

  Names of the point, or of the start and end of the regions; NULL for
  "TSS" / "TSS", "TES"

## Value

A list with \`breaks\` (bin boundaries, from 0), \`labels\` (as
EnrichedHeatmap's \`axis_name\`) and \`inner\` (boundaries of the point
or the region ends)
