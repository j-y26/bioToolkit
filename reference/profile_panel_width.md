# Width of a profile heatmap that keeps its axis labels apart

EnrichedHeatmap aligns the first axis label to the left edge, the last
to the right edge, and centres the others on their bin boundaries. Each
part of the axis (a flank, the region body) must hold the labels that
reach into it, plus a small gap. Text is measured with the PDF device's
font metrics (Helvetica, which has Arial's widths).

## Usage

``` r
profile_panel_width(axis, layout, fontsize)
```

## Arguments

- axis:

  Result of
  [`profile_axis()`](https://j-y26.github.io/bioToolkit/reference/profile_axis.md)

- layout:

  Layout from
  [`profile_matrices()`](https://j-y26.github.io/bioToolkit/reference/profile_matrices.md)

- fontsize:

  Size of the axis labels in points

## Value

Width in inches, at least 0.9
