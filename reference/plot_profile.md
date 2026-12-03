# Mean profiles of signal around regions

Draws the mean signal in each bin around a set of regions, one line per
sample or condition, as deepTools `plotProfile`. Takes the matrices of
[`plot_profile_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md).
Panels have a fixed size; save the plot with
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md).

## Usage

``` r
plot_profile(
  mats,
  upstream = NULL,
  downstream = upstream,
  body.bins = 0,
  point.labels = NULL,
  row.split = NULL,
  cols = NULL,
  se = FALSE,
  ncol = NULL,
  title = NULL,
  y.title = "Mean signal",
  legend.title = NULL,
  panel.width = 2,
  panel.height = 1.5,
  legend.position = "right",
  bg = "transparent"
)
```

## Arguments

- mats:

  A named list of matrices (regions x bins), one per sample or
  condition, plain or `normalizedMatrix` objects from
  [`EnrichedHeatmap::normalizeToMatrix()`](https://rdrr.io/pkg/EnrichedHeatmap/man/normalizeToMatrix.html).
  The names are the panel titles. A single matrix is drawn as one panel

- upstream, downstream:

  Length of the flanks in bp, before and after the point (or region).
  Required for plain matrices; \`downstream\` defaults to \`upstream\`

- body.bins:

  Number of bins of the scaled region body: 0 (default) for a reference
  point, more for scaled regions

- point.labels:

  Names of the point (reference point), or of the start and end of the
  regions (scaled regions). If NULL (default), "TSS", or "TSS" and
  "TES", as deepTools

- row.split:

  Groups of regions, one value per row (e.g. genes up, down or
  unchanged): one panel each, in the order of the factor levels (or of
  appearance). Default is NULL

- cols:

  Colours of the lines, one per matrix: a qualitative palette name, or
  colours named by matrix or in order. If NULL (default), the package's
  group colours

- se:

  Whether to draw the standard error of the mean as a band around each
  line, default is FALSE. With thousands of regions it is usually too
  narrow to see

- ncol:

  Number of panel columns with \`row.split\`. If NULL (default), up to 4

- title:

  Plot title, default is NULL

- y.title:

  Title of the y-axis, default is "Mean signal"

- legend.title:

  Title of the colour legend, default is NULL (none)

- panel.width:

  Width of a panel in inches, default is 2

- panel.height:

  Height of a panel in inches, default is 1.5

- legend.position:

  Position of the legend, default is "right"

- bg:

  Background colour, default is "transparent"

## Value

A ggplot object; its source data
([`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md))
hold one row per matrix, group of regions and bin: \`group\` (the
matrix), \`region_group\` (with \`row.split\`), \`bin\`, \`n\`
(regions), \`mean\` and \`se\`

## See also

[`plot_profile_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md)

## Examples

``` r
set.seed(1)
# 300 regions x 60 bins of 100 bp, 3 kb on each side of the TSS
peak <- dnorm(seq(-3, 3, length.out = 60), sd = 0.4)
sim <- function(height) {
    strength <- rexp(300)
    outer(strength, peak * height) + matrix(rexp(300 * 60, 10), 300)
}
mats <- list(WT = sim(2), KO = sim(1))
plot_profile(mats, upstream = 3000, y.title = "Mean CPM")


# Regions in two groups, one panel each
plot_profile(
    mats,
    upstream = 3000,
    row.split = rep(c("Bound", "Unbound"), each = 150)
)

```
