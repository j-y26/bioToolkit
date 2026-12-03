# Save a figure with and without its legend

A small utility writing the files of one figure in one call:
\`\<path\>.pdf\` / \`.png\` without the legend, and
\`\<path\>\_withLegend.pdf\` / \`.png\` with it, each sized to fit by
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md).
Takes ggplots, patchworks and ComplexHeatmap figures (including
EnrichedHeatmap).

## Usage

``` r
save_figure_set(
  plot,
  path,
  formats = c("pdf", "png"),
  legends = NULL,
  legend.file = FALSE,
  draw.args = NULL,
  ...
)
```

## Arguments

- plot:

  A ggplot, a patchwork, or a ComplexHeatmap `Heatmap` / `HeatmapList`

- path:

  Path of the files without extension, e.g. "figures/heatmap"; missing
  folders are created

- formats:

  File formats, default is \`c("pdf", "png")\`

- legends:

  ComplexHeatmap only: a list of `Legend()` objects drawn, side by side
  in one row, in the "\_withLegend" version. Build the heatmap without
  its own legends (\`show_heatmap_legend = FALSE\` in `Heatmap()`,
  \`show_legend = FALSE\` in `HeatmapAnnotation()`), or they are drawn
  too. If NULL (default), the heatmap's own legends are drawn

- legend.file:

  Whether to also save the legend alone as
  \`\<path\>\_legend.\<format\>\`, default is FALSE. For ggplots (not
  patchworks) the legend of
  [`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md);
  for heatmaps, \`legends\` (which must be given)

- draw.args:

  ComplexHeatmap only: a list of arguments of
  [`ComplexHeatmap::draw()`](https://rdrr.io/pkg/ComplexHeatmap/man/draw-dispatch.html),
  e.g. \`list(column_title = "Title")\`. Default is NULL

- ...:

  Further arguments of
  [`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)
  (\`dpi\`, \`bg\`, \`family\`, and \`width\` / \`height\` for figures
  without a fixed size)

## Value

The paths of the files written, invisibly

## Details

Without the legend: ggplots get \`legend.position = "none"\` (on every
plot of a patchwork); heatmaps are drawn with \`show_heatmap_legend =
FALSE\` and \`show_annotation_legend = FALSE\`. With the legend, the
figure is drawn as it is, or, for a heatmap with \`legends\`, with those
legends added on the right (\`heatmap_legend_list\` of `draw()`).

## See also

[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)

## Examples

``` r
library(ggplot2)
p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
    geom_point() +
    theme_bioToolkit() +
    panel_size_theme(2, 2)
save_figure_set(p, file.path(tempdir(), "mtcars"), formats = "pdf")

if (FALSE) { # \dontrun{
ht <- ComplexHeatmap::Heatmap(
    matrix(rnorm(60), 10),
    name = "z",
    width = grid::unit(1.5, "in"),
    height = grid::unit(2, "in"),
    show_heatmap_legend = FALSE
)
lgd <- ComplexHeatmap::Legend(
    col_fun = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
    title = "z"
)
save_figure_set(ht, "figures/heatmap", legends = list(lgd), legend.file = TRUE)
} # }
```
