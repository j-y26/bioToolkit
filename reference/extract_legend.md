# Extract the legend of a plot

Takes the legend out of a ggplot or a ComplexHeatmap figure, to save it
as its own file
([`save_legend`](https://j-y26.github.io/bioToolkit/reference/save_legend.md),
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md))
or place it in a layout. By default the legend is exactly as drawn with
the plot; the arguments change it when needed.

## Usage

``` r
extract_legend(plot, direction = NULL, title.position = NULL, ncol = NULL, ...)

# S3 method for class 'bt_legend'
print(x, ...)
```

## Arguments

- plot:

  A ggplot, or a ComplexHeatmap `Heatmap` / `HeatmapList` (e.g. from
  [`plot_profile_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md))

- direction:

  Direction of the legend: NULL (default) keeps the plot's; "horizontal"
  lays the keys out in a row, "vertical" in a column. Several legends
  (e.g. colour and size) are placed side by side or stacked accordingly

- title.position:

  Position of the legend title: NULL (default) keeps the plot's; or one
  of "top", "bottom", "left" and "right". ggplots only

- ncol:

  Number of columns of the keys of each legend of groups (e.g. cell
  types or conditions): NULL (default) keeps the plot's. Colour bars
  have no columns and are kept as they are

- ...:

  ggplots only: other theme settings applied to the legend before it is
  taken out, e.g. \`legend.text = element_text(size = 8)\`,
  \`legend.key.spacing.x = unit(4, "pt")\` or \`legend.box =
  "vertical"\`

- x:

  A legend from \`extract_legend()\`

## Value

For a ggplot, the legend as a grob (class \`bt_legend\`), drawn when
printed. For a ComplexHeatmap figure, a ComplexHeatmap `Legends` object
(draw it with
[`ComplexHeatmap::draw()`](https://rdrr.io/pkg/ComplexHeatmap/man/draw-dispatch.html))

## Details

A plot whose legend is hidden (\`legend.position = "none"\`, as in
[`plot_volcano`](https://j-y26.github.io/bioToolkit/reference/plot_volcano.md)
with \`annotate.counts = "arrow"\`) still gives its legend, drawn as it
would be on the right. Legends of patchworks are not supported; extract
them from the individual plots.

The legend saved by
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)
is re-built on the kind of device it is written with, so its text fits
whatever the file format. A small margin (the theme's small text size, 9
pt) is kept around it, so that the end labels of colour bars, which
overhang the legend box, are not cut.

In a patchwork the legend has no fixed size: give \`width\` and
\`height\` to
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
or save the plot (without its legend, \`plot + theme(legend.position =
"none")\`) and the legend separately.

For a ComplexHeatmap figure, the legends are those `draw()` shows beside
it: the colour legend of each heatmap with \`show_heatmap_legend =
TRUE\` (e.g. the signal scale of a profile heatmap), then the legends of
its annotations, each once, with the titles, fonts and breaks set in the
heatmap. They are stacked (\`direction = "vertical"\`, the default) or
placed side by side.

## See also

[`save_legend`](https://j-y26.github.io/bioToolkit/reference/save_legend.md),
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)

## Examples

``` r
set.seed(1)
de <- data.frame(
    logFC = rnorm(500, sd = 1.5),
    PValue = runif(500)^4,
    row.names = paste0("Gene", 1:500)
)
de$FDR <- p.adjust(de$PValue, "BH")
p <- plot_volcano(de, method = "edgeR", label = "none")
leg <- extract_legend(p)
leg

extract_legend(p, direction = "horizontal")

extract_legend(p, ncol = 3)

if (FALSE) { # \dontrun{
save_plot(p + ggplot2::theme(legend.position = "none"), "volcano.pdf")
save_plot(leg, "volcano_legend.pdf")
} # }
```
