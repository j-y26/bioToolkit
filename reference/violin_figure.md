# Violin plot of one or more features from their long table

The panels shared by
[`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md)
and
[`plot_violin`](https://j-y26.github.io/bioToolkit/reference/plot_violin.md):
one per feature, then combined.

## Usage

``` r
violin_figure(
  dd,
  view,
  annotate,
  titles,
  value_titles,
  log,
  percent,
  hline,
  split.by.cols,
  split.by.side,
  group.bar.width,
  group.labels,
  flip,
  stack,
  box,
  box.width,
  pt.n,
  pt.size,
  alpha,
  adjust,
  cols,
  ncol,
  cell.width,
  cell.height,
  panel.width,
  panel.height,
  raster,
  raster.dpi,
  seed,
  legend.position,
  bg
)
```

## Arguments

- dd:

  Values in long form, as
  [`distribution_data()`](https://j-y26.github.io/bioToolkit/reference/distribution_data.md)
  returns

- view:

  List named by feature of the ends of the value axis, \`c(lower,
  upper)\` on the data scale (NA for the data's end)

- annotate:

  Character vector named by feature: "none", "pct" (% of cells above 0)
  or "n" (number of values), per violin

- titles, value_titles:

  Lists named by feature of the panel and value axis titles (NULL for
  none)

- log, percent:

  Logical vectors named by feature

- hline:

  Values of reference lines, or NULL

- split.by.cols, split.by.side, group.bar.width, group.labels, flip,
  stack, box, box.width, pt.n, pt.size, alpha, adjust, cols, ncol,
  cell.width, cell.height, panel.width, panel.height, raster,
  raster.dpi, seed, legend.position, bg:

  As in
  [`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md)

## Value

A ggplot object for one feature, otherwise a patchwork
