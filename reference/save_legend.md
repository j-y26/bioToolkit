# Save the legend of a plot

Saves the legend of a figure on its own, as PDF and PNG files in a
folder of legends, e.g. once for a set of figures that share it (as the
panels of one colour scheme). The legend is taken out with
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)
and saved by
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
sized to fit. It can also be laid out in a given number of columns, one
set of files per number.

## Usage

``` r
save_legend(plot, path, name, ncol = NULL, formats = c("pdf", "png"), ...)
```

## Arguments

- plot:

  A ggplot, a ComplexHeatmap `Heatmap` / `HeatmapList`, or a legend from
  [`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)

- path:

  Folder the files are written in, e.g. "figures/legends"; created if
  missing

- name:

  Name of the files, without extension, e.g. "volcano_legend"

- ncol:

  Number of columns of the keys of each legend of groups: NULL (default)
  saves the legend as drawn, as \`\<name\>.\<format\>\`. One or more
  numbers save one version per number, as
  \`\<name\>\_ncol\<N\>.\<format\>\` (e.g. \`ncol = c(1, 2)\`)

- formats:

  File formats, default is \`c("pdf", "png")\`

- ...:

  Further arguments of
  [`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
  e.g. \`dpi\`, \`bg\` or \`family\`

## Value

The paths of the files written, invisibly

## Details

To change the legend in other ways (direction, title position, text
size), take it out first with
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)
and give the result here; \`ncol\` is then applied to it as well.
Legends of patchworks are not supported; save the legend of one of its
plots.

## See also

[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md),
[`save_figure_set`](https://j-y26.github.io/bioToolkit/reference/save_figure_set.md)

## Examples

``` r
library(ggplot2)
p <- ggplot(mtcars, aes(wt, mpg, colour = factor(carb))) +
    geom_point() +
    theme_bioToolkit() +
    panel_size_theme(2, 2)
dir <- file.path(tempdir(), "legends")
save_legend(p, dir, "carb_legend", formats = "pdf")
save_legend(p, dir, "carb_legend", ncol = c(1, 2), formats = "pdf")
list.files(dir)
#> [1] "carb_legend.pdf"       "carb_legend_ncol1.pdf" "carb_legend_ncol2.pdf"
```
