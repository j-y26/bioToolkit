# Save a plot to a file sized to fit it

Saves a ggplot or patchwork to PDF (vector), PNG or any format
[`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html)
supports.

For plots whose panels have a fixed size (all plots of this package, or
any ggplot with
[`panel_size_theme`](https://j-y26.github.io/bioToolkit/reference/panel_size_theme.md)),
the width and height of the file are computed from the panels, strips,
legends and margins, so that nothing is cropped and no white space is
added. They are measured on the same kind of device the file is written
with, so that font metrics match. Patchworks of such plots, including
nested ones, keep the size of every panel.

Plots without fixed panel sizes are saved at \`width\` by \`height\`
inches, as with
[`ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html).

A legend from
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)
is saved on its own, sized to fit, with a small margin.

ComplexHeatmap figures (a `Heatmap`, an `EnrichedHeatmap`, a list of
them joined with \`+\`, or legends made with `Legend()` /
`packLegend()`) are drawn with
[`ComplexHeatmap::draw()`](https://rdrr.io/pkg/ComplexHeatmap/man/draw-dispatch.html)
on the kind of device they are written with, measured, and written at
that size, titles, annotations and legends included. Their size is fixed
when the heatmap bodies have an absolute \`width\` and \`height\` (e.g.
`width = unit(2, "in")`); otherwise give \`width\` and \`height\`.
`draw()` paints a white background by default; here it is \`bg\`
(transparent unless given).

Files are written with cairo when R has it (`capabilities("cairo")`):
[`cairo_pdf`](https://rdrr.io/r/grDevices/cairo.html) for PDFs, and
[`png`](https://rdrr.io/r/grDevices/png.html) (or
[`jpeg()`](https://rdrr.io/r/grDevices/png.html),
[`tiff()`](https://rdrr.io/r/grDevices/png.html),
[`bmp()`](https://rdrr.io/r/grDevices/png.html)) with `type = "cairo"`
for raster files. Fonts are embedded, Unicode text is drawn, a hyphen
stays a hyphen (base [`pdf()`](https://rdrr.io/r/grDevices/pdf.html)
draws "-" with the wider minus glyph), and PDF and PNG share the same
font. Without cairo, for other formats (e.g. SVG), or when \`device\` is
given,
[`ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)'s
device is used and \`family\` is ignored.

## Usage

``` r
save_plot(
  plot,
  filename,
  width = NULL,
  height = NULL,
  dpi = 1000,
  bg = NULL,
  family = "Arial",
  draw.args = NULL,
  ...
)
```

## Arguments

- plot:

  A ggplot or patchwork object, a legend from
  [`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md),
  or a ComplexHeatmap figure: a `Heatmap` (or `EnrichedHeatmap`), a
  `HeatmapList`, or `Legends`

- filename:

  File to save to; the format is inferred from the extension (".pdf",
  ".png", ".svg", ".tiff", ...)

- width, height:

  Size of the file in inches, used only for plots without fixed panel
  sizes, for which they are required. Default is NULL

- dpi:

  Resolution of raster formats, default is 1000

- bg:

  Background colour. If NULL (default), taken from the plot. A
  transparent background is kept in PDF, PNG, TIFF and SVG; formats
  without transparency (JPEG, BMP) get a white one instead

- family:

  Font family of all text that has no font of its own (the default of
  ggplot2 and of
  [`theme_bioToolkit()`](https://j-y26.github.io/bioToolkit/reference/theme_bioToolkit.md);
  a \`base.family\` set in the theme is kept). Default is "Arial". If
  the font is not installed, the system substitutes one (e.g. Liberation
  Sans, which has Arial's widths, or the wider DejaVu Sans). NULL keeps
  the devices' default "sans"

- draw.args:

  A list of arguments of
  [`ComplexHeatmap::draw()`](https://rdrr.io/pkg/ComplexHeatmap/man/draw-dispatch.html)
  for ComplexHeatmap figures, e.g. \`list(column_title = "Title", ht_gap
  = grid::unit(0.1, "in"))\`. Default is NULL. Not used for ggplots

- ...:

  Additional arguments passed to
  [`ggsave`](https://ggplot2.tidyverse.org/reference/ggsave.html) (not
  used for ComplexHeatmap figures)

## Value

The width and height of the saved file in inches, invisibly

## See also

[`save_figure_set`](https://j-y26.github.io/bioToolkit/reference/save_figure_set.md),
[`panel_size_theme`](https://j-y26.github.io/bioToolkit/reference/panel_size_theme.md),
[`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md),
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)

## Examples

``` r
library(ggplot2)
p <- ggplot(mtcars, aes(wt, mpg)) + geom_point() +
    theme_bioToolkit() + panel_size_theme(2.5, 2)
f <- tempfile(fileext = ".pdf")
save_plot(p, f)

if (FALSE) { # \dontrun{
# ComplexHeatmap: fixed body size, so the file is sized to fit
ht <- ComplexHeatmap::Heatmap(
    matrix(rnorm(60), 10),
    name = "z",
    width = grid::unit(1.5, "in"),
    height = grid::unit(2, "in")
)
save_plot(ht, "heatmap.pdf", draw.args = list(column_title = "Genes"))
} # }
```
