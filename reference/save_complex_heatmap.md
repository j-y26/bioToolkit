# Save a ComplexHeatmap figure sized to fit

Draws the figure on a small device of the format it is written in (so
that font metrics match), measures the drawn size, then draws it again
into the file at that size. Legends get a margin of the theme's small
text size on each side, as
[`extract_legend`](https://j-y26.github.io/bioToolkit/reference/extract_legend.md)
legends.

## Usage

``` r
save_complex_heatmap(plot, filename, width, height, dpi, bg, family, draw.args)
```

## Arguments

- plot:

  A Heatmap, HeatmapList or Legends

- filename, width, height, dpi, bg, family, draw.args:

  As in
  [`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)

## Value

The width and height of the saved file in inches, invisibly
