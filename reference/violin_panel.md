# Violins, points and boxes of one feature

Violins, points and boxes of one feature

## Usage

``` r
violin_panel(
  d,
  pts,
  group_cols,
  flip,
  box,
  box.width,
  pt.size,
  alpha,
  adjust,
  layer_fun,
  seed,
  annotate = "none",
  lims = c(NA_real_, NA_real_),
  split_side = if (flip) "right" else "top",
  hline = NULL
)
```

## Arguments

- d:

  Long table of one feature
  ([`distribution_data()`](https://j-y26.github.io/bioToolkit/reference/distribution_data.md))

- pts:

  Rows of \`d\` drawn as points

- group_cols:

  Colours named by group

- flip:

  Whether violins are horizontal

- box, box.width, pt.size, alpha, adjust, seed:

  As in
  [`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md)

- layer_fun:

  Function rasterizing the point layer, or not

- annotate:

  Text printed at the far end of each violin: "none", "pct" (% of cells
  above 0) or "n" (number of values drawn)

- lims:

  Ends of the value axis on the scale they are drawn on (log10 for a log
  axis), where violins and boxes are cut; NA for none

- split_side:

  Side of the split.by block names: "top" / "bottom" (vertical violins)
  or "left" / "right" (horizontal)

- hline:

  Values of reference lines across the violins, or NULL

## Value

A ggplot object (no scales for the value axis yet)
