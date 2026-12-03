# Violin plot of values in a table

Draws the distribution of one numeric column of a long table in each
group of rows as violins, with a box of the inter-quartile range and
median and the rows as points: for example the log2 fold changes of the
genes of a few programs and of all other genes (background), in each
cell type. The table counterpart of
[`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md)
(same violins, sizes and blocks); save it with
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md).

## Usage

``` r
plot_violin(
  data,
  value,
  group.by,
  split.by = NULL,
  split.by.cols = NULL,
  split.by.side = c("opposite", "labels"),
  group.bar.width = 3.5,
  group.labels = c("legend", "axis"),
  flip = FALSE,
  limits = c("q1", "q99"),
  hline = NULL,
  show.n = FALSE,
  box = TRUE,
  box.width = 0.2,
  points = TRUE,
  pt.n = 1500,
  pt.size = NULL,
  alpha = 0.4,
  adjust = 1,
  cols = NULL,
  title = NULL,
  value.title = NULL,
  cell.width = 0.35,
  cell.height = 0.35,
  panel.width = NULL,
  panel.height = NULL,
  raster = NULL,
  raster.dpi = 1000,
  seed = 42,
  legend.position = NULL,
  bg = "transparent"
)
```

## Arguments

- data:

  A data frame with one row per value (e.g. one row per gene and cell
  type)

- value:

  Name of the numeric column to draw

- group.by:

  Name of the column of the groups compared: one violin per group,
  filled with the group's colour. Levels are the factor levels, or
  sorted values otherwise

- split.by:

  Name of the column of a higher-level grouping, drawn as labelled
  blocks of violins (e.g. \`group.by = "program", split.by =
  "cell_type"\`). Default is NULL

- split.by.cols:

  Colours of the bars marking the \`split.by\` blocks: NULL (default)
  for black bars, a qualitative palette name, or colours named by level
  of \`split.by\`

- split.by.side:

  Side of the \`split.by\` blocks: "opposite" (default; opposite the
  group names: on top, or on the right with \`flip = TRUE\`) or "labels"
  (beyond the group names)

- group.bar.width:

  Thickness of the \`split.by\` bars in points, default is 3.5

- group.labels:

  How the groups are named: "legend" (default; a colour legend of
  \`group.by\`, no names or ticks on the group axis, which suits
  repeated blocks and long names) or "axis" (names on the group axis, no
  legend)

- flip:

  Whether to draw horizontal violins (groups on the y-axis, the first at
  the top), default is FALSE (vertical, groups on x)

- limits:

  Ends of the value axis (a zoom: see Details), as \`c(lower, upper)\`.
  Each end is a number, a quantile such as "q1" / "q99", or NA for the
  end of the data. Default is \`c("q1", "q99")\`; NULL shows the full
  range

- hline:

  Values of reference lines across the violins (vertical when \`flip =
  TRUE\`), e.g. 0 for fold changes. Default is NULL

- show.n:

  Whether to write the number of values of each violin at the far end of
  the value axis, default is FALSE

- box:

  Whether to draw the box (inter-quartile range and median), default is
  TRUE

- box.width:

  Width of the box, as a fraction of a violin's slot, default is 0.2

- points:

  Whether to draw the values as jittered points, default is TRUE

- pt.n:

  Largest number of values drawn as points per violin, picked at random
  (\`seed\`), default is 1500. Inf draws all

- pt.size:

  Size of the points. If NULL (default), one size for every violin of
  the plot, from the largest number of points drawn in one violin (see
  Details)

- alpha:

  Opacity of the points, default is 0.4

- adjust:

  Bandwidth multiplier of the densities, default is 1

- cols:

  Colours of the groups: NULL (default) for the colours
  [`DimPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DimPlot_bioToolkit.md)
  gives them ("scanpy-20" up to 20 groups), a qualitative palette name,
  or colours named by group (or in level order)

- title:

  Title of the plot, default is NULL

- value.title:

  Title of the value axis. If NULL (default), the name of the \`value\`
  column

- cell.width, cell.height:

  Width (vertical violins) or height (horizontal violins) of one
  violin's slot in inches, default is 0.35

- panel.width, panel.height:

  Length of the value axis in inches: the panel height for vertical
  violins and the width for horizontal ones. If NULL (default), 1.6;
  when stacked, 0.5 (rows) or 0.8 (columns, \`flip = TRUE\`)

- raster:

  Whether to rasterize the points: NULL (default) does so above 2000
  points; or TRUE / FALSE

- raster.dpi:

  Resolution of rasterized points, default is 1000

- seed:

  Random seed of the sampled and jittered points, default is 42

- legend.position:

  Position of the group legend. If NULL (default), "right" with
  \`group.labels = "legend"\` and "none" with "axis"

- bg:

  Background colour, default is "transparent"

## Value

A ggplot object

## Details

Rows without a value, or without a level of \`group.by\` (or
\`split.by\`), are left out, with a message. Colours are given to all
levels of \`group.by\`, so that they stay the same in plots of parts of
the table.

\`limits\` only sets the view: densities, boxes and medians are computed
from all values, violins and boxes are cut at the ends of the axis, and
points beyond them are not drawn. A quantile is taken of the values of
each violin, and the axis spans the lowest lower quantile to the highest
upper one: long tails of a large group (e.g. thousands of background
genes) are cut without cutting the bulk of a small group whose values
are all shifted.

Point sizes with \`pt.size = NULL\` are as in
[`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md).

The source data
([`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md))
are the rows of \`data\` that are drawn, with all their columns.

## See also

[`VlnPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/VlnPlot_bioToolkit.md),
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
[`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md)

## Examples

``` r
set.seed(1)
de <- data.frame(
    cell_type = rep(c("Cardiomyocyte", "Fibroblast"), each = 600),
    gene_set = rep(rep(c("Background", "Program A", "Program B"), c(500, 50, 50)), 2),
    log2FC = rnorm(1200, sd = 0.5)
)
de$log2FC[de$gene_set == "Program A"] <- de$log2FC[de$gene_set == "Program A"] + 1
plot_violin(
    de,
    value = "log2FC",
    group.by = "gene_set",
    split.by = "cell_type",
    hline = 0,
    cols = c(Background = "grey80", `Program A` = "#d62728", `Program B` = "#1f77b4")
)

```
