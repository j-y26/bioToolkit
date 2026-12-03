# Heatmap of a matrix

Draws any numeric matrix (features x columns, e.g. expression of genes
across samples, or a score of gene programs across cell types and
contrasts) as a heatmap with a fixed cell size: every row is
\`cell.height\` and every column \`cell.width\` inches, so tiles and
text are the same size in every figure. Rows can be grouped
(\`features\` as a named list), columns marked by group (\`group.by\`)
and arranged in blocks (\`split.by\`), as in
[`DotPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DotPlot_bioToolkit.md).
Rows and columns are drawn in the order given, without clustering (use
ComplexHeatmap for dendrograms). For Seurat objects, see
[`DoHeatmap_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DoHeatmap_bioToolkit.md).
Save it with
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md);
the values behind it are returned by
[`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md).

## Usage

``` r
plot_heatmap(
  data,
  value = NULL,
  feature.col = NULL,
  features = NULL,
  column.data = NULL,
  group.by = NULL,
  split.by = NULL,
  scale = c("none", "row", "column"),
  min.cutoff = NA,
  max.cutoff = NA,
  cols = NULL,
  marks = NULL,
  group.marker = c("dot", "strip", "none"),
  group.cols = NULL,
  feature.group.cols = NULL,
  feature.group.side = c("opposite", "labels"),
  split.by.cols = NULL,
  split.by.side = c("opposite", "labels"),
  group.bar.width = 3.5,
  flip = FALSE,
  italic.genes = TRUE,
  x.angle = 45,
  fill.title = NULL,
  cell.width = 0.18,
  cell.height = 0.18,
  legend.position = c("right", "left", "top", "bottom", "none"),
  bg = "transparent"
)
```

## Arguments

- data:

  A numeric matrix with row names (features) and column names (e.g.
  samples), or a long table (data frame) with one row per feature and
  column: its values in \`value\`, the features in \`feature.col\` and
  the columns in \`group.by\` (and \`split.by\`)

- value:

  For a long table, the column of the values

- feature.col:

  For a long table, the column of the features (rows of the heatmap). If
  NULL (default), "feature"

- features:

  Features to draw, in order: a character vector, or a named list of
  character vectors, drawn as labelled blocks of rows. Matched exactly
  (case matters). If NULL (default), all features: the rows of a matrix,
  or the levels (else the order of appearance) of \`feature.col\`

- column.data:

  For a matrix, a data frame with one row per column of \`data\` (row
  names = column names of \`data\`, as the \`colData\` of a
  SummarizedExperiment), holding the \`group.by\` and \`split.by\`
  columns

- group.by:

  Groups compared, each marked by its colour (see \`group.marker\`). For
  a matrix, a column of \`column.data\`: the columns of \`data\` are
  ordered by group within each block and a legend names the colours. For
  a long table, a column of \`data\`: one heatmap column per group (in
  each block), named by the group. Default is NULL

- split.by:

  Higher-level grouping, drawn like facets: one labelled block of
  columns per level (a column of \`column.data\` for a matrix, of
  \`data\` for a long table). Default is NULL

- scale:

  Whether values are z-scored: "none" (default; values as given), "row"
  (each feature across the columns drawn) or "column" (each column
  across the features drawn). Rows and columns are those of \`data\`,
  whatever \`flip\`

- min.cutoff, max.cutoff:

  Ends of the colour scale: a number, a quantile of the values drawn
  such as "q5" / "q95", or NA (default). For z-scores, NA gives -2.5 /
  2.5, trimmed to the most extreme value on each side; for values that
  are all \>= 0, 0 and the largest value; for other signed values, the
  most extreme value on each side. Signed scales are centred on 0.
  Values beyond the ends get the colour of the end

- cols:

  Colours of the heatmap. If NULL (default), "blue-magenta" (diverging,
  light centre) for z-scores and signed values; near white to "seq-blue"
  for values that are all \>= 0. Otherwise a palette name (see
  [`show_palettes`](https://j-y26.github.io/bioToolkit/reference/show_palettes.md))
  or colours from low to high, e.g. \`c(low, mid, high)\`

- marks:

  Text drawn on the tiles, in black (e.g. "\*" for significant values):
  for a matrix, a matrix of the same rows and columns as \`data\`
  (matched by names when it has them); for a long table, a column of
  \`data\`. Logical values draw "\*" where TRUE; NA and "" draw nothing.
  Default is NULL (none)

- group.marker:

  How each group is marked with its colour next to the column names:
  "dot" (default; a coloured dot), "strip" (a colour strip) or "none"

- group.cols:

  Colours of the groups: NULL (default) for the colours
  [`DimPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DimPlot_bioToolkit.md)
  gives them ("scanpy-20" up to 20 groups), a qualitative palette name,
  or colours named by group (or in level order)

- feature.group.cols:

  Colours of the bars marking the blocks of features (a named list of
  \`features\`): NULL (default) for black bars, a qualitative palette
  name, or colours named by block

- feature.group.side:

  Side of the blocks of features: "opposite" (default; opposite the
  feature names: on the right, or on top with \`flip = TRUE\`) or
  "labels" (beyond the feature names)

- split.by.cols:

  Colours of the bars marking the \`split.by\` blocks: NULL (default)
  for black bars, a qualitative palette name, or colours named by level
  of \`split.by\`

- split.by.side:

  Side of the \`split.by\` blocks: "opposite" (default; opposite the
  column names: on top, or on the right with \`flip = TRUE\`) or
  "labels" (beyond the column names)

- group.bar.width:

  Thickness of the bars marking blocks of features and \`split.by\`
  blocks, in points, default is 3.5

- flip:

  Whether to draw features as columns and the columns of \`data\` as
  rows (a 90 degree rotation), default is FALSE

- italic.genes:

  Whether feature names are set in italics (genes), default is TRUE. Set
  FALSE for features that are not genes (e.g. gene programs, pathways,
  proteins)

- x.angle:

  Angle of the labels below the heatmap: 45 (default), 90 or 0
  (horizontal, for short names)

- fill.title:

  Title of the colour legend. If NULL (default), "Value" (the \`value\`
  column for a long table), with "(z-score)" when scaled

- cell.width, cell.height:

  Width of a column and height of a row in inches, default is 0.18 (13
  pt)

- legend.position:

  Position of the legends: "right" (default), "left", "top", "bottom" or
  "none"

- bg:

  Background colour, default is "transparent". Tiles are set apart by
  thin gaps that show the background

## Value

A ggplot object

## Details

Missing values (and, for a long table, combinations of feature and
column without a row) are drawn as grey tiles. Columns of a matrix
without a value of \`group.by\` or \`split.by\`, and rows of a long
table without a feature, group or split, are left out with a message. A
feature (or column) with the same value everywhere has no z-score and is
drawn at 0, with a message.

The source data
([`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md))
hold one row per tile: the \`feature_group\`, \`feature\`, \`column\`,
\`group\`, \`split\`, \`value\` (as given), \`value_scaled\` (when
scaled) and \`mark\`, when used.

## See also

[`DoHeatmap_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DoHeatmap_bioToolkit.md),
[`DotPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DotPlot_bioToolkit.md),
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md),
[`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md)

## Examples

``` r
set.seed(1)
# Expression of 12 genes in 6 samples, 3 per condition
m <- matrix(rnorm(72, mean = 5), nrow = 12,
            dimnames = list(paste0("Gene", 1:12), paste0("S", 1:6)))
m[1:4, 4:6] <- m[1:4, 4:6] + 2
samples <- data.frame(condition = rep(c("WT", "KO"), each = 3),
                      row.names = colnames(m))
plot_heatmap(m, column.data = samples, group.by = "condition", scale = "row")


# Genes in blocks; significant tiles marked
genes <- list(Up = paste0("Gene", 1:4), Other = paste0("Gene", 5:8))
plot_heatmap(m, features = genes, column.data = samples, group.by = "condition",
             scale = "row", marks = m > 6.5)


# A long table: a score per program, cell type and contrast
scores <- expand.grid(program = c("Fibrosis", "Hypertrophy", "Metabolism"),
                      cell_type = c("CM", "FB", "EC"),
                      contrast = c("KO vs WT", "Het vs WT"))
scores$shift <- rnorm(nrow(scores), sd = 0.5)
plot_heatmap(scores, value = "shift", feature.col = "program",
             group.by = "cell_type", split.by = "contrast",
             italic.genes = FALSE, x.angle = 0, cell.width = 0.3)

```
