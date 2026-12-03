# Profile heatmaps of signal around regions

Draws one heatmap per sample or condition, side by side, of a signal
(ATAC, ChIP, CUT&RUN coverage) in bins around a set of regions, with the
mean profile on top, as deepTools `plotHeatmap`. Built with
EnrichedHeatmap. The panels share their row order, colour scale and
profile axis, so that they can be compared. Save the figure with
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)
or
[`save_figure_set`](https://j-y26.github.io/bioToolkit/reference/save_figure_set.md),
which size the file to fit.

## Usage

``` r
plot_profile_heatmap(
  mats,
  upstream = NULL,
  downstream = upstream,
  body.bins = 0,
  point.labels = NULL,
  row.order = "mean",
  row.split = NULL,
  cols = NULL,
  min.cutoff = NA,
  max.cutoff = "q99",
  group.cols = NULL,
  row.split.cols = NULL,
  titles = NULL,
  legend.title = "Signal",
  profile = TRUE,
  profile.height = 0.6,
  panel.width = NULL,
  panel.height = 3,
  raster.dpi = 1000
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

- row.order:

  Order of the rows: "mean" (default; mean signal over all matrices,
  highest first), "none" (as given), or the row indices in the order to
  draw them, e.g. \`order(rowMeans(mats\$WT), decreasing = TRUE)\` to
  sort by one sample

- row.split:

  Groups of regions, one value per row (e.g. genes up, down or
  unchanged), drawn as blocks in the order of the factor levels (or of
  appearance). Default is NULL

- cols:

  Colours of the heatmap: a sequential or diverging palette name, or
  colours from low to high. If NULL (default), white to "seq-blue", or
  "blue-magenta" for signed values

- min.cutoff, max.cutoff:

  Ends of the colour scale: a number, a quantile of all values such as
  "q99", or NA for the data's minimum (maximum). Default \`min.cutoff\`
  (NA) is 0 for signal (the 1st percentile for signed values); default
  \`max.cutoff\` is "q99"

- group.cols:

  Colours of the profile lines, one per matrix: a qualitative palette
  name, or colours named by matrix or in order. If NULL (default), the
  package's group colours. Not used with \`row.split\`

- row.split.cols:

  Colours of the groups of regions (bars and profile lines), as
  \`group.cols\`

- titles:

  Panel titles, default is the names of \`mats\`. Titles, the names of
  \`row.split\` groups and \`legend.title\` read the markup of
  [`rich_labels`](https://j-y26.github.io/bioToolkit/reference/rich_labels.md),
  e.g. italic gene names: \`c("WT", "\*Gene1\* cKO")\`

- legend.title:

  Title of the colour legend, default is "Signal"

- profile:

  Whether to draw the mean profile on top, default is TRUE

- profile.height:

  Height of the profile in inches, default is 0.6

- panel.width:

  Width of each heatmap in inches. If NULL (default), 0.9, or wider when
  the axis labels would overlap (e.g. scaled regions with short flanks)

- panel.height:

  Height of the heatmaps in inches, default is 3.0

- raster.dpi:

  Resolution of the rasterized heatmap bodies, default is 1000

## Value

A ComplexHeatmap `HeatmapList` (a `Heatmap` for a single matrix): print
it to draw it, or save it with
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)

## Details

**Input.** Each matrix has one row per region (the same regions in the
same order in every matrix) and one column per bin, from upstream to
downstream, already normalised (e.g. CPM): normalisation is an
analytical choice made upstream. Two layouts, as deepTools
`computeMatrix`:

- reference point (\`body.bins = 0\`): bins from \`upstream\` bp before
  a point (TSS, peak centre) to \`downstream\` bp after it;

- scale regions (\`body.bins \> 0\`): \`upstream\` bp before the region,
  the region itself scaled to \`body.bins\` bins, and \`downstream\` bp
  after it.

The flank bins are of one width, so a matrix of \`n\` columns has \`(n -
body.bins) \* upstream / (upstream + downstream)\` upstream bins.
Matrices from
[`EnrichedHeatmap::normalizeToMatrix()`](https://rdrr.io/pkg/EnrichedHeatmap/man/normalizeToMatrix.html)
carry their own layout, and \`upstream\`, \`downstream\` and
\`body.bins\` are then read from them.

**Rows.** By default the rows are sorted by their mean signal over all
matrices, highest on top (deepTools' default). Regions are not
clustered. With \`row.split\`, each group of regions is a block, sorted
within itself, marked by a bar and named on the left; the profiles on
top then show one line per group of regions, in its colour.

**Colours.** One scale for all panels: from 0 (white) to the 99th
percentile of all values by default (\`max.cutoff\`), so that a few very
high bins do not wash out the rest. Signed values (e.g. log2 ratios to a
control) get a diverging scale centred at 0.

## See also

[`plot_profile`](https://j-y26.github.io/bioToolkit/reference/plot_profile.md)
for the mean profiles alone,
[`save_plot`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)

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
ht <- plot_profile_heatmap(mats, upstream = 3000, legend.title = "CPM")
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
# Files with and without the legend
save_figure_set(ht, file.path(tempdir(), "tss_heatmap"), formats = "pdf")

# Sorted by the WT signal, regions in two groups
plot_profile_heatmap(
    mats,
    upstream = 3000,
    row.order = order(rowMeans(mats$WT), decreasing = TRUE),
    row.split = rep(c("Bound", "Unbound"), each = 150)
)
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
#> 'magick' package is suggested to install to give better rasterization.
#> 
#> Set `ht_opt$message = FALSE` to turn off this message.
```
