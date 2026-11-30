# Grid of pathway enrichment across comparisons

Shows gene sets (rows) across comparisons (columns), e.g. the Hallmark
sets across cell types: colour is the normalized enrichment score (GSEA)
or adjusted p-value (over-representation), size the adjusted p-value or
the number of genes, and non-significant results are faded. For the top
gene sets of one or a few results, see
[`plot_enrichment_dots`](https://j-y26.github.io/bioToolkit/reference/plot_enrichment_dots.md).

## Usage

``` r
plot_enrichment_grid(
  enrichment,
  terms = NULL,
  comparisons = NULL,
  n = 5,
  fill = NULL,
  size = NULL,
  padj.cutoff = 0.05,
  padj.scale = c("log", "-log10", "linear"),
  significance = c("fade", "grey", "hide"),
  size.max = NULL,
  cluster.terms = TRUE,
  term.replace = NULL,
  wrap.width = 40,
  cols = NULL,
  comparison.marker = c("none", "dot", "strip"),
  comparison.cols = NULL,
  comparison.group.cols = NULL,
  comparison.group.side = c("opposite", "labels"),
  term.group.cols = NULL,
  term.group.side = c("opposite", "labels"),
  group.bar.width = 3.5,
  flip = FALSE,
  cell.width = 0.18,
  cell.height = 0.18,
  legend.position = c("right", "left", "top", "bottom", "none"),
  bg = "transparent",
  ...
)
```

## Arguments

- enrichment:

  Results of
  [`standardize_enrichment`](https://j-y26.github.io/bioToolkit/reference/standardize_enrichment.md),
  or anything it reads (a table, a clusterProfiler result, or a named
  list of them, one per comparison)

- terms:

  Gene sets to show (names after cleaning, or the original
  \`term_id\`s): a character vector, or a named list (groups of rows).
  If NULL (default), the \`n\` most significant of each comparison,
  combined

- comparisons:

  Comparisons to show, in this order: a character vector, or a named
  list (groups of comparisons, marked by bars and named, e.g.
  \`list(Lymphoid = c("B", "NK"), Myeloid = c("CD14 Mono"))\`). If NULL
  (default), all of them, in their level order. A comparison can be in
  only one group

- n:

  Number of top gene sets per comparison when \`terms\` is NULL, default
  is 5

- fill:

  What the colour shows: "nes" or "padj" (adjusted p-value, see
  \`padj.scale\`). If NULL (default), "nes" when the results have NES
  (GSEA), else "padj"

- size:

  What the dot size shows: "padj" (larger for smaller adjusted p-values:
  size grows with -log10 padj), "count" or "gene_ratio". If NULL
  (default), "padj" when colour shows NES, else "count"

- padj.cutoff:

  Adjusted p-value below which a result is significant, default is 0.05

- padj.scale:

  How adjusted p-values are coloured (with \`fill = "padj"\`): "log"
  (default; on the -log10 scale, the legend labelled in adjusted
  p-values, e.g. 0.01 and \\10^{-5}\\), "-log10" (legend in -log10 padj)
  or "linear" (linear in the adjusted p-value; sets below about 0.001
  then look alike, so it suits results of one order of magnitude). The
  smallest adjusted p-value is always the darkest. With \`size =
  "padj"\`, the size legend is labelled in adjusted p-values too, unless
  "-log10"

- significance:

  "fade" (default; significant dots opaque with a dark ring, the others
  faded), "grey" (non-significant dots grey) or "hide"

- size.max:

  Value drawn as the largest dot (larger values are drawn at that size).
  If NULL (default), 10 for -log10 adjusted p-values, else the largest
  value

- cluster.terms:

  Whether to order gene sets by hierarchical clustering of their colour
  values across comparisons (within their groups), default is TRUE.
  Otherwise in the order given, or by the first comparison's value

- term.replace:

  Replacements in gene set names, applied after cleaning: a named
  character vector of regular expressions and their replacements, e.g.
  \`c("Extracellular matrix" = "ECM")\`. Default is NULL

- wrap.width:

  Gene set names are wrapped onto lines of at most this many characters,
  default is 40

- cols:

  Colours of the colour scale: NULL (default; "blue-magenta" for NES,
  "seq-purple" for adjusted p-values), a palette name or colours from
  low to high (from the least to the most significant for adjusted
  p-values)

- comparison.marker:

  How each comparison is marked with its colour next to its name: "none"
  (default), "dot" (a coloured dot) or "strip" (a colour strip), as the
  groups of
  [`DotPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DotPlot_bioToolkit.md)

- comparison.cols:

  Colours of the comparison markers: NULL (default) for the colours
  [`DimPlot_bioToolkit`](https://j-y26.github.io/bioToolkit/reference/DimPlot_bioToolkit.md)
  gives the comparisons in their level order ("scanpy-20" up to 20), so
  that cell types match their colours in an embedding; a qualitative
  palette name, or colours named by comparison (or in level order)

- comparison.group.cols:

  Colours of the bars marking the groups of comparisons (a named list of
  \`comparisons\`): NULL (default) for black bars, a qualitative palette
  name, or colours named by group

- comparison.group.side:

  Side of the comparison groups: "opposite" (default; opposite the
  comparison names: on top, or on the right with \`flip = TRUE\`) or
  "labels" (beyond the comparison names)

- term.group.cols:

  Colours of the bars marking the groups of gene sets (a named list of
  \`terms\`): NULL (default) for black bars, a qualitative palette name,
  or colours named by group

- term.group.side:

  Side of the gene set groups: "opposite" (default; opposite the gene
  set names: on the right, or on top with \`flip = TRUE\`) or "labels"
  (beyond the gene set names)

- group.bar.width:

  Thickness of the bars marking the groups of gene sets and of
  comparisons, in points, default is 3.5

- flip:

  Whether to draw comparisons as rows and gene sets as columns, default
  is FALSE

- cell.width, cell.height:

  Width of a column and height of a row in inches, default is 0.18

- legend.position:

  Position of the legends, default is "right"

- bg:

  Background colour, default is "transparent"

- ...:

  Arguments to
  [`standardize_enrichment`](https://j-y26.github.io/bioToolkit/reference/standardize_enrichment.md)
  when \`enrichment\` is not standardized yet (e.g. \`comparison.col\`)

## Value

A ggplot object; its source data
([`export_source_data`](https://j-y26.github.io/bioToolkit/reference/export_source_data.md))
are the plotted rows of the standardized table (with
\`comparison_group\` when comparisons are grouped)

## See also

[`plot_enrichment_dots`](https://j-y26.github.io/bioToolkit/reference/plot_enrichment_dots.md),
[`plot_enrichment_bars`](https://j-y26.github.io/bioToolkit/reference/plot_enrichment_bars.md),
[`standardize_enrichment`](https://j-y26.github.io/bioToolkit/reference/standardize_enrichment.md)

## Examples

``` r
set.seed(1)
sets <- paste0("HALLMARK_SET_", 1:12)
gsea <- function() data.frame(pathway = sets, pval = runif(12)^3, NES = rnorm(12, sd = 1.5),
                              size = 100)
res <- lapply(list(A = gsea(), B = gsea(), C = gsea()), function(d) {
    d$padj <- p.adjust(d$pval, "BH")
    d
})
plot_enrichment_grid(res, n = 4)

# Comparisons in groups (bars), each marked by a coloured dot
plot_enrichment_grid(res, n = 4,
                     comparisons = list(G1 = c("A", "B"), G2 = "C"),
                     comparison.marker = "dot")

```
