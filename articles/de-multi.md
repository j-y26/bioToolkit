# Differential expression: many comparisons

**Question:** across several comparisons, how many genes change, which
genes and gene programs change where, and do two comparisons agree?

| Function | Shows | Best for |
|----|----|----|
| [`plot_multi_volcano()`](https://j-y26.github.io/bioToolkit/reference/plot_multi_volcano.md) | the genes of each comparison, one column each | the size and shape of each response |
| [`plot_de_dots()`](https://j-y26.github.io/bioToolkit/reference/plot_de_dots.md) | chosen genes × comparisons: fold change and significance | specific genes across comparisons |
| [`plot_violin()`](https://j-y26.github.io/bioToolkit/reference/plot_violin.md) | the fold changes of gene groups (programs and the background), per comparison | whether a whole program shifts |
| [`plot_heatmap()`](https://j-y26.github.io/bioToolkit/reference/plot_heatmap.md) | any matrix or long table as tiles | one number per program (or gene) and comparison; genes across samples |
| [`plot_fc_quadrant()`](https://j-y26.github.io/bioToolkit/reference/plot_fc_quadrant.md) | fold changes of one comparison against another | whether two responses agree |

[`plot_multi_volcano()`](https://j-y26.github.io/bioToolkit/reference/plot_multi_volcano.md),
[`plot_de_dots()`](https://j-y26.github.io/bioToolkit/reference/plot_de_dots.md)
and
[`plot_fc_quadrant()`](https://j-y26.github.io/bioToolkit/reference/plot_fc_quadrant.md)
read their input with
[`standardize_de()`](https://j-y26.github.io/bioToolkit/reference/standardize_de.md)
(see [DE: one
comparison](https://j-y26.github.io/bioToolkit/articles/de-single.md)):
a **named list** of DE tables (names are the comparisons), or one long
table with a comparison column (`comparison.col`, e.g. `"cluster"` for
[`Seurat::FindAllMarkers()`](https://satijalab.org/seurat/reference/FindAllMarkers.html)).

As in the single-cell plots, the comparisons play the part of `group.by`
(the units compared, marked by their colour) and the optional `groups`
of comparisons (e.g. a lineage above its cell types) that of `split.by`:
blocks marked by a bar and a name, black by default (`groups.cols`),
opposite the comparison names (`groups.side`).

**Data:** interferon-β (IFN-β) vs control in each cell type of the PBMCs
of [Kang et al. 2018](https://doi.org/10.1038/nbt.4042): counts summed
per donor, condition and cell type (pseudobulk), edgeR quasi-likelihood
test paired by donor, for the 6 cell types with at least 10 cells in
every sample. Testing samples rather than cells avoids the inflated
p-values of per-cell tests, which treat cells as replicates.

``` r

de <- docs_kang_de()
names(de)
#> [1] "CD4 T"       "CD8 T"       "NK"          "B"           "CD14 Mono"  
#> [6] "FCGR3A Mono"
# DE genes per cell type
vapply(de, function(t) sum(t$FDR < 0.05), integer(1))
#>       CD4 T       CD8 T          NK           B   CD14 Mono FCGR3A Mono 
#>        1392         228         461         565        2510        1057
```

## Multi-comparison volcano

One column per comparison, marked by a strip of its colour and its name
on top: genes at their log2 fold change, the up- and down-regulated ones
each spread by their density, so the shape of each response shows; the
non-significant genes spread evenly in light grey behind them; the
cutoffs (±`logfc.cutoff`, default 1) as dashed lines; counts of up- and
down-regulated genes above and below.

``` r

plot_multi_volcano(de)
```

![](de-multi_files/figure-html/multi-1.png)

CD14 monocytes respond with the most genes; the top genes of every cell
type include interferon-stimulated genes. Colour is the −log10 adjusted
p-value (warm for up, cool for down), saturating at the 95th percentile
of the DE genes; each side of the colour bar ends at its own most
significant gene, so the direction with weaker p-values is not faded.

### Variants

- `groups`
- `flip`
- `layout`
- `color.by`
- `order`
- Cutoffs and `show.ns`

A second level: comparisons of a group are drawn together, the group
marked by a bar and its name at the bottom (`groups.side = "labels"`
puts it at the top, beyond the comparison names).

``` r

lineage <- c(
    "CD4 T" = "Lymphoid",
    "CD8 T" = "Lymphoid",
    "NK" = "Lymphoid",
    "B" = "Lymphoid",
    "CD14 Mono" = "Myeloid",
    "FCGR3A Mono" = "Myeloid"
)
plot_multi_volcano(de, groups = lineage)
```

![](de-multi_files/figure-html/multi-groups-2.png)

Comparisons as rows: down-regulated genes on the left, up-regulated on
the right, the comparison names and strips on the left.
`comparison.cols` takes a palette name, or colours named by comparison
(e.g. the cell type colours of the embedding plots):

``` r

plot_multi_volcano(
    de,
    flip = TRUE,
    groups = lineage,
    comparison.cols = "okabe-ito",
    label.n = 2
)
```

![](de-multi_files/figure-html/multi-flip-3.png)

`"pvalue"` places genes across their column by −log10 adjusted p-value,
relative to the most significant gene on their side of 0 (each column is
a sideways volcano). It suits bulk results, where thousands of
non-significant genes would fill the column with grey in the default
layout; `"jitter"` spreads all genes uniformly.

``` r

plot_multi_volcano(de, layout = "pvalue")
```

![](de-multi_files/figure-html/multi-layout-4.png)

`"sharing"` colours genes by the number of comparisons they are DE in:
responses shared by all cell types versus specific to one. `"direction"`
uses one colour per direction.

``` r

plot_multi_volcano(de, color.by = "sharing", label = "none")
```

![](de-multi_files/figure-html/multi-sharing-5.png)

`"n_de"` puts the comparisons with the most DE genes first; `"cluster"`
groups comparisons with similar fold-change profiles.

``` r

plot_multi_volcano(de, order = "cluster", label.n = 2)
```

![](de-multi_files/figure-html/multi-order-6.png)

A lower `logfc.cutoff`, and only the DE genes (`show.ns = FALSE`):

``` r

plot_multi_volcano(
    de,
    show.ns = FALSE,
    logfc.cutoff = 0.5,
    label = "none"
)
```

![](de-multi_files/figure-html/multi-ns-7.png)

## DE dot plot

Chosen genes across comparisons: colour is the log2 fold change, size
the −log10 adjusted p-value, and non-significant results are faded. Each
comparison is marked by a coloured dot, as the groups of the single-cell
dot plot (`comparison.marker = "dot"`, `"strip"` or `"none"`). Without
`features`, the top `n` genes of each comparison:

``` r

plot_de_dots(de, n = 3)
```

![](de-multi_files/figure-html/dots-8.png)

The colour scale is centred on 0 and runs from the most negative to the
most positive fold change of the significant dots, each side to its own
full colour; give `logfc.limits` to share one scale between figures.

### Variants

- Gene groups
- `significance`
- Clustering and `flip`
- `groups`

A named list of genes draws groups of columns, marked by bars on top
(coloured with `feature.group.cols`):

``` r

genes <- list(
    "Interferon-stimulated" = c("ISG15", "IFI6", "IFIT1", "IFIT3", "MX1", "OAS1"),
    "Chemokines" = c("CXCL10", "CCL2", "CCL8")
)
plot_de_dots(de, features = genes)
```

![](de-multi_files/figure-html/dots-features-9.png)

`"grey"` draws non-significant results grey; `"hide"` leaves them out:

``` r

plot_de_dots(de, features = genes, significance = "grey")
```

![](de-multi_files/figure-html/dots-grey-10.png)

Genes and comparisons ordered by clustering of their fold changes; genes
as rows, comparisons as columns marked by colour strips:

``` r

plot_de_dots(
    de,
    n = 4,
    cluster.features = TRUE,
    cluster.comparisons = TRUE,
    flip = TRUE,
    comparison.marker = "strip"
)
```

![](de-multi_files/figure-html/dots-cluster-11.png)

Comparisons in groups of rows, each marked by a bar and its name (here
in colour, beyond the comparison names):

``` r

plot_de_dots(
    de,
    features = genes,
    groups = lineage,
    groups.cols = c(Lymphoid = "#2C5DA8", Myeloid = "#B5338A"),
    groups.side = "labels"
)
```

![](de-multi_files/figure-html/dots-groups-12.png)

## Gene programs: fold-change distributions

Does a whole program of genes move, and is the shift larger in some cell
types?
[`plot_violin()`](https://j-y26.github.io/bioToolkit/reference/plot_violin.md)
draws a numeric column of any long table: here the log2 fold changes of
the genes of two MSigDB Hallmark programs, and of the background (tested
genes in none of the programs below), in each cell type. `group.by`
gives the violins compared (filled by colour, named in the legend),
`split.by` the labelled blocks.

``` r

# Symbols shared by several genes carry their Ensembl ID ("CCL5_ENSG...")
symbol <- function(x) sub("_ENSG[0-9]+$", "", x)
hallmark <- docs_hallmark()
hallmark_sets <- split(hallmark$gene_symbol, hallmark$gs_name)
programs <- c(
    "IFN-α response" = "HALLMARK_INTERFERON_ALPHA_RESPONSE",
    "IFN-γ response" = "HALLMARK_INTERFERON_GAMMA_RESPONSE",
    "Inflammatory response" = "HALLMARK_INFLAMMATORY_RESPONSE",
    "TNF-α via NF-κB" = "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "IL-6 / JAK / STAT3" = "HALLMARK_IL6_JAK_STAT3_SIGNALING",
    "Oxidative phosphorylation" = "HALLMARK_OXIDATIVE_PHOSPHORYLATION",
    "MYC targets V1" = "HALLMARK_MYC_TARGETS_V1"
)
program_genes <- hallmark_sets[programs]
names(program_genes) <- names(programs)

# Long table: one row per gene and class in each cell type (a gene in two
# programs is in both)
fc_rows <- list()
for (ct in names(de)) {
    gene <- symbol(rownames(de[[ct]]))
    logfc <- de[[ct]]$logFC
    background <- !(gene %in% unlist(program_genes))
    fc_rows[[length(fc_rows) + 1]] <- data.frame(
        cell_type = ct,
        class = "Background",
        gene = gene[background],
        logFC = logfc[background]
    )
    for (p in names(program_genes)) {
        hit <- gene %in% program_genes[[p]]
        fc_rows[[length(fc_rows) + 1]] <- data.frame(
            cell_type = ct,
            class = p,
            gene = gene[hit],
            logFC = logfc[hit]
        )
    }
}
fc_long <- do.call(rbind, fc_rows)
fc_long$cell_type <- factor(fc_long$cell_type, levels = names(de))
fc_long$class <- factor(fc_long$class, levels = c("Background", names(programs)))
```

``` r

shown <- c("Background", "IFN-α response", "Oxidative phosphorylation")
two_programs <- fc_long$class %in% shown
plot_violin(
    droplevels(fc_long[two_programs, ]),
    value = "logFC",
    group.by = "class",
    split.by = "cell_type",
    hline = 0,
    cols = c("grey70", "#B5338A", "#2C5DA8")
)
```

![](de-multi_files/figure-html/violin-13.png)

The interferon-α response genes are shifted up in every cell type, most
in CD14 monocytes; oxidative phosphorylation genes sit on the
background, a little below it in the monocytes. A box marks the median
and quartiles, and up to `pt.n` genes per violin (1,500) are drawn as
points, all at one size chosen from the largest number of points in a
violin. The view is zoomed to the 1st to 99th percentile of each violin
(`limits`); densities and boxes use all values. The comparison is
descriptive: genes of one program are not independent of each other, so
no p-value is drawn for program vs background.

### Variants

- `limits`
- `flip` and `show.n`
- `group.labels`

`limits = NULL` shows every value; numbers or quantiles set either end,
e.g. `c(-2, "q99")`:

``` r

plot_violin(
    droplevels(fc_long[two_programs, ]),
    value = "logFC",
    group.by = "class",
    split.by = "cell_type",
    limits = NULL,
    hline = 0,
    cols = c("grey70", "#B5338A", "#2C5DA8")
)
```

![](de-multi_files/figure-html/violin-limits-14.png)

Violins along the rows, with the number of genes of each:

``` r

plot_violin(
    droplevels(fc_long[two_programs, ]),
    value = "logFC",
    group.by = "class",
    split.by = "cell_type",
    flip = TRUE,
    show.n = TRUE,
    hline = 0,
    points = FALSE,
    cols = c("grey70", "#B5338A", "#2C5DA8")
)
```

![](de-multi_files/figure-html/violin-flip-15.png)

`"axis"` names each violin under it, in place of the legend:

``` r

plot_violin(
    droplevels(fc_long[two_programs, ]),
    value = "logFC",
    group.by = "class",
    split.by = "cell_type",
    group.labels = "axis",
    hline = 0,
    cols = c("grey70", "#B5338A", "#2C5DA8")
)
```

![](de-multi_files/figure-html/violin-axis-16.png)

## Heatmap

[`plot_heatmap()`](https://j-y26.github.io/bioToolkit/reference/plot_heatmap.md)
draws any matrix, or a long table, as tiles of a fixed size
(`cell.width`, `cell.height`), in the order given: no clustering. Here
the violins above become one number per program and cell type: the shift
of the program’s median log2 fold change from the background’s median.

``` r

medians <- aggregate(logFC ~ cell_type + class, data = fc_long, FUN = median)
background <- medians[medians$class == "Background", ]
shift <- medians[medians$class != "Background", ]
background_median <- background$logFC[match(shift$cell_type, background$cell_type)]
shift$shift <- shift$logFC - background_median
head(shift, 3)
#>   cell_type          class    logFC    shift
#> 7     CD4 T IFN-α response 2.489777 2.531231
#> 8     CD8 T IFN-α response 2.248340 2.305924
#> 9        NK IFN-α response 2.058381 2.115949

plot_heatmap(
    shift,
    value = "shift",
    feature.col = "class",
    group.by = "cell_type",
    italic.genes = FALSE,
    fill.title = "Shift\n(median log2FC)"
)
```

![](de-multi_files/figure-html/shift-17.png)

In a long table, `feature.col` gives the rows (in the order of its
factor levels), `group.by` the columns (each marked by its colour, as
the comparisons of the dot plot), and `split.by`, when given, blocks of
columns. Signed values get the diverging scale centred on 0, each side
reaching its full colour at its own extreme; values that are all ≥ 0 a
sequential one from 0.

### Variants

- A matrix, `marks` and `split.by`
- Samples: `column.data` and `scale`
- `flip`

A matrix of genes × cell types (log2 fold changes), genes in blocks (a
named list of `features`), significant results marked by `marks` (a
logical matrix draws “\*” where TRUE; any text matrix works), cell types
in blocks of their lineage from `column.data`. Genes not tested in a
cell type are grey:

``` r

gene_ids <- unique(unlist(genes))
de_matrix <- function(column) {
    m <- vapply(
        de,
        function(t) t[match(gene_ids, symbol(rownames(t))), column],
        numeric(length(gene_ids))
    )
    rownames(m) <- gene_ids
    m
}
lfc <- de_matrix("logFC")
fdr <- de_matrix("FDR")
cell_types <- data.frame(lineage = lineage, row.names = names(lineage))
plot_heatmap(
    lfc,
    features = genes,
    column.data = cell_types,
    split.by = "lineage",
    marks = fdr < 0.05,
    fill.title = "log2FC"
)
```

![](de-multi_files/figure-html/heatmap-matrix-18.png)

Genes across the 24 samples of bulk RNA-seq of macrophages ([Alasoo et
al. 2018](https://doi.org/10.1038/s41588-018-0046-7); naive, IFN-γ,
*Salmonella* and both, 6 donors): log2 CPM of the 6 most variable
expressed genes of two Hallmark programs, z-scored per gene
(`scale = "row"`). `column.data` holds a row per sample; `group.by`
orders the columns by condition and marks them, with a legend:

``` r

mac <- docs_macrophage()
log_cpm <- log2(t(t(mac$counts) / colSums(mac$counts)) * 1e6 + 1)
# The most variable genes of a set among those expressed (mean log2 CPM > 2)
top_variable <- function(genes, n = 6) {
    genes <- intersect(genes, rownames(log_cpm))
    genes <- genes[rowMeans(log_cpm[genes, ]) > 2]
    v <- apply(log_cpm[genes, ], 1, stats::var)
    names(sort(v, decreasing = TRUE))[seq_len(n)]
}
ifng <- top_variable(hallmark_sets$HALLMARK_INTERFERON_GAMMA_RESPONSE)
tnfa <- top_variable(setdiff(hallmark_sets$HALLMARK_TNFA_SIGNALING_VIA_NFKB, ifng))
plot_heatmap(
    log_cpm,
    features = list("IFN-γ response" = ifng, "TNF-α via NF-κB" = tnfa),
    column.data = mac$samples,
    group.by = "condition",
    scale = "row"
)
```

![](de-multi_files/figure-html/heatmap-samples-19.png)

z-scores compare the samples within each gene, not genes with each
other; `scale = "column"` z-scores each sample across the genes drawn.

Features as columns, the columns of the data as rows:

``` r

plot_heatmap(
    shift,
    value = "shift",
    feature.col = "class",
    group.by = "cell_type",
    italic.genes = FALSE,
    fill.title = "Shift\n(median log2FC)",
    flip = TRUE
)
```

![](de-multi_files/figure-html/heatmap-flip-20.png)

## Quadrant plot

The fold changes of two comparisons against each other. Genes
significant in both are coloured by whether they change the same way:
consistently up, consistently down, or in opposite directions
(inconsistent); all others are grey. Counts of these genes in each
quadrant, and the correlation of the fold changes above the panel. Do
monocytes and B cells respond to IFN-β with the same genes?

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["B"]],
    name.x = "CD14 Mono",
    name.y = "B",
    label.n = 3
)
```

![](de-multi_files/figure-html/quadrant-21.png)

Most genes changed in both change in the same direction (top-right and
bottom-left), and B cells respond to fewer genes, more weakly (the cloud
lies below the diagonal on the right). “Consistent” needs significance
in both comparisons: a gene significant in one only is among the others,
whatever its sign in the other.

### Variants

- `color.by`
- `trend`
- Two treatments
- `categories` and `cor.on`
- `label = "selected"`
- Peaks to genes: `map.y`

`color.by = "direction"` keeps only the consistent genes in colour
(genes changed in opposite directions join the others, and only the
top-right and bottom-left are counted). `color.by = "significance"`
colours where each gene is significant: in both (same or opposite
direction), in one only, or in neither.

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["B"]],
    name.x = "CD14 Mono",
    name.y = "B",
    color.by = "direction",
    label = "none"
)
```

![](de-multi_files/figure-html/quadrant-color-by-22.png)

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["B"]],
    name.x = "CD14 Mono",
    name.y = "B",
    color.by = "significance",
    label = "none"
)
```

![](de-multi_files/figure-html/quadrant-color-by-23.png)

A least-squares line of y on x, fitted on the genes of the correlation
(`cor.on`), with a 95% band (`trend.interval`): “confidence” (default)
shows where the fitted line lies, as `geom_smooth(method = "lm")` draws
it, and is very narrow with many genes; “prediction” shows where 95% of
the genes are expected to fall around the line. Both fold changes are
noisy estimates, which biases a least-squares slope toward 0 (regression
dilution): the line shows the trend, but its slope is not the ratio of
the two responses.

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["B"]],
    name.x = "CD14 Mono",
    name.y = "B",
    cor.on = "significant",
    trend = TRUE,
    trend.interval = "prediction",
    label = "none"
)
```

![](de-multi_files/figure-html/quadrant-trend-24.png)

The comparisons can come from different experiments, tools or designs.
Here, macrophages ([Alasoo et
al. 2018](https://doi.org/10.1038/s41588-018-0046-7)) stimulated with
IFN-γ or infected with *Salmonella*, each against naive, paired by
donor. Fold change cutoffs are set per comparison (`logfc.cutoff.x`,
`logfc.cutoff.y`; likewise `padj.cutoff.x`, `padj.cutoff.y`) and drawn
as thin dashed lines:

``` r

mac <- docs_macrophage()
counts <- filter_low_expression_genes(mac$counts, min_group_size = 6)
y <- edgeR::normLibSizes(edgeR::DGEList(counts))
design <- model.matrix(~ donor + condition, data = mac$samples)
fit <- edgeR::glmQLFit(y, design)
test_ifng <- edgeR::glmQLFTest(fit, coef = "conditionIFNg")
test_sl1344 <- edgeR::glmQLFTest(fit, coef = "conditionSL1344")
de_ifng <- edgeR::topTags(test_ifng, n = Inf)
de_sl1344 <- edgeR::topTags(test_sl1344, n = Inf)
plot_fc_quadrant(
    de_ifng,
    de_sl1344,
    name.x = "IFN-γ",
    name.y = "Salmonella",
    logfc.cutoff.x = 1,
    logfc.cutoff.y = 1
)
```

![](de-multi_files/figure-html/quadrant-mac-25.png)

With `color.by = "significance"`, colour only genes significant in both;
correlation of the genes significant in either comparison:

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["CD4 T"]],
    name.x = "CD14 Mono",
    name.y = "CD4 T",
    color.by = "significance",
    categories = "both",
    cor.on = "significant",
    correlation = "pearson"
)
```

![](de-multi_files/figure-html/quadrant-both-26.png)

``` r

plot_fc_quadrant(
    de[["CD14 Mono"]],
    de[["B"]],
    name.x = "CD14 Mono",
    name.y = "B",
    label = "selected",
    label.features = c("ISG15", "CXCL10", "IFIT1", "MX1")
)
```

![](de-multi_files/figure-html/quadrant-selected-27.png)

To compare RNA with chromatin (ATAC, ChIP, CUT&RUN), map the peaks of
`de.y` to genes with `map.y` (e.g. from a ChIPseeker annotation); with
several peaks per gene, the most significant one is used
(`map.summary`). The peak table below is **simulated** from the monocyte
RNA fold changes, only to show the input format:

``` r

rna <- de[["CD14 Mono"]]
set.seed(1)
genes_with_peaks <- sample(rownames(rna), 3000)
n_peaks <- sample(1:3, length(genes_with_peaks), replace = TRUE)
peak_gene <- rep(genes_with_peaks, n_peaks)
peak_logfc <- 0.5 * rna[peak_gene, "logFC"] + rnorm(length(peak_gene), sd = 0.6)
peaks <- data.frame(
    logFC = peak_logfc,
    row.names = paste0("peak_", seq_along(peak_gene))
)
peaks$PValue <- 2 * pnorm(-abs(peaks$logFC) / 0.4)
peaks$FDR <- p.adjust(peaks$PValue, "BH")
peak_to_gene <- data.frame(peak = rownames(peaks), gene = peak_gene)
head(peak_to_gene, 3)
#>     peak     gene
#> 1 peak_1 CYB561D2
#> 2 peak_2  PLEKHF2
#> 3 peak_3  PLEKHF2

plot_fc_quadrant(
    rna,
    peaks,
    name.x = "RNA",
    name.y = "ATAC (simulated)",
    map.y = peak_to_gene
)
```

![](de-multi_files/figure-html/quadrant-peaks-28.png)
