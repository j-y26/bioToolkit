# Genomic signal: profiles around regions

**Question:** how does the signal around a set of regions (TSSs, peaks,
gene bodies) differ between samples or conditions, and in which regions?

| Function | Shows | Best for |
|----|----|----|
| [`plot_profile_heatmap()`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md) | one heatmap per sample, side by side: a row per region, the mean profile on top | every region, sorted, compared across samples (deepTools `plotHeatmap`) |
| [`plot_profile()`](https://j-y26.github.io/bioToolkit/reference/plot_profile.md) | the mean profiles alone, one line per sample | the average shape, in a small panel (deepTools `plotProfile`) |

Both take a **named list of region × bin matrices**, one per sample or
condition, with the same regions in the same order. The values are drawn
as given: normalise them upstream (e.g. CPM), since that is an
analytical choice. Two layouts, as deepTools `computeMatrix`:

- **reference point**: bins around one point (TSS, peak centre), with
  `upstream` / `downstream` in bp;
- **scaled regions**: the region (e.g. gene body) scaled to `body.bins`
  bins, between `upstream` and `downstream` flanks.

Matrices from
[`EnrichedHeatmap::normalizeToMatrix()`](https://rdrr.io/pkg/EnrichedHeatmap/man/normalizeToMatrix.html)
carry their layout and need none of these arguments. Computing the
matrices is left to EnrichedHeatmap or deepTools.

**Data:** simulated. Chromatin accessibility at 2,000 TSSs (3 kb on each
side, 100 bp bins) in a wild type and a knockout: each TSS has a peak
whose height varies between TSSs; 400 of them open further in the
knockout.

``` r

set.seed(1)
n_regions <- 2000
# Bin centres, in kb from the TSS: 60 bins of 100 bp
pos <- seq(-2.95, 2.95, by = 0.1)
# A peak at the TSS, 1 at its top
peak <- exp(-(pos / 0.4)^2)
# Accessibility of each TSS, and the TSSs that open in the knockout
strength <- rlnorm(n_regions, meanlog = 1, sdlog = 0.6)
gained <- seq_len(n_regions) <= 400
simulate <- function(gain) {
    height <- strength * ifelse(gained, gain, 1)
    noise <- matrix(rexp(n_regions * length(pos), rate = 2), n_regions)
    outer(height, peak) + noise
}
tss <- list(WT = simulate(1), KO = simulate(2.5))
dim(tss$WT)
#> [1] 2000   60
region_group <- ifelse(gained, "Gained", "Stable")
```

## Profile heatmap

``` r

plot_profile_heatmap(
    tss,
    upstream = 3000,
    legend.title = "CPM"
)
```

![](profiles_files/figure-html/heatmap-1.png)

The panels share everything that makes them comparable: the row order
(by default the mean signal over all matrices, highest first, as
deepTools), the colour scale (0 to the 99th percentile of all values;
`max.cutoff`) and the axis of the profiles on top. Each panel is as wide
as its axis labels need (`panel.width`) and 3 in tall (`panel.height`);
the heatmap bodies are rasterized at 1000 dpi (`raster.dpi`), so PDFs
stay small. The result is a ComplexHeatmap figure: save it with
[`save_plot()`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)
or
[`save_figure_set()`](https://j-y26.github.io/bioToolkit/reference/save_figure_set.md)
(see [Saving](#saving)).

### Variants

- `row.split`
- `row.order`
- Scaled regions
- Signed values
- From `normalizeToMatrix()`

Regions in groups, drawn as blocks, with one profile line per group in
its colour (`row.split.cols`):

``` r

plot_profile_heatmap(
    tss,
    upstream = 3000,
    row.split = region_group,
    legend.title = "CPM"
)
```

![](profiles_files/figure-html/heatmap-split-2.png)

A factor gives the order of the groups; otherwise they come in their
order of appearance.

Rows in any order, e.g. by the wild-type signal alone (`"none"` keeps
the order of the matrices):

``` r

plot_profile_heatmap(
    tss,
    upstream = 3000,
    row.order = order(rowMeans(tss$WT), decreasing = TRUE),
    legend.title = "CPM"
)
```

![](profiles_files/figure-html/heatmap-order-3.png)

Gene bodies scaled to 40 bins between 2 kb flanks (20 bins each). Here a
signal that rises along the body, lower in the knockout:

``` r

n_genes <- 1000
body <- c(rep(0.1, 20), seq(0.3, 1, length.out = 40), rep(0.1, 20))
level <- rlnorm(n_genes, meanlog = 0.5, sdlog = 0.5)
simulate_body <- function(scale) {
    noise <- matrix(rexp(n_genes * length(body), rate = 4), n_genes)
    outer(level * scale, body) + noise
}
genes <- list(WT = simulate_body(1), KO = simulate_body(0.6))
plot_profile_heatmap(
    genes,
    upstream = 2000,
    body.bins = 40,
    legend.title = "CPM"
)
```

![](profiles_files/figure-html/heatmap-scaled-4.png)

The labels “TSS” and “TES” are the deepTools defaults (`point.labels`).

A difference (here the log2 ratio of knockout to wild type) is drawn on
a diverging scale centred on 0, from the 1st to the 99th percentile:

``` r

log_ratio <- log2((tss$KO + 0.5) / (tss$WT + 0.5))
plot_profile_heatmap(
    list("KO / WT" = log_ratio),
    upstream = 3000,
    row.split = region_group,
    legend.title = "log2 ratio"
)
```

![](profiles_files/figure-html/heatmap-signed-5.png)

[`EnrichedHeatmap::normalizeToMatrix()`](https://rdrr.io/pkg/EnrichedHeatmap/man/normalizeToMatrix.html)
turns a signal (here simulated windows of 50 bp with a score) and
regions (TSSs) into a matrix that knows its layout:

``` r

tss_sites <- GenomicRanges::GRanges(
    "chr1",
    IRanges::IRanges(seq(1e5, by = 5e4, length.out = 300), width = 1)
)
# Windows of 50 bp within 4 kb of each TSS, scored by a peak at the TSS
simulate_track <- function(gain) {
    starts <- unlist(lapply(
        GenomicRanges::start(tss_sites),
        function(s) seq(s - 4000, s + 3950, by = 50)
    ))
    windows <- GenomicRanges::GRanges("chr1", IRanges::IRanges(starts, width = 50))
    d <- GenomicRanges::distance(windows, tss_sites[rep(seq_along(tss_sites), each = 160)])
    height <- rep(rlnorm(length(tss_sites), 1, 0.6) * gain, each = 160)
    windows$score <- height * exp(-(d / 400)^2) + rexp(length(windows), 2)
    windows
}
nm <- lapply(
    list(WT = simulate_track(1), KO = simulate_track(2)),
    EnrichedHeatmap::normalizeToMatrix,
    target = tss_sites,
    value_column = "score",
    extend = 3000,
    w = 100,
    mean_mode = "w0"
)
plot_profile_heatmap(nm, legend.title = "Score")
```

![](profiles_files/figure-html/heatmap-normalize-6.png)

## Mean profiles

[`plot_profile()`](https://j-y26.github.io/bioToolkit/reference/plot_profile.md)
draws the mean profiles alone, one line per matrix; groups of regions
(`row.split`) become panels, and `se = TRUE` adds a band of ±1 standard
error of the mean:

``` r

plot_profile(
    tss,
    upstream = 3000,
    row.split = region_group,
    se = TRUE,
    y.title = "Mean CPM"
)
```

![](profiles_files/figure-html/profile-7.png)

Panels are 2 × 1.5 in (`panel.width`, `panel.height`), with up to 4 per
row (`ncol`); the line colours are `cols`. The source data hold the mean
(and standard error) per matrix, group and bin.

## Saving

[`plot_profile_heatmap()`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md)
returns a ComplexHeatmap figure (a `HeatmapList`), which
[`save_plot()`](https://j-y26.github.io/bioToolkit/reference/save_plot.md)
measures and writes at its size, with the same font, resolution and
transparent background as the ggplots.
[`save_figure_set()`](https://j-y26.github.io/bioToolkit/reference/save_figure_set.md)
writes it without and with its legend (see [Figure
essentials](https://j-y26.github.io/bioToolkit/articles/figures.html#complexheatmap-figures)):

``` r

ht <- plot_profile_heatmap(tss, upstream = 3000, legend.title = "CPM")
save_plot(ht, "tss_heatmap.pdf")
save_figure_set(ht, "figures/tss_heatmap")
```

Each figure has its own colour scale;
[`save_legend()`](https://j-y26.github.io/bioToolkit/reference/save_legend.md)
writes the colour bar of one on its own, in a folder of legends:

``` r

save_legend(ht, "figures/legends", "tss_heatmap_cpm")
```

Panel titles, names of groups of regions and the legend title read the
markup of
[`rich_labels()`](https://j-y26.github.io/bioToolkit/reference/rich_labels.md),
e.g. a genotype with its gene in italics:
`titles = c("WT", "*Gene1* cKO")`.
