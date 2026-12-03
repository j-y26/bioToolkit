# Saving ComplexHeatmap figures and figure sets

# A small heatmap with a fixed body size and no legends of its own
fixed_heatmap <- function(name = "z") {
    m <- matrix(
        seq(-2, 2, length.out = 30),
        nrow = 5,
        dimnames = list(paste0("Gene", 1:5), paste0("S", 1:6))
    )
    ComplexHeatmap::Heatmap(
        m,
        name = name,
        width = grid::unit(1.2, "in"),
        height = grid::unit(1, "in"),
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_heatmap_legend = FALSE
    )
}

test_that("save_plot sizes a ComplexHeatmap to fit and keeps it transparent", {
    skip_if_not_installed("ComplexHeatmap")
    skip_if_not_installed("png")
    ht <- fixed_heatmap()
    f <- tempfile(fileext = ".pdf")
    dims <- save_plot(ht, f)
    expect_true(file.exists(f))
    # Body plus row / column names: larger than the body, but not by much
    expect_gt(dims[["width"]], 1.2)
    expect_lt(dims[["width"]], 2.5)
    expect_gt(dims[["height"]], 1)
    expect_lt(dims[["height"]], 2)
    g <- tempfile(fileext = ".png")
    dims_png <- save_plot(ht, g, dpi = 100)
    img <- png::readPNG(g)
    expect_equal(dim(img)[2], round(dims_png[["width"]] * 100), tolerance = 1)
    # draw()'s white background is replaced by the transparent default
    expect_equal(img[1, 1, 4], 0)
    # A title from draw.args makes the figure taller
    dims_title <- save_plot(ht, f, draw.args = list(column_title = "Title"))
    expect_gt(dims_title[["height"]], dims[["height"]])
})

test_that("save_plot needs a size for heatmaps without a fixed body", {
    skip_if_not_installed("ComplexHeatmap")
    ht <- ComplexHeatmap::Heatmap(matrix(1:6, 2), name = "v")
    f <- tempfile(fileext = ".pdf")
    expect_error(save_plot(ht, f), "no fixed size")
    dims <- save_plot(ht, f, width = 3, height = 2)
    expect_equal(unname(dims), c(3, 2))
    expect_error(save_plot(fixed_heatmap(), f, draw.args = "x"), "must be a list")
})

test_that("save_plot saves ComplexHeatmap legends with a margin", {
    skip_if_not_installed("ComplexHeatmap")
    lgd <- ComplexHeatmap::Legend(
        labels = c("WT", "KO"),
        legend_gp = grid::gpar(fill = c("grey40", "#D55E00")),
        title = "Condition"
    )
    f <- tempfile(fileext = ".pdf")
    dims <- save_plot(lgd, f)
    expect_true(file.exists(f))
    # Margin of 9 pt on each side
    expect_gt(dims[["width"]], 2 * 9 / 72)
    expect_lt(dims[["width"]], 2)
})

test_that("save_plot saves a list of EnrichedHeatmaps", {
    skip_if_not_installed("EnrichedHeatmap")
    m <- matrix(seq_len(40 * 20) %% 7, nrow = 40)
    enriched <- function(name) {
        nm <- EnrichedHeatmap::as.normalizedMatrix(
            m,
            k_upstream = 10,
            k_downstream = 10,
            k_target = 0,
            extend = c(1000, 1000),
            signal_name = name,
            target_name = "TSS"
        )
        EnrichedHeatmap::EnrichedHeatmap(
            nm,
            name = name,
            width = grid::unit(0.9, "in"),
            height = grid::unit(2, "in"),
            top_annotation = ComplexHeatmap::HeatmapAnnotation(
                profile = EnrichedHeatmap::anno_enriched(height = grid::unit(0.5, "in"))
            )
        )
    }
    f <- tempfile(fileext = ".pdf")
    dims <- save_plot(enriched("a") + enriched("b"), f)
    expect_true(file.exists(f))
    # Two bodies of 0.9 in, the profiles above them
    expect_gt(dims[["width"]], 1.8)
    expect_gt(dims[["height"]], 2.5)
})

test_that("save_figure_set writes ggplots with and without the legend", {
    library(ggplot2)
    p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
        geom_point() +
        theme_bioToolkit() +
        panel_size_theme(1.5, 1.5)
    path <- file.path(tempfile(), "sub", "scatter")
    files <- save_figure_set(p, path, legend.file = TRUE)
    expect_equal(
        basename(files),
        c("scatter.pdf", "scatter.png", "scatter_withLegend.pdf", "scatter_withLegend.png",
          "scatter_legend.pdf", "scatter_legend.png")
    )
    expect_true(all(file.exists(files)))
    # The version with the legend is wider
    none <- save_plot(p + theme(legend.position = "none"), tempfile(fileext = ".pdf"))
    with <- save_plot(p, tempfile(fileext = ".pdf"))
    expect_gt(with[["width"]], none[["width"]])
    # An extension given in `path` is dropped
    files <- save_figure_set(p, paste0(path, ".pdf"), formats = "pdf")
    expect_equal(basename(files), c("scatter.pdf", "scatter_withLegend.pdf"))
    # Patchworks: both versions, but no legend file
    expect_length(save_figure_set(p | p, path, formats = "pdf"), 2)
    expect_error(save_figure_set(p | p, path, legend.file = TRUE), "not available for patchworks")
})

test_that("save_figure_set writes heatmaps with packed legends", {
    skip_if_not_installed("ComplexHeatmap")
    col <- grDevices::colorRampPalette(c("#2166AC", "white", "#B2182B"))(3)
    lgd <- list(
        ComplexHeatmap::Legend(at = c(-2, 0, 2), legend_gp = grid::gpar(fill = col), title = "z"),
        ComplexHeatmap::Legend(
            labels = c("WT", "KO"),
            legend_gp = grid::gpar(fill = c("grey40", "#D55E00")),
            title = "Condition"
        )
    )
    path <- file.path(tempfile(), "heatmap")
    files <- save_figure_set(fixed_heatmap(), path, formats = "png", legends = lgd,
                             legend.file = TRUE, dpi = 100)
    expect_equal(basename(files), c("heatmap.png", "heatmap_withLegend.png", "heatmap_legend.png"))
    skip_if_not_installed("png")
    width <- function(f) dim(png::readPNG(f))[2]
    # The legends are drawn beside the heatmap
    expect_gt(width(files[2]), width(files[1]) + 30)
    expect_error(save_figure_set(fixed_heatmap(), path, legend.file = TRUE), "needs `legends`")
    expect_error(save_figure_set(fixed_heatmap(), path, legends = list("x")), "Legend\\(\\) objects")
    expect_error(save_figure_set(lgd[[1]], path), "is a legend")
    expect_error(save_figure_set(1:3, path), "must be a ggplot")
})

test_that("save_figure_set refuses ComplexHeatmap legends for ggplots", {
    library(ggplot2)
    skip_if_not_installed("ComplexHeatmap")
    p <- ggplot(mtcars, aes(wt, mpg)) +
        geom_point() +
        panel_size_theme(1, 1)
    lgd <- ComplexHeatmap::Legend(labels = "a", title = "x")
    expect_error(save_figure_set(p, tempfile(), legends = list(lgd)), "for ComplexHeatmap figures")
})
