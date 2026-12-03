# Profile heatmaps and mean profiles

# Regions x bins around a point: a peak at the centre whose height differs by
# matrix, on a little background
sim_profiles <- function(n = 40,
                         bins = 20,
                         heights = c(WT = 2, KO = 1)) {
    set.seed(1)
    peak <- dnorm(seq(-3, 3, length.out = bins))
    strength <- seq(1, 0.1, length.out = n)
    lapply(heights, function(h) {
        outer(strength, peak * h) + matrix(runif(n * bins, 0, 0.01), n)
    })
}

test_that("profile_layout splits the flanks into bins of one width", {
    lay <- profile_layout(120, 3000, 3000, 0)
    expect_equal(c(lay$n_up, lay$n_body, lay$n_down), c(60L, 0L, 60L))
    lay <- profile_layout(100, 1000, 2000, 40)
    expect_equal(c(lay$n_up, lay$n_body, lay$n_down), c(20L, 40L, 40L))
    expect_error(profile_layout(121, 3000, 3000, 0), "bins of one width")
    expect_error(profile_layout(120, NULL, NULL, 0), "Give `upstream`")
    expect_error(profile_layout(120, 3000, 3000, 2.5), "whole number")
})

test_that("profile_axis names the flanks, the point and the region ends", {
    ax <- profile_axis(profile_layout(120, 3000, 3000, 0), NULL)
    expect_equal(ax$labels, c("-3 kb", "TSS", "+3 kb"))
    expect_equal(ax$breaks, c(0, 60, 120))
    expect_equal(ax$inner, 60)
    ax <- profile_axis(profile_layout(100, 500, 2500, 40), c("Start", "End"))
    expect_equal(ax$labels, c("-500 bp", "Start", "End", "+2.5 kb"))
    expect_equal(ax$breaks, c(0, 10, 50, 100))
    expect_error(profile_axis(profile_layout(100, 500, 2500, 40), "TSS"), "2 names")
})

test_that("profile_matrices checks the matrices and reads normalizedMatrix layouts", {
    mats <- sim_profiles()
    expect_error(profile_matrices(unname(mats), 1000, 1000, 0), "unique name")
    bad <- mats
    bad$KO <- bad$KO[-1, ]
    expect_error(profile_matrices(bad, 1000, 1000, 0), "same rows")
    named <- lapply(mats, function(m) {
        rownames(m) <- paste0("r", seq_len(nrow(m)))
        m
    })
    rownames(named$KO) <- rev(rownames(named$KO))
    expect_error(profile_matrices(named, 1000, 1000, 0), "same order")
    # A single matrix is one panel
    expect_named(profile_matrices(mats$WT, 1000, 1000, 0)$mats, "Signal")

    skip_if_not_installed("EnrichedHeatmap")
    nm <- lapply(mats, function(m) {
        EnrichedHeatmap::as.normalizedMatrix(
            m,
            k_upstream = 5,
            k_downstream = 5,
            k_target = 10,
            extend = c(500, 500)
        )
    })
    input <- profile_matrices(nm, NULL, NULL, 0)
    expect_equal(input$layout$n_body, 10L)
    expect_equal(input$layout$upstream, 500)
    expect_false(inherits(input$mats$WT, "normalizedMatrix"))
    expect_message(profile_matrices(nm, 1000, 1000, 0), "their own")
    expect_error(profile_matrices(list(a = nm$WT, b = mats$KO), 1000, 1000, 0), "all plain")
})

test_that("profile_row_order sorts by the mean over all matrices", {
    mats <- sim_profiles()
    mats <- lapply(mats, function(m) m[nrow(m):1, ])
    expect_equal(profile_row_order("mean", mats), 40:1)
    expect_equal(profile_row_order("none", mats), 1:40)
    expect_equal(profile_row_order(c(2:40, 1), mats), c(2:40, 1L))
    expect_error(profile_row_order(1:3, mats), "each row index once")
})

test_that("profile_colour_fun starts at white and caps at a quantile", {
    skip_if_not_installed("circlize")
    v <- c(0:99, 1000)
    f <- profile_colour_fun(v, NULL, NA, "q99")
    expect_equal(f(0), "#FFFFFFFF")
    # The cap: values above it get the top colour
    expect_equal(f(1000), f(unname(stats::quantile(v, 0.99))))
    # Signed values: diverging, the centre colour at 0
    g <- profile_colour_fun(c(-3, -1, 0, 1, 2), NULL, NA, NA)
    centre <- bt_palette("blue-magenta")[6]
    expect_equal(substr(g(0), 1, 7), centre)
})

test_that("plot_profile_heatmap shares row order and scale across panels", {
    skip_if_not_installed("EnrichedHeatmap")
    skip_if_not_installed("circlize")
    mats <- sim_profiles()
    ht <- plot_profile_heatmap(mats, upstream = 1000, legend.title = "CPM")
    expect_s4_class(ht, "HeatmapList")
    expect_length(ht@ht_list, 2)
    # One row order, by the mean over both matrices: strongest regions on top
    expect_equal(ht@ht_list$WT@row_order, profile_row_order("mean", mats))
    expect_equal(ht@ht_list$KO@row_order, ht@ht_list$WT@row_order)
    expect_equal(ht@ht_list$WT@row_order[1:3], 1:3)
    # One legend for the shared scale
    expect_true(ht@ht_list$WT@heatmap_param$show_heatmap_legend)
    expect_false(ht@ht_list$KO@heatmap_param$show_heatmap_legend)
    expect_identical(
        ht@ht_list$WT@matrix_color_mapping@col_fun(0:4),
        ht@ht_list$KO@matrix_color_mapping@col_fun(0:4)
    )

    # Saved at a fixed size
    f <- tempfile(fileext = ".pdf")
    dims <- save_plot(ht, f)
    expect_true(file.exists(f))
    expect_gt(dims[["width"]], 2 * 0.9)
    expect_gt(dims[["height"]], 2.5 + 0.6)

    # Groups of regions; one panel without a profile
    split_ht <- plot_profile_heatmap(
        mats,
        upstream = 1000,
        row.split = rep(c("A", "B"), each = 20)
    )
    expect_s4_class(split_ht, "HeatmapList")
    single <- plot_profile_heatmap(mats$WT, upstream = 1000, profile = FALSE)
    expect_s4_class(single, "Heatmap")
    expect_error(plot_profile_heatmap(mats, upstream = 1000, row.split = 1:3), "one value per row")
    expect_error(plot_profile_heatmap(mats, upstream = 1000, titles = "a"), "one title per matrix")
})

test_that("plot_profile_heatmap reads markup and gives its legend", {
    skip_if_not_installed("EnrichedHeatmap")
    skip_if_not_installed("circlize")
    mats <- sim_profiles()
    ht <- plot_profile_heatmap(
        mats,
        upstream = 1000,
        legend.title = "*Gene1* CPM",
        titles = c("WT", "*Gene1* cKO"),
        row.split = rep(c("*Gene1* bound", "Other"), each = 20)
    )
    expect_equal(ht@ht_list$KO@column_title[[1]], quote(italic("Gene1") * " cKO"))
    expect_equal(ht@ht_list$WT@row_title[[1]], quote(italic("Gene1") * " bound"))
    expect_equal(ht@ht_list$WT@matrix_legend_param$title, quote(bolditalic("Gene1") * bold(" CPM")))

    # The colour legend of the shared scale, once
    lg <- extract_legend(ht)
    expect_s4_class(lg, "Legends")
    dir <- file.path(tempdir(), "profile_legends")
    files <- save_legend(ht, dir, "cpm", formats = "pdf")
    expect_identical(files, file.path(dir, "cpm.pdf"))
    expect_true(file.exists(files))
    expect_message(save_legend(ht, dir, "cpm", ncol = 2, formats = "pdf"), "no legend of groups")
    expect_error(save_legend(lg, dir, "cpm", ncol = 2), "already built")
})

test_that("profile_panel_width widens panels whose axis labels would overlap", {
    ref <- profile_layout(120, 3000, 3000, 0)
    w_ref <- profile_panel_width(profile_axis(ref, NULL), ref, 9)
    expect_gte(w_ref, 0.9)
    expect_lt(w_ref, 1.2)
    # Short flanks of scaled regions need a wider panel
    scaled <- profile_layout(100, 1500, 1500, 40)
    expect_gt(profile_panel_width(profile_axis(scaled, NULL), scaled, 9), 1.5)
})

test_that("plot_profile draws one line per matrix and keeps the means", {
    mats <- sim_profiles()
    p <- plot_profile(mats, upstream = 1000)
    expect_s3_class(p, "ggplot")
    src <- export_source_data(p)$plot
    expect_named(src, c("group", "bin", "n", "mean"))
    expect_equal(nrow(src), 2 * 20)
    expect_equal(src$mean[src$group == "WT"], colMeans(mats$WT))
    # The axis is labelled at the flank ends and the point
    b <- ggplot_build(p)
    expect_equal(b$layout$panel_params[[1]]$x$get_labels(), c("-1 kb", "TSS", "+1 kb"))

    # Groups of regions as panels, with the standard error
    g <- rep(c("Bound", "Unbound"), each = 20)
    p2 <- plot_profile(mats, upstream = 1000, row.split = g, se = TRUE)
    src2 <- export_source_data(p2)$plot
    expect_true(all(c("region_group", "se") %in% names(src2)))
    expect_equal(levels(src2$region_group), c("Bound", "Unbound"))
    expect_equal(nrow(src2), 2 * 2 * 20)
    expect_equal(length(unique(ggplot_build(p2)$layout$layout$PANEL)), 2)
    f <- tempfile(fileext = ".pdf")
    expect_true(all(save_plot(p2, f) > 0))
})

test_that("plot_profile sets panels apart by their end labels", {
    mats <- list(A = matrix(runif(200), 10), B = matrix(runif(200), 10))
    p <- plot_profile(mats, upstream = 1000, row.split = rep(c("x", "y"), each = 5))
    gap <- as.numeric(grid::convertUnit(p$theme$panel.spacing.x, "in"))
    ends <- text_widths(c("-1 kb", "+1 kb"), theme_sizes()$small)
    expect_equal(gap, sum(ends) / 2 + 0.1)
})
