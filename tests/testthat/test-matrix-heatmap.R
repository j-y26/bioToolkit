# Heatmap of a matrix or long table

sim_matrix <- function() {
    m <- matrix(seq_len(24) / 2, nrow = 4,
                dimnames = list(paste0("Gene", 1:4), paste0("S", 1:6)))
    cd <- data.frame(condition = c("WT", "KO", "WT", "KO", "WT", "KO"),
                     batch = rep(c("A", "B"), each = 3),
                     row.names = colnames(m))
    list(m = m, cd = cd)
}

# Layer of a built plot drawn with a given geom
layer_of <- function(p, geom) {
    b <- ggplot2::ggplot_build(p)
    i <- which(vapply(p$layers, function(l) inherits(l$geom, geom), logical(1)))[1]
    b$data[[i]]
}

test_that("plot_heatmap draws a matrix as tiles in the given order", {
    s <- sim_matrix()
    p <- plot_heatmap(s$m)
    expect_s3_class(p, "ggplot")
    tiles <- layer_of(p, "GeomTile")
    expect_equal(nrow(tiles), 24)
    src <- attr(p, "source_data")
    expect_equal(nrow(src), 24)
    expect_equal(src$value[src$feature == "Gene2" & src$column == "S3"], s$m["Gene2", "S3"])
    # Non-negative values: a sequential scale from 0, no axis layer, no size scale
    expect_null(p$scales$get_scales("size"))
    expect_equal(p$scales$get_scales("fill")$limits, c(0, max(s$m)))
    expect_false(any(vapply(p$layers, function(l) inherits(l$geom, "GeomGridAxis"), logical(1))))
})

test_that("plot_heatmap orders columns by split and group, with a marker legend", {
    s <- sim_matrix()
    p <- plot_heatmap(s$m, column.data = s$cd, group.by = "condition", split.by = "batch")
    src <- attr(p, "source_data")
    cols <- unique(src$column)
    # Batch A (S1-S3) then B; KO before WT (sorted levels) in each
    expect_equal(cols, c("S2", "S1", "S3", "S4", "S6", "S5"))
    expect_true(all(c("group", "split") %in% names(src)))
    expect_equal(p$scales$get_scales("colour")$name, "condition")
    # Columns without a group are left out
    s$cd$condition[1] <- NA
    expect_message(p2 <- plot_heatmap(s$m, column.data = s$cd, group.by = "condition"), "left out")
    expect_false("S1" %in% attr(p2, "source_data")$column)
    expect_error(plot_heatmap(s$m, group.by = "condition"), "need `column.data`")
    expect_error(plot_heatmap(s$m, column.data = s$cd, group.by = "x"), "column of `column.data`")
})

test_that("plot_heatmap z-scores rows or columns", {
    s <- sim_matrix()
    s$m["Gene4", ] <- 1
    expect_message(p <- plot_heatmap(s$m, scale = "row"), "same value everywhere")
    src <- attr(p, "source_data")
    g1 <- src$value_scaled[src$feature == "Gene1"]
    expect_equal(mean(g1), 0)
    expect_equal(stats::sd(g1), 1)
    expect_true(all(src$value_scaled[src$feature == "Gene4"] == 0))
    # Diverging, centred on 0, with the default cap of 2.5 trimmed to the data
    lim <- p$scales$get_scales("fill")$limits
    expect_true(lim[1] < 0 && lim[2] > 0 && max(abs(lim)) <= 2.5)
    q <- plot_heatmap(s$m[1:3, ], scale = "column")
    sq <- attr(q, "source_data")
    expect_equal(mean(sq$value_scaled[sq$column == "S1"]), 0)
})

test_that("plot_heatmap keeps NA values and draws marks", {
    s <- sim_matrix()
    s$m["Gene1", "S1"] <- NA
    mk <- s$m > 10
    p <- plot_heatmap(s$m, marks = mk, scale = "row")
    src <- attr(p, "source_data")
    expect_true(is.na(src$value_scaled[src$feature == "Gene1" & src$column == "S1"]))
    expect_equal(sum(!is.na(src$mark)), sum(mk, na.rm = TRUE))
    text <- layer_of(p, "GeomText")
    expect_equal(nrow(text), sum(mk, na.rm = TRUE))
    expect_true(all(text$label == "*"))
    expect_error(plot_heatmap(s$m, marks = matrix("*", 2, 2)), "same size")
})

test_that("plot_heatmap takes features as groups and warns on missing ones", {
    s <- sim_matrix()
    expect_warning(p <- plot_heatmap(s$m, features = list(A = c("Gene2", "Gene1"), B = c("Gene4", "gene3"))),
                   "matching only in case: Gene3")
    src <- attr(p, "source_data")
    expect_equal(unique(src$feature), c("Gene2", "Gene1", "Gene4"))
    expect_equal(levels(src$feature_group), c("A", "B"))
    # flip: features along x
    f <- plot_heatmap(s$m, features = c("Gene1", "Gene2"), flip = TRUE)
    tiles <- layer_of(f, "GeomTile")
    expect_equal(length(unique(tiles$x)), 2)
    expect_equal(length(unique(tiles$y)), 6)
    expect_equal(nrow(attr(f, "source_data")), 12)
})

test_that("plot_heatmap reads a long table: groups as columns within splits", {
    d <- expand.grid(program = c("P1", "P2"), cell_type = c("CM", "FB"), contrast = c("KO", "Het"),
                     stringsAsFactors = FALSE)
    d$shift <- seq_len(nrow(d)) - 4
    d$sig <- d$shift > 2
    d <- d[-1, ]
    p <- plot_heatmap(d, value = "shift", feature.col = "program", group.by = "cell_type",
                      split.by = "contrast", marks = "sig", italic.genes = FALSE)
    src <- attr(p, "source_data")
    # Every combination is a tile; the missing one is NA
    expect_equal(nrow(src), 8)
    expect_true(is.na(src$value[src$feature == "P1" & src$group == "CM" & src$split == "KO"]))
    expect_equal(levels(src$split), c("Het", "KO"))
    expect_equal(sum(!is.na(src$mark)), sum(d$sig))
    # The columns are named by their group: no marker legend
    expect_null(p$scales$get_scales("colour"))
    expect_equal(p$scales$get_scales("fill")$name, "shift")
    expect_error(plot_heatmap(rbind(d, d), value = "shift", feature.col = "program", group.by = "cell_type",
                              split.by = "contrast"), "more than one row")
    expect_error(plot_heatmap(d, feature.col = "program", group.by = "cell_type"), "needs `value`")
})

test_that("plot_heatmap checks x.angle and saves at its fixed size", {
    s <- sim_matrix()
    expect_error(plot_heatmap(s$m, x.angle = 30), "0, 45 or 90")
    f <- tempfile(fileext = ".pdf")
    expect_no_error(save_plot(plot_heatmap(s$m, x.angle = 90), f))
    expect_true(file.exists(f))
})
