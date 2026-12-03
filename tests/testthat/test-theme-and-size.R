# Shared theme, fixed-size engine and source data

test_that("theme sizes are fixed and scale with a custom base size", {
    expect_equal(theme_sizes(), list(base = 11, small = 9, large = 12, line = 0.5, axis = 1))
    scaled <- theme_sizes(base.size = 22)
    expect_equal(scaled[c("base", "small", "large")], list(base = 22, small = 18, large = 24))
    # Line widths do not scale with the text
    expect_equal(scaled[c("line", "axis")], list(line = 0.5, axis = 1))
})

test_that("line widths in points convert to ggplot2 units", {
    # A linewidth of 1 is ggplot2::.pt device units of 0.75 pt each
    expect_equal(pt_to_linewidth(0.75 * ggplot2::.pt), 1)
    expect_equal(pt_to_size(ggplot2::.pt), 1)
})

test_that("theme_bioToolkit applies the theme sizes", {
    th <- theme_bioToolkit("axis")
    expect_equal(th$axis.text$size, 9)
    expect_equal(th$axis.title$size, 11)
    # 1 pt axes, while the thin lines (grid plots) stay at 0.5 pt
    expect_equal(th$axis.line$linewidth, pt_to_linewidth(1))
    expect_equal(th$axis.ticks$linewidth, pt_to_linewidth(1))
    expect_equal(theme_bioToolkit("axis", base.size = 8)$axis.text$size, 9 * 8 / 11)
    grid <- theme_bioToolkit("grid")
    # Grid plots have the same 1 pt axes
    expect_equal(grid$axis.line$linewidth, pt_to_linewidth(1))
    expect_equal(grid$axis.ticks$linewidth, pt_to_linewidth(1))
    expect_equal(grid$axis.text.x$angle, 45)
    emb <- theme_bioToolkit("embedding")
    expect_equal(emb$legend.text$size, 11)
    expect_equal(emb$strip.text$size, 12)
    # Text labels are black: strips must not inherit ggplot2's grey10
    # (the embedding theme has no axis text)
    black_text <- function(th, els) {
        for (el in els) expect_equal(ggplot2::calc_element(el, th)$colour, "black")
    }
    labels <- c("strip.text.x.top", "strip.text.y.left", "legend.text")
    black_text(theme_bioToolkit("axis"), c(labels, "axis.text.x"))
    black_text(grid, c(labels, "axis.text.x"))
    black_text(emb, labels)
    # Transparent by default, opaque on request
    expect_equal(theme_bioToolkit()$plot.background$fill, "transparent")
    expect_equal(theme_bioToolkit(bg = "white")$plot.background$fill, "white")
})

test_that("italic_labels sets only genes in italics", {
    out <- italic_labels(c("Cd3e", "nCount_RNA"), c(TRUE, FALSE))
    expect_true(is.expression(out))
    expect_equal(out[[1]], quote(italic("Cd3e")))
    expect_equal(out[[2]], "nCount_RNA")
    named <- italic_labels(c("Cd3e", "x"), c(Cd3e = TRUE))
    expect_equal(named[[2]], "x")
    # Symbols that would break parse() are kept
    expect_equal(italic_labels("HLA-DRA")[[1]], quote(italic("HLA-DRA")))
})

test_that("rich_labels reads italics, bold, superscripts and subscripts", {
    # No markup and no genes: the labels are returned as they are
    expect_identical(rich_labels(c("WT", "KO_1", "*")), c("WT", "KO_1", "*"))
    out <- rich_labels(c("WT", "*Gene1* cKO"))
    expect_true(is.expression(out))
    expect_equal(out[[1]], "WT")
    expect_equal(out[[2]], quote(italic("Gene1") * " cKO"))
    # A superscript gives every label an invisible one, for a common baseline
    geno <- rich_labels(c("WT", "*Gene1*^fl/fl^"))
    expect_equal(geno[[1]], quote("WT" * vphantom("" ^ "X")))
    expect_equal(geno[[2]], quote(italic("Gene1") * "" ^ "fl/fl" * vphantom("" ^ "X")))
    expect_equal(rich_labels("CD45~high~")[[1]], quote("CD45" * "" ["high"] * vphantom("" ["X"])))
    # Bold throughout: italics become bold italics
    expect_equal(rich_labels("*Gene1* KO", bold = TRUE)[[1]], quote(bolditalic("Gene1") * bold(" KO")))
    expect_equal(rich_labels("**a** b")[[1]], quote(bold("a") * " b"))
    # Genes without markup are italic; labels with markup follow it
    genes <- rich_labels(c("Cd3e", "*Gene1* cKO"), is.gene = TRUE)
    expect_equal(genes[[1]], quote(italic("Cd3e")))
    expect_equal(genes[[2]], quote(italic("Gene1") * " cKO"))
    # Escaped markers are drawn as they are
    expect_identical(rich_labels("a\\*b*"), "a*b*")
    expect_equal(rich_labels(c("a\\*b*", "*c*"))[[1]], "a*b*")
    # Line breaks with markup are stacked
    expect_equal(
        rich_labels("*Gene1*\nKO")[[1]],
        quote(atop(displaystyle(italic("Gene1")), displaystyle("KO")))
    )
    expect_identical(strip_markup(c("*Gene1*^fl/fl^; *Gene2*-Cre", "**B** \\*")), c("Gene1fl/fl; Gene2-Cre", "B *"))
    # Legend titles: bold with markup, plain strings left to the theme
    expect_identical(bold_title("Value\n(z-score)"), "Value\n(z-score)")
    expect_equal(bold_title("*Gene1* CPM"), quote(bolditalic("Gene1") * bold(" CPM")))
})

test_that("markup is drawn in heatmap strips, legends and labels", {
    set.seed(1)
    m <- matrix(rnorm(24), 4, dimnames = list(paste0("G", 1:4), paste0("S", 1:6)))
    cd <- data.frame(
        genotype = rep(c("WT", "*Gene1*^fl/fl^"), each = 3),
        region = rep(c("*Gene1* RV", "LV"), 3),
        row.names = colnames(m)
    )
    p <- plot_heatmap(m, column.data = cd, group.by = "genotype", split.by = "region")
    # The strips get expressions, bold throughout
    strips <- p$facet$params$labeller(data.frame(x_group = c("*Gene1* RV", "LV", ".strip")))
    expect_equal(strips[[1]][[1]][[1]], quote(bolditalic("Gene1") * bold(" RV")))
    expect_identical(strips[[1]][[3]][[1]], "")
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
})

test_that("labels with markup parse back as drawn, without parentheses", {
    # One flat product: deparsed and parsed again it is the same expression
    ex <- rich_labels(c("*Cd19*^+^ B", "x^*fl* a^"), bold = TRUE)
    lab <- parsed_labels(c("*Cd19*^+^ B", "x^*fl* a^"), bold = TRUE)
    expect_true(lab$parse)
    expect_false(any(grepl("(", lab$label, fixed = TRUE) & !grepl("bold(", lab$label, fixed = TRUE)))
    expect_identical(lapply(lab$label, function(l) parse(text = l)[[1]]), as.list(ex))
    expect_false(grepl("* (", deparse1(ex[[1]]), fixed = TRUE))
    # Without markup, text is drawn as it is
    expect_identical(parsed_labels(c("WT", "KO_1")), list(label = c("WT", "KO_1"), parse = FALSE))
    # Plain titles stay strings
    expect_identical(rich_title("Mean CPM"), "Mean CPM")
    expect_equal(rich_title("*Gene1* KO"), quote(italic("Gene1") * " KO"))
    expect_null(rich_title(NULL))
    # Strips: only labels with markup are converted, in the strip's face
    plain <- markup_labeller(face = "plain")(data.frame(panel = c("WT", "*Gene1* KO")))
    expect_equal(plain[[1]][[2]][[1]], quote(italic("Gene1") * " KO"))
    expect_identical(markup_labeller()(data.frame(panel = c("WT", "KO")))[[1]], c("WT", "KO"))
})

test_that("plots read markup in group names, panels and titles", {
    set.seed(1)
    df <- data.frame(value = rnorm(60), g = rep(c("WT", "*Gene1* cKO"), 30), s = rep(c("A", "*B*"), each = 30))
    p <- plot_violin(df, value = "value", group.by = "g", split.by = "s", group.labels = "axis",
                     title = "*Gene1* score")
    expect_equal(p$labels$title, quote(bolditalic("Gene1") * bold(" score")))
    built <- ggplot2::ggplot_build(p)
    x_labels <- built$layout$panel_scales_x[[1]]$get_labels()
    expect_equal(x_labels[[1]], quote(italic("Gene1") * " cKO"))
    expect_equal(p$facet$params$labeller(data.frame(split = "*B*"))[[1]][[1]][[1]], quote(bolditalic("B")))

    rk <- data.frame(feature = paste0("G", 1:20), score = rnorm(20), sp = rep(c("WT", "*Gene1* cKO"), 10))
    r <- suppressMessages(plot_rank(rk, rank.by = "score", feature.col = "feature", split.by = "sp",
                                    y.title = "*Gene1* score"))
    expect_equal(r$labels$y, quote(italic("Gene1") * " score"))
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off())
    expect_s3_class(ggplot2::ggplotGrob(p), "gtable")
    expect_s3_class(ggplot2::ggplotGrob(r), "gtable")
})

test_that("panel_size_theme returns the expected units", {
    th <- panel_size_theme(2, 3, ncol = 2, nrow = 1, panel.spacing = 0.1)
    expect_equal(as.numeric(th$panel.widths), c(2, 2))
    expect_equal(grid::unitType(th$panel.widths), c("inches", "inches"))
    expect_equal(as.numeric(th$panel.heights), 3)
    expect_equal(as.numeric(th$panel.spacing), 0.1)
    # One width per facet column
    expect_equal(as.numeric(panel_size_theme(c(1, 2.5), 1)$panel.widths), c(1, 2.5))
    expect_error(panel_size_theme(-1), "positive")
})

test_that("a dot grid with 10 rows of 0.2 in measures 2 in tall", {
    library(ggplot2)
    df <- expand.grid(gene = paste0("g", 1:10), group = paste0("G", 1:4))
    df$size <- seq_len(nrow(df))
    p <- ggplot(df, aes(group, gene, size = size)) +
        geom_point() +
        scale_x_discrete(expand = grid_expansion()) +
        scale_y_discrete(expand = grid_expansion()) +
        theme_bioToolkit("grid") +
        panel_size_theme(grid_panel_size(4, 0.2), grid_panel_size(10, 0.2))
    # A null device, so that building the grob writes no Rplots.pdf
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    gt <- ggplotGrob(p)
    panel <- gt$layout[gt$layout$name == "panel", ]
    expect_equal(grid::convertHeight(gt$heights[panel$t], "in", valueOnly = TRUE), 2)
    expect_equal(grid::convertWidth(gt$widths[panel$l], "in", valueOnly = TRUE), 0.8)
    # Each category spans exactly one cell: the y range is 10 units
    expect_equal(diff(ggplot_build(p)$layout$panel_params[[1]]$y$continuous_range), 10)
    size <- fixed_gtable_size(gt)
    expect_gt(size[["height"]], 2)
})

test_that("save_plot sizes fixed plots and needs a size for others", {
    library(ggplot2)
    p <- ggplot(mtcars, aes(wt, mpg)) + geom_point() + theme_bioToolkit()
    f <- tempfile(fileext = ".pdf")
    expect_error(save_plot(p, f), "no fixed panel size")
    dims <- save_plot(p, f, width = 3, height = 2)
    expect_equal(unname(dims), c(3, 2))
    fixed <- p + panel_size_theme(2, 1.5)
    expect_message(dims <- save_plot(fixed, f, width = 9, height = 9), "ignored")
    expect_gt(dims[["width"]], 2)
    expect_lt(dims[["width"]], 3.5)
    expect_true(file.exists(f))
    png <- tempfile(fileext = ".png")
    save_plot(fixed, png, dpi = 100)
    skip_if_not_installed("png")
    skip_if_not_installed("jpeg")
    # The default transparent background is kept in PNG
    expect_equal(png::readPNG(png)[1, 1, 4], 0)
    # A patchwork of transparent plots stays transparent
    pw <- tempfile(fileext = ".png")
    save_plot(fixed | fixed, pw, dpi = 100)
    expect_equal(png::readPNG(pw)[1, 1, 4], 0)
    # JPEG has no transparency: the background is white, not black
    jpg <- tempfile(fileext = ".jpg")
    save_plot(fixed, jpg, dpi = 100)
    expect_gt(min(jpeg::readJPEG(jpg)[1, 1, ]), 0.95)
})

test_that("save_plot writes PDFs with cairo", {
    library(ggplot2)
    skip_if_not(capabilities("cairo"))
    p <- ggplot(data.frame(x = c(-2, 2), y = c(-0.5, 1)), aes(x, y)) +
        geom_point()
    f <- tempfile(fileext = ".pdf")
    save_plot((p | p) & panel_size_theme(1, 1), f)
    expect_true(file.exists(f))
    # cairo embeds its fonts (a /FontFile stream); base pdf() does not
    pdf_bytes <- readBin(f, "raw", file.size(f))
    expect_gt(length(grepRaw("/FontFile", pdf_bytes, fixed = TRUE)), 0)
})

test_that("export_source_data writes one table per plot", {
    library(ggplot2)
    a <- ggplot(mtcars, aes(wt, mpg)) + geom_point()
    b <- ggplot(mtcars, aes(hp, qsec)) + geom_point()
    attr(b, "source_data") <- data.frame(x = 1:3)
    f <- tempfile(fileext = ".csv")
    tabs <- export_source_data(a, f)
    expect_equal(nrow(utils::read.csv(f)), nrow(mtcars))
    # Row names are kept as a column
    expect_equal(names(tabs$plot)[1], "row")
    tabs <- export_source_data(a | b, f)
    expect_length(tabs, 2)
    expect_equal(tabs[[2]], data.frame(x = 1:3))
    files <- paste0(sub("\\.csv$", "", f), "_", names(tabs), ".csv")
    expect_true(all(file.exists(files)))
    expect_error(export_source_data(a, tempfile(fileext = ".txt")), "csv or .xlsx")
    skip_if_not_installed("writexl")
    x <- tempfile(fileext = ".xlsx")
    export_source_data(a | b, x)
    expect_true(file.exists(x))
})
