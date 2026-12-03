# Legends as separate figures


#' @title Extract the legend of a plot
#'
#' @description Takes the legend out of a ggplot or a ComplexHeatmap figure,
#'              to save it as its own file (\code{\link{save_legend}},
#'              \code{\link{save_plot}}) or place it in a layout. By default
#'              the legend is exactly as drawn with the plot; the arguments
#'              change it when needed.
#'
#' @param plot A ggplot, or a ComplexHeatmap \code{Heatmap} /
#'             \code{HeatmapList} (e.g. from \code{\link{plot_profile_heatmap}})
#'
#' @param direction Direction of the legend: NULL (default) keeps the plot's;
#'                  "horizontal" lays the keys out in a row, "vertical" in a
#'                  column. Several legends (e.g. colour and size) are placed
#'                  side by side or stacked accordingly
#'
#' @param title.position Position of the legend title: NULL (default) keeps
#'                       the plot's; or one of "top", "bottom", "left" and
#'                       "right". ggplots only
#'
#' @param ncol Number of columns of the keys of each legend of groups (e.g.
#'             cell types or conditions): NULL (default) keeps the plot's.
#'             Colour bars have no columns and are kept as they are
#'
#' @param ... ggplots only: other theme settings applied to the legend before
#'            it is taken out, e.g. `legend.text = element_text(size = 8)`,
#'            `legend.key.spacing.x = unit(4, "pt")` or `legend.box = "vertical"`
#'
#' @details
#' A plot whose legend is hidden (`legend.position = "none"`, as in
#' \code{\link{plot_volcano}} with `annotate.counts = "arrow"`) still gives its
#' legend, drawn as it would be on the right. Legends of patchworks are not
#' supported; extract them from the individual plots.
#'
#' The legend saved by \code{\link{save_plot}} is re-built on the kind of device
#' it is written with, so its text fits whatever the file format. A small
#' margin (the theme's small text size, 9 pt) is kept around it, so that the end
#' labels of colour bars, which overhang the legend box, are not cut.
#'
#' In a patchwork the legend has no fixed size: give `width` and `height` to
#' \code{\link{save_plot}}, or save the plot (without its legend,
#' `plot + theme(legend.position = "none")`) and the legend separately.
#'
#' For a ComplexHeatmap figure, the legends are those \code{draw()} shows
#' beside it: the colour legend of each heatmap with `show_heatmap_legend =
#' TRUE` (e.g. the signal scale of a profile heatmap), then the legends of
#' its annotations, each once, with the titles, fonts and breaks set in the
#' heatmap. They are stacked (`direction = "vertical"`, the default) or
#' placed side by side.
#'
#' @return For a ggplot, the legend as a grob (class `bt_legend`), drawn when
#'         printed. For a ComplexHeatmap figure, a ComplexHeatmap
#'         \code{Legends} object (draw it with \code{ComplexHeatmap::draw()})
#'
#' @examples
#' set.seed(1)
#' de <- data.frame(
#'     logFC = rnorm(500, sd = 1.5),
#'     PValue = runif(500)^4,
#'     row.names = paste0("Gene", 1:500)
#' )
#' de$FDR <- p.adjust(de$PValue, "BH")
#' p <- plot_volcano(de, method = "edgeR", label = "none")
#' leg <- extract_legend(p)
#' leg
#' extract_legend(p, direction = "horizontal")
#' extract_legend(p, ncol = 3)
#' \dontrun{
#' save_plot(p + ggplot2::theme(legend.position = "none"), "volcano.pdf")
#' save_plot(leg, "volcano_legend.pdf")
#' }
#'
#' @seealso \code{\link{save_legend}}, \code{\link{save_plot}}
#'
#' @export
#'
extract_legend <- function(plot,
                           direction = NULL,
                           title.position = NULL,
                           ncol = NULL,
                           ...) {
    if (!is.null(direction)) direction <- match.arg(direction, c("vertical", "horizontal"))
    if (!is.null(ncol)) check_legend_ncol(ncol, single = TRUE)
    if (is_complex_heatmap(plot) && !methods::is(plot, "Legends")) {
        if (!is.null(title.position) || ...length()) {
            stop("`title.position` and theme settings (`...`) are for ggplots; set the legend of a ",
                 "heatmap with `heatmap_legend_param` in Heatmap()", call. = FALSE)
        }
        return(heatmap_legends(plot, direction = direction, ncol = ncol))
    }
    if (!is_ggplot(plot) || inherits(plot, "patchwork")) {
        stop("`plot` must be a ggplot (not a patchwork) or a ComplexHeatmap heatmap", call. = FALSE)
    }
    if (!is.null(direction)) {
        # legend.box arranges several legends the same way as the keys
        plot <- plot + theme(legend.direction = direction, legend.box = direction)
    }
    if (!is.null(title.position)) {
        title.position <- match.arg(title.position, c("top", "bottom", "left", "right"))
        plot <- plot + theme(legend.title.position = title.position)
    }
    if (...length()) plot <- plot + theme(...)
    if (!is.null(ncol)) plot <- legend_ncol(plot, ncol)

    # Built once now (font metrics of a PDF device) so that the legend can be
    # drawn and placed in layouts; save_plot() re-builds it for its device
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    built <- legend_gtable(plot)
    legend <- built$legend
    attr(legend, "legend_plot") <- built$plot
    class(legend) <- c("bt_legend", class(legend))
    legend
}


#' @title Save the legend of a plot
#'
#' @description Saves the legend of a figure on its own, as PDF and PNG files
#'              in a folder of legends, e.g. once for a set of figures that
#'              share it (as the panels of one colour scheme). The legend is
#'              taken out with \code{\link{extract_legend}} and saved by
#'              \code{\link{save_plot}}, sized to fit. It can also be laid out
#'              in a given number of columns, one set of files per number.
#'
#' @param plot A ggplot, a ComplexHeatmap \code{Heatmap} / \code{HeatmapList},
#'             or a legend from \code{\link{extract_legend}}
#'
#' @param path Folder the files are written in, e.g. "figures/legends";
#'             created if missing
#'
#' @param name Name of the files, without extension, e.g. "volcano_legend"
#'
#' @param ncol Number of columns of the keys of each legend of groups: NULL
#'             (default) saves the legend as drawn, as `<name>.<format>`.
#'             One or more numbers save one version per number, as
#'             `<name>_ncol<N>.<format>` (e.g. `ncol = c(1, 2)`)
#'
#' @param formats File formats, default is `c("pdf", "png")`
#'
#' @param ... Further arguments of \code{\link{save_plot}}, e.g. `dpi`,
#'            `bg` or `family`
#'
#' @details
#' To change the legend in other ways (direction, title position, text
#' size), take it out first with \code{\link{extract_legend}} and give the
#' result here; `ncol` is then applied to it as well. Legends of patchworks
#' are not supported; save the legend of one of its plots.
#'
#' @return The paths of the files written, invisibly
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg, colour = factor(carb))) +
#'     geom_point() +
#'     theme_bioToolkit() +
#'     panel_size_theme(2, 2)
#' dir <- file.path(tempdir(), "legends")
#' save_legend(p, dir, "carb_legend", formats = "pdf")
#' save_legend(p, dir, "carb_legend", ncol = c(1, 2), formats = "pdf")
#' list.files(dir)
#'
#' @seealso \code{\link{extract_legend}}, \code{\link{save_figure_set}}
#'
#' @export
#'
save_legend <- function(plot,
                        path,
                        name,
                        ncol = NULL,
                        formats = c("pdf", "png"),
                        ...) {
    if (!is.character(path) || length(path) != 1 || !nzchar(path)) {
        stop("`path` must be the folder to write the legend in", call. = FALSE)
    }
    if (!is.character(name) || length(name) != 1 || !nzchar(name)) {
        stop("`name` must be the file name, without extension", call. = FALSE)
    }
    if (!is.null(ncol)) check_legend_ncol(ncol)
    # A taken-out ggplot legend keeps the plot it came from, so that it can
    # be laid out again; a ComplexHeatmap Legends object cannot
    if (inherits(plot, "bt_legend")) {
        source_plot <- attr(plot, "legend_plot")
    } else if (methods::is(plot, "Legends")) {
        if (!is.null(ncol)) {
            stop("`ncol` cannot be applied to a ComplexHeatmap legend that is already built: give ",
                 "the heatmap instead", call. = FALSE)
        }
        source_plot <- NULL
    } else {
        source_plot <- plot
    }

    # One legend as drawn, or one per number of columns
    legends <- if (is.null(ncol)) {
        list(if (is.null(source_plot)) plot else extract_legend(source_plot))
    } else {
        lapply(ncol, function(n) extract_legend(source_plot, ncol = n))
    }
    suffixes <- if (is.null(ncol)) "" else paste0("_ncol", ncol)

    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    files <- character(0)
    for (i in seq_along(legends)) {
        for (fmt in formats) {
            f <- file.path(path, paste0(name, suffixes[i], ".", fmt))
            save_plot(legends[[i]], f, ...)
            files <- c(files, f)
        }
    }
    invisible(files)
}


#' Check a number of legend columns
#'
#' @param ncol Value to check
#'
#' @param single Whether one number is expected
#'
#' @return `ncol`, invisibly; an error if it is not one or more positive
#'         whole numbers
#'
#' @keywords internal
check_legend_ncol <- function(ncol,
                              single = FALSE) {
    ok <- is.numeric(ncol) &&
        length(ncol) >= 1 &&
        all(!is.na(ncol) & ncol >= 1 & ncol == round(ncol)) &&
        (!single || length(ncol) == 1)
    if (!ok) {
        what <- if (single) "a positive whole number" else "positive whole numbers"
        stop("`ncol` must be ", what, call. = FALSE)
    }
    invisible(ncol)
}


#' Lay out the keys of a ggplot's legends of groups in columns
#'
#' Every legend of a discrete, non-position scale (e.g. colours of groups,
#' shapes) gets `ncol` columns; its other settings (`override.aes`, order,
#' reverse) are kept. Colour bars and binned legends are left as they are.
#'
#' @param plot A ggplot
#'
#' @param ncol Number of columns
#'
#' @return The ggplot, with its legends of groups set to `ncol` columns
#'
#' @keywords internal
legend_ncol <- function(plot,
                        ncol) {
    # Scales added by default (e.g. a colour mapped without a scale) only
    # exist once the plot is built
    scales <- ggplot_build(plot)$plot$scales$scales
    changed <- list()
    for (sc in scales) {
        if (!inherits(sc, "ScaleDiscrete") || inherits(sc, "ScaleDiscretePosition")) next
        aes_name <- sc$aesthetics[1]
        # A guide set with guides() is used over the scale's own
        guide <- plot_guide(plot, aes_name)
        if (is.null(guide)) guide <- sc$guide
        if (is.character(guide)) {
            if (!identical(guide, "legend")) next
            changed[[aes_name]] <- guide_legend(ncol = ncol)
        } else if (inherits(guide, "GuideLegend") &&
                   !inherits(guide, c("GuideColourbar", "GuideBins"))) {
            changed[[aes_name]] <- guide_with_ncol(guide, ncol)
        }
    }
    if (!length(changed)) {
        message("The plot has no legend of groups to lay out in columns; `ncol` is not used")
        return(plot)
    }
    plot + do.call(guides, changed)
}


#' The guide set with guides() for an aesthetic
#'
#' ggplot2 keeps the guides of a plot as a list matched to `aesthetics`, or,
#' once guides have been added to it more than once, as a list named by
#' aesthetic.
#'
#' @param plot A ggplot
#'
#' @param aes_name Aesthetic, e.g. "colour"
#'
#' @return The guide (a Guide or a string), or NULL when none is set
#'
#' @keywords internal
plot_guide <- function(plot,
                       aes_name) {
    guides <- plot$guides$guides
    keys <- names(guides)
    if (is.null(keys) || !any(nzchar(keys))) keys <- plot$guides$aesthetics
    i <- match(aes_name, keys)
    if (is.na(i)) NULL else guides[[i]]
}


#' A copy of a legend guide with its keys in columns
#'
#' @param guide A legend guide (ggproto)
#'
#' @param ncol Number of columns
#'
#' @return A new guide inheriting from `guide`, with `ncol` columns
#'
#' @keywords internal
guide_with_ncol <- function(guide,
                            ncol) {
    # ggproto() looks up its parent lazily: forced here, in a frame of its
    # own, so that the copy never becomes its own parent
    force(guide)
    copy <- ggplot2::ggproto(NULL, guide)
    params <- guide$params
    params$ncol <- ncol
    params["nrow"] <- list(NULL)
    copy$params <- params
    copy
}


#' The legends of a ComplexHeatmap figure, as draw() shows them
#'
#' Colour legends of the heatmaps shown with their legend
#' (`show_heatmap_legend`), from their colour mapping and legend parameters
#' (slots `matrix_color_mapping` and `matrix_legend_param`, see
#' `?"Heatmap-class"`), then the legends of their annotations, each once.
#'
#' @param plot A Heatmap or HeatmapList
#'
#' @param direction "vertical" (NULL; stacked) or "horizontal" (side by side)
#'
#' @param ncol Number of columns of discrete legends, or NULL
#'
#' @return Packed ComplexHeatmap Legends
#'
#' @keywords internal
heatmap_legends <- function(plot,
                            direction = NULL,
                            ncol = NULL) {
    check_installed("ComplexHeatmap", reason = "to extract heatmap legends")
    hts <- if (methods::is(plot, "HeatmapList")) plot@ht_list else list(plot)
    mappings <- list()
    params <- list()
    add <- function(cm, param) {
        mappings[[length(mappings) + 1]] <<- cm
        params[[length(params) + 1]] <<- param
    }
    annotations <- list()
    for (ht in hts) {
        if (methods::is(ht, "Heatmap")) {
            if (isTRUE(ht@heatmap_param$show_heatmap_legend)) {
                add(ht@matrix_color_mapping, ht@matrix_legend_param)
            }
            sides <- c("top_annotation", "bottom_annotation", "left_annotation", "right_annotation")
            own <- lapply(sides, function(side) methods::slot(ht, side))
            annotations <- c(annotations, Filter(Negate(is.null), own))
        } else if (methods::is(ht, "HeatmapAnnotation")) {
            annotations <- c(annotations, list(ht))
        }
    }
    # Annotation legends: ComplexHeatmap lists only those shown
    for (ha in annotations) {
        cms <- ComplexHeatmap::get_color_mapping_list(ha)
        ps <- ComplexHeatmap::get_legend_param_list(ha)
        for (k in seq_along(cms)) add(cms[[k]], ps[[k]])
    }
    if (!length(mappings)) stop("The heatmap has no legend", call. = FALSE)
    # One legend per name, as draw() shows them
    keep <- !duplicated(vapply(mappings, function(cm) cm@name, character(1)))

    # Discrete legends (groups) can be laid out in columns; colour bars cannot
    discrete <- vapply(mappings, function(cm) cm@type == "discrete", logical(1))
    legends <- lapply(which(keep), function(k) {
        param <- as.list(params[[k]])
        if (!is.null(ncol) && discrete[k]) param$ncol <- ncol
        ComplexHeatmap::color_mapping_legend(mappings[[k]], param = param, plot = FALSE)
    })
    if (!is.null(ncol) && !any(discrete[keep])) {
        message("The heatmap has no legend of groups to lay out in columns; `ncol` is not used")
    }
    if (is.null(direction)) direction <- "vertical"
    ComplexHeatmap::packLegend(
        list = legends,
        direction = direction,
        gap = grid::unit(4, "mm")
    )
}


#' Build a plot and take out its legend
#'
#' Builds the plot on the current device. A hidden legend is drawn on the
#' right instead.
#'
#' @param plot A ggplot
#'
#' @return A list with the `legend` (a gtable), the full plot gtable (`gt`)
#'         and the `plot` it was built from (with the legend shown)
#'
#' @keywords internal
legend_gtable <- function(plot) {
    find <- function(gt) {
        boxes <- grep("^guide-box", gt$layout$name)
        boxes[!vapply(gt$grobs[boxes], inherits, logical(1), "zeroGrob")]
    }
    gt <- ggplotGrob(plot)
    boxes <- find(gt)
    if (!length(boxes)) {
        # Hidden legend (legend.position = "none"): draw it on the right
        plot <- plot + theme(legend.position = "right")
        gt <- ggplotGrob(plot)
        boxes <- find(gt)
    }
    if (!length(boxes)) stop("The plot has no legend", call. = FALSE)
    if (length(boxes) > 1) {
        message("The plot has legends in ", length(boxes), " positions; the first (",
                sub("guide-box-", "", gt$layout$name[boxes[1]]), ") is extracted")
    }
    list(legend = gt$grobs[[boxes[1]]], gt = gt, plot = plot)
}


#' Size of a legend in inches, with a margin
#'
#' Measured on the current device.
#'
#' @param legend A legend gtable
#'
#' @return `c(width, height)` in inches, including a margin of the theme's
#'         small text size (9 pt) on each side
#'
#' @keywords internal
legend_size <- function(legend) {
    # Colour bar end labels are centred on the bar ends and overhang the
    # legend box; the margin keeps them inside the file
    pad <- theme_sizes()$small / 72
    c(width = grid::convertWidth(grid::grobWidth(legend), "in", valueOnly = TRUE) + 2 * pad,
      height = grid::convertHeight(grid::grobHeight(legend), "in", valueOnly = TRUE) + 2 * pad)
}


#' @param x A legend from `extract_legend()`
#'
#' @rdname extract_legend
#' @export
print.bt_legend <- function(x,
                            ...) {
    grid::grid.newpage()
    grid::grid.draw(x)
    invisible(x)
}


# Legend blocks
# -------------
# Legends of several plots arranged in columns, e.g. the colour bars of the
# panels of plot_enrichment_dots() in one column and their size legends in
# the next, each column in panel order. Like extract_legend(), the legends
# are built from their plots on the device they are drawn on (in
# makeContent()), so that their text fits whatever the file format; the
# size used for the layout is measured once on a PDF device, with some room
# to spare.


#' A block of legends in columns
#'
#' @param columns A list of columns, each a list of ggplots whose legends are
#'                stacked top to bottom
#'
#' @param gap Gap between legends and between columns, in inches
#'
#' @return A grob (class `bt_legend_block`), its legends built when drawn
#'
#' @keywords internal
legend_block_grob <- function(columns,
                              gap = 0.15) {
    columns <- Filter(length, columns)
    grid::gTree(columns = columns, gap = gap, cl = "bt_legend_block")
}


#' Legends of a legend block, built and placed on the current device
#'
#' @param x A legend block
#'
#' @return A list of `grobs` (legends in viewports, top-left aligned),
#'         `width` and `height` of the block, in inches
#'
#' @keywords internal
legend_block_layout <- function(x) {
    kids <- list()
    x0 <- 0
    height <- 0
    for (col in x$columns) {
        legends <- lapply(col, function(p) legend_gtable(p)$legend)
        ws <- vapply(legends, function(l) grid::convertWidth(grid::grobWidth(l), "in", valueOnly = TRUE),
                     numeric(1))
        hs <- vapply(legends, function(l) grid::convertHeight(grid::grobHeight(l), "in", valueOnly = TRUE),
                     numeric(1))
        y0 <- 0
        for (k in seq_along(legends)) {
            vp <- grid::viewport(
                x = grid::unit(x0, "in"),
                y = grid::unit(1, "npc") - grid::unit(y0, "in"),
                width = grid::unit(ws[k], "in"),
                height = grid::unit(hs[k], "in"),
                just = c("left", "top")
            )
            kids <- c(kids, list(grid::grobTree(legends[[k]], vp = vp)))
            y0 <- y0 + hs[k] + x$gap
        }
        height <- max(height, y0 - x$gap)
        x0 <- x0 + max(ws) + x$gap
    }
    list(grobs = kids, width = x0 - x$gap, height = height)
}


#' @importFrom grid makeContent
#' @export
makeContent.bt_legend_block <- function(x) {
    grid::setChildren(x, do.call(grid::gList, legend_block_layout(x)$grobs))
}


#' A ggplot of fixed width holding a legend block at its top left
#'
#' Only the width is fixed: placed in a patchwork over several rows of
#' fixed-size panels, the figure takes their height.
#'
#' @param block A legend block (\code{legend_block_grob()})
#'
#' @param pad Room left of the legends, in inches
#'
#' @return A ggplot object, with the block's measured height (inches, PDF
#'         metrics plus 5%) as attribute `block_height`
#'
#' @keywords internal
legend_block_figure <- function(block,
                                pad = 0.15) {
    # Measured on a PDF device; 5% more, so that other devices' fonts fit
    grDevices::pdf(NULL)
    size <- tryCatch(legend_block_layout(block), finally = grDevices::dev.off())
    placed <- grid::grobTree(block, vp = grid::viewport(
        x = grid::unit(pad, "in"),
        width = grid::unit(1, "npc") - grid::unit(pad, "in"),
        just = "left"
    ))
    fig <- ggplot(data.frame(x = c(0, 1), y = c(0, 1)), aes(x = .data$x, y = .data$y)) +
        geom_blank() +
        annotation_custom(placed, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
        scale_x_continuous(expand = expansion(0)) +
        scale_y_continuous(expand = expansion(0)) +
        coord_cartesian(clip = "off") +
        theme_void() +
        theme(
            panel.widths = grid::unit(size$width * 1.05 + pad, "in"),
            plot.margin = margin(0, 0, 0, 0)
        )
    attr(fig, "block_height") <- size$height * 1.05
    fig
}
