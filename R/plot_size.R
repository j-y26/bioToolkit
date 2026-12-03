# Fixed-size plotting engine


#' @title Theme giving panels a fixed absolute size
#'
#' @description Sets the size of every panel of a plot in inches, so that it is
#'              identical across figures whatever the number of panels and the
#'              size or position of the legend. Add it to any ggplot, then save
#'              the plot with \code{\link{save_plot}}, which sizes the file to
#'              fit. Requires ggplot2 >= 4.0.0.
#'
#' @param panel.width Width of a panel in inches: one value for all panel
#'                    columns, or one value per column (e.g. from facets of
#'                    different numbers of categories)
#'
#' @param panel.height Height of a panel in inches: one value for all panel
#'                     rows, or one per row. Default is `panel.width` when it
#'                     is a single value
#'
#' @param ncol,nrow Number of panel columns and rows, default is 1. Ignored
#'                  when `panel.width` (`panel.height`) gives one value per
#'                  column (row)
#'
#' @param panel.spacing Gap between panels in inches. If NULL (default), the
#'                      theme's own spacing is kept
#'
#' @return A ggplot2 theme
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg)) + geom_point() +
#'     theme_bioToolkit() + panel_size_theme(2.5, 2)
#' \dontrun{
#' save_plot(p, "mtcars.pdf")
#' }
#'
#' @seealso \code{\link{save_plot}}, \code{\link{theme_bioToolkit}}
#'
#' @export
#'
panel_size_theme <- function(panel.width,
                             panel.height = panel.width,
                             ncol = 1,
                             nrow = 1,
                             panel.spacing = NULL) {
    check_fixed_panel_support()
    check_size <- function(x, arg) {
        if (!is.numeric(x) || length(x) == 0 || anyNA(x) || any(x <= 0)) {
            stop("`", arg, "` must be positive numbers (inches)", call. = FALSE)
        }
    }
    check_size(panel.width, "panel.width")
    check_size(panel.height, "panel.height")
    # Given one unit per panel column / row, ggplot2 sizes each panel rather
    # than the panel area as a whole
    widths <- if (length(panel.width) > 1) panel.width else rep(panel.width, ncol)
    heights <- if (length(panel.height) > 1) panel.height else rep(panel.height, nrow)
    th <- theme(
        panel.widths = unit(widths, "in"),
        panel.heights = unit(heights, "in")
    )
    if (!is.null(panel.spacing)) th <- th + theme(panel.spacing = unit(panel.spacing, "in"))
    th
}


#' Panel size of a grid of categories
#'
#' With `cell` inches per category, a panel holding `n` categories is
#' `n * cell` inches. For facets of different numbers of categories (e.g.
#' `facet_grid(space = "free")`), give `n` per facet column (or row) to get
#' one panel size per column (row), for \code{\link{panel_size_theme}}.
#'
#' @param n Number of categories, one value per panel column (or row)
#'
#' @param cell Size of one category in inches
#'
#' @return Panel sizes in inches, one per element of `n`
#'
#' @keywords internal
grid_panel_size <- function(n,
                            cell) {
    if (!is.numeric(cell) || length(cell) != 1 || is.na(cell) || cell <= 0) {
        stop("Cell sizes must be a single positive number (inches)", call. = FALSE)
    }
    # A facet with no category would get a zero-size panel, which ggplot2
    # rejects; it gets one cell instead
    pmax(n, 1) * cell
}


#' Scale expansion that makes categories tile a grid panel exactly
#'
#' A discrete scale of n categories spans 1 to n; expanding it by half a
#' category on each side makes it span n units, so that each category gets
#' exactly the `cell` size given to \code{\link{grid_panel_size}}. (ggplot2's
#' default of 0.6 would make cells slightly smaller than asked.)
#'
#' @return An expansion vector for the `expand` argument of a discrete scale
#'
#' @keywords internal
grid_expansion <- function() {
    expansion(add = 0.5)
}


#' Whether a gtable has an absolute size
#'
#' @param gt A gtable
#'
#' @return TRUE if none of its widths and heights are relative ("null") units
#'
#' @keywords internal
has_fixed_size <- function(gt) {
    !any(grid::unitType(gt$widths) == "null") && !any(grid::unitType(gt$heights) == "null")
}


#' @title Save a plot to a file sized to fit it
#'
#' @description Saves a ggplot or patchwork to PDF (vector), PNG or any format
#'              \code{\link[ggplot2]{ggsave}} supports.
#'
#'              For plots whose panels have a fixed size (all plots of this
#'              package, or any ggplot with \code{\link{panel_size_theme}}),
#'              the width and height of the file are computed from the panels,
#'              strips, legends and margins, so that nothing is cropped and no
#'              white space is added. They are measured on the same kind of
#'              device the file is written with, so that font metrics match.
#'              Patchworks of such plots, including nested ones, keep the
#'              size of every panel.
#'
#'              Plots without fixed panel sizes are saved at `width` by
#'              `height` inches, as with \code{ggsave()}.
#'
#'              A legend from \code{\link{extract_legend}} is saved on its own,
#'              sized to fit, with a small margin.
#'
#'              ComplexHeatmap figures (a \code{Heatmap}, an
#'              \code{EnrichedHeatmap}, a list of them joined with `+`, or
#'              legends made with \code{Legend()} / \code{packLegend()}) are
#'              drawn with \code{ComplexHeatmap::draw()} on the kind of device
#'              they are written with, measured, and written at that size,
#'              titles, annotations and legends included. Their size is fixed
#'              when the heatmap bodies have an absolute `width` and `height`
#'              (e.g. \code{width = unit(2, "in")}); otherwise give `width`
#'              and `height`. \code{draw()} paints a white background by
#'              default; here it is `bg` (transparent unless given).
#'
#'              Files are written with cairo when R has it
#'              (\code{capabilities("cairo")}): \code{\link[grDevices]{cairo_pdf}}
#'              for PDFs, and \code{\link[grDevices]{png}} (or \code{jpeg()},
#'              \code{tiff()}, \code{bmp()}) with \code{type = "cairo"} for
#'              raster files. Fonts are embedded, Unicode text is drawn, a
#'              hyphen stays a hyphen (base \code{pdf()} draws "-" with the
#'              wider minus glyph), and PDF and PNG share the same font. Without
#'              cairo, for other formats (e.g. SVG), or when `device` is given,
#'              \code{ggsave()}'s device is used and `family` is ignored.
#'
#' @param plot A ggplot or patchwork object, a legend from
#'             \code{\link{extract_legend}}, or a ComplexHeatmap figure: a
#'             \code{Heatmap} (or \code{EnrichedHeatmap}), a
#'             \code{HeatmapList}, or \code{Legends}
#'
#' @param filename File to save to; the format is inferred from the extension
#'                 (".pdf", ".png", ".svg", ".tiff", ...)
#'
#' @param width,height Size of the file in inches, used only for plots without
#'                     fixed panel sizes, for which they are required. Default
#'                     is NULL
#'
#' @param dpi Resolution of raster formats, default is 1000
#'
#' @param bg Background colour. If NULL (default), taken from the plot. A
#'           transparent background is kept in PDF, PNG, TIFF and SVG; formats
#'           without transparency (JPEG, BMP) get a white one instead
#'
#' @param family Font family of all text that has no font of its own (the
#'               default of ggplot2 and of \code{theme_bioToolkit()}; a
#'               `base.family` set in the theme is kept). Default is "Arial".
#'               If the font is not installed, the system substitutes one
#'               (e.g. Liberation Sans, which has Arial's widths, or the wider
#'               DejaVu Sans). NULL keeps the devices' default "sans"
#'
#' @param draw.args A list of arguments of \code{ComplexHeatmap::draw()} for
#'                  ComplexHeatmap figures, e.g. `list(column_title = "Title",
#'                  ht_gap = grid::unit(0.1, "in"))`. Default is NULL. Not used
#'                  for ggplots
#'
#' @param ... Additional arguments passed to \code{\link[ggplot2]{ggsave}}
#'            (not used for ComplexHeatmap figures)
#'
#' @return The width and height of the saved file in inches, invisibly
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg)) + geom_point() +
#'     theme_bioToolkit() + panel_size_theme(2.5, 2)
#' f <- tempfile(fileext = ".pdf")
#' save_plot(p, f)
#'
#' \dontrun{
#' # ComplexHeatmap: fixed body size, so the file is sized to fit
#' ht <- ComplexHeatmap::Heatmap(
#'     matrix(rnorm(60), 10),
#'     name = "z",
#'     width = grid::unit(1.5, "in"),
#'     height = grid::unit(2, "in")
#' )
#' save_plot(ht, "heatmap.pdf", draw.args = list(column_title = "Genes"))
#' }
#'
#' @seealso \code{\link{save_figure_set}}, \code{\link{panel_size_theme}},
#'          \code{\link{export_source_data}}, \code{\link{extract_legend}}
#'
#' @export
#'
save_plot <- function(plot,
                      filename,
                      width = NULL,
                      height = NULL,
                      dpi = 1000,
                      bg = NULL,
                      family = "Arial",
                      draw.args = NULL,
                      ...) {
    # NULL keeps the devices' own default family
    if (is.null(family)) family <- "sans"
    # ComplexHeatmap figures are drawn with draw(), not built as a gtable
    if (is_complex_heatmap(plot)) {
        if (...length()) message("Arguments in `...` are not used for ComplexHeatmap figures")
        return(save_complex_heatmap(
            plot,
            filename,
            width = width,
            height = height,
            dpi = dpi,
            bg = bg,
            family = family,
            draw.args = draw.args
        ))
    }
    is_legend <- inherits(plot, "bt_legend")
    if (!(is_ggplot(plot) || inherits(plot, "patchwork") || is_legend)) {
        stop("`plot` must be a ggplot, a patchwork, a legend from extract_legend() ",
             "or a ComplexHeatmap figure", call. = FALSE)
    }
    dots <- list(...)
    # PDFs and raster files are written with cairo when R has it: base pdf()
    # draws the hyphen "-" with the minus glyph (ISOLatin1 encoding), cannot
    # draw Unicode (Greek letters) and does not embed its fonts. Both cairo
    # devices take the same `family`, used for all text without a font of its
    # own (ggplot2's default ""): left to "sans", cairo PDFs get Helvetica (or
    # a stand-in) while PNGs get the system's sans-serif
    ext <- file_extension(filename)
    use_cairo <- is.null(dots$device) &&
        capabilities("cairo") &&
        ext %in% c("pdf", "png", "jpg", "jpeg", "tif", "tiff", "bmp")
    cairo_dev <- file_device(ext, family, dpi)
    # Build the gtable once, on the same device it will be saved with, and
    # draw that exact gtable so measured and saved layouts cannot differ. The
    # measuring device is kept small (1 inch), as only its fonts matter
    old_dev <- grDevices::dev.cur()
    if (use_cairo) {
        tmp <- tempfile(fileext = paste0(".", ext))
        cairo_dev(tmp, width = 1, height = 1)
        on.exit(unlink(tmp), add = TRUE)
    } else {
        grDevices::pdf(NULL)
    }
    measure_dev <- grDevices::dev.cur()
    is_patchwork <- inherits(plot, "patchwork")
    if (is_patchwork) plot <- patchwork_background(plot)
    # The gtable is measured while its device is still open; the device is
    # closed whatever happens, and the caller's device made current again
    measured <- tryCatch({
        if (is_legend) {
            # The legend is re-built from its plot on this device, so that its
            # text is measured with the fonts it is written with; the full
            # plot gives the background
            built <- legend_gtable(attr(plot, "legend_plot"))
            list(gt = built$legend, full = built$gt, fixed = TRUE, dims = legend_size(built$legend))
        } else {
            gt <- if (is_patchwork) patchwork::patchworkGrob(fix_nested_patchworks(plot)) else ggplotGrob(plot)
            fixed <- has_fixed_size(gt)
            list(gt = gt, full = gt, fixed = fixed,
                 dims = if (fixed) fixed_gtable_size(gt, patchwork = is_patchwork))
        }
    }, finally = {
        grDevices::dev.off(measure_dev)
        if (old_dev > 1) grDevices::dev.set(old_dev)
    })
    gt <- measured$gt
    if (measured$fixed) {
        dims <- measured$dims
        if (!is.null(width) || !is.null(height)) {
            message("The plot has fixed panel sizes; `width` and `height` are ignored")
        }
    } else {
        if (is.null(width) || is.null(height)) {
            stop("The plot has no fixed panel size: give `width` and `height` in inches, ",
                 "or add panel_size_theme() to the plot", call. = FALSE)
        }
        dims <- c(width = width, height = height)
    }

    if (is.null(bg)) {
        full <- measured$full
        background <- full$grobs[[match("background", full$layout$name)]]
        bg <- if (is.null(background$gp$fill)) "transparent" else background$gp$fill
    }
    # JPEG and BMP have no alpha channel: a transparent background would be
    # written as black by some devices, so white is used instead
    if (grepl("\\.(jpe?g|bmp)$", filename, ignore.case = TRUE) &&
        (is.na(bg) || identical(bg, "transparent"))) {
        bg <- "white"
    }

    if (use_cairo) dots$device <- cairo_dev
    do.call(
        ggsave,
        c(
            list(
                filename,
                gt,
                width = dims[["width"]],
                height = dims[["height"]],
                units = "in",
                dpi = dpi,
                bg = bg,
                limitsize = FALSE
            ),
            dots
        )
    )
    invisible(dims)
}


#' Lower-case extension of a file name
#'
#' @param filename A file name
#'
#' @return The extension without the dot, e.g. "pdf"
#'
#' @keywords internal
file_extension <- function(filename) {
    tolower(sub(".*\\.", "", filename))
}


#' Device function writing one file format
#'
#' PDFs are written with \code{cairo_pdf()}, raster formats with
#' `type = "cairo"`, both with the given font `family`; without cairo, the
#' base \code{pdf()} and raster devices are used and `family` is not set. SVG
#' (a cairo device in R) takes the family too.
#'
#' @param ext File extension ("pdf", "png", "jpeg", "tiff", "bmp", "svg")
#'
#' @param family Font family
#'
#' @param dpi Resolution of raster formats
#'
#' @param cairo Whether to use the cairo devices, default is TRUE
#'
#' @return A function(filename, width, height, bg, ...) opening the device,
#'         with sizes in inches
#'
#' @keywords internal
file_device <- function(ext,
                        family,
                        dpi,
                        cairo = TRUE) {
    force(ext)
    force(family)
    force(dpi)
    function(filename, width, height, bg = "white", ...) {
        if (ext == "pdf") {
            if (!cairo) {
                return(grDevices::pdf(filename, width = width, height = height, bg = bg, ...))
            }
            return(grDevices::cairo_pdf(
                filename,
                width = width,
                height = height,
                bg = bg,
                ...,
                family = family
            ))
        }
        if (ext == "svg") {
            return(grDevices::svg(
                filename,
                width = width,
                height = height,
                bg = bg,
                ...,
                family = family
            ))
        }
        raster_fun <- switch(
            ext,
            png = grDevices::png,
            jpg = ,
            jpeg = grDevices::jpeg,
            tif = ,
            tiff = grDevices::tiff,
            bmp = grDevices::bmp,
            stop("Unsupported file format: .", ext, call. = FALSE)
        )
        # ggsave() passes `res` and `units` only to a device function that
        # declares them, so both are set here
        args <- list(
            filename,
            width = width,
            height = height,
            units = "in",
            res = dpi,
            bg = bg,
            ...
        )
        if (cairo) args <- c(args, list(type = "cairo", family = family))
        do.call(raster_fun, args)
    }
}


#' Whether an object is a ComplexHeatmap figure
#'
#' @param x Any object
#'
#' @return TRUE for a Heatmap (including an EnrichedHeatmap), a HeatmapList or
#'         Legends
#'
#' @keywords internal
is_complex_heatmap <- function(x) {
    isS4(x) && (methods::is(x, "Heatmap") || methods::is(x, "HeatmapList") || methods::is(x, "Legends"))
}


#' Save a ComplexHeatmap figure sized to fit
#'
#' Draws the figure on a small device of the format it is written in (so that
#' font metrics match), measures the drawn size, then draws it again into the
#' file at that size. Legends get a margin of the theme's small text size on
#' each side, as \code{\link{extract_legend}} legends.
#'
#' @param plot A Heatmap, HeatmapList or Legends
#'
#' @param filename,width,height,dpi,bg,family,draw.args As in
#'        \code{\link{save_plot}}
#'
#' @return The width and height of the saved file in inches, invisibly
#'
#' @keywords internal
save_complex_heatmap <- function(plot,
                                 filename,
                                 width,
                                 height,
                                 dpi,
                                 bg,
                                 family,
                                 draw.args) {
    check_installed("ComplexHeatmap", reason = "to save heatmaps")
    if (!is.null(draw.args) && !is.list(draw.args)) stop("`draw.args` must be a list", call. = FALSE)
    ext <- file_extension(filename)
    if (is.null(bg)) bg <- "transparent"
    # JPEG and BMP have no alpha channel: white instead of transparent
    if (ext %in% c("jpg", "jpeg", "bmp") && (is.na(bg) || identical(bg, "transparent"))) bg <- "white"
    is_legend <- methods::is(plot, "Legends")
    cairo <- capabilities("cairo")
    if (ext == "svg" && !cairo) stop("SVG needs R built with cairo", call. = FALSE)
    open_dev <- file_device(ext, family, dpi, cairo = cairo)

    # Heatmaps: draw()'s white background replaced by `bg`, unless given in
    # draw.args. Legends are drawn at the centre of the device
    args <- if (is_legend) list() else list(background = bg)
    args <- utils::modifyList(args, as.list(draw.args))
    draw_figure <- function() do.call(ComplexHeatmap::draw, c(list(plot), args))
    pad <- if (is_legend) theme_sizes()$small / 72 else 0

    # Measure on a 1-inch device of the same format; the caller's device is
    # made current again whatever happens
    old_dev <- grDevices::dev.cur()
    tmp <- tempfile(fileext = paste0(".", ext))
    on.exit(unlink(tmp), add = TRUE)
    open_dev(tmp, width = 1, height = 1)
    measure_dev <- grDevices::dev.cur()
    size <- tryCatch({
        drawn <- draw_figure()
        w <- if (is_legend) ComplexHeatmap::width.Legends(plot) else ComplexHeatmap::width.HeatmapList(drawn)
        h <- if (is_legend) ComplexHeatmap::height.Legends(plot) else ComplexHeatmap::height.HeatmapList(drawn)
        # A body without an absolute size takes the device's ("npc" / "null")
        types <- unlist(c(grid::unitType(w, recurse = TRUE), grid::unitType(h, recurse = TRUE)))
        list(
            fixed = !any(types %in% c("npc", "null")),
            dims = c(
                width = grid::convertWidth(w, "in", valueOnly = TRUE) + 2 * pad,
                height = grid::convertHeight(h, "in", valueOnly = TRUE) + 2 * pad
            )
        )
    }, finally = {
        grDevices::dev.off(measure_dev)
        if (old_dev > 1) grDevices::dev.set(old_dev)
    })
    if (size$fixed) {
        dims <- size$dims
        if (!is.null(width) || !is.null(height)) {
            message("The heatmap has a fixed size; `width` and `height` are ignored")
        }
    } else {
        if (is.null(width) || is.null(height)) {
            stop("The heatmap has no fixed size: give `width` and `height` in inches, or give the ",
                 "heatmap bodies an absolute `width` and `height`", call. = FALSE)
        }
        dims <- c(width = width, height = height)
    }

    open_dev(filename, width = dims[["width"]], height = dims[["height"]], bg = bg)
    out_dev <- grDevices::dev.cur()
    tryCatch(draw_figure(), finally = {
        grDevices::dev.off(out_dev)
        if (old_dev > 1) grDevices::dev.set(old_dev)
    })
    invisible(dims)
}


#' @title Save a figure with and without its legend
#'
#' @description A small utility writing the files of one figure in one call:
#'              `<path>.pdf` / `.png` without the legend, and
#'              `<path>_withLegend.pdf` / `.png` with it, each sized to fit
#'              by \code{\link{save_plot}}. Takes ggplots, patchworks and
#'              ComplexHeatmap figures (including EnrichedHeatmap).
#'
#' @param plot A ggplot, a patchwork, or a ComplexHeatmap \code{Heatmap} /
#'             \code{HeatmapList}
#'
#' @param path Path of the files without extension, e.g. "figures/heatmap";
#'             missing folders are created
#'
#' @param formats File formats, default is `c("pdf", "png")`
#'
#' @param legends ComplexHeatmap only: a list of \code{Legend()} objects
#'                drawn, side by side in one row, in the "_withLegend"
#'                version. Build the heatmap without its own legends
#'                (`show_heatmap_legend = FALSE` in \code{Heatmap()},
#'                `show_legend = FALSE` in \code{HeatmapAnnotation()}), or
#'                they are drawn too. If NULL (default), the heatmap's own
#'                legends are drawn
#'
#' @param legend.file Whether to also save the legend alone as
#'                    `<path>_legend.<format>`, default is FALSE. For ggplots
#'                    (not patchworks) the legend of \code{\link{extract_legend}};
#'                    for heatmaps, `legends` (which must be given)
#'
#' @param draw.args ComplexHeatmap only: a list of arguments of
#'                  \code{ComplexHeatmap::draw()}, e.g. `list(column_title =
#'                  "Title")`. Default is NULL
#'
#' @param ... Further arguments of \code{\link{save_plot}} (`dpi`, `bg`,
#'            `family`, and `width` / `height` for figures without a fixed
#'            size)
#'
#' @details
#' Without the legend: ggplots get `legend.position = "none"` (on every plot
#' of a patchwork); heatmaps are drawn with `show_heatmap_legend = FALSE` and
#' `show_annotation_legend = FALSE`. With the legend, the figure is drawn as
#' it is, or, for a heatmap with `legends`, with those legends added on the
#' right (`heatmap_legend_list` of \code{draw()}).
#'
#' @return The paths of the files written, invisibly
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg, colour = factor(cyl))) +
#'     geom_point() +
#'     theme_bioToolkit() +
#'     panel_size_theme(2, 2)
#' save_figure_set(p, file.path(tempdir(), "mtcars"), formats = "pdf")
#'
#' \dontrun{
#' ht <- ComplexHeatmap::Heatmap(
#'     matrix(rnorm(60), 10),
#'     name = "z",
#'     width = grid::unit(1.5, "in"),
#'     height = grid::unit(2, "in"),
#'     show_heatmap_legend = FALSE
#' )
#' lgd <- ComplexHeatmap::Legend(
#'     col_fun = circlize::colorRamp2(c(-2, 0, 2), c("blue", "white", "red")),
#'     title = "z"
#' )
#' save_figure_set(ht, "figures/heatmap", legends = list(lgd), legend.file = TRUE)
#' }
#'
#' @seealso \code{\link{save_plot}}, \code{\link{extract_legend}}
#'
#' @export
#'
save_figure_set <- function(plot,
                            path,
                            formats = c("pdf", "png"),
                            legends = NULL,
                            legend.file = FALSE,
                            draw.args = NULL,
                            ...) {
    is_ch <- is_complex_heatmap(plot)
    if (is_ch && methods::is(plot, "Legends")) {
        stop("`plot` is a legend: save it with save_plot()", call. = FALSE)
    }
    if (!is_ch && !(is_ggplot(plot) || inherits(plot, "patchwork"))) {
        stop("`plot` must be a ggplot, a patchwork or a ComplexHeatmap figure", call. = FALSE)
    }
    if (!is.null(legends) && !is_ch) {
        stop("`legends` is for ComplexHeatmap figures; a ggplot's legend comes from the plot",
             call. = FALSE)
    }
    if (legend.file && is_ch && is.null(legends)) {
        stop("`legend.file = TRUE` for a heatmap needs `legends`", call. = FALSE)
    }
    if (legend.file && inherits(plot, "patchwork")) {
        stop("`legend.file = TRUE` is not available for patchworks: save the legend of one of ",
             "its plots with extract_legend() and save_plot()", call. = FALSE)
    }
    path <- sub("\\.[A-Za-z]+$", "", path)
    dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)

    # The two versions (and the legend), as arguments of save_plot()
    if (is_ch) {
        hide <- list(show_heatmap_legend = FALSE, show_annotation_legend = FALSE)
        args_none <- utils::modifyList(as.list(draw.args), hide)
        args_legend <- if (is.null(legends)) {
            draw.args
        } else {
            # Legends side by side in one row, 4 mm apart. draw() hides a
            # legend list together with its own legends, so the show_*
            # switches are left on here
            packed <- pack_legends(legends)
            utils::modifyList(as.list(draw.args), list(heatmap_legend_list = list(packed)))
        }
        figures <- list(
            list(plot = plot, suffix = "", draw.args = args_none),
            list(plot = plot, suffix = "_withLegend", draw.args = args_legend)
        )
        if (legend.file) figures <- c(figures, list(list(plot = packed, suffix = "_legend")))
    } else {
        hidden <- theme(legend.position = "none")
        no_legend <- if (inherits(plot, "patchwork")) plot & hidden else plot + hidden
        figures <- list(
            list(plot = no_legend, suffix = ""),
            list(plot = plot, suffix = "_withLegend")
        )
        if (legend.file) figures <- c(figures, list(list(plot = extract_legend(plot), suffix = "_legend")))
    }

    files <- character(0)
    for (fig in figures) {
        for (fmt in formats) {
            f <- paste0(path, fig$suffix, ".", fmt)
            save_plot(fig$plot, f, draw.args = fig$draw.args, ...)
            files <- c(files, f)
        }
    }
    invisible(files)
}


#' Pack ComplexHeatmap legends side by side in one row
#'
#' @param legends A list of Legend objects, or one
#'
#' @return Packed Legends
#'
#' @keywords internal
pack_legends <- function(legends) {
    check_installed("ComplexHeatmap", reason = "to pack legends")
    if (methods::is(legends, "Legends")) legends <- list(legends)
    ok <- vapply(legends, methods::is, logical(1), "Legends")
    if (!is.list(legends) || !all(ok)) {
        stop("`legends` must be a list of ComplexHeatmap::Legend() objects", call. = FALSE)
    }
    ComplexHeatmap::packLegend(list = legends, direction = "horizontal", gap = grid::unit(4, "mm"))
}


#' Give a patchwork the background of its plots
#'
#' A patchwork draws its own background, taken from ggplot2's global theme
#' (white by default) unless set with \code{patchwork::plot_annotation()}. When
#' it is not set, the background of the first plot is used, so that a
#' patchwork of transparent plots stays transparent and one of white plots
#' stays white.
#'
#' @param plot A patchwork object
#'
#' @return The patchwork, with a background set
#'
#' @keywords internal
patchwork_background <- function(plot) {
    if (!is.null(plot$patches$annotation$theme$plot.background)) return(plot)
    first <- patchwork_parts(plot)$plots[[1]]
    if (inherits(first, "patchwork")) first <- patchwork_parts(first)$plots[[1]]
    if (!is_ggplot(first)) return(plot)
    background <- calc_element("plot.background", theme_get() + first$theme)
    if (is.null(background)) return(plot)
    plot + patchwork::plot_annotation(theme = theme(plot.background = background))
}


#' Give the nested patchworks of a patchwork a fixed size
#'
#' patchwork aligns the panels of the plots it combines, but a nested patchwork
#' (e.g. `a | b` in `(a | b) / c`) has no panel of its own, so its fixed size is
#' lost: the outer layout is left with relative sizes, and plots sharing a row
#' or column with it are stretched. On every level that holds a nested
#' patchwork, each plot is therefore drawn into a ggplot whose single panel has
#' exactly that plot's size, centred in its cell. Levels without nesting are
#' left to patchwork's own alignment. Must be called with the device the plot
#' is measured on open.
#'
#' @param plot A patchwork object
#'
#' @return The patchwork, rebuilt if it holds nested patchworks
#'
#' @keywords internal
fix_nested_patchworks <- function(plot) {
    parts <- patchwork_parts(plot)
    if (!any(vapply(parts$plots, inherits, logical(1), "patchwork"))) return(plot)
    plots <- lapply(parts$plots, function(p) {
        # Elements without a fixed size, such as spacers, are left as they are
        tryCatch(fixed_size_figure(p), error = function(e) p)
    })
    patchwork::wrap_plots(plots) + parts$layout + parts$annotation
}



#' The plots, layout and annotation of a patchwork
#'
#' A patchwork is the last plot added to it, carrying the earlier plots in its
#' `patches`; the last plot is split off and appended to them, unless it is the
#' empty placeholder that \code{patchwork::wrap_plots()} creates.
#'
#' @param plot A patchwork object
#'
#' @return A list with `plots`, `layout` and `annotation`
#'
#' @keywords internal
patchwork_parts <- function(plot) {
    parts <- plot$patches
    last <- plot
    last$patches <- NULL
    class(last) <- setdiff(class(last), "patchwork")
    if (!inherits(last, "plot_filler")) parts$plots <- c(parts$plots, list(last))
    parts
}


#' A ggplot holding a plot as one panel of the plot's fixed size
#'
#' @param plot A ggplot or patchwork object with fixed panel sizes
#'
#' @return A ggplot object
#'
#' @keywords internal
fixed_size_figure <- function(plot) {
    is_patchwork <- inherits(plot, "patchwork")
    gt <- if (is_patchwork) patchwork::patchworkGrob(fix_nested_patchworks(plot)) else ggplotGrob(plot)
    size <- fixed_gtable_size(gt, patchwork = is_patchwork)
    ggplot(data.frame(x = c(0, 1), y = c(0, 1)), aes(x = x, y = y)) +
        geom_blank() +
        annotation_custom(gt, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
        scale_x_continuous(expand = expansion(0)) +
        scale_y_continuous(expand = expansion(0)) +
        theme_void() +
        panel_size_theme(size[["width"]], size[["height"]]) +
        theme(plot.margin = margin(0, 0, 0, 0))
}


#' Absolute size of a gtable, including legends that overflow their cell
#'
#' A legend taller than a fixed-height panel (right/left) or wider than a
#' fixed-width panel (top/bottom) spills outside its cell and is not reflected
#' in the gtable's widths/heights. The legend is centred on its cell and the
#' gtable is centred on the device, so the device is enlarged just enough for
#' the legend to keep `margin` inches from the device edge
#' (\code{overflow_fit()}); a legend that spills into the strips or titles
#' above or below its cell, but stays within the gtable, needs no more room.
#' (Before bioToolkit 0.7.0, single plots were enlarged to the legend size
#' plus twice the larger of the spaces before and after its cell, which added
#' up to several inches of blank space to grid plots with tall strips.)
#'
#' @param gt A gtable with absolute widths and heights
#'
#' @param patchwork Whether `gt` is the gtable of a patchwork
#'
#' @param margin Smallest gap between a legend and the device edge, in inches
#'
#' @return Named numeric vector with width and height in inches
#'
#' @keywords internal
fixed_gtable_size <- function(gt,
                              patchwork = FALSE,
                              margin = 0.1) {
    if (any(grid::unitType(gt$widths) == "null") || any(grid::unitType(gt$heights) == "null")) {
        stop("The plot has no fixed size; set theme(panel.widths, panel.heights)", call. = FALSE)
    }
    widths <- grid::convertWidth(gt$widths, "in", valueOnly = TRUE)
    heights <- grid::convertHeight(gt$heights, "in", valueOnly = TRUE)
    width <- sum(widths)
    height <- sum(heights)

    for (i in grep("^guide-box", gt$layout$name)) {
        legend <- gt$grobs[[i]]
        if (inherits(legend, "zeroGrob")) next
        pos <- gt$layout[i, ]
        legend_w <- grid::convertWidth(grid::grobWidth(legend), "in", valueOnly = TRUE)
        legend_h <- grid::convertHeight(grid::grobHeight(legend), "in", valueOnly = TRUE)
        before_w <- sum(widths[seq_len(pos$l - 1)])
        before_h <- sum(heights[seq_len(pos$t - 1)])
        cell_w <- sum(widths[pos$l:pos$r])
        cell_h <- sum(heights[pos$t:pos$b])
        if (legend_w > cell_w + 1e-3) {
            width <- max(width, overflow_fit(legend_w, before_w + cell_w / 2, sum(widths), margin))
        }
        if (legend_h > cell_h + 1e-3) {
            height <- max(height, overflow_fit(legend_h, before_h + cell_h / 2, sum(heights), margin))
        }
    }
    c(width = width, height = height)
}


#' Device size fitting a legend centred on a point of a centred gtable
#'
#' @param legend Size of the legend
#'
#' @param centre Position of the legend's centre within the gtable
#'
#' @param total Size of the gtable
#'
#' @param margin Smallest gap between the legend and the device edge
#'
#' @return The device size
#'
#' @keywords internal
overflow_fit <- function(legend,
                         centre,
                         total,
                         margin) {
    spill <- max(legend / 2 + margin - centre, centre + legend / 2 + margin - total, 0)
    total + 2 * spill
}
