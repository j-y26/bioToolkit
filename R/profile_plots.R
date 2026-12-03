# Profile heatmaps and mean profiles of signal around genomic regions


#' @title Profile heatmaps of signal around regions
#'
#' @description Draws one heatmap per sample or condition, side by side, of a
#'              signal (ATAC, ChIP, CUT&RUN coverage) in bins around a set of
#'              regions, with the mean profile on top, as deepTools
#'              \code{plotHeatmap}. Built with EnrichedHeatmap. The panels
#'              share their row order, colour scale and profile axis, so
#'              that they can be compared. Save the figure with
#'              \code{\link{save_plot}} or \code{\link{save_figure_set}},
#'              which size the file to fit.
#'
#' @details
#' \strong{Input.} Each matrix has one row per region (the same regions in
#' the same order in every matrix) and one column per bin, from upstream to
#' downstream, already normalised (e.g. CPM): normalisation is an analytical
#' choice made upstream. Two layouts, as deepTools \code{computeMatrix}:
#' \itemize{
#'   \item reference point (`body.bins = 0`): bins from `upstream` bp before
#'         a point (TSS, peak centre) to `downstream` bp after it;
#'   \item scale regions (`body.bins > 0`): `upstream` bp before the region,
#'         the region itself scaled to `body.bins` bins, and `downstream` bp
#'         after it.
#' }
#' The flank bins are of one width, so a matrix of `n` columns has
#' `(n - body.bins) * upstream / (upstream + downstream)` upstream bins.
#' Matrices from \code{EnrichedHeatmap::normalizeToMatrix()} carry their own
#' layout, and `upstream`, `downstream` and `body.bins` are then read from
#' them.
#'
#' \strong{Rows.} By default the rows are sorted by their mean signal over
#' all matrices, highest on top (deepTools' default). Regions are not
#' clustered. With `row.split`, each group of regions is a block, sorted
#' within itself, marked by a bar and named on the left; the profiles on top
#' then show one line per group of regions, in its colour.
#'
#' \strong{Colours.} One scale for all panels: from 0 (white) to the 99th
#' percentile of all values by default (`max.cutoff`), so that a few very
#' high bins do not wash out the rest. Signed values (e.g. log2 ratios to
#' a control) get a diverging scale centred at 0.
#'
#' @param mats A named list of matrices (regions x bins), one per sample or
#'             condition, plain or \code{normalizedMatrix} objects from
#'             \code{EnrichedHeatmap::normalizeToMatrix()}. The names are the
#'             panel titles. A single matrix is drawn as one panel
#'
#' @param upstream,downstream Length of the flanks in bp, before and after
#'                            the point (or region). Required for plain
#'                            matrices; `downstream` defaults to `upstream`
#'
#' @param body.bins Number of bins of the scaled region body: 0 (default) for
#'                  a reference point, more for scaled regions
#'
#' @param point.labels Names of the point (reference point), or of the start
#'                     and end of the regions (scaled regions). If NULL
#'                     (default), "TSS", or "TSS" and "TES", as deepTools
#'
#' @param row.order Order of the rows: "mean" (default; mean signal over all
#'                  matrices, highest first), "none" (as given), or the row
#'                  indices in the order to draw them, e.g.
#'                  `order(rowMeans(mats$WT), decreasing = TRUE)` to sort by
#'                  one sample
#'
#' @param row.split Groups of regions, one value per row (e.g. genes up,
#'                  down or unchanged), drawn as blocks in the order of the
#'                  factor levels (or of appearance). Default is NULL
#'
#' @param cols Colours of the heatmap: a sequential or diverging palette
#'             name, or colours from low to high. If NULL (default), white
#'             to "seq-blue", or "blue-magenta" for signed values
#'
#' @param min.cutoff,max.cutoff Ends of the colour scale: a number, a
#'                              quantile of all values such as "q99", or NA
#'                              for the data's minimum (maximum). Default
#'                              `min.cutoff` (NA) is 0 for signal (the 1st
#'                              percentile for signed values); default
#'                              `max.cutoff` is "q99"
#'
#' @param group.cols Colours of the profile lines, one per matrix: a
#'                   qualitative palette name, or colours named by matrix or
#'                   in order. If NULL (default), the package's group
#'                   colours. Not used with `row.split`
#'
#' @param row.split.cols Colours of the groups of regions (bars and profile
#'                       lines), as `group.cols`
#'
#' @param titles Panel titles, default is the names of `mats`. Titles, the
#'               names of `row.split` groups and `legend.title` read the
#'               markup of \code{\link{rich_labels}}, e.g. italic gene names:
#'               `c("WT", "*Gene1* cKO")`
#'
#' @param legend.title Title of the colour legend, default is "Signal"
#'
#' @param profile Whether to draw the mean profile on top, default is TRUE
#'
#' @param profile.height Height of the profile in inches, default is 0.6
#'
#' @param panel.width Width of each heatmap in inches. If NULL (default),
#'                    0.9, or wider when the axis labels would overlap
#'                    (e.g. scaled regions with short flanks)
#'
#' @param panel.height Height of the heatmaps in inches, default is 3.0
#'
#' @param raster.dpi Resolution of the rasterized heatmap bodies, default is
#'                   1000
#'
#' @return A ComplexHeatmap \code{HeatmapList} (a \code{Heatmap} for a single
#'         matrix): print it to draw it, or save it with
#'         \code{\link{save_plot}}
#'
#' @examplesIf requireNamespace("EnrichedHeatmap", quietly = TRUE)
#' set.seed(1)
#' # 300 regions x 60 bins of 100 bp, 3 kb on each side of the TSS
#' peak <- dnorm(seq(-3, 3, length.out = 60), sd = 0.4)
#' sim <- function(height) {
#'     strength <- rexp(300)
#'     outer(strength, peak * height) + matrix(rexp(300 * 60, 10), 300)
#' }
#' mats <- list(WT = sim(2), KO = sim(1))
#' ht <- plot_profile_heatmap(mats, upstream = 3000, legend.title = "CPM")
#' # Files with and without the legend
#' save_figure_set(ht, file.path(tempdir(), "tss_heatmap"), formats = "pdf")
#'
#' # Sorted by the WT signal, regions in two groups
#' plot_profile_heatmap(
#'     mats,
#'     upstream = 3000,
#'     row.order = order(rowMeans(mats$WT), decreasing = TRUE),
#'     row.split = rep(c("Bound", "Unbound"), each = 150)
#' )
#'
#' @seealso \code{\link{plot_profile}} for the mean profiles alone,
#'          \code{\link{save_plot}}
#'
#' @export
#'
plot_profile_heatmap <- function(mats,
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
                                 panel.height = 3.0,
                                 raster.dpi = 1000) {
    check_installed("EnrichedHeatmap", reason = "to draw profile heatmaps")
    check_installed("circlize", reason = "for the colours of profile heatmaps")
    input <- profile_matrices(mats, upstream, downstream, body.bins)
    mats <- input$mats
    lay <- input$layout
    n_rows <- nrow(mats[[1]])
    axis <- profile_axis(lay, point.labels)
    ord <- profile_row_order(row.order, mats)
    groups <- profile_row_groups(row.split, n_rows)
    sz <- theme_sizes()
    if (is.null(panel.width)) panel.width <- profile_panel_width(axis, lay, sz$small)
    if (is.null(titles)) titles <- names(mats)
    if (length(titles) != length(mats)) {
        stop("`titles` must have one title per matrix", call. = FALSE)
    }
    # Titles, group names and the legend title read markup (gt_render()
    # titles are drawn by ComplexHeatmap as they are)
    if (!inherits(titles, "gridtext")) titles <- rich_labels(titles)
    group_titles <- if (!is.null(groups)) rich_labels(levels(groups))
    legend.title <- bold_title(legend.title)

    # One colour scale for all panels
    col_fun <- profile_colour_fun(
        unlist(mats, use.names = FALSE),
        cols,
        min.cutoff,
        max.cutoff
    )

    # Profile lines: one per matrix in its colour, or one per group of
    # regions in the group's colour. One y range for all panels
    line_cols <- if (is.null(groups)) {
        group_colours(group.cols, factor(names(mats), levels = names(mats)), "group.cols")$cols
    } else {
        group_colours(row.split.cols, groups, "row.split.cols")$cols
    }
    means <- profile_means(mats, groups, se = FALSE)$mean
    ylim <- range(c(0, means), na.rm = TRUE)
    ylim <- ylim + c(-0.05, 0.05) * diff(ylim) * (ylim != 0)

    # Thin bar of the group colour on the left of the first panel
    bars <- NULL
    if (!is.null(groups)) {
        bars <- ComplexHeatmap::rowAnnotation(
            region = ComplexHeatmap::anno_block(
                gp = grid::gpar(fill = unname(line_cols), col = NA),
                width = grid::unit(3.5, "pt")
            ),
            show_annotation_name = FALSE
        )
    }

    ht_list <- NULL
    for (i in seq_along(mats)) {
        g <- names(mats)[i]
        first <- i == 1
        nm <- EnrichedHeatmap::as.normalizedMatrix(
            mats[[g]],
            k_upstream = lay$n_up,
            k_downstream = lay$n_down,
            k_target = lay$n_body,
            extend = c(lay$upstream, lay$downstream),
            signal_name = g,
            target_name = axis$labels[2]
        )
        top <- NULL
        if (profile) {
            # Lines 1 pt wide (grid lwd is in 1/96 inch); the y axis on the
            # first panel only, as all panels share it
            lwd <- 96 / 72
            top <- ComplexHeatmap::HeatmapAnnotation(
                profile = EnrichedHeatmap::anno_enriched(
                    gp = grid::gpar(
                        col = if (is.null(groups)) line_cols[[g]] else unname(line_cols),
                        lwd = lwd
                    ),
                    ylim = ylim,
                    axis = first,
                    axis_param = list(
                        side = "left",
                        gp = grid::gpar(fontsize = sz$small)
                    ),
                    height = grid::unit(profile.height, "in")
                ),
                show_annotation_name = FALSE
            )
        }
        ht <- EnrichedHeatmap::EnrichedHeatmap(
            nm,
            col = col_fun,
            name = g,
            row_order = ord,
            row_split = groups,
            # Groups of regions named on the first panel only
            row_title = if (first) group_titles else NULL,
            row_title_rot = 0,
            row_title_gp = grid::gpar(fontsize = sz$small),
            left_annotation = if (first) bars else NULL,
            column_title = titles[i],
            column_title_gp = grid::gpar(fontsize = sz$base),
            top_annotation = top,
            axis_name = axis$labels,
            axis_name_gp = grid::gpar(fontsize = sz$small),
            axis_name_rot = 0,
            width = grid::unit(panel.width, "in"),
            height = grid::unit(panel.height, "in"),
            # A raster of `raster.dpi` (ComplexHeatmap rasterizes at 72 dpi
            # times raster_quality): thousands of rows stay sharp in a PDF
            use_raster = TRUE,
            raster_quality = raster.dpi / 72,
            # The panels share the colour scale, so one legend is enough
            show_heatmap_legend = first,
            heatmap_legend_param = list(
                title = legend.title,
                title_gp = grid::gpar(fontsize = sz$base, fontface = "bold"),
                labels_gp = grid::gpar(fontsize = sz$small),
                legend_height = grid::unit(1, "in")
            )
        )
        ht_list <- if (is.null(ht_list)) ht else ht_list + ht
    }
    ht_list
}


#' @title Mean profiles of signal around regions
#'
#' @description Draws the mean signal in each bin around a set of regions,
#'              one line per sample or condition, as deepTools
#'              \code{plotProfile}. Takes the matrices of
#'              \code{\link{plot_profile_heatmap}}. Panels have a fixed size;
#'              save the plot with \code{\link{save_plot}}.
#'
#' @inheritParams plot_profile_heatmap
#'
#' @param row.split Groups of regions, one value per row (e.g. genes up,
#'                  down or unchanged): one panel each, in the order of the
#'                  factor levels (or of appearance). Default is NULL
#'
#' @param cols Colours of the lines, one per matrix: a qualitative palette
#'             name, or colours named by matrix or in order. If NULL
#'             (default), the package's group colours
#'
#' @param se Whether to draw the standard error of the mean as a band around
#'           each line, default is FALSE. With thousands of regions it is
#'           usually too narrow to see
#'
#' @param ncol Number of panel columns with `row.split`. If NULL (default), up
#'             to 4
#'
#' @param title Plot title, default is NULL
#'
#' @param y.title Title of the y-axis, default is "Mean signal"
#'
#' @param legend.title Title of the colour legend, default is NULL (none)
#'
#' @param panel.width Width of a panel in inches, default is 2
#'
#' @param panel.height Height of a panel in inches, default is 1.5
#'
#' @param legend.position Position of the legend, default is "right"
#'
#' @param bg Background colour, default is "transparent"
#'
#' @return A ggplot object; its source data
#'         (\code{\link{export_source_data}}) hold one row per matrix, group
#'         of regions and bin: `group` (the matrix), `region_group` (with
#'         `row.split`), `bin`, `n` (regions), `mean` and `se`
#'
#' @examples
#' set.seed(1)
#' # 300 regions x 60 bins of 100 bp, 3 kb on each side of the TSS
#' peak <- dnorm(seq(-3, 3, length.out = 60), sd = 0.4)
#' sim <- function(height) {
#'     strength <- rexp(300)
#'     outer(strength, peak * height) + matrix(rexp(300 * 60, 10), 300)
#' }
#' mats <- list(WT = sim(2), KO = sim(1))
#' plot_profile(mats, upstream = 3000, y.title = "Mean CPM")
#'
#' # Regions in two groups, one panel each
#' plot_profile(
#'     mats,
#'     upstream = 3000,
#'     row.split = rep(c("Bound", "Unbound"), each = 150)
#' )
#'
#' @seealso \code{\link{plot_profile_heatmap}}
#'
#' @export
#'
plot_profile <- function(mats,
                         upstream = NULL,
                         downstream = upstream,
                         body.bins = 0,
                         point.labels = NULL,
                         row.split = NULL,
                         cols = NULL,
                         se = FALSE,
                         ncol = NULL,
                         title = NULL,
                         y.title = "Mean signal",
                         legend.title = NULL,
                         panel.width = 2,
                         panel.height = 1.5,
                         legend.position = "right",
                         bg = "transparent") {
    input <- profile_matrices(mats, upstream, downstream, body.bins)
    mats <- input$mats
    axis <- profile_axis(input$layout, point.labels)
    groups <- profile_row_groups(row.split, nrow(mats[[1]]))
    df <- profile_means(mats, groups, se = se)
    line_cols <- group_colours(cols, df$group, "cols")$cols
    # Bin i spans [i - 1, i] on x, so that the point (and the ends of the
    # regions) sit on bin boundaries, as on the heatmaps
    df$x <- df$bin - 0.5
    lw <- pt_to_linewidth(1)

    p <- ggplot(df, aes(x = .data$x, y = .data$mean))
    # Grey dashed lines at the point, or at the start and end of the regions
    p <- p + geom_vline(
        xintercept = axis$inner,
        colour = "grey60",
        linewidth = pt_to_linewidth(0.5),
        linetype = "dashed"
    )
    if (se) {
        p <- p + geom_ribbon(
            aes(
                ymin = .data$mean - .data$se,
                ymax = .data$mean + .data$se,
                fill = .data$group
            ),
            alpha = 0.25,
            colour = NA
        )
    }
    p <- p +
        geom_line(
            aes(colour = .data$group),
            linewidth = lw
        ) +
        scale_colour_manual(
            values = line_cols,
            labels = rich_labels,
            name = bold_title(legend.title),
            aesthetics = c("colour", "fill")
        ) +
        scale_x_continuous(
            breaks = axis$breaks,
            labels = axis$labels,
            limits = range(axis$breaks),
            expand = expansion(0)
        ) +
        scale_y_continuous(expand = expansion(mult = c(0.02, 0.05))) +
        # From 0, as the profiles of the heatmaps, so that heights compare
        expand_limits(y = 0) +
        labs(
            title = bold_title(title),
            x = NULL,
            y = rich_title(y.title)
        ) +
        theme_bioToolkit("axis", bg = bg) +
        theme(legend.position = legend.position)

    if (!is.null(groups)) {
        n_panels <- nlevels(groups)
        layout <- panel_layout(n_panels, ncol, by.row = TRUE, default_ncol = min(n_panels, 4L))
        # The end labels of the x-axis hang half outside their panel: panels
        # side by side are set apart by half of each, plus a gap, so that
        # "+3 kb" of one panel does not run into "-3 kb" of the next
        end_w <- text_widths(utils::tail(axis$labels, 1), theme_sizes()$small) / 2 +
            text_widths(axis$labels[1], theme_sizes()$small) / 2
        p <- p +
            facet_wrap(
                vars(.data$region_group),
                ncol = layout$ncol,
                labeller = markup_labeller()
            ) +
            panel_size_theme(
                panel.width,
                panel.height,
                ncol = layout$ncol,
                nrow = layout$nrow
            ) +
            theme(panel.spacing.x = unit(end_w + 0.1, "in"))
    } else {
        p <- p + panel_size_theme(panel.width, panel.height)
    }

    src <- df[setdiff(names(df), "x")]
    if (!se) src$se <- NULL
    attr(p, "source_data") <- src
    p
}


#' Check profile matrices and read their layout
#'
#' @param mats A named list of matrices or normalizedMatrix objects, or one
#'             matrix
#'
#' @param upstream,downstream,body.bins As in
#'        \code{\link{plot_profile_heatmap}}, for plain matrices
#'
#' @return A list with `mats` (plain numeric matrices, named) and `layout`
#'         (`n_up`, `n_body`, `n_down` bins; `upstream`, `downstream` bp)
#'
#' @keywords internal
profile_matrices <- function(mats,
                             upstream,
                             downstream,
                             body.bins) {
    if (is.matrix(mats) || is.data.frame(mats)) mats <- list(Signal = mats)
    if (!is.list(mats) || length(mats) == 0) {
        stop("`mats` must be a named list of matrices (regions x bins)", call. = FALSE)
    }
    if (is.null(names(mats)) || any(!nzchar(names(mats))) || anyDuplicated(names(mats))) {
        stop("`mats` must be a list with a unique name for each matrix", call. = FALSE)
    }
    is_nm <- vapply(mats, inherits, logical(1), "normalizedMatrix")
    if (any(is_nm) && !all(is_nm)) {
        stop("`mats` must be all plain matrices or all normalizedMatrix objects", call. = FALSE)
    }

    # Layout: from the normalizedMatrix objects, which carry it, or from the
    # arguments
    if (all(is_nm)) {
        if (!is.null(upstream)) {
            message("`mats` are normalizedMatrix objects: their own upstream, downstream and ",
                    "body bins are used")
        }
        layouts <- lapply(mats, function(m) {
            ext <- attr(m, "extend")
            list(
                n_up = length(attr(m, "upstream_index")),
                n_body = length(attr(m, "target_index")),
                n_down = length(attr(m, "downstream_index")),
                upstream = ext[1],
                downstream = ext[2]
            )
        })
        if (length(unique(layouts)) > 1) {
            stop("The normalizedMatrix objects in `mats` have different bins or flanks", call. = FALSE)
        }
        layout <- layouts[[1]]
    } else {
        layout <- NULL
    }

    # Plain numeric matrices of one size, rows in the same order
    mats <- lapply(mats, function(m) {
        m <- as.matrix(m)
        if (!is.numeric(m)) stop("Every matrix in `mats` must be numeric", call. = FALSE)
        matrix(as.numeric(m), nrow(m), dimnames = dimnames(m))
    })
    dims <- vapply(mats, dim, integer(2))
    if (any(dims[1, ] != dims[1, 1]) || any(dims[2, ] != dims[2, 1])) {
        stop("All matrices in `mats` must have the same rows (regions) and columns (bins)",
             call. = FALSE)
    }
    rn <- lapply(mats, rownames)
    if (!all(vapply(rn, is.null, logical(1))) && length(unique(rn)) > 1) {
        stop("The matrices in `mats` must hold the same regions in the same order ",
             "(their row names differ)", call. = FALSE)
    }

    if (is.null(layout)) {
        layout <- profile_layout(ncol(mats[[1]]), upstream, downstream, body.bins)
    }
    if (layout$upstream <= 0 || layout$downstream <= 0) {
        stop("`upstream` and `downstream` must be positive (bp)", call. = FALSE)
    }
    list(mats = mats, layout = layout)
}


#' Bins of a plain profile matrix
#'
#' The flanks are split into bins of one width, in proportion to their
#' lengths.
#'
#' @param n Number of columns
#'
#' @param upstream,downstream,body.bins As in
#'        \code{\link{plot_profile_heatmap}}
#'
#' @return A list with `n_up`, `n_body`, `n_down`, `upstream`, `downstream`
#'
#' @keywords internal
profile_layout <- function(n,
                           upstream,
                           downstream,
                           body.bins) {
    if (is.null(upstream)) {
        stop("Give `upstream` (and `downstream` if different), the flank lengths in bp",
             call. = FALSE)
    }
    if (!is.numeric(upstream) || !is.numeric(downstream) ||
        length(upstream) != 1 || length(downstream) != 1) {
        stop("`upstream` and `downstream` must be single numbers (bp)", call. = FALSE)
    }
    if (!is.numeric(body.bins) || length(body.bins) != 1 || body.bins < 0 ||
        body.bins != round(body.bins)) {
        stop("`body.bins` must be a whole number, 0 for a reference point", call. = FALSE)
    }
    n_flank <- n - body.bins
    if (n_flank < 2) stop("`body.bins` leaves no bins for the flanks", call. = FALSE)
    n_up <- n_flank * upstream / (upstream + downstream)
    if (abs(n_up - round(n_up)) > 1e-8) {
        stop(n_flank, " flank bins cannot be split into ", upstream, " bp upstream and ",
             downstream, " bp downstream with bins of one width", call. = FALSE)
    }
    n_up <- as.integer(round(n_up))
    list(
        n_up = n_up,
        n_body = as.integer(body.bins),
        n_down = as.integer(n_flank - n_up),
        upstream = upstream,
        downstream = downstream
    )
}


#' Labels of the bin axis of profiles
#'
#' @param layout Layout from \code{profile_matrices()}
#'
#' @param point.labels Names of the point, or of the start and end of the
#'                     regions; NULL for "TSS" / "TSS", "TES"
#'
#' @return A list with `breaks` (bin boundaries, from 0), `labels` (as
#'         EnrichedHeatmap's `axis_name`) and `inner` (boundaries of the point
#'         or the region ends)
#'
#' @keywords internal
profile_axis <- function(layout,
                         point.labels) {
    scaled <- layout$n_body > 0
    n_points <- if (scaled) 2 else 1
    if (is.null(point.labels)) point.labels <- if (scaled) c("TSS", "TES") else "TSS"
    if (length(point.labels) != n_points) {
        stop("`point.labels` must give ", n_points,
             if (scaled) " names (start and end of the regions)" else " name (the reference point)",
             call. = FALSE)
    }
    # "3 kb" from 1 kb up, "500 bp" below
    distance <- function(bp) {
        if (bp < 1000) return(paste(bp, "bp"))
        paste(format(bp / 1000, trim = TRUE, drop0trailing = TRUE), "kb")
    }
    inner <- layout$n_up + c(0, if (scaled) layout$n_body)
    n <- layout$n_up + layout$n_body + layout$n_down
    list(
        breaks = c(0, inner, n),
        labels = c(
            paste0("-", distance(layout$upstream)),
            point.labels,
            paste0("+", distance(layout$downstream))
        ),
        inner = inner
    )
}


#' Width of a profile heatmap that keeps its axis labels apart
#'
#' EnrichedHeatmap aligns the first axis label to the left edge, the last to
#' the right edge, and centres the others on their bin boundaries. Each part
#' of the axis (a flank, the region body) must hold the labels that reach
#' into it, plus a small gap. Text is measured with the PDF device's font
#' metrics (Helvetica, which has Arial's widths).
#'
#' @param axis Result of \code{profile_axis()}
#'
#' @param layout Layout from \code{profile_matrices()}
#'
#' @param fontsize Size of the axis labels in points
#'
#' @return Width in inches, at least 0.9
#'
#' @keywords internal
profile_panel_width <- function(axis,
                                layout,
                                fontsize) {
    w <- text_widths(axis$labels, fontsize)
    gap <- 0.05
    k <- length(w)
    n <- layout$n_up + layout$n_body + layout$n_down
    # Inches needed by each part between two labels: all of an end label,
    # half of a centred one
    half <- c(1, rep(0.5, k - 2), 1) * w
    need <- half[-k] + half[-1] + gap
    bins <- c(layout$n_up, if (layout$n_body > 0) layout$n_body, layout$n_down)
    max(0.9, need / (bins / n))
}


#' Widths of text labels in inches
#'
#' Text is measured with the PDF device's font metrics (Helvetica, which has
#' Arial's widths), on a null device; the caller's device stays current.
#'
#' @param labels Character vector
#'
#' @param fontsize Font size in points
#'
#' @return Widths in inches, one per label
#'
#' @keywords internal
text_widths <- function(labels,
                        fontsize) {
    old_dev <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    on.exit({
        grDevices::dev.off()
        if (old_dev > 1) grDevices::dev.set(old_dev)
    })
    vapply(labels, function(x) {
        grid::convertWidth(
            grid::grobWidth(grid::textGrob(x, gp = grid::gpar(fontsize = fontsize))),
            "in",
            valueOnly = TRUE
        )
    }, numeric(1), USE.NAMES = FALSE)
}


#' Row order of profile heatmaps
#'
#' @param row.order "mean", "none" or row indices
#'
#' @param mats Plain matrices
#'
#' @return Row indices
#'
#' @keywords internal
profile_row_order <- function(row.order,
                              mats) {
    n <- nrow(mats[[1]])
    if (is.character(row.order) && length(row.order) == 1) {
        if (row.order == "none") return(seq_len(n))
        if (row.order == "mean") {
            # Mean of each row over all matrices; NA bins are left out
            score <- Reduce(`+`, lapply(mats, rowMeans, na.rm = TRUE)) / length(mats)
            return(order(score, decreasing = TRUE))
        }
    }
    if (is.numeric(row.order) && length(row.order) == n && setequal(row.order, seq_len(n))) {
        return(as.integer(row.order))
    }
    stop("`row.order` must be \"mean\", \"none\", or each row index once", call. = FALSE)
}


#' Groups of regions of profiles
#'
#' @param row.split NULL, or one value per row
#'
#' @param n Number of rows
#'
#' @return NULL or a factor (levels as given, or in order of appearance)
#'
#' @keywords internal
profile_row_groups <- function(row.split,
                               n) {
    if (is.null(row.split)) return(NULL)
    if (length(row.split) != n) {
        stop("`row.split` must have one value per row of the matrices (", n, ")", call. = FALSE)
    }
    if (anyNA(row.split)) stop("`row.split` has missing values", call. = FALSE)
    if (is.factor(row.split)) return(droplevels(row.split))
    factor(row.split, levels = unique(row.split))
}


#' Colour function of profile heatmaps
#'
#' Sequential from `min.cutoff` (default 0) to `max.cutoff`, or, for signed
#' values, diverging with 0 at the centre colour and each side stretched to
#' its own end (as the package's other diverging scales).
#'
#' @param v All values
#'
#' @param cols,min.cutoff,max.cutoff As in \code{\link{plot_profile_heatmap}}
#'
#' @return A \code{circlize::colorRamp2()} function
#'
#' @keywords internal
profile_colour_fun <- function(v,
                               cols,
                               min.cutoff,
                               max.cutoff) {
    v <- v[is.finite(v)]
    if (length(v) == 0) stop("The matrices hold no finite values", call. = FALSE)
    signed <- any(v < 0)
    if (signed) {
        lo <- cutoff_value(min.cutoff, v, function(x) unname(stats::quantile(x, 0.01)))
        hi <- cutoff_value(max.cutoff, v, max)
        lim <- diverging_limits(v, lo, hi, center = 0)
        colours <- resolve_continuous_palette(cols, diverging = TRUE)
        # Palette positions 0..1: the first half spans lim[1]..0, the second
        # 0..lim[2]; a side without values is left out
        p <- seq(0, 1, length.out = length(colours))
        breaks <- ifelse(p <= 0.5, lim[1] * (1 - p / 0.5), lim[2] * (p - 0.5) / 0.5)
        keep <- !duplicated(breaks)
        if (lim[1] == 0) keep <- p >= 0.5
        if (lim[2] == 0) keep <- p <= 0.5
        return(circlize::colorRamp2(breaks[keep], colours[keep]))
    }
    lo <- cutoff_value(min.cutoff, v, function(x) 0)
    hi <- cutoff_value(max.cutoff, v, max)
    if (hi <= lo) hi <- lo + 1
    # Default: white for no signal, then the blue ramp
    colours <- if (is.null(cols)) {
        c("#FFFFFF", bt_palette("seq-blue"))
    } else {
        resolve_continuous_palette(cols, diverging = FALSE)
    }
    circlize::colorRamp2(seq(lo, hi, length.out = length(colours)), colours)
}


#' Mean signal per bin of profile matrices
#'
#' @param mats Plain matrices, named
#'
#' @param groups NULL or a factor of the rows
#'
#' @param se Whether to compute the standard error of the mean
#'
#' @return A data frame with `group` (the matrix, a factor), `region_group`
#'         (with `groups`), `bin`, `n` (regions with a value), `mean` and
#'         `se` (NA without `se`)
#'
#' @keywords internal
profile_means <- function(mats,
                          groups,
                          se) {
    rows <- seq_len(nrow(mats[[1]]))
    sets <- if (is.null(groups)) list(all = rows) else split(rows, groups)
    out <- lapply(names(mats), function(g) {
        do.call(rbind, lapply(names(sets), function(s) {
            m <- mats[[g]][sets[[s]], , drop = FALSE]
            n <- colSums(!is.na(m))
            sd <- if (se) apply(m, 2, stats::sd, na.rm = TRUE) else NA_real_
            data.frame(
                group = g,
                region_group = s,
                bin = seq_len(ncol(m)),
                n = n,
                mean = colMeans(m, na.rm = TRUE),
                se = sd / sqrt(n)
            )
        }))
    })
    df <- do.call(rbind, out)
    rownames(df) <- NULL
    df$group <- factor(df$group, levels = names(mats))
    if (is.null(groups)) {
        df$region_group <- NULL
    } else {
        df$region_group <- factor(df$region_group, levels = levels(groups))
    }
    df
}
