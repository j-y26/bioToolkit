# Functions to plot better reduction plots for Seurat objects

#' @title Publication-quality dimensionality reduction plot
#'
#' @description Plots cells on a 2D reduction (UMAP, tSNE, PCA, ...) coloured by
#'              a grouping variable, optionally split into one panel per level
#'              of a second variable. Every panel (the scatter itself) has a
#'              fixed absolute size set by `panel.width` and `panel.height`, so
#'              panels are identical across figures regardless of how many there
#'              are and of the legend's size or position. Split plots share a
#'              single legend covering all groups, even when a panel contains
#'              only some of them. Use \code{\link{save_plot}} to save it: the
#'              output file is sized to fit the panels, strips, legend and
#'              margins exactly. Text sizes follow
#'              \code{\link{theme_bioToolkit}}.
#'
#' @param object A Seurat object
#'
#' @param group.by Metadata column to colour cells by. If NULL, the active
#'                 identities are used
#'
#' @param split.by Metadata column to split the plot by, one panel per level.
#'                 If NULL (default), a single panel is drawn. Levels with no
#'                 cells are dropped
#'
#' @param reduction Name of the reduction to plot, default is "umap"
#'
#' @param dims The two dimensions of the reduction to plot, default is 1 and 2
#'
#' @param cells Cells to plot, as names or indices (e.g. from
#'              \code{Seurat::WhichCells()}). Other cells are left out of the
#'              plot entirely. If NULL (default), all cells are plotted
#'
#' @param cells.highlight Cells to colour, as names or indices. Other plotted
#'                        cells are drawn in `na.value` and left out of the
#'                        legend. If NULL (default), all plotted cells are
#'                        coloured
#'
#' @param full.extent Whether the axes span all cells of the object rather than
#'                    only the plotted ones, so that a plot of a subset of cells
#'                    lines up with a plot of the whole object. Default is FALSE
#'
#' @param cols Colours for the groups. If NULL (default), "scanpy-20" (or
#'             "scanpy-102" above 20 groups). Otherwise a palette name (see
#'             \code{\link{show_palettes}}), colours named by group (e.g.
#'             picked with \code{bt_palette("scanpy-20")[c(1, 3, 2)]} and
#'             named by cell type), or colours in the order of the group
#'             levels. Every level of `group.by` gets a colour, including
#'             levels with no plotted cell, so that a plot of a subset of cells
#'             uses the same colours as a plot of all
#'
#' @param na.value Colour of cells with no group and of cells not in
#'                 `cells.highlight`, default is "grey88"
#'
#' @param pt.size Point size, default is 0.3
#'
#' @param alpha Point transparency, default is 1
#'
#' @param shuffle Whether to plot cells in random order so that no group is
#'                systematically drawn on top, default is TRUE
#'
#' @param outline Whether to draw an outline around the cell clouds, default is
#'                FALSE
#'
#' @param outline.color Colour of the outline: "black" (default), "darken" for a
#'                      darkened version of each group's colour, or any colour
#'
#' @param outline.size Thickness of the outline (in point size units), default
#'                     is 0.6
#'
#' @param outline.darken Amount to darken group colours by when
#'                       `outline.color = "darken"`, between 0 and 1, default
#'                       is 0.4
#'
#' @param label Whether to label groups at their median position, default is
#'              FALSE. When split, groups are labelled within each panel
#'
#' @param label.size Size of the group labels in mm, default is 3.5
#'
#' @param show.n Whether to write the number of plotted cells ("n = 1,234")
#'               in a corner of each panel, default is FALSE. All plotted
#'               cells are counted (after `cells`), including those not in
#'               `cells.highlight`; with `split.by`, each panel shows its own
#'               count
#'
#' @param n.position Corner for the count: "bottom.right" (default),
#'                   "bottom.left", "top.right" or "top.left". The dimension
#'                   arrows are drawn in the bottom left corner
#'
#' @param n.size Font size of the count in points. If NULL (default), the
#'               base text size of \code{\link{theme_bioToolkit}} (11)
#'
#' @param mark Whether to draw a dashed line around the cell cloud of each
#'             group of `mark.by`, kept a fixed distance away from the cells,
#'             default is FALSE. Typically, cells are coloured by a fine
#'             annotation (`group.by`) and outlined by a broader one
#'             (`mark.by`). Stray cells far from the rest of their group are
#'             left outside the line, and a group split into separate clouds
#'             gets one line around each. Only cells in `cells.highlight` are
#'             outlined, and when split, groups are outlined within each panel
#'
#' @param mark.by Metadata column whose groups are outlined. If NULL
#'                (default), the groups of `group.by`
#'
#' @param mark.cols Colours of the outlines, as for `cols`. If NULL (default),
#'                  the colours of `cols` when `mark.by` is the same as
#'                  `group.by`, and the default colours otherwise
#'
#' @param mark.linetype Line type of the outlines, default is "dashed"
#'
#' @param mark.linewidth Line width of the outlines, default is 0.5
#'
#' @param mark.expand Distance the outlines are pushed out from the edge of
#'                    the cell clouds, in inches, default is 0.04 (about 1 mm).
#'                    The smoothed edge itself already lies slightly beyond the
#'                    outermost cells
#'
#' @param mark.smooth Smoothing of the outlines in inches, default is 0.05.
#'                    Larger values give rounder outlines that bridge larger
#'                    gaps between cells
#'
#' @param mark.coverage Fraction of each group's cells, from its densest
#'                      regions, that the outlines are drawn around, default is
#'                      0.98. Lower values leave more of the sparse, stray cells
#'                      outside the line
#'
#' @param legend.position Position of the legend, one of "right" (default),
#'                        "left", "top", "bottom", "inside" or "none"
#'
#' @param legend.ncol Number of legend columns. If NULL (default), ggplot2
#'                    chooses based on the number of groups and the position
#'
#' @param legend.pt.size Size of the legend keys, default is 3.5
#'
#' @param legend.text.size Font size of the legend text in points. If NULL
#'                         (default), the theme's base size (11)
#'
#' @param ncol Number of panel columns when `split.by` is given. If NULL
#'             (default), all panels are laid out in a single row
#'
#' @param by.row Whether panels fill the grid row by row (default, TRUE) or
#'               column by column (FALSE)
#'
#' @param arrow.panels Panels that get the dimension arrows: "bottom.left"
#'                     (default; the first panel of the bottom row), "all",
#'                     "left" / "right" (the first / last panel of each row),
#'                     "top" / "bottom" (the top / lowest panel of each
#'                     column) or "none"
#'
#' @param panel.width Width of a single panel in inches, default is 4
#'
#' @param panel.height Height of a single panel in inches, default is
#'                     `panel.width`
#'
#' @param panel.spacing Gap between panels in inches, default is 0.1
#'
#' @param strip.text.size Font size of the panel (split) labels in points. If
#'                        NULL (default), the theme's large size (12)
#'
#' @param strip.text.face Font face of the panel labels, default is "bold"
#'
#' @param raster Whether to rasterize the points while keeping text, legend
#'               and arrows as vectors: NULL (default) rasterizes when there
#'               are more than `raster.threshold` cells, or TRUE / FALSE
#'
#' @param raster.threshold Number of cells above which `raster = NULL`
#'                         rasterizes, default is 10000
#'
#' @param raster.dpi Resolution of the rasterized points, default is 1000. Match
#'                   the `dpi` used when saving raster (e.g. png) output
#'
#' @param bg Background colour, default is "transparent", so that the figure
#'           can be placed on any background (gaps inside outlines and label
#'           halos are then white). Use e.g. "white" for an opaque background
#'
#' @param seed Random seed used for shuffling and label placement, default is
#'             42. The global random number generator state is not changed
#'
#' @param ... Arguments of the dimension arrows, as in
#'            \code{\link{add_dimension_arrows}}: the arrows scale with the
#'            panel size, and `arrow.scale` makes them larger or smaller
#'            (e.g. `arrow.scale = 0.8`; default 1, 2 cm arrows on a 3.5-inch
#'            panel); the snake_case names used before 0.10.0 are deprecated.
#'            `rasterize` is accepted as a deprecated alias of `raster`
#'
#' @return a ggplot object
#'
#' @import ggplot2
#' @export
#'
DimPlot_bioToolkit <- function(
    object,
    group.by = NULL,
    split.by = NULL,
    reduction = "umap",
    dims = c(1, 2),
    cells = NULL,
    cells.highlight = NULL,
    full.extent = FALSE,
    cols = NULL,
    na.value = "grey88",
    pt.size = 0.3,
    alpha = 1,
    shuffle = TRUE,
    outline = FALSE,
    outline.color = "black",
    outline.size = 0.6,
    outline.darken = 0.4,
    label = FALSE,
    label.size = 3.5,
    show.n = FALSE,
    n.position = c("bottom.right", "bottom.left", "top.right", "top.left"),
    n.size = NULL,
    mark = FALSE,
    mark.by = NULL,
    mark.cols = NULL,
    mark.linetype = "dashed",
    mark.linewidth = 0.5,
    mark.expand = 0.04,
    mark.smooth = 0.05,
    mark.coverage = 0.98,
    legend.position = c("right", "left", "top", "bottom", "inside", "none"),
    legend.ncol = NULL,
    legend.pt.size = 3.5,
    legend.text.size = NULL,
    ncol = NULL,
    by.row = TRUE,
    arrow.panels = c("bottom.left", "all", "left", "right", "top", "bottom", "none"),
    panel.width = 4,
    panel.height = panel.width,
    panel.spacing = 0.1,
    strip.text.size = NULL,
    strip.text.face = "bold",
    raster = NULL,
    raster.threshold = 1e4,
    raster.dpi = 1000,
    bg = "transparent",
    seed = 42,
    ...
) {

    # Preparation
    check_fixed_panel_support()
    legend.position <- match.arg(legend.position)
    arrow.panels <- match.arg(arrow.panels)
    n.position <- match.arg(n.position)
    arrow_args <- list(...)
    raster <- resolve_raster_arg(raster, arrow_args)
    arrow_args$rasterize <- NULL
    arrow_args <- resolve_arrow_args(arrow_args, "DimPlot_bioToolkit")
    dims <- resolve_dims(dims, reduction)
    # Text sizes not given are taken from theme_sizes(), as in theme_bioToolkit()
    sizes <- theme_sizes()
    if (is.null(legend.text.size)) legend.text.size <- sizes$base
    if (is.null(strip.text.size)) strip.text.size <- sizes$large
    if (is.null(n.size)) n.size <- sizes$base
    if (mark) {
        if (!(is.numeric(mark.expand) && length(mark.expand) == 1 && mark.expand >= 0)) {
            stop("`mark.expand` must be a single non-negative number", call. = FALSE)
        }
        if (!(is.numeric(mark.smooth) && length(mark.smooth) == 1 && mark.smooth > 0)) {
            stop("`mark.smooth` must be a single positive number", call. = FALSE)
        }
        if (!(is.numeric(mark.coverage) && length(mark.coverage) == 1 &&
              mark.coverage > 0 && mark.coverage <= 1)) {
            stop("`mark.coverage` must be a single number in (0, 1]", call. = FALSE)
        }
    }

    # Embedding of the plotted cells, with axis limits and split panels
    rd <- reduction_data(object, reduction, dims$dims, cells, split.by, full.extent)
    df <- rd$df

    # Fetch groups for the plotted cells so rows are guaranteed to align. The
    # levels are those of all cells of the object, so that colours do not
    # depend on which cells are plotted
    df$group <- fetch_group(object, group.by, rownames(df))
    df$highlight <- highlight_flags(object, rownames(df), cells.highlight)

    # Resolve colours up front so outlines can reuse them: `cols`, else the
    # default palette. Levels are kept for all cells, not per panel or
    # highlight, so that every panel of a split plot is coloured the same way
    # and colours do not shift with the plotted or highlighted cells
    resolved <- group_colours(cols, df$group)
    df$group <- resolved$group
    cols <- resolved$cols
    # The legend lists the groups present among the coloured cells only
    legend_breaks <- levels(droplevels(df$group[df$highlight]))

    # Groups to outline, by default those of group.by in the same colours
    if (mark) {
        same_groups <- is.null(mark.by) || identical(mark.by, group.by)
        if (same_groups) {
            df$mark <- df$group
            mark.cols <- if (is.null(mark.cols)) cols else group_colours(mark.cols, df$mark, "mark.cols")$cols
        } else {
            resolved <- group_colours(mark.cols, fetch_group(object, mark.by, rownames(df)), "mark.cols")
            df$mark <- resolved$group
            mark.cols <- resolved$cols
        }
    }

    if (shuffle) df <- with_seed(seed, df[sample.int(nrow(df)), ])

    layout <- panel_layout(rd$n_panels, ncol, by.row, default_ncol = rd$n_panels)
    layer_fun <- points_layer_fun(raster, nrow(df), raster.threshold, raster.dpi)
    halo.color <- halo_colour(bg)

    p <- ggplot(df, aes(x = x, y = y))

    if (outline) {
        if (identical(outline.color, "darken")) {
            check_installed("colorspace", reason = "to darken outline colours")
            dark <- colorspace::darken(c(cols[levels(df$group)], na.value), amount = outline.darken)
            outline.color <- unname(dark[as.integer(df$group)])
            outline.color[is.na(df$group) | !df$highlight] <- dark[length(dark)]
        }
        p <- p + outline_layers(df, pt.size, outline.size, outline.color, halo.color, layer_fun)
    }

    # Cells outside the highlight are drawn first, in a constant colour that is
    # not mapped and therefore stays out of the legend
    if (any(!df$highlight)) {
        p <- p + layer_fun(geom_point(
            data = df[!df$highlight, ], colour = na.value,
            size = pt.size, alpha = alpha, stroke = 0
        ))
    }

    p <- p +
        layer_fun(geom_point(
            aes(colour = group), data = df[df$highlight, ],
            size = pt.size, alpha = alpha, stroke = 0
        )) +
        # drop = FALSE keeps every group in the legend even when a panel, or the
        # whole plot, does not contain all of them
        scale_colour_manual(
            values = cols,
            breaks = legend_breaks,
            labels = rich_labels,
            na.value = na.value,
            drop = FALSE
        ) +
        guides(colour = guide_legend(
            ncol = legend.ncol,
            override.aes = list(size = legend.pt.size, alpha = 1)
        )) +
        extent_scales(rd) +
        embedding_theme(
            panel.width = panel.width, panel.height = panel.height,
            ncol = layout$ncol, nrow = layout$nrow,
            panel.spacing = panel.spacing, legend.position = legend.position,
            legend.text.size = legend.text.size, strip.text.size = strip.text.size,
            strip.text.face = strip.text.face, bg = bg,
            arrow.scale = arrow_args$arrow_scale %||% 1
        ) +
        theme(
            legend.title = element_blank(),
            legend.key.size = unit(0.45, "cm"),
            legend.key.spacing.y = unit(0.05, "cm")
        )

    if (rd$split_plot) {
        p <- p + facet_wrap(
            ~ panel,
            ncol = layout$ncol,
            nrow = layout$nrow,
            dir = layout$dir,
            labeller = markup_labeller(face = strip.text.face)
        )
    }

    # Outlines are drawn over the cells, as vectors, and their distance from
    # the cells is set in inches on the fixed-size panel
    if (mark) {
        paths <- mark_paths(
            df[df$highlight, ], by_panel = rd$split_plot, xlim = rd$xlim, ylim = rd$ylim,
            panel.width = panel.width, panel.height = panel.height,
            expand = mark.expand, smooth = mark.smooth, coverage = mark.coverage
        )
        if (!is.null(paths)) {
            paths$colour <- unname(mark.cols[as.character(paths$mark)])
            p <- p + mark_layer(paths, mark.linetype, mark.linewidth)
        }
    }

    if (label) {
        p <- p + group_label_layer(
            df[df$highlight, ], by_panel = rd$split_plot, label.size = label.size,
            label.color = "black", halo.color = halo.color, seed = seed
        )
    }

    # Number of plotted cells in a corner of each panel, drawn last so that it
    # stays above the cells, outlines and labels
    if (show.n) {
        p <- p + cell_count_layer(
            df,
            by_panel = rd$split_plot,
            xlim = rd$xlim,
            ylim = rd$ylim,
            position = n.position,
            size = pt_to_size(n.size)
        )
    }

    # Arrows in place of axes, in the panels chosen by `arrow.panels` (by
    # default once, in the bottom left panel)
    idx <- arrow_panel_index(rd$n_panels, layout$ncol, layout$nrow, layout$by.row, arrow.panels)
    add_reduction_arrows(
        p,
        reduction = reduction,
        labels = dims$labels,
        arrow_args = arrow_args,
        panel = if (arrow.panels == "none") character(0) else if (rd$split_plot) levels(df$panel)[idx]
    )
}


