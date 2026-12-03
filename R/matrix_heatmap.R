# Heatmap of any numeric matrix or long table


#' @title Heatmap of a matrix
#'
#' @description Draws any numeric matrix (features x columns, e.g. expression
#'              of genes across samples, or a score of gene programs across
#'              cell types and contrasts) as a heatmap with a fixed cell
#'              size: every row is `cell.height` and every column
#'              `cell.width` inches, so tiles and text are the same size in
#'              every figure. Rows can be grouped (`features` as a named
#'              list), columns marked by group (`group.by`) and arranged in
#'              blocks (`split.by`), as in \code{\link{DotPlot_bioToolkit}}.
#'              Rows and columns are drawn in the order given, without
#'              clustering (use ComplexHeatmap for dendrograms). For Seurat
#'              objects, see \code{\link{DoHeatmap_bioToolkit}}. Save it with
#'              \code{\link{save_plot}}; the values behind it are returned by
#'              \code{\link{export_source_data}}.
#'
#' @param data A numeric matrix with row names (features) and column names
#'             (e.g. samples), or a long table (data frame) with one row per
#'             feature and column: its values in `value`, the features in
#'             `feature.col` and the columns in `group.by` (and `split.by`)
#'
#' @param value For a long table, the column of the values
#'
#' @param feature.col For a long table, the column of the features (rows of
#'                    the heatmap). If NULL (default), "feature"
#'
#' @param features Features to draw, in order: a character vector, or a
#'                 named list of character vectors, drawn as labelled blocks
#'                 of rows. Matched exactly (case matters). If NULL
#'                 (default), all features: the rows of a matrix, or the
#'                 levels (else the order of appearance) of `feature.col`
#'
#' @param column.data For a matrix, a data frame with one row per column of
#'                    `data` (row names = column names of `data`, as the
#'                    `colData` of a SummarizedExperiment), holding the
#'                    `group.by` and `split.by` columns
#'
#' @param group.by Groups compared, each marked by its colour (see
#'                 `group.marker`). For a matrix, a column of `column.data`:
#'                 the columns of `data` are ordered by group within each
#'                 block and a legend names the colours. For a long table, a
#'                 column of `data`: one heatmap column per group (in each
#'                 block), named by the group. Default is NULL
#'
#' @param split.by Higher-level grouping, drawn like facets: one labelled
#'                 block of columns per level (a column of `column.data` for
#'                 a matrix, of `data` for a long table). Default is NULL
#'
#' @param scale Whether values are z-scored: "none" (default; values as
#'              given), "row" (each feature across the columns drawn) or
#'              "column" (each column across the features drawn). Rows and
#'              columns are those of `data`, whatever `flip`
#'
#' @param min.cutoff,max.cutoff Ends of the colour scale: a number, a
#'                              quantile of the values drawn such as "q5" /
#'                              "q95", or NA (default). For z-scores, NA gives
#'                              -2.5 / 2.5, trimmed to the most extreme
#'                              value on each side; for values that are all
#'                              >= 0, 0 and the largest value; for other
#'                              signed values, the most extreme value on each
#'                              side. Signed scales are centred on 0. Values
#'                              beyond the ends get the colour of the end
#'
#' @param cols Colours of the heatmap. If NULL (default), "blue-magenta"
#'             (diverging, light centre) for z-scores and signed values;
#'             near white to "seq-blue" for values that are all >= 0.
#'             Otherwise a palette name (see \code{\link{show_palettes}}) or
#'             colours from low to high, e.g. `c(low, mid, high)`
#'
#' @param marks Text drawn on the tiles, in black (e.g. "*" for significant
#'              values): for a matrix, a matrix of the same rows and columns
#'              as `data` (matched by names when it has them); for a long
#'              table, a column of `data`. Logical values draw "*" where
#'              TRUE; NA and "" draw nothing. Default is NULL (none)
#'
#' @param group.marker How each group is marked with its colour next to the
#'                     column names: "dot" (default; a coloured dot), "strip"
#'                     (a colour strip) or "none"
#'
#' @param group.cols Colours of the groups: NULL (default) for the colours
#'                   \code{\link{DimPlot_bioToolkit}} gives them ("scanpy-20"
#'                   up to 20 groups), a qualitative palette name, or colours
#'                   named by group (or in level order)
#'
#' @param feature.group.cols Colours of the bars marking the blocks of
#'                           features (a named list of `features`): NULL
#'                           (default) for black bars, a qualitative palette
#'                           name, or colours named by block
#'
#' @param feature.group.side Side of the blocks of features: "opposite"
#'                           (default; opposite the feature names: on the
#'                           right, or on top with `flip = TRUE`) or "labels"
#'                           (beyond the feature names)
#'
#' @param split.by.cols Colours of the bars marking the `split.by` blocks:
#'                      NULL (default) for black bars, a qualitative palette
#'                      name, or colours named by level of `split.by`
#'
#' @param split.by.side Side of the `split.by` blocks: "opposite" (default;
#'                      opposite the column names: on top, or on the right
#'                      with `flip = TRUE`) or "labels" (beyond the column
#'                      names)
#'
#' @param group.bar.width Thickness of the bars marking blocks of features
#'                        and `split.by` blocks, in points, default is 3.5
#'
#' @param flip Whether to draw features as columns and the columns of `data`
#'             as rows (a 90 degree rotation), default is FALSE
#'
#' @param italic.genes Whether feature names are set in italics (genes),
#'                     default is TRUE. Set FALSE for features that are not
#'                     genes (e.g. gene programs, pathways, proteins)
#'
#' @param x.angle Angle of the labels below the heatmap: 45 (default), 90 or
#'                0 (horizontal, for short names)
#'
#' @param fill.title Title of the colour legend. If NULL (default), "Value"
#'                   (the `value` column for a long table), with "(z-score)"
#'                   when scaled
#'
#' @param cell.width,cell.height Width of a column and height of a row in
#'                               inches, default is 0.18 (13 pt)
#'
#' @param legend.position Position of the legends: "right" (default),
#'                        "left", "top", "bottom" or "none"
#'
#' @param bg Background colour, default is "transparent". Tiles are set apart
#'           by thin gaps that show the background
#'
#' @details
#' Missing values (and, for a long table, combinations of feature and column
#' without a row) are drawn as grey tiles. Columns of a matrix without a
#' value of `group.by` or `split.by`, and rows of a long table without a
#' feature, group or split, are left out with a message. A feature (or
#' column) with the same value everywhere has no z-score and is drawn at 0,
#' with a message.
#'
#' The source data (\code{\link{export_source_data}}) hold one row per tile:
#' the `feature_group`, `feature`, `column`, `group`, `split`, `value` (as
#' given), `value_scaled` (when scaled) and `mark`, when used.
#'
#' @return A ggplot object
#'
#' @examples
#' set.seed(1)
#' # Expression of 12 genes in 6 samples, 3 per condition
#' m <- matrix(rnorm(72, mean = 5), nrow = 12,
#'             dimnames = list(paste0("Gene", 1:12), paste0("S", 1:6)))
#' m[1:4, 4:6] <- m[1:4, 4:6] + 2
#' samples <- data.frame(condition = rep(c("WT", "KO"), each = 3),
#'                       row.names = colnames(m))
#' plot_heatmap(m, column.data = samples, group.by = "condition", scale = "row")
#'
#' # Genes in blocks; significant tiles marked
#' genes <- list(Up = paste0("Gene", 1:4), Other = paste0("Gene", 5:8))
#' plot_heatmap(m, features = genes, column.data = samples, group.by = "condition",
#'              scale = "row", marks = m > 6.5)
#'
#' # A long table: a score per program, cell type and contrast
#' scores <- expand.grid(program = c("Fibrosis", "Hypertrophy", "Metabolism"),
#'                       cell_type = c("CM", "FB", "EC"),
#'                       contrast = c("KO vs WT", "Het vs WT"))
#' scores$shift <- rnorm(nrow(scores), sd = 0.5)
#' plot_heatmap(scores, value = "shift", feature.col = "program",
#'              group.by = "cell_type", split.by = "contrast",
#'              italic.genes = FALSE, x.angle = 0, cell.width = 0.3)
#'
#' @seealso \code{\link{DoHeatmap_bioToolkit}}, \code{\link{DotPlot_bioToolkit}},
#'          \code{\link{save_plot}}, \code{\link{export_source_data}}
#'
#' @import ggplot2
#' @export
#'
plot_heatmap <- function(
    data,
    value = NULL,
    feature.col = NULL,
    features = NULL,
    column.data = NULL,
    group.by = NULL,
    split.by = NULL,
    scale = c("none", "row", "column"),
    min.cutoff = NA,
    max.cutoff = NA,
    cols = NULL,
    marks = NULL,
    group.marker = c("dot", "strip", "none"),
    group.cols = NULL,
    feature.group.cols = NULL,
    feature.group.side = c("opposite", "labels"),
    split.by.cols = NULL,
    split.by.side = c("opposite", "labels"),
    group.bar.width = 3.5,
    flip = FALSE,
    italic.genes = TRUE,
    x.angle = 45,
    fill.title = NULL,
    cell.width = 0.18,
    cell.height = 0.18,
    legend.position = c("right", "left", "top", "bottom", "none"),
    bg = "transparent"
) {
    scale <- match.arg(scale)
    group.marker <- match.arg(group.marker)
    feature.group.side <- match.arg(feature.group.side)
    split.by.side <- match.arg(split.by.side)
    legend.position <- match.arg(legend.position)

    # Both inputs become one matrix (features x columns), a table of the
    # columns (id, label, group, split) and, optionally, a matrix of marks
    long <- is.data.frame(data)
    hm <- if (long) {
        heatmap_from_table(
            data,
            value,
            feature.col,
            group.by,
            split.by,
            marks,
            column.data
        )
    } else {
        heatmap_from_matrix(data, column.data, group.by, split.by, marks)
    }

    # Features drawn: all, or those given (a feature in two blocks twice)
    if (is.null(features)) features <- rownames(hm$values)
    ft <- dot_feature_table(features)
    all_features <- rownames(hm$values)
    missing <- setdiff(unique(ft$feature), all_features)
    if (length(missing)) {
        # Names that differ only in case (e.g. human vs mouse symbols)
        near <- unique(all_features[tolower(all_features) %in% tolower(missing)])
        near_note <- if (length(near)) {
            paste0(" (matching only in case: ", paste(near, collapse = ", "), ")")
        }
        warning(
            length(missing), " feature(s) not in `data` are left out: ",
            paste(missing, collapse = ", "),
            near_note,
            call. = FALSE
        )
        ft <- ft[!(ft$feature %in% missing), , drop = FALSE]
    }
    if (nrow(ft) == 0) stop("None of `features` are in `data`", call. = FALSE)
    vals <- hm$values[unique(ft$feature), hm$columns$id, drop = FALSE]

    # z-scores across the tiles drawn
    fill_mat <- vals
    if (scale != "none") fill_mat <- zscore_matrix(vals, scale)

    # Colours: diverging around 0 for z-scores and signed values
    v <- as.vector(fill_mat)
    signed <- scale != "none" || any(v < 0, na.rm = TRUE)
    limits <- heatmap_fill_limits(v, scale != "none", signed, min.cutoff, max.cutoff)
    fill_cols <- if (is.null(cols) && !signed) {
        # From near white, so that tiles of values near 0 recede
        c("grey97", bt_palette("seq-blue"))
    } else {
        resolve_continuous_palette(cols, diverging = signed)
    }
    if (is.null(fill.title)) {
        fill.title <- paste0(
            if (long) value else "Value",
            if (scale != "none") "\n(z-score)"
        )
    }

    # One row per tile: feature (as listed) and column
    cl <- hm$columns
    idx <- expand.grid(i = seq_len(nrow(ft)), j = seq_len(nrow(cl)))
    df <- data.frame(
        id = ft$id[idx$i],
        feature = ft$feature[idx$i],
        column = cl$id[idx$j],
        stringsAsFactors = FALSE
    )
    if (!is.null(ft$feature_group)) df$feature_group <- ft$feature_group[idx$i]
    pick <- function(m) {
        m[cbind(match(df$feature, rownames(m)), match(df$column, colnames(m)))]
    }
    df$value <- pick(vals)
    if (scale != "none") df$value_scaled <- pick(fill_mat)
    if (!is.null(hm$marks)) df$mark <- pick(hm$marks)

    # Engine table: features as rows (default) or columns (flip)
    feat <- factor(df$id, levels = unique(ft$id))
    column <- factor(df$column, levels = cl$id)
    feat_group <- if (!is.null(ft$feature_group)) {
        factor(df$feature_group, levels = levels(ft$feature_group))
    }
    column_group <- if (!is.null(cl$split)) cl$split[idx$j]
    eng <- data.frame(fill = if (scale != "none") df$value_scaled else df$value)
    if (!flip) {
        eng$x <- column
        eng$y <- feat
        eng$x_group <- column_group
        eng$y_group <- feat_group
    } else {
        eng$x <- feat
        eng$y <- column
        eng$x_group <- feat_group
        eng$y_group <- column_group
    }
    if (!is.null(hm$marks)) eng$label <- df$mark
    # Group markers next to the column names; for a matrix, a legend names
    # the colours (for a long table the columns are named by their group)
    has_marker <- !is.null(cl$group) && group.marker != "none"
    if (has_marker) {
        group_cols <- group_colours(group.cols, hm$group_levels, arg = "group.cols")$cols
        tile_group <- as.character(cl$group[idx$j])
        eng$strip <- unname(group_cols[tile_group])
        eng$strip_label <- factor(tile_group, levels = levels(droplevels(cl$group)))
    }
    feat_labels <- stats::setNames(ft$feature, ft$id)
    column_labels <- stats::setNames(cl$label, cl$id)
    italic <- stats::setNames(rep(italic.genes, length(feat_labels)), names(feat_labels))
    # Bar colours of the blocks of features and of columns (black by default)
    feat_bar_cols <- if (!is.null(feat_group)) {
        group_bar_colours(
            feature.group.cols,
            levels(droplevels(feat_group)),
            "feature.group.cols"
        )
    }
    split_bar_cols <- if (!is.null(column_group)) {
        group_bar_colours(
            split.by.cols,
            levels(droplevels(column_group)),
            "split.by.cols"
        )
    }

    p <- dot_grid_plot(
        eng,
        x.labels = if (!flip) column_labels else feat_labels,
        y.labels = if (!flip) feat_labels else column_labels,
        geom = "tile",
        x.italic = if (!flip) FALSE else italic,
        y.italic = if (!flip) italic else FALSE,
        fill.colours = fill_cols,
        fill.limits = limits,
        fill.center = if (signed) 0 else NULL,
        fill.title = fill.title,
        na.value = "grey85",
        strip.axis = if (has_marker) (if (!flip) "x" else "y"),
        strip.style = if (group.marker == "dot") "dot" else "strip",
        strip.title = if (has_marker && !long) group.by,
        x.angle = x.angle,
        cell.width = cell.width,
        cell.height = cell.height,
        x.group.side = if (!flip) split.by.side else feature.group.side,
        y.group.side = if (!flip) feature.group.side else split.by.side,
        x.group.cols = if (!flip) split_bar_cols else feat_bar_cols,
        y.group.cols = if (!flip) feat_bar_cols else split_bar_cols,
        bar.width = group.bar.width,
        legend.position = legend.position,
        bg = bg
    )

    # Source data: one row per tile, with the column's group and split
    src <- df
    src$column <- cl$label[idx$j]
    if (!is.null(cl$group)) src$group <- cl$group[idx$j]
    if (!is.null(cl$split)) src$split <- cl$split[idx$j]
    src_cols <- c("feature_group", "feature", "column", "group", "split",
                  "value", "value_scaled", "mark")
    attr(p, "source_data") <- src[, intersect(src_cols, names(src))]
    p
}


#' Heatmap input from a matrix
#'
#' @param data A numeric matrix with row and column names
#'
#' @param column.data,group.by,split.by,marks As in \code{\link{plot_heatmap}}
#'
#' @return A list with `values` (the matrix), `columns` (one row per column
#'         drawn, in order: `id`, `label`, and `group` / `split` factors when
#'         given), `group_levels` (all levels of `group.by`, for the colours)
#'         and `marks` (a character matrix, or NULL)
#'
#' @keywords internal
heatmap_from_matrix <- function(data,
                                column.data,
                                group.by,
                                split.by,
                                marks) {
    m <- tryCatch(as.matrix(data), error = function(e) NULL)
    if (is.null(m) || !is.numeric(m)) {
        stop("`data` must be a numeric matrix, or a long table (data frame) with `value`",
             call. = FALSE)
    }
    if (is.null(rownames(m)) || is.null(colnames(m))) {
        stop("The matrix needs row names (features) and column names", call. = FALSE)
    }
    if (anyDuplicated(rownames(m)) || anyDuplicated(colnames(m))) {
        stop("Row and column names of the matrix must be unique", call. = FALSE)
    }
    cl <- data.frame(id = colnames(m), label = colnames(m), stringsAsFactors = FALSE)
    group_levels <- NULL
    if (!is.null(group.by) || !is.null(split.by)) {
        if (is.null(column.data)) {
            stop("`group.by` and `split.by` need `column.data`", call. = FALSE)
        }
        cd <- as.data.frame(column.data)
        # Rows of column.data: matched by name, or taken in order when it has
        # no row names of its own
        if (all(colnames(m) %in% rownames(cd))) {
            cd <- cd[colnames(m), , drop = FALSE]
        } else if (nrow(cd) == ncol(m) && .row_names_info(cd) < 0) {
            message("`column.data` has no row names: its rows are taken as the columns ",
                    "of `data`, in order")
        } else {
            stop("The row names of `column.data` must include the column names of `data`",
                 call. = FALSE)
        }
        for (arg in c("group.by", "split.by")) {
            col <- get(arg)
            ok <- is.character(col) && length(col) == 1 && col %in% colnames(cd)
            if (!is.null(col) && !ok) {
                stop("`", arg, "` must name a column of `column.data`", call. = FALSE)
            }
        }
        as_group <- function(x) if (is.factor(x)) x else factor(x)
        if (!is.null(group.by)) {
            group_levels <- as_group(cd[[group.by]])
            cl$group <- group_levels
        }
        if (!is.null(split.by)) cl$split <- as_group(cd[[split.by]])
        keep <- rep(TRUE, nrow(cl))
        if (!is.null(cl$group)) keep <- keep & !is.na(cl$group)
        if (!is.null(cl$split)) keep <- keep & !is.na(cl$split)
        if (!all(keep)) {
            message(sum(!keep), " column(s) without a value of `",
                    paste(c(group.by, split.by), collapse = "` or `"), "` are left out")
            cl <- cl[keep, , drop = FALSE]
        }
        if (nrow(cl) == 0) stop("No columns to plot", call. = FALSE)
        # Columns ordered by block, then group; the given order within them
        keys <- unname(as.list(cl[intersect(c("split", "group"), names(cl))]))
        ord <- do.call(order, c(keys, list(seq_len(nrow(cl)))))
        cl <- cl[ord, , drop = FALSE]
        if (!is.null(cl$group)) cl$group <- droplevels(cl$group)
        if (!is.null(cl$split)) cl$split <- droplevels(cl$split)
    }
    if (!is.null(column.data) && is.null(group.by) && is.null(split.by)) {
        message("`column.data` is used only with `group.by` or `split.by`")
    }
    mk <- NULL
    if (!is.null(marks)) {
        mk <- as.matrix(marks)
        if (!is.null(rownames(mk)) && !is.null(colnames(mk))) {
            named <- all(rownames(m) %in% rownames(mk)) && all(colnames(m) %in% colnames(mk))
            if (!named) {
                stop("`marks` must have the row and column names of `data`", call. = FALSE)
            }
            mk <- mk[rownames(m), colnames(m), drop = FALSE]
        } else if (!identical(dim(mk), dim(m))) {
            stop("`marks` must be a matrix of the same size as `data`", call. = FALSE)
        }
        mk <- mark_text(mk)
        dimnames(mk) <- dimnames(m)
    }
    rownames(cl) <- NULL
    list(values = m, columns = cl, group_levels = group_levels, marks = mk)
}


#' Heatmap input from a long table
#'
#' @param data A data frame, one row per feature and column
#'
#' @param value,feature.col,group.by,split.by,marks,column.data As in
#'        \code{\link{plot_heatmap}}
#'
#' @return As \code{heatmap_from_matrix()}: the columns are the groups, or
#'         the split and group combinations present, in split then group
#'         level order
#'
#' @keywords internal
heatmap_from_table <- function(data,
                               value,
                               feature.col,
                               group.by,
                               split.by,
                               marks,
                               column.data) {
    if (!is.null(column.data)) {
        stop("`column.data` is for a matrix; for a long table, `group.by` and ",
             "`split.by` are columns of `data`", call. = FALSE)
    }
    if (is.null(feature.col)) feature.col <- "feature"
    args <- list(
        value = value,
        feature.col = feature.col,
        group.by = group.by,
        split.by = split.by,
        marks = marks
    )
    for (arg in names(args)) {
        col <- args[[arg]]
        if (is.null(col) && arg %in% c("split.by", "marks")) next
        if (!(is.character(col) && length(col) == 1 && col %in% colnames(data))) {
            hint <- if (arg == "value" && is.null(value)) {
                " (a long table needs `value`; for a matrix, as.matrix())"
            }
            stop("`", arg, "` must name a column of `data`", hint, call. = FALSE)
        }
    }
    v <- data[[value]]
    if (!is.numeric(v)) stop("Column '", value, "' must be numeric", call. = FALSE)
    # Features: factor levels, else the order of appearance
    as_group <- function(x) if (is.factor(x)) x else factor(x, levels = unique(x[!is.na(x)]))
    feature <- as_group(data[[feature.col]])
    # Groups and blocks: factor levels, else sorted (as in plot_violin)
    as_level <- function(x) if (is.factor(x)) x else factor(x)
    group_levels <- as_level(data[[group.by]])
    split <- if (!is.null(split.by)) as_level(data[[split.by]])
    keep <- !is.na(feature) & !is.na(group_levels)
    if (!is.null(split)) keep <- keep & !is.na(split)
    if (!all(keep)) {
        message(sum(!keep), " row(s) without a value of '",
                paste(c(feature.col, group.by, split.by), collapse = "', '"), "' are left out")
    }
    if (!any(keep)) stop("No rows to plot", call. = FALSE)
    feature <- droplevels(feature[keep])
    units <- dot_units(group_levels[keep], if (!is.null(split)) split[keep])
    unit <- as.character(units$unit)
    if (anyDuplicated(paste(feature, unit, sep = "\r"))) {
        stop("`data` has more than one row per feature and ",
             if (is.null(split.by)) "`group.by`" else "`group.by` and `split.by`",
             ": summarise it first, or give a matrix with `column.data`", call. = FALSE)
    }
    # Matrix of values; combinations without a row stay NA
    cl <- units$table
    m <- matrix(
        NA_real_,
        nrow = nlevels(feature),
        ncol = nrow(cl),
        dimnames = list(levels(feature), as.character(cl$unit))
    )
    m[cbind(as.character(feature), unit)] <- v[keep]
    mk <- NULL
    if (!is.null(marks)) {
        mk <- matrix(NA_character_, nrow(m), ncol(m), dimnames = dimnames(m))
        mk[cbind(as.character(feature), unit)] <- mark_text(data[[marks]][keep])
    }
    columns <- data.frame(
        id = as.character(cl$unit),
        label = as.character(cl$group),
        stringsAsFactors = FALSE
    )
    columns$group <- cl$group
    if (!is.null(cl$split)) columns$split <- cl$split
    list(values = m, columns = columns, group_levels = group_levels, marks = mk)
}


#' Text of heatmap marks
#'
#' @param x Marks: logical (TRUE draws "*") or text
#'
#' @return A character vector or matrix of the same shape, NA for no mark
#'
#' @keywords internal
mark_text <- function(x) {
    out <- if (is.logical(x)) ifelse(x %in% TRUE, "*", NA_character_) else as.character(x)
    out[!is.na(out) & !nzchar(out)] <- NA_character_
    if (is.matrix(x)) dim(out) <- dim(x)
    out
}


#' z-score the rows or columns of a matrix
#'
#' Missing values are left out of the mean and standard deviation and stay
#' missing. A row (column) with the same value everywhere has no z-score:
#' it is set to 0, with a message.
#'
#' @param m A numeric matrix
#'
#' @param by "row" or "column"
#'
#' @return The matrix of z-scores
#'
#' @keywords internal
zscore_matrix <- function(m,
                          by) {
    z <- if (by == "row") t(scale(t(m))) else scale(m)
    attr(z, "scaled:center") <- NULL
    attr(z, "scaled:scale") <- NULL
    # Constant rows (columns) give 0 / 0
    flat <- is.nan(z) | is.infinite(z)
    if (any(flat)) {
        n <- if (by == "row") sum(rowSums(flat) > 0) else sum(colSums(flat) > 0)
        what <- if (by == "row") "feature" else "column"
        message(n, " ", what, "(s) with the same value everywhere have no z-score ",
                "and are drawn at 0")
        z[flat] <- 0
    }
    dimnames(z) <- dimnames(m)
    z
}
