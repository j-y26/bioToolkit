# Shared theme and text helpers


#' Text sizes and line widths of `theme_bioToolkit()`
#'
#' @param base.size If not NULL, the base text size; the small and large sizes
#'                  are scaled with it so that their ratios are kept
#'
#' @return A list with `base` (11), `small` (9), `large` (12), `line` (0.5;
#'         thin lines) and `axis` (1; axis lines and ticks), in points
#'
#' @keywords internal
theme_sizes <- function(base.size = NULL) {
    sizes <- list(base = 11, small = 9, large = 12, line = 0.5, axis = 1)
    if (!is.null(base.size)) {
        ratio <- base.size / sizes$base
        sizes$small <- sizes$small * ratio
        sizes$large <- sizes$large * ratio
        sizes$base <- base.size
    }
    sizes
}


#' Convert a line width in points to ggplot2 `linewidth` units
#'
#' ggplot2 draws a `linewidth` of 1 as `ggplot2::.pt` device line widths, each
#' of which is 1/96 inch, i.e. 0.75 pt.
#'
#' @param pt Line width in points
#'
#' @return The `linewidth` giving that width
#'
#' @keywords internal
pt_to_linewidth <- function(pt) {
    pt * 96 / 72 / ggplot2::.pt
}


#' Convert a line width in points to the `stroke` of ggplot2 points
#'
#' ggplot2 draws the outline of a point `stroke * ggplot2::.stroke / 2`
#' device line widths wide, each 1/96 inch, i.e. 0.75 pt.
#'
#' @param pt Outline width in points
#'
#' @return The `stroke` giving that width
#'
#' @keywords internal
pt_to_stroke <- function(pt) {
    pt * 96 / 72 * 2 / ggplot2::.stroke
}


#' Convert a font size in points to the mm used by `geom_text()` `size`
#'
#' @param pt Font size in points
#'
#' @keywords internal
pt_to_size <- function(pt) {
    pt / ggplot2::.pt
}


#' @title The bioToolkit ggplot2 theme
#'
#' @description The theme shared by all plots of the package: 11 pt text
#'              (9 pt tick labels and legend text, 12 pt titles), 1 pt axis
#'              lines and 0.5 pt other lines. Three layouts are provided:
#'              \describe{
#'                \item{"axis"}{Classic axes: axis lines and black ticks, no
#'                      grid. For scatter, volcano, MA, bar and PCA plots.}
#'                \item{"grid"}{The axes of "axis", plus light grid lines,
#'                      no axis titles and x labels rotated by 45 degrees. For
#'                      dot plots and heatmaps, whose rows and columns are
#'                      categories.}
#'                \item{"embedding"}{No axes at all, with extra room at the
#'                      bottom left for the dimension arrows. For UMAP / tSNE
#'                      plots.}
#'              }
#'
#'              Panel sizes are not part of the theme; add
#'              \code{\link{panel_size_theme}} to fix them.
#'
#' @param type Layout of the theme, one of "axis" (default), "grid" or
#'             "embedding"
#'
#' @param base.size Base font size in points. If NULL (default), 11; otherwise
#'                  the other text sizes are scaled with it
#'
#' @param base.family Font family. If NULL (default), the device default
#'                    (Helvetica in PDF, which journals accept as Arial's
#'                    equivalent)
#'
#' @param bg Background colour, default is "transparent" (NA also means
#'           transparent), so that figures can be placed on any background.
#'           Use e.g. "white" for an opaque background
#'
#' @return A ggplot2 theme
#'
#' @examples
#' library(ggplot2)
#' p <- ggplot(mtcars, aes(wt, mpg)) + geom_point()
#' p + theme_bioToolkit()
#' p + theme_bioToolkit(base.size = 8)
#'
#' @seealso \code{\link{panel_size_theme}}, \code{\link{save_plot}},
#'          \code{\link{italic_labels}}
#'
#' @import ggplot2
#' @export
#'
theme_bioToolkit <- function(type = c("axis", "grid", "embedding"),
                             base.size = NULL,
                             base.family = NULL,
                             bg = "transparent") {
    type <- match.arg(type)
    sz <- theme_sizes(base.size)
    family <- if (is.null(base.family)) "" else base.family
    lw <- pt_to_linewidth(sz$line)
    transparent_bg <- is.na(bg) || identical(bg, "transparent")
    plot_bg <- element_rect(fill = if (transparent_bg) "transparent" else bg, colour = NA)

    # Elements shared by the three layouts: legends without a box, strips
    # without a background, and the plot background
    common <- theme(
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.margin = margin(0, 0, 0, 0),
        # Gap between panel and legend on whichever side the legend is
        legend.box.spacing = unit(0.3, "cm"),
        strip.background = element_blank(),
        plot.background = plot_bg,
        panel.background = element_blank(),
        plot.title = element_text(size = sz$large, face = "bold", hjust = 0,
                                  margin = margin(b = 0.15, unit = "cm")),
        plot.title.position = "panel"
    )

    if (type == "embedding") {
        # Margins scale with a custom base size (1 at the default 11 pt)
        k <- sz$base / theme_sizes()$base
        # The look of the reduction plots: nothing but the cells, the legend
        # and the strips. The legend text is the base size because it names the
        # groups, which are the content of the plot
        return(
            theme_void(base_size = sz$base, base_family = family) +
                common +
                theme(
                    legend.text = element_text(size = sz$base),
                    # Legend titles are bold in every plot
                    legend.title = element_text(size = sz$base, face = "bold"),
                    strip.text = element_text(size = sz$large, face = "bold",
                                              margin = margin(b = 0.15, unit = "cm")),
                    # Extra bottom / left margin makes room for the arrow labels;
                    # it scales with a custom base size
                    plot.margin = margin(0.2 * k, 0.2 * k, 0.6 * k, 0.6 * k, "cm")
                )
        )
    }

    th <- theme_classic(base_size = sz$base, base_family = family,
                        base_line_size = lw, base_rect_size = lw) +
        common +
        theme(
            axis.title = element_text(size = sz$base, colour = "black"),
            axis.text = element_text(size = sz$small, colour = "black"),
            # Axes use their own, firmer width (`axis`)
            axis.line = element_line(colour = "black", linewidth = pt_to_linewidth(sz$axis)),
            axis.ticks = element_line(colour = "black", linewidth = pt_to_linewidth(sz$axis)),
            # Ticks scale with the text, so they stay in proportion with a
            # custom base size
            axis.ticks.length = unit(sz$small / 3, "pt"),
            # Legend titles are bold in every plot; plotmath titles need bold_title()
            legend.title = element_text(size = sz$base, face = "bold"),
            legend.text = element_text(size = sz$small),
            # Colour set explicitly: theme_classic() keeps ggplot2's grey10
            # strip text otherwise. Every strip label (split.by blocks,
            # feature groups, facets) inherits this black
            strip.text = element_text(size = sz$base, face = "bold", colour = "black",
                                      margin = margin(b = 0.1, t = 0.1, unit = "cm")),
            plot.margin = margin(0.2, 0.2, 0.2, 0.2, "cm")
        )

    if (type == "grid") {
        # Rows and columns are categories: the 1 pt axes of "axis" plots,
        # light grid lines to follow a row or column, no axis titles (the
        # labels name the categories) and rotated x labels
        th <- th + theme(
            axis.title = element_blank(),
            axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
            panel.grid.major = element_line(colour = "grey92", linewidth = lw)
        )
    }
    th
}


#' A legend title in bold, also when it is a plotmath expression
#'
#' The `face` of a theme element does not apply to plotmath expressions (e.g.
#' `quote(-log[10] ~ "padj")`), which are drawn plain unless wrapped in
#' `bold()`. Strings are returned as they are (the theme makes them bold).
#'
#' @param x A string, a plotmath expression, or NULL
#'
#' @return `x`, with expressions wrapped in `bold()` (italic ones in
#'         `bolditalic()`)
#'
#' @keywords internal
bold_title <- function(x) {
    if (is.null(x)) return(x)
    if (is.character(x)) {
        # A title with markup becomes an expression, bold throughout; plain
        # strings are left to the theme
        if (length(x) == 1 && has_markup(x)) return(rich_labels(x, bold = TRUE)[[1]])
        return(unescape_markup(x))
    }
    if (is.expression(x)) x <- x[[1]]
    if (is.call(x) && identical(x[[1]], as.name("italic"))) x[[1]] <- as.name("bolditalic")
    if (is.call(x) && as.character(x[[1]]) %in% c("bold", "bolditalic")) return(x)
    bquote(bold(.(x)))
}


#' @title Labels with gene names in italics
#'
#' @description Gene symbols are set in italics by convention. This turns
#'              labels into plotmath expressions, italic where they are genes
#'              and plain otherwise, and can be passed directly as the `labels`
#'              of a discrete scale. Labels are used as they are: the case of
#'              gene symbols (e.g. "CD3E" in human, "Cd3e" in mouse and rat) is
#'              not changed. Labels with markup (see \code{\link{rich_labels}})
#'              follow their markup.
#'
#' @param x Character vector of labels
#'
#' @param is.gene Whether each label is a gene: a single TRUE / FALSE for all,
#'                a logical vector along `x`, or a logical vector named by
#'                label. Labels missing from a named vector are plain
#'
#' @return An expression vector, one element per label
#'
#' @examples
#' library(ggplot2)
#' df <- data.frame(gene = c("Cd3e", "Ms4a1", "nCount_RNA"), value = 1:3)
#' ggplot(df, aes(value, gene)) +
#'     geom_point() +
#'     scale_y_discrete(labels = function(x) italic_labels(x, x != "nCount_RNA"))
#'
#' @seealso \code{\link{rich_labels}}
#'
#' @export
#'
italic_labels <- function(x,
                          is.gene = TRUE) {
    as.expression(rich_labels(x, is.gene = is.gene))
}


#' @title Labels with markup: italics, bold, superscripts
#'
#' @description Reads a small markup in labels and turns them into plotmath
#'              expressions, so that part of a label can be set in italics
#'              (a gene name in a genotype or a condition), in bold, or
#'              raised or lowered. The labels of bioToolkit plots (column and
#'              feature names, group and block names, legend titles and keys)
#'              are read this way; this function does the same for any
#'              ggplot scale or facet.
#'
#' @param x Character vector of labels
#'
#' @param is.gene Whether each label without markup is a gene, set in italics:
#'                a single TRUE / FALSE for all, a logical vector along `x`,
#'                or a logical vector named by label (labels missing from it
#'                are plain). Default is FALSE
#'
#' @param bold Whether the labels are bold throughout (e.g. strip text or
#'             legend titles), default is FALSE. A theme's bold face does not
#'             apply to plotmath expressions, so it is set here
#'
#' @details
#' The markup:
#' \itemize{
#'   \item `*text*` in italics, e.g. `"*Gene1* cKO"`;
#'   \item `**text**` in bold;
#'   \item `^text^` raised (superscript), `~text~` lowered (subscript), e.g.
#'         `"*Gene1*^fl/fl^; *Gene2*-Cre"`, `"CD45~high~"`.
#' }
#' Only labels with a complete pair are read; any other label is drawn as it
#' is, so a lone "*" or the underscores of sample names (`"KO_1"`) are
#' never markup. A backslash keeps a marker as it is: in R, `"a\\\\*b*"`
#' draws "a*b*". Italics and bold cannot be nested in each other; the contents of
#' a superscript or subscript can be italic or bold.
#'
#' When any label of `x` has a superscript (or subscript), every label gets an
#' invisible one of the same height, so that the labels of an axis keep a
#' common baseline. Labels with markup and line breaks are drawn as centred
#' lines (plotmath has no line breaks).
#'
#' Groups given as text are ordered by their text, markers included (so
#' `"*Gene1* cKO"` comes before `"WT"`); give a factor to set the order.
#'
#' @return The labels unchanged (but for escaped markers) when none has
#'         markup and none is a gene; otherwise an expression vector, one
#'         element per label
#'
#' @examples
#' library(ggplot2)
#' df <- data.frame(
#'     genotype = c("WT", "*Gene1*^fl/fl^; *Gene2*-Cre"),
#'     value = c(1, 2)
#' )
#' ggplot(df, aes(genotype, value)) +
#'     geom_col() +
#'     scale_x_discrete(labels = rich_labels)
#' rich_labels(c("WT", "*Gene1* cKO"))
#'
#' @seealso \code{\link{italic_labels}}
#'
#' @export
#'
rich_labels <- function(x,
                        is.gene = FALSE,
                        bold = FALSE) {
    x <- as.character(x)
    if (!is.null(names(is.gene))) {
        flag <- is.gene[x]
        is.gene <- !is.na(flag) & flag
    } else {
        is.gene <- rep_len(as.logical(is.gene), length(x))
    }
    is.gene <- !is.na(is.gene) & is.gene
    marked <- has_markup(x)
    if (!any(marked) && !any(is.gene)) return(unescape_markup(x))

    calls <- lapply(seq_along(x), function(i) {
        if (is.na(x[i])) return(NA_character_)
        markup_label(x[i], bold = bold, italic = is.gene[i] && !marked[i])
    })
    # An invisible superscript / subscript on every label (zero width) gives
    # all labels the same height, so that they share a baseline
    protected <- protect_escapes(x[marked])
    phantoms <- list(
        if (any(grepl("\\^.+?\\^", protected, perl = TRUE))) quote(vphantom("" ^ "X")),
        if (any(grepl("~.+?~", protected, perl = TRUE))) quote(vphantom("" ["X"]))
    )
    for (ph in Filter(Negate(is.null), phantoms)) {
        calls <- lapply(calls, function(cl) {
            if (identical(cl, NA_character_)) return(cl)
            bquote(.(cl) * .(ph))
        })
    }
    as.expression(calls)
}


# Markup read in labels. At each place "**" is tried before "*"; pairs are
# matched shortest first. The four groups are bold, italic, superscript and
# subscript
MARKUP_PATTERN <- "\\*\\*(.+?)\\*\\*|\\*(.+?)\\*|\\^(.+?)\\^|~(.+?)~"

# Escaped markers ("\*", "\^", "\~") are swapped for private-use characters
# while the markup is read, and swapped back in the text drawn
MARKUP_ESCAPES <- c("\\*" = "\uE001", "\\^" = "\uE002", "\\~" = "\uE003")


#' Escaped markers swapped out of (or back into) labels
#'
#' @param x Character vector
#'
#' @return `x` with escaped markers as placeholders (`protect_escapes()`), or
#'         with placeholders and escapes as the plain marker
#'         (`unescape_markup()`)
#'
#' @keywords internal
protect_escapes <- function(x) {
    for (i in seq_along(MARKUP_ESCAPES)) {
        x <- gsub(names(MARKUP_ESCAPES)[i], MARKUP_ESCAPES[[i]], x, fixed = TRUE)
    }
    x
}


#' @rdname protect_escapes
#' @keywords internal
unescape_markup <- function(x) {
    x <- protect_escapes(x)
    for (i in seq_along(MARKUP_ESCAPES)) {
        x <- gsub(MARKUP_ESCAPES[[i]], substring(names(MARKUP_ESCAPES)[i], 2), x, fixed = TRUE)
    }
    x
}


#' Whether labels have markup
#'
#' @param x Character vector
#'
#' @return A logical vector along `x` (FALSE for NA)
#'
#' @keywords internal
has_markup <- function(x) {
    x <- as.character(x)
    !is.na(x) & grepl(MARKUP_PATTERN, protect_escapes(x), perl = TRUE)
}


#' Labels without their markup
#'
#' The text that is drawn, for estimates of label widths.
#'
#' @param x Character vector
#'
#' @return `x` with the markers removed
#'
#' @keywords internal
strip_markup <- function(x) {
    x <- protect_escapes(as.character(x))
    repeat {
        stripped <- gsub(MARKUP_PATTERN, "\\1\\2\\3\\4", x, perl = TRUE)
        if (identical(stripped, x)) break
        x <- stripped
    }
    unescape_markup(x)
}


#' One label with markup as a plotmath expression
#'
#' @param s A string
#'
#' @param bold,italic Face of the text outside markup
#'
#' @return A plotmath call (or a string, for a label without markup in the
#'         plain face); lines are stacked with `atop()`
#'
#' @keywords internal
markup_label <- function(s,
                         bold = FALSE,
                         italic = FALSE) {
    lines <- strsplit(protect_escapes(s), "\n", fixed = TRUE)[[1]]
    if (!length(lines)) return("")
    calls <- lapply(lines, function(l) {
        cl <- markup_call(l, bold = bold, italic = italic)
        if (is.null(cl)) "" else cl
    })
    if (length(calls) == 1) return(calls[[1]])
    # displaystyle() keeps every line at full size inside atop()
    Reduce(function(a, b) bquote(atop(displaystyle(.(a)), displaystyle(.(b)))), calls)
}


#' A piece of a label (escapes protected) as a plotmath call
#'
#' The pieces of the label are joined side by side in one flat product
#' (`a * b * c`, never `a * (b * c)`): deparsed for \code{geom_text(parse =
#' TRUE)}, nested products would come back as parentheses, which plotmath
#' draws.
#'
#' @param s A string, escapes protected
#'
#' @param bold,italic Current face
#'
#' @return A plotmath call or string, or NULL for an empty string
#'
#' @keywords internal
markup_call <- function(s,
                        bold = FALSE,
                        italic = FALSE) {
    pieces <- markup_pieces(s, bold, italic)
    if (!length(pieces)) return(NULL)
    Reduce(function(a, b) bquote(.(a) * .(b)), pieces)
}


#' The pieces of a label, each in its style
#'
#' The first pair of markers is drawn in its style; the text before it, and
#' the rest (read in turn), in the current face.
#'
#' @param s A string, escapes protected
#'
#' @param bold,italic Current face
#'
#' @return A list of plotmath calls and strings, in order
#'
#' @keywords internal
markup_pieces <- function(s,
                          bold,
                          italic) {
    m <- regexpr(MARKUP_PATTERN, s, perl = TRUE)
    if (m == -1) return(Filter(Negate(is.null), list(markup_text(s, bold, italic))))
    start <- as.integer(m)
    end <- start + attr(m, "match.length")
    caps <- attr(m, "capture.start")[1, ]
    lens <- attr(m, "capture.length")[1, ]
    # The group that matched: 1 bold, 2 italic, 3 superscript, 4 subscript
    k <- which(caps > 0)[1]
    inner <- substr(s, caps[k], caps[k] + lens[k] - 1)
    # Raised or lowered text sits on an empty base, so that it does not bind
    # to the text before it; several pieces are grouped with {} (invisible
    # in plotmath, where () would be drawn)
    raised <- function() {
        x <- markup_call(inner, bold, italic)
        if (is.call(x) && identical(x[[1]], as.name("*"))) call("{", x) else x
    }
    styled <- switch(
        k,
        markup_pieces(inner, bold = TRUE, italic = italic),
        markup_pieces(inner, bold = bold, italic = TRUE),
        list(bquote("" ^ .(raised()))),
        list(bquote("" [.(raised())]))
    )
    c(
        Filter(Negate(is.null), list(markup_text(substr(s, 1, start - 1), bold, italic))),
        styled,
        markup_pieces(substring(s, end), bold, italic)
    )
}


#' Text of a label in a face, as plotmath
#'
#' @param s A string, escapes protected
#'
#' @param bold,italic Face
#'
#' @return A string (plain face), a call of `bold()`, `italic()` or
#'         `bolditalic()`, or NULL for an empty string
#'
#' @keywords internal
markup_text <- function(s,
                        bold,
                        italic) {
    if (!nzchar(s)) return(NULL)
    s <- unescape_markup(s)
    face <- if (bold && italic) {
        "bolditalic"
    } else if (bold) {
        "bold"
    } else if (italic) {
        "italic"
    }
    if (is.null(face)) s else call(face, s)
}


#' A facet labeller that reads markup
#'
#' The face of the strip text does not apply to plotmath expressions, so
#' labels with markup are given it here (strips are bold in bioToolkit
#' themes).
#'
#' @param blank Values drawn as empty strips (e.g. the facet that only holds
#'              the group markers), or NULL
#'
#' @param face Face of the strip text: "bold" (default), "plain", "italic" or
#'             "bold.italic"
#'
#' @return A labeller function for \code{facet_grid()} / \code{facet_wrap()}
#'
#' @keywords internal
markup_labeller <- function(blank = NULL,
                            face = "bold") {
    bold <- face %in% c("bold", "bold.italic")
    italic <- face %in% c("italic", "bold.italic")
    function(labels) {
        lapply(labels, function(v) {
            v <- as.character(v)
            v[v %in% blank] <- ""
            # Without markup the strip's own face applies, so only labels with
            # markup are converted (an italic face: the others become italic)
            out <- if (any(has_markup(v))) {
                rich_labels(v, is.gene = italic, bold = bold)
            } else {
                unescape_markup(v)
            }
            # Strips take a list with one expression per label
            if (is.expression(out)) lapply(out, as.expression) else out
        })
    }
}


#' A title that reads markup, in the plain face
#'
#' For axis titles and other plain text; bold titles (plot and legend
#' titles) use \code{bold_title()}.
#'
#' @param x A string, a plotmath expression, or NULL
#'
#' @return `x`, as an expression when it is a string with markup
#'
#' @keywords internal
rich_title <- function(x) {
    if (!is.character(x) || length(x) != 1) return(x)
    if (has_markup(x)) rich_labels(x)[[1]] else unescape_markup(x)
}


#' Labels with markup for text drawn in a panel
#'
#' \code{geom_text()} and ggrepel draw expressions from strings with
#' `parse = TRUE`; labels are then plotmath strings (deparsed from
#' \code{rich_labels()}), so that every label parses.
#'
#' @param x Character vector of labels
#'
#' @param bold Whether the text is bold (`fontface = "bold"` does not apply
#'             to plotmath)
#'
#' @return A list with `label` (the labels, as plotmath strings when any has
#'         markup) and `parse` (whether they must be parsed)
#'
#' @keywords internal
parsed_labels <- function(x,
                          bold = FALSE) {
    x <- as.character(x)
    if (!any(has_markup(x))) return(list(label = unescape_markup(x), parse = FALSE))
    ex <- rich_labels(x, bold = bold)
    list(
        label = vapply(ex, function(e) paste(deparse(e), collapse = ""), character(1)),
        parse = TRUE
    )
}
