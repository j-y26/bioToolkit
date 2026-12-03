# Labels with markup for text drawn in a panel

[`geom_text()`](https://ggplot2.tidyverse.org/reference/geom_text.html)
and ggrepel draw expressions from strings with \`parse = TRUE\`; labels
are then plotmath strings (deparsed from
[`rich_labels()`](https://j-y26.github.io/bioToolkit/reference/rich_labels.md)),
so that every label parses.

## Usage

``` r
parsed_labels(x, bold = FALSE)
```

## Arguments

- x:

  Character vector of labels

- bold:

  Whether the text is bold (\`fontface = "bold"\` does not apply to
  plotmath)

## Value

A list with \`label\` (the labels, as plotmath strings when any has
markup) and \`parse\` (whether they must be parsed)
