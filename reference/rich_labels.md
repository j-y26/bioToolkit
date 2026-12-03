# Labels with markup: italics, bold, superscripts

Reads a small markup in labels and turns them into plotmath expressions,
so that part of a label can be set in italics (a gene name in a genotype
or a condition), in bold, or raised or lowered. The labels of bioToolkit
plots (column and feature names, group and block names, legend titles
and keys) are read this way; this function does the same for any ggplot
scale or facet.

## Usage

``` r
rich_labels(x, is.gene = FALSE, bold = FALSE)
```

## Arguments

- x:

  Character vector of labels

- is.gene:

  Whether each label without markup is a gene, set in italics: a single
  TRUE / FALSE for all, a logical vector along \`x\`, or a logical
  vector named by label (labels missing from it are plain). Default is
  FALSE

- bold:

  Whether the labels are bold throughout (e.g. strip text or legend
  titles), default is FALSE. A theme's bold face does not apply to
  plotmath expressions, so it is set here

## Value

The labels unchanged (but for escaped markers) when none has markup and
none is a gene; otherwise an expression vector, one element per label

## Details

The markup:

- \`\*text\*\` in italics, e.g. \`"\*Gene1\* cKO"\`;

- \`\*\*text\*\*\` in bold;

- \`^text^\` raised (superscript), \`~text~\` lowered (subscript), e.g.
  \`"\*Gene1\*^fl/fl^; \*Gene2\*-Cre"\`, \`"CD45~high~"\`.

Only labels with a complete pair are read; any other label is drawn as
it is, so a lone "\*" or the underscores of sample names (\`"KO_1"\`)
are never markup. A backslash keeps a marker as it is: in R,
\`"a\\\*b\*"\` draws "a\*b\*". Italics and bold cannot be nested in each
other; the contents of a superscript or subscript can be italic or bold.

When any label of \`x\` has a superscript (or subscript), every label
gets an invisible one of the same height, so that the labels of an axis
keep a common baseline. Labels with markup and line breaks are drawn as
centred lines (plotmath has no line breaks).

Groups given as text are ordered by their text, markers included (so
\`"\*Gene1\* cKO"\` comes before \`"WT"\`); give a factor to set the
order.

## See also

[`italic_labels`](https://j-y26.github.io/bioToolkit/reference/italic_labels.md)

## Examples

``` r
library(ggplot2)
df <- data.frame(
    genotype = c("WT", "*Gene1*^fl/fl^; *Gene2*-Cre"),
    value = c(1, 2)
)
ggplot(df, aes(genotype, value)) +
    geom_col() +
    scale_x_discrete(labels = rich_labels)

rich_labels(c("WT", "*Gene1* cKO"))
#> expression("WT", italic("Gene1") * " cKO")
```
