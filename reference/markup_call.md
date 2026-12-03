# A piece of a label (escapes protected) as a plotmath call

The pieces of the label are joined side by side in one flat product (\`a
\* b \* c\`, never \`a \* (b \* c)\`): deparsed for
`geom_text(parse = TRUE)`, nested products would come back as
parentheses, which plotmath draws.

## Usage

``` r
markup_call(s, bold = FALSE, italic = FALSE)
```

## Arguments

- s:

  A string, escapes protected

- bold, italic:

  Current face

## Value

A plotmath call or string, or NULL for an empty string
