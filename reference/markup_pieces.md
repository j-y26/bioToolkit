# The pieces of a label, each in its style

The first pair of markers is drawn in its style; the text before it, and
the rest (read in turn), in the current face.

## Usage

``` r
markup_pieces(s, bold, italic)
```

## Arguments

- s:

  A string, escapes protected

- bold, italic:

  Current face

## Value

A list of plotmath calls and strings, in order
