# Widths of text labels in inches

Text is measured with the PDF device's font metrics (Helvetica, which
has Arial's widths), on a null device; the caller's device stays
current.

## Usage

``` r
text_widths(labels, fontsize)
```

## Arguments

- labels:

  Character vector

- fontsize:

  Font size in points

## Value

Widths in inches, one per label
