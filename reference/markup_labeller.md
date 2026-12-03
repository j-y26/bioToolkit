# A facet labeller that reads markup

The face of the strip text does not apply to plotmath expressions, so
labels with markup are given it here (strips are bold in bioToolkit
themes).

## Usage

``` r
markup_labeller(blank = NULL, face = "bold")
```

## Arguments

- blank:

  Values drawn as empty strips (e.g. the facet that only holds the group
  markers), or NULL

- face:

  Face of the strip text: "bold" (default), "plain", "italic" or
  "bold.italic"

## Value

A labeller function for
[`facet_grid()`](https://ggplot2.tidyverse.org/reference/facet_grid.html)
/
[`facet_wrap()`](https://ggplot2.tidyverse.org/reference/facet_wrap.html)
