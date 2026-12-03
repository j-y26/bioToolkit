# Colour function of profile heatmaps

Sequential from \`min.cutoff\` (default 0) to \`max.cutoff\`, or, for
signed values, diverging with 0 at the centre colour and each side
stretched to its own end (as the package's other diverging scales).

## Usage

``` r
profile_colour_fun(v, cols, min.cutoff, max.cutoff)
```

## Arguments

- v:

  All values

- cols, min.cutoff, max.cutoff:

  As in
  [`plot_profile_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md)

## Value

A
[`circlize::colorRamp2()`](https://rdrr.io/pkg/circlize/man/colorRamp2.html)
function
