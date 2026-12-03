# Combine one plot per feature

Combine one plot per feature

## Usage

``` r
combine_feature_plots(plots, ncol, stack, flip, bg, collect = FALSE)
```

## Arguments

- plots:

  Named list of ggplot objects

- ncol:

  Columns of the grid when not stacked, or NULL

- stack:

  Whether to stack them as rows (columns when \`flip\`)

- flip:

  Whether groups are on the y-axis

- bg:

  Background colour

- collect:

  Whether to collect the legends (the same group legend in every plot is
  then shown once), default is FALSE

## Value

The plot itself for one feature, otherwise a patchwork
