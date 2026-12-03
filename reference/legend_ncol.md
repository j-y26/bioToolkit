# Lay out the keys of a ggplot's legends of groups in columns

Every legend of a discrete, non-position scale (e.g. colours of groups,
shapes) gets \`ncol\` columns; its other settings (\`override.aes\`,
order, reverse) are kept. Colour bars and binned legends are left as
they are.

## Usage

``` r
legend_ncol(plot, ncol)
```

## Arguments

- plot:

  A ggplot

- ncol:

  Number of columns

## Value

The ggplot, with its legends of groups set to \`ncol\` columns
