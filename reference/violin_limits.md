# Ends of the value axis of plot_violin()

A quantile is taken of each violin's values: the axis spans the lowest
lower quantile to the highest upper one, so that every violin keeps its
bulk in view.

## Usage

``` r
violin_limits(limits, v, unit)
```

## Arguments

- limits:

  NULL, or \`c(lower, upper)\`: numbers, quantiles ("q1") or NA

- v:

  Values

- unit:

  Violin of each value (a factor)

## Value

\`c(lower, upper)\`, NA for an open end
