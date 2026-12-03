# Point size of a violin plot from its number of points

\`min(1, max(0.1, 6 / sqrt(n)))\`: the points cover about the same share
of a violin's jitter band whatever their number (0.6 at 100, 0.15 at
1500).

## Usage

``` r
auto_point_size(n)
```

## Arguments

- n:

  Largest number of points drawn in one violin

## Value

A point size
