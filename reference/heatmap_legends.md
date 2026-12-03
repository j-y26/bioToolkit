# The legends of a ComplexHeatmap figure, as draw() shows them

Colour legends of the heatmaps shown with their legend
(\`show_heatmap_legend\`), from their colour mapping and legend
parameters (slots \`matrix_color_mapping\` and \`matrix_legend_param\`,
see \`?"Heatmap-class"\`), then the legends of their annotations, each
once.

## Usage

``` r
heatmap_legends(plot, direction = NULL, ncol = NULL)
```

## Arguments

- plot:

  A Heatmap or HeatmapList

- direction:

  "vertical" (NULL; stacked) or "horizontal" (side by side)

- ncol:

  Number of columns of discrete legends, or NULL

## Value

Packed ComplexHeatmap Legends
