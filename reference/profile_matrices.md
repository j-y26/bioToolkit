# Check profile matrices and read their layout

Check profile matrices and read their layout

## Usage

``` r
profile_matrices(mats, upstream, downstream, body.bins)
```

## Arguments

- mats:

  A named list of matrices or normalizedMatrix objects, or one matrix

- upstream, downstream, body.bins:

  As in
  [`plot_profile_heatmap`](https://j-y26.github.io/bioToolkit/reference/plot_profile_heatmap.md),
  for plain matrices

## Value

A list with \`mats\` (plain numeric matrices, named) and \`layout\`
(\`n_up\`, \`n_body\`, \`n_down\` bins; \`upstream\`, \`downstream\` bp)
