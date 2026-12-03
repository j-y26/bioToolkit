# Mean signal per bin of profile matrices

Mean signal per bin of profile matrices

## Usage

``` r
profile_means(mats, groups, se)
```

## Arguments

- mats:

  Plain matrices, named

- groups:

  NULL or a factor of the rows

- se:

  Whether to compute the standard error of the mean

## Value

A data frame with \`group\` (the matrix, a factor), \`region_group\`
(with \`groups\`), \`bin\`, \`n\` (regions with a value), \`mean\` and
\`se\` (NA without \`se\`)
