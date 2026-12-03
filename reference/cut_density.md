# Cut a density (violin) at the ends of the value axis

Cut a density (violin) at the ends of the value axis

## Usage

``` r
cut_density(d, lims)
```

## Arguments

- d:

  Rows of one violin after the stat (\`y\` sorted or not, with
  \`violinwidth\`), in the orientation of \`flip_data()\`

- lims:

  Ends of the axis on the scale drawn, \`c(lower, upper)\`, NA for an
  open end

## Value

The rows within \`lims\`, closed at each end that cuts the violin by a
row with the width interpolated there
