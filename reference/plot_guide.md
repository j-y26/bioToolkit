# The guide set with guides() for an aesthetic

ggplot2 keeps the guides of a plot as a list matched to \`aesthetics\`,
or, once guides have been added to it more than once, as a list named by
aesthetic.

## Usage

``` r
plot_guide(plot, aes_name)
```

## Arguments

- plot:

  A ggplot

- aes_name:

  Aesthetic, e.g. "colour"

## Value

The guide (a Guide or a string), or NULL when none is set
