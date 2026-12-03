# Device function writing one file format

PDFs are written with
[`cairo_pdf()`](https://rdrr.io/r/grDevices/cairo.html), raster formats
with \`type = "cairo"\`, both with the given font \`family\`; without
cairo, the base [`pdf()`](https://rdrr.io/r/grDevices/pdf.html) and
raster devices are used and \`family\` is not set. SVG (a cairo device
in R) takes the family too.

## Usage

``` r
file_device(ext, family, dpi, cairo = TRUE)
```

## Arguments

- ext:

  File extension ("pdf", "png", "jpeg", "tiff", "bmp", "svg")

- family:

  Font family

- dpi:

  Resolution of raster formats

- cairo:

  Whether to use the cairo devices, default is TRUE

## Value

A function(filename, width, height, bg, ...) opening the device, with
sizes in inches
