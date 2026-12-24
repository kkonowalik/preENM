# Aggregate GHS-BUILT-S to ~1 km settlement layers

The JRC Global Human Settlement Layer GHS-BUILT-S (built-up surface, m2
per 100 m cell; e.g.
`GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif`, ~2.8 GB, from
<https://ghsl.jrc.ec.europa.eu>) is too large to query directly. This
builds, once, two ~1 km (30 arc-second) layers in longitude/latitude:
the **mean** built-up m2 per 100 m cell (settlement density; divided by
100 it is the built-up %) and the **maximum** (the most built 100 m
cell, i.e. a building nearby). Use them as `ghs_mean` and `ghs_max` in
[`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md).
A country takes seconds, an area as large as Europe about ten minutes,
the whole world hours, so give the `extent` you need.

## Usage

``` r
aggregate_ghs(
  ghs_file,
  path,
  extent = c(xmin = -180, ymin = -60, xmax = 180, ymax = 85),
  res = 1/120
)
```

## Arguments

- ghs_file:

  Path to the GHS-BUILT-S GeoTIFF (the global file, or a tile that
  covers the region).

- path:

  Output folder. Layers of the same region already there are used again;
  layers of another region stop the function.

- extent:

  Region to cover; restrict it to yours to save time and space. A
  raster, `sf` object or
  [`terra::ext()`](https://rspatial.github.io/terra/reference/ext.html)
  in degrees, or four numbers in degrees by name (`xmin`, `xmax`,
  `ymin`, `ymax`). Numbers without names are read in the order
  `c(xmin, ymin, xmax, ymax)`, which differs from the other functions of
  preENM, with a warning.

- res:

  Output resolution in degrees (default 30 arc-seconds).

## Value

A named character vector with the paths of the `mean` and `max` layers.

## Details

**Method.** The file is in the Mollweide projection, in which cells of
longitude and latitude are slanted, the more the farther they lie from
Greenwich. The file is therefore read at a dense grid of points in
degrees, at most half a cell (50 m) apart, and the points inside each
output cell are summarised (preENM's implementation of a zonal mean and
maximum). The mean differs a little from the exact share of the area,
because a 100 m cell that lies across an edge is counted by its points
(in six regions tested with the file of 2030 the median difference was 4
to 7%, without a bias). Before preENM 2.95.0 the summary of GDAL was
used, which reads a rectangle between two corners of the cell: in
Siberia, eastern Asia and South America it reached beside the cell, and
in North America and Australia it left out part of it. Layers built then
are built again.

**Limits.** Only the built-up surface makes sense here: other products
of the Global Human Settlement Layer hold people per cell (GHS-POP) or
class codes (GHS-SMOD), whose mean is not a density of buildings, and
are refused. The values are per cell of the file, so take the file of
100 m cells: with another cell size the limits of
[`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md)
do not apply, and a warning says so.

## References

Pesaresi, M., Politis, P. (2023) GHS-BUILT-S R2023A - GHS built-up
surface grid, derived from Sentinel2 composite and Landsat,
multitemporal (1975-2030). European Commission, Joint Research Centre
(JRC).
[doi:10.2905/9F06F36F-4B11-47EC-ABB0-4F8B7B1D72EA](https://doi.org/10.2905/9F06F36F-4B11-47EC-ABB0-4F8B7B1D72EA)

## Examples

``` r
if (FALSE) { # \dontrun{
ghs <- aggregate_ghs("GHS_BUILT_S_E2030_GLOBE_R2023A_54009_100_V1_0.tif",
                     "data", extent = c(xmin = -25, xmax = 45,
                                        ymin = 35, ymax = 72))
lay <- filter_layers(ghs_mean = ghs[["mean"]], ghs_max = ghs[["max"]])
} # }
```
