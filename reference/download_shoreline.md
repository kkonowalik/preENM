# Download a detailed shoreline (GSHHG land polygons)

Downloads the Global Self-consistent, Hierarchical, High-resolution
Geography (GSHHG) shoreline v2.3.7 (about 150 MB, once) and unzips the
land polygons (level 1) at the chosen resolution. The result is the
`land` layer of
[`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md)
for the `at_sea` test. Any other land polygon file (e.g. OpenStreetMap
land polygons) works too.

## Usage

``` r
download_shoreline(path, resolution = c("h", "f", "i", "l", "c"), urls = NULL)
```

## Arguments

- path:

  Folder for the download (re-used next time).

- resolution:

  `"h"` high (~200 m, default), `"f"` full, `"i"` intermediate, `"l"`
  low or `"c"` crude.

- urls:

  Download addresses tried in turn; by default that of the authors and a
  copy in the Internet Archive.

## Value

The path of the land-polygon shapefile.

## References

Wessel, P., Smith, W.H.F. (1996) A global, self-consistent,
hierarchical, high-resolution shoreline database. *Journal of
Geophysical Research* 101, 8741-8743.

## Examples

``` r
if (FALSE) { # \dontrun{
land <- download_shoreline("data/coast")
lay <- filter_layers(land = land)
} # }
```
