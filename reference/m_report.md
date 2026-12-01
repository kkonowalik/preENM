# Report of an accessible area (M)

Areas of the automatic M, of what the expert additions contribute (area
outside the automatic M) and of the final M, with the share of records
inside. Areas include the sea unless `land` was used; give a `raster`
(any predictor, which is `NA` over the sea) to also get the land area.

## Usage

``` r
m_report(m, raster = NULL, env = NULL)
```

## Arguments

- m:

  An `m_area` object from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).

- raster:

  Optional raster; adds the area of its non-`NA` cells.

- env:

  Optional predictor layers: adds, as attribute `"availability"`, how
  evenly M offers the records' conditions of each predictor
  ([`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)).

## Value

A data.frame with one row per part.

## Examples

``` r
sim <- simulate_enm_data(seed = 1, n_presence = 150)
m <- delimit_m(sim$presence, link_km = 120, thin_km = 5)
m_report(m, raster = sim$env)
#>              part area_km2 land_area_km2 records_inside_pct
#> 1       automatic   390427        380084                100
#> 2 added_by_expert        0             0                 NA
#> 3               M   390427        380084                100
```
