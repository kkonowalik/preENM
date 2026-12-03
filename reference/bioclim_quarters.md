# Where do the quarter-selected bioclimatic variables switch quarters?

A check before modelling for bio8, bio9, bio18 and bio19 (and, given
monthly PET, the four ENVIREM variables PET of the wettest, driest,
warmest and coldest quarter): for every cell, which quarter the variable
uses, by how much that quarter won, and how often and how far
neighbouring cells disagree. Where two quarters are nearly equally wet
or warm, neighbouring cells pick different ones and the variable jumps
along a line without climatic meaning (Booth 2022). This function turns
those jumps into numbers for your own area, so that you can decide
whether the four variables are safe there, as Booth advises doing by
eye.

## Usage

``` r
bioclim_quarters(
  tmean,
  prec,
  indices = NULL,
  pet = NULL,
  regions = NULL,
  region_col = NULL,
  n_sample = 1e+05,
  tie_margin = 0.1,
  seed = 1,
  path = NULL,
  prefix = "",
  overwrite = FALSE
)
```

## Arguments

- tmean, prec:

  Monthly mean temperature and precipitation: 12-layer
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s
  (January to December) or 12 file paths each, on the same grid. Without
  monthly mean temperature use `(tmax + tmin) / 2`. Values are used in
  their own units.

- indices:

  Which variables: any of `"bio8"`, `"bio9"`, `"bio18"`, `"bio19"`,
  `"pet_wettest_quarter"`, `"pet_driest_quarter"`,
  `"pet_warmest_quarter"` and `"pet_coldest_quarter"`. Default: the four
  bioclimatic variables, and the four PET variables when `pet` is given.

- pet:

  Optional monthly potential evapotranspiration (12 layers or files, mm
  per month), e.g. the monthly PET of ENVIREM, for the PET variables.

- regions:

  Optional regions for separate summaries: polygons (`sf`,
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  or a path) with names in `region_col`, or a list of tile breaks, e.g.
  `list(x = c(-30, 5, 30), y = c(30, 60, 90))`, as in
  [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md).

- region_col:

  Column with the region names (default: the first text column).

- n_sample:

  Number of cells whose neighbours are compared; all cells when the
  raster has no more.

- tie_margin:

  Relative margin below which a cell is a near tie.

- seed:

  Seed of the sample (`NULL` for none).

- path:

  Optional folder: the rasters of selected quarters and margins are
  written there as `<prefix>quarter_<index>.tif` and
  `<prefix>margin_<index>.tif` (recommended for large areas).

- prefix:

  File name prefix.

- overwrite:

  Overwrite existing files.

## Value

An object of class `bioclim_quarters`: a list with `quarter` (a
categorical
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html),
one layer per index, values 1-12 = first month of the selected quarter,
labelled by the months), `margin` (margin in the units of the selecting
quantity), `relative_margin` (0-1), `value` (the variable itself),
`summary` (one row per index and region: `cells` sampled, `pairs_rook`,
`switch_rook` and `switch_queen` (shares of neighbour pairs that
switch), `boundary` (share of cells on a boundary), `near_tie` (share of
near ties), `shift_median` (months), `jump_median` and `jump_q90` across
switches, `same_median` (median jump between neighbours on the same
quarter), `jump_ratio` (`jump_median / same_median`) and `grade`),
`shifts` (rook pairs that switch, by shift in months, with counts and
shares), `jumps` (one row per switching rook pair: index, region, shift
and jump), `quarter_shares` (sampled cells per selected quarter) and
`settings`.

## Details

**What is computed.** Quarters are any three consecutive months, also
across the year's end, as in WorldClim; a quarter is named by its months
(e.g. `"JJA"`) and numbered by its first month (1-12). Each variable
selects a quarter by one quantity and summarises another over it:

|                       |                          |                     |
|-----------------------|--------------------------|---------------------|
| Index                 | Selects the quarter by   | Summarises          |
| `bio8`                | highest precipitation    | mean temperature    |
| `bio9`                | lowest precipitation     | mean temperature    |
| `bio18`               | highest mean temperature | precipitation (sum) |
| `bio19`               | lowest mean temperature  | precipitation (sum) |
| `pet_wettest_quarter` | highest precipitation    | mean monthly PET    |
| `pet_driest_quarter`  | lowest precipitation     | mean monthly PET    |
| `pet_warmest_quarter` | highest mean temperature | mean monthly PET    |
| `pet_coldest_quarter` | lowest mean temperature  | mean monthly PET    |

The PET variables are ENVIREM's `PETWettestQuarter`, `PETDriestQuarter`,
`PETWarmestQuarter` and `PETColdestQuarter` (Title & Bemmels 2018). They
select by one quantity and report another that responds to temperature
and radiation rather than rain, so a switch caused by a small difference
in rain can make a large jump in PET.

The **margin** of a cell is how far the selected quarter leads the best
quarter that does not overlap it (whose first month is at least three
months away), in the units of the selecting quantity (mm for
precipitation, degrees for temperature). Overlapping quarters are left
out because they always come close to the winner; the competitor that
matters is another season. The **relative margin** divides it by the
range of the 12 quarters: 0 is an exact tie between two seasons, 1 a
clear single season. A cell is a **near tie** when its relative margin
is below `tie_margin` (0.1 by default: preENM default, not from the
literature); there the quarter may switch with another climate product,
period or calculation scheme (Merkenschlager et al. 2023; Bede-Fazekas &
Somodi 2024).

Neighbours are compared in a sample of cells (all cells if the raster
has at most `n_sample`): for each sampled cell its 4 (rook) or 8 (queen)
neighbours with values. A pair **switches** when the two cells use
different quarters; its **shift** is the distance between the two
quarters on the annual circle, 1 to 6 months; its **jump** is the
absolute difference of the variable between the two cells. The jumps are
compared with those between neighbours that use the same quarter, which
reflect the ordinary gradient of the climate. A cell is on a
**boundary** when one of its queen neighbours uses another quarter.

**Status and limits.** The measurements (selected quarter, margin, share
of switching neighbours, shift and jump) are a preENM method; the
problem they measure is established (Booth 2022), and its dependence on
the calculation scheme, the data set and the period is documented by
Merkenschlager et al. (2023) and Bede-Fazekas & Somodi (2020, 2024). The
shares depend on the resolution: finer grids have more cells between two
seasons, so fewer of their pairs switch but the jumps stay as large.
They describe one climate product and period; run it for each product
and period you use, cut to your M (e.g. with
[`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md))
or with M among `regions`. Ties take the first quarter, as in WorldClim.
The grading of the boundary share (none, below 0.1%, below 1%, below 5%,
above) is a preENM default, not from the literature. To test it, vary
`tie_margin`, the climate product and the period, and compare the maps
of
[`plot_bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/plot_bioclim_quarters.md)
with those of the variables themselves.

The smooth substitutes of
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
(`temp_wet_weighted`, `temp_dry_weighted`, `prec_warm_weighted`,
`prec_cold_weighted`, and `pet_wet_weighted` to `pet_cold_weighted` for
the PET variables) choose no quarter and cannot switch.

## References

Bede-Fazekas, A., Somodi, I. (2020) The way bioclimatic variables are
calculated has impact on potential distribution models. *Methods in
Ecology and Evolution* 11, 1559-1570.
[doi:10.1111/2041-210X.13488](https://doi.org/10.1111/2041-210X.13488)

Bede-Fazekas, A., Somodi, I. (2024) Precipitation and temperature
timings underlying bioclimatic variables rearrange under climate change
globally. *Global Change Biology* 30, e17496.
[doi:10.1111/gcb.17496](https://doi.org/10.1111/gcb.17496)

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

Merkenschlager, C., Bangelesa, F., Paeth, H., Hertig, E. (2023) Blessing
and curse of bioclimatic variables: a comparison of different
calculation schemes and datasets for species distribution modeling
within the extended Mediterranean area. *Ecology and Evolution* 13,
e10553. [doi:10.1002/ece3.10553](https://doi.org/10.1002/ece3.10553)

Title, P.O., Bemmels, J.B. (2018) ENVIREM: an expanded set of
bioclimatic and topographic variables increases flexibility and improves
performance of ecological niche modeling. *Ecography* 41, 291-307.
[doi:10.1111/ecog.02880](https://doi.org/10.1111/ecog.02880)

## See also

[`plot_bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/plot_bioclim_quarters.md);
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
for the variables and their smooth substitutes.

## Examples

``` r
# two rainy seasons, spring and late summer, whose sizes change from
# west to east: the wettest quarter switches in the middle
r <- terra::rast(nrows = 20, ncols = 30, xmin = 0, xmax = 12, ymin = 40,
                 ymax = 48, nlyrs = 12)
x <- terra::init(r[[1]], "x") / 12
y <- terra::init(r[[1]], "y")
season <- sin((1:12 - 4) / 12 * 2 * pi)
tmean <- terra::rast(lapply(1:12, function(m) 29 - 1.5 * (y - 40) +
                              11 * season[m]))
spring <- exp(-((1:12 - 3)^2) / 2)
summer <- exp(-((1:12 - 8)^2) / 2)
prec <- terra::rast(lapply(1:12, function(m) {
  20 + 90 * (1 - x) * spring[m] + 90 * x * summer[m]
}))
bq <- bioclim_quarters(tmean, prec)
bq
#> Quarters selected by bio8, bio9, bio18, bio19: 600 cells (all)
#> 
#> IN SHORT
#> - bio8: 7% of the cells lie on a boundary where the quarter changes
#>   (widespread); 2% of neighbouring pairs use different quarters, most often
#>   5 months apart. Across a boundary the value jumps by a median of 14, 23
#>   times the step between neighbours on the same quarter. 7% of the cells
#>   are near ties. Check the map of bio8 there, or use temp_wet_weighted,
#>   which chooses no quarter.
#> - bio9: 13% of the cells lie on a boundary where the quarter changes
#>   (widespread); 3% of neighbouring pairs use different quarters, most often
#>   1 month apart. Across a boundary the value jumps by a median of 2.5, 4.2
#>   times the step between neighbours on the same quarter. 23% of the cells
#>   are near ties. Check the map of bio9 there, or use temp_dry_weighted,
#>   which chooses no quarter.
#> - bio18: no neighbouring cells in the sample use different quarters, so the
#>   variable does not jump here.
#> - bio19: no neighbouring cells in the sample use different quarters, so the
#>   variable does not jump here.
#> 
#>  index cells boundary switch_rook near_tie shift_median jump_median same_median
#>   bio8   600       7%          2%       7%            5          14         0.6
#>   bio9   600      13%          3%      23%            1         2.5         0.6
#>  bio18   600       0%          0%       0%           NA          NA         5.2
#>  bio19   600       0%          0%       0%           NA          NA         2.2
#>  jump_ratio      grade
#>          23 widespread
#>         4.2 widespread
#>          NA       none
#>          NA       none
#> 
#> boundary = share of cells with a queen neighbour on another quarter;
#> switch_rook = share of neighbour pairs (4 neighbours) on different quarters
#> (8 neighbours: switch_queen in $summary); near_tie = relative margin below
#> 0.1 (the best non-overlapping quarter within that share of the range of the
#> 12 quarters); shift_median = months between the quarters of switching pairs
#> (1-6); jump = absolute difference of the variable across a switch, in its
#> units; same_median = the same between neighbours on the same quarter;
#> jump_ratio = jump_median / same_median. Grades of the boundary share: none,
#> negligible (below 0.1%), local (below 1%), noticeable (below 5%),
#> widespread: preENM defaults, not from the literature. Shares depend on the
#> resolution; see ?bioclim_quarters.
plot_bioclim_quarters(bq, "bio8")
```
