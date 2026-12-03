# Derived climate variables from monthly climatologies

Computes ecologically meaningful variables that standard bioclimatic
variables lack, from the 12 monthly means of maximum, minimum and mean
temperature and monthly precipitation, e.g. CHELSA or WorldClim
climatologies (see
[`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md)).
They were chosen for plants with different photosynthetic pathways
(C3/C4: water deficit, evaporative demand, heat, and whether rain falls
in the warm season), but are useful for any water- or heat-limited
species.

## Usage

``` r
climate_indices(
  tmax,
  tmin,
  prec,
  tmean = NULL,
  indices = "all",
  heat_threshold = 30,
  gdd_base = 5,
  frost_threshold = 0,
  tdew_offset = 0,
  temp_units = c("auto", "C", "K", "K10"),
  path = NULL,
  prefix = "",
  overwrite = FALSE
)
```

## Arguments

- tmax, tmin, prec:

  Monthly maximum and minimum temperature and precipitation: 12-layer
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)s
  (January to December) or 12 file paths (e.g. from
  [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md)).

- tmean:

  Monthly mean temperature; default `(tmax + tmin) / 2`.

- indices:

  Which indices to compute: names of indices or of groups of them (see
  [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md)),
  or `"all"` (default: every unflagged index from monthly data; a group
  brings its unflagged members, flagged ones are computed only by name).

- heat_threshold:

  Temperature (degC) above which `heat_stress` sums.

- gdd_base:

  Base temperature (degC) of `gdd`, `lgp`, `ra_gs` and the day-length
  indices of the growing season: 5 suits temperate plants; use 0 for
  arctic-alpine plants or about 10 for thermophilous plants and many
  insects.

- frost_threshold:

  Temperature (degC) below which `cold_stress` sums and `frost_months`
  counts.

- tdew_offset:

  Dew point below Tmin (degC) for `vpd`.

- temp_units:

  `"auto"`, `"C"`, `"K"` or `"K10"` (Kelvin x 10).

- path:

  Optional folder: each index is written to `<prefix><index>.tif`
  (recommended for large areas).

- prefix:

  File name prefix, e.g. `"CHELSA_MPI-ESM1-2-HR_ssp370_"`.

- overwrite:

  Overwrite existing files; otherwise existing files are kept and read
  (so interrupted runs continue).

## Value

A
[terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
with one layer per index.

## Details

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| Index | Group | Meaning | Unit | Useful for | Source |
| `vpd` | `water` | mean vapour pressure deficit (dew point from Tmin) | kPa | dryness of the air: stomatal closure and transpiration of plants, desiccation of amphibians, snails and insects | Allen et al. 1998; Grossiord et al. 2020 |
| `pet` | `water` | potential evapotranspiration (Hargreaves-Samani) | mm/year | evaporative demand and available energy; plant productivity and species richness | Hargreaves & Samani 1985; Allen et al. 1998 |
| `cmd` | `water` | climatic moisture deficit: sum of monthly PET - P where positive | mm/year | drought not met by rain: forest-steppe limits, drought-sensitive trees, C3 versus C4 grasses | Stephenson 1990; Wang et al. 2012 |
| `aridity` | `water` | aridity index P / PET (\< 0.05 hyper-arid, \> 0.65 humid) | \- | the humid-arid gradient: biome limits, dryland and desert taxa | UNEP 1992 |
| `heat_stress` | `heat` | sum over months of Tmax above `heat_threshold` | degC x months | exposure to hot months: upper thermal limits of alpine and boreal taxa and of ectotherms; C4 advantage | this package; Ehleringer et al. 1997 |
| `prec_warm_share` | `season` | share of the annual precipitation that falls in the warmest quarter (bio18 / bio12; the summer rain index) | 0-1 | rain in the warm season: C4 versus C3 grasses, monsoon versus Mediterranean taxa | Teeri & Stowe 1976; Paruelo & Lauenroth 1996 |
| `heat_rain_sync` | `season` | heat-rain synchrony: 1 = the warmest and the wettest month coincide, 0 = six months apart | 0-1 | whether water arrives when it is warm: summer-rain versus winter-rain floras, C3/C4 balance | this package; Paruelo & Lauenroth 1996 |
| `gdd` | `heat` | growing degree days: monthly Tmean above `gdd_base` x days | degC x days | heat sum for growth and development: cold range limits of plants, number of insect generations | Woodward 1987; Prentice et al. 1992 |
| `cold_stress` | `cold` | sum over months of Tmin below `frost_threshold` | degC x months | winter severity: frost-sensitive plants, survival of overwintering stages | Woodward 1987; Sakai & Larcher 1987 |
| `frost_months` | `cold` | number of months with Tmin below `frost_threshold` | months | duration of frost: evergreen versus deciduous plants, length of dormancy or hibernation | Woodward 1987; Sakai & Larcher 1987 |
| `continentality` | `heat` | Tmean of the warmest month - that of the coldest | degC | annual temperature amplitude: oceanic versus continental species | Rivas-Martinez et al. 2011 |
| `dry_months` | `water` | months with P \< 2 x Tmean (the dry season of Walter-Lieth diagrams) | months | length of the dry season: Mediterranean and savanna taxa, drought-deciduous plants | Bagnouls & Gaussen 1953; Walter & Lieth 1960 |
| `lgp` | `season` | length of the growing period: months with Tmean \>= `gdd_base` and P \>= PET / 2 | months | time when both warmth and water allow growth: crops and their wild relatives, annual plants | FAO 1978 |
| `emberger` | `water` | Emberger's pluviothermic quotient 2000 P / (M^2 - m^2), M and m in Kelvin | \- | Mediterranean bioclimatic stages (arid to humid); lower = drier | Emberger 1955; Daget 1977 |
| `ellenberg` | `water` | Ellenberg's quotient: Tmean of the warmest month / annual P x 1000 | degC/mm x 1000 | humidity gradient of temperate forests: beech dominates below about 30, oaks above | Ellenberg 1963; Fang & Lechowicz 2006 |
| `kira_warmth` | `heat` | Kira's warmth index WI = sum of (Tmean - 5) over months with Tmean \> 5 degC | degC x months | vegetation zones of East Asia (evergreen broad-leaved forest between 85 and 180) | Kira 1945; Kira 1991 |
| `kira_coldness` | `cold` | Kira's coldness index CI = -(sum of (5 - Tmean)) over months with Tmean \< 5 degC: zero or negative, as defined by Kira | degC x months | cold limit of evergreen broad-leaved trees in East Asia (about -10) | Kira 1945; Kira 1991 |
| `ra` | `light` | mean extraterrestrial radiation over the year (latitude only) | MJ m-2 day-1 | light at the top of the atmosphere; in a model a smooth stand-in for latitude | Allen et al. 1998 |
| `ra_gs` | `light` | extraterrestrial radiation received in the months with Tmean \>= `gdd_base` | MJ m-2 | light available while it is warm enough to grow: productivity at high latitudes and elevations | this package; Allen et al. 1998 |
| `daylength_start` | `light` | day length in the middle of the month in which the growing season starts | hours | photoperiod at the onset of growth: bud burst, flowering of long-day plants, end of diapause | Koerner & Basler 2010; Way & Montgomery 2015 |
| `daylength_end` | `light` | day length in the middle of the month in which the growing season ends | hours | photoperiod at the end of the season: growth cessation and bud set of trees, start of diapause | Bradshaw & Holzapfel 2007; Way & Montgomery 2015 |
| `daylength_gs` | `light` | mean day length of the months with Tmean \>= `gdd_base` | hours | photoperiod during growth: long-day versus short-day plants, daily activity time of diurnal animals | Saikkonen et al. 2012 |
| `daylight_gs` | `light` | hours of daylight in the months with Tmean \>= `gdd_base` | hours | time for photosynthesis or foraging in the season: a short northern summer with long days against a long southern one | this package; Saikkonen et al. 2012 |
| `daylength_max` | `light` | day length on the summer solstice (latitude only; 24 = midnight sun) | hours | the longest day: species that need a critical day length to flower or to breed; like `ra` a stand-in for latitude | Allen et al. 1998; Bradshaw & Holzapfel 2007 |
| `days_to_solstice` | `light` | days from the start of the growing season to the summer solstice (negative = it starts later) | days | share of the season on lengthening days: phenological timing, species whose flowering is triggered before the solstice | this package; Koerner & Basler 2010 |

All are computed by default; choose some by name or by group with
[`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md),
e.g. `indices = climate_index_names("water")` or
`indices = c("cold", "gdd")`. "Useful for" gives examples of the
questions an index was made for or is commonly used in, not a limit on
its use; "Source" gives the origin of the index or of its ecological use
(see the references), and "this package" marks definitions that are
ours. Kira's indices always use 5 degC, whereas `gdd` uses `gdd_base`
and counts days; `continentality` uses mean, not extreme, temperatures,
unlike bio7. `ra` and `daylength_max` depend on latitude alone: in a
model they act as a smooth stand-in for latitude, so use them only with
that in mind. The other light indices combine latitude with the
temperature season, so they differ between a mountain and its foreland
and change with the climate of another period.

**Formulas.** Saturation vapour pressure \\e_s(T) = 0.6108 \exp(17.27 T
/ (T + 237.3))\\ (kPa); monthly VPD \\= (e_s(T\_{max}) +
e_s(T\_{min}))/2 - e_s(T\_{min} - d)\\ with `tdew_offset` \\d\\ (FAO-56
suggests 2-3 degC in arid climates), and the annual mean of the 12
months. PET per month \\= 0.0023 \times 0.408 R_a (T\_{mean} + 17.8)
\sqrt{T\_{max} - T\_{min}}\\ (mm/day, with extraterrestrial radiation
\\R_a\\ in MJ m-2 day-1 from latitude and the mid-month day, FAO-56 eq.
21; 0.408 converts it to mm of evaporation) times the days of the month,
never below 0. The quarters for `prec_warm_share` are any three
consecutive months, also across the year's end (e.g. December-February),
the warmest by mean temperature, as for bioclim variables:
`prec_warm_share` equals bio18 / bio12, so do not use it together with
both. Ties in `heat_rain_sync` take the first month. In `emberger`, M is
the mean maximum temperature of the warmest month and m the mean minimum
of the coldest, P the annual precipitation. `gdd`, `lgp`,
`frost_months`, `cold_stress` and `dry_months` are computed from monthly
means, so they are approximations of the daily quantities: days above
the base within a month whose mean is below it (or frosts in a month
whose mean minimum is above the threshold) are not counted. The growing
season of `daylength_start` starts in the first month with Tmean at or
above `gdd_base`, counting from the coldest month (which is itself the
start where every month is warm enough); cells without such a month get
`NA`. Day length is \\24 \omega_s / \pi\\ with the sunset hour angle
\\\omega_s\\ of FAO-56 (eq. 25 and 34). The season ends in the last
month at or above `gdd_base` before the coldest month (`daylength_end`).
`daylength_gs` is the mean of the mid-month day lengths of the months at
or above `gdd_base`, weighted by their days (`NA` without such a month),
and `daylight_gs` their sum over those days (0 without such a month).
For `days_to_solstice` the start of the season is placed between two
mid-month days by linear interpolation of the monthly mean temperatures
(where every month is warm enough it is the middle of the coldest
month); the solstice is day 172 north and day 355 south of the equator,
and the result lies between -182 and 182. With monthly means it is
accurate to about one or two weeks. Several indices are strongly
correlated with each other and with bioclim variables (e.g. `gdd` with
bio1, `ellenberg` and `emberger` with `aridity`); let
[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
choose among them.

**Bioclimatic variables and smooth substitutes.** bio1 to bio19 follow
the WorldClim definitions (quarters are any three consecutive months;
bio4 is 100 x the SD of the monthly means, bio15 is 100 x SD(P) / (1 +
mean P), eq. 16 of O'Donnell & Ignizio 2012, which equals the CV of P +
1), so they match the other indices in grid and period. bio8, bio9,
bio18, bio19, `prec_warm_share` and `heat_rain_sync` are flagged (see
[`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md);
Booth 2022) and computed only when asked by name. `temp_wet_weighted`
and `temp_dry_weighted` are the mean temperature weighted by monthly
precipitation and by dryness (max(P) - P); `prec_warm_weighted` and
`prec_cold_weighted` are 3 x the mean precipitation weighted by warmth
(T - min(T)) and coldness (max(T) - T), in mm per quarter. Without a
season (equal weights of 0) they fall back to the plain mean.
`temp_wet_weighted` is the quantity called precipitation-weighted
temperature (PWT) in ice-core and isotope climatology (Persson et al.
2011; Bronnimann et al. 2013). `pet_wet_weighted`, `pet_dry_weighted`,
`pet_warm_weighted` and `pet_cold_weighted` weight the monthly PET in
the same four ways (mean monthly PET, mm per month): smooth counterparts
of ENVIREM's `PETWettestQuarter`, `PETDriestQuarter`,
`PETWarmestQuarter` and `PETColdestQuarter` (Title & Bemmels 2018),
which select a quarter and share the problem of bio8 to bio19 (see
[`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md)).
ENVIREM also offers versions of `continentality`, `emberger`, `gdd`,
`aridity` and `pet`.

**The weighted indices are annual means plus one synchrony term.** With
\\\bar T\\ and \\\bar P\\ the means of the 12 monthly values and \\C\\
their covariance over the 12 months (divisor 12), exactly:
`temp_wet_weighted` \\= \bar T + C / \mathrm{mean}(P)\\;
`temp_dry_weighted` \\= \bar T - C / \mathrm{mean}(\max P - P)\\;
`prec_warm_weighted` / 3 \\= \bar P + C / \mathrm{mean}(T - \min T)\\;
`prec_cold_weighted` / 3 \\= \bar P - C / \mathrm{mean}(\max T - T)\\.
They are therefore highly correlated with bio1 (the first two) or bio12
(the last two): above 0.9 in simulated climates, so
[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
rarely keeps one together with bio1 or bio12. The **departures**
`temp_wet_departure`, `temp_dry_departure`, `prec_warm_departure` and
`prec_cold_departure` subtract the annual mean (\\\bar T\\, or 3 \\\bar
P\\ = bio12 / 4) and keep only the synchrony term: positive when the wet
months are the warm ones (and negative for the dry and cold forms). Use
them when bio1 or bio12 is also among the candidates; the absolute forms
are easier to read on their own. The precipitation departures are in mm
per quarter, so their size grows with the amount of rain: uncorrelated
with bio12, but larger where it rains more. The identities and the
correlations come from this package; the construction of the departures
is ours.

**Two measures of synchrony.** `temp_prec_corr` is the Pearson
correlation of the 12 monthly temperatures with the 12 monthly
precipitation sums; it standardises away the amplitudes of both cycles
(cf. Madden & Williams 1978 and Huang & van den Dool 1993 for the
correlation of monthly anomalies, a related statistic).
`temp_prec_angle` treats the months as directions 30 degrees apart, sums
the monthly temperatures and the monthly precipitation as vectors
(Markham 1970) and returns the cosine of the angle between the two
resultants: +1 when the rain peaks with the heat, -1 when the peaks are
six months apart. It measures timing only: the difference in phase of
the annual (first harmonic) cycles, bounded, without ties, and
unaffected by a second rainy season of equal size. Amplitude is carried
by the departures: for two sinusoidal cycles \\C = A_T A_P
\cos(\Delta\phi) / 2\\. A cycle without amplitude has no direction, and
then `temp_prec_angle` is 0.

**Former names.** Until version 2.56 these indices were called `t_wet`,
`t_dry`, `p_warm`, `p_cold`, `tp_correlation`, `sri` and
`synchronicity`. The old names are still accepted in `indices` (and in
`groups` and `drop` of
[`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md)),
with a message naming the new ones; the layers are returned under the
new names.

**Approximations.** `vpd` uses monthly mean Tmax and Tmin with Tmin
(minus `tdew_offset`) as the dew point: a climatological approximation,
not the monthly mean of daily VPD, and no humidity data enter it. `pet`
(Hargreaves & Samani 1985) is an empirical, temperature-based estimate
without humidity, wind or measured radiation; it, `cmd` and `aridity`
are not equivalent to FAO Penman-Monteith values.

**Units.** Temperatures must be in degC and precipitation in mm per
month. CHELSA V2.1 stores temperature as K x 10 with a scale (0.1) and
offset (-273.15) in the files, which terra applies when reading, so the
values are already in degC: do **not** divide them by 10.
`temp_units = "auto"` checks the values and converts Kelvin (or K x 10
read without the scale) and stops if they look divided by 10 by mistake.

Run it on files already cut to your region (e.g. with
[`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md),
which keeps CHELSA's values exact), in their own longitude/latitude
grid, and project the results afterwards if needed: projecting 7 results
is faster than projecting 48 monthly layers, and the indices are
computed on unsmoothed values. Any CRS works; latitude is computed for
each cell.

## References

Allen, R.G., Pereira, L.S., Raes, D., Smith, M. (1998) Crop
evapotranspiration. FAO Irrigation and Drainage Paper 56.

Bagnouls, F., Gaussen, H. (1953) Saison seche et indice xerothermique.
*Bulletin de la Societe d'Histoire Naturelle de Toulouse* 88, 193-239.

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

Bronnimann, S., Mariani, I., Schwikowski, M., Auchmann, R., Eichler, A.
(2013) Simulating the temperature and precipitation signal in an Alpine
ice core. *Climate of the Past* 9, 2013-2022.
[doi:10.5194/cp-9-2013-2013](https://doi.org/10.5194/cp-9-2013-2013)

Bradshaw, W.E., Holzapfel, C.M. (2007) Evolution of animal
photoperiodism. *Annual Review of Ecology, Evolution, and Systematics*
38, 1-25.

Busby, J.R. (1991) BIOCLIM - a bioclimate analysis and prediction
system. *Plant Protection Quarterly* 6, 8-9.

Daget, P. (1977) Le bioclimat mediterraneen: analyse des formes
climatiques par le systeme d'Emberger. *Vegetatio* 34, 87-103.

Ehleringer, J.R., Cerling, T.E., Helliker, B.R. (1997) C4
photosynthesis, atmospheric CO2, and climate. *Oecologia* 112, 285-299.

Ellenberg, H. (1963) Vegetation Mitteleuropas mit den Alpen. Ulmer,
Stuttgart.

Emberger, L. (1955) A biogeographic classification of climates. *Recueil
des Travaux des Laboratoires de Botanique, Geologie et Zoologie de la
Faculte des Sciences de l'Universite de Montpellier, Serie Botanique* 7,
3-43.

Fang, J., Lechowicz, M.J. (2006) Climatic limits for the present
distribution of beech (Fagus L.) species in the world. *Journal of
Biogeography* 33, 1804-1819.

FAO (1978) Report on the agro-ecological zones project. World Soil
Resources Report 48.

Grossiord, C. et al. (2020) Plant responses to rising vapor pressure
deficit. *New Phytologist* 226, 1550-1566.

Hargreaves, G.H., Samani, Z.A. (1985) Reference crop evapotranspiration
from temperature. *Applied Engineering in Agriculture* 1, 96-99.

Hijmans, R.J., Cameron, S.E., Parra, J.L., Jones, P.G., Jarvis, A.
(2005) Very high resolution interpolated climate surfaces for global
land areas. *International Journal of Climatology* 25, 1965-1978.
[doi:10.1002/joc.1276](https://doi.org/10.1002/joc.1276)

Huang, J., van den Dool, H.M. (1993) Monthly precipitation-temperature
relations and temperature prediction over the United States. *Journal of
Climate* 6, 1111-1132.
[doi:10.1175/1520-0442(1993)006\<1111:MPTRAT\>2.0.CO;2](https://doi.org/10.1175/1520-0442%281993%29006%3C1111%3AMPTRAT%3E2.0.CO%3B2)

Karger, D.N. et al. (2017) Climatologies at high resolution for the
earth's land surface areas. *Scientific Data* 4, 170122.

Kira, T. (1945) A new classification of climate in eastern Asia as the
basis for agricultural geography. Horticultural Institute, Kyoto
University.

Kira, T. (1991) Forest ecosystems of East and Southeast Asia in a global
perspective. *Ecological Research* 6, 185-200.

Koerner, C., Basler, D. (2010) Phenology under global warming. *Science*
327, 1461-1462.

O'Donnell, M.S., Ignizio, D.A. (2012) Bioclimatic predictors for
supporting ecological applications in the conterminous United States.
U.S. Geological Survey Data Series 691.
[doi:10.3133/ds691](https://doi.org/10.3133/ds691)

Madden, R.A., Williams, J. (1978) The correlation between temperature
and precipitation in the United States and Europe. *Monthly Weather
Review* 106, 142-147.
[doi:10.1175/1520-0493(1978)106\<0142:TCBTAP\>2.0.CO;2](https://doi.org/10.1175/1520-0493%281978%29106%3C0142%3ATCBTAP%3E2.0.CO%3B2)

Markham, C.G. (1970) Seasonality of precipitation in the United States.
*Annals of the Association of American Geographers* 60, 593-597.
[doi:10.1111/j.1467-8306.1970.tb00743.x](https://doi.org/10.1111/j.1467-8306.1970.tb00743.x)

Paruelo, J.M., Lauenroth, W.K. (1996) Relative abundance of plant
functional types in grasslands and shrublands of North America.
*Ecological Applications* 6, 1212-1224.

Persson, A., Langen, P.L., Ditlevsen, P., Vinther, B.M. (2011) The
influence of precipitation weighting on interannual variability of
stable water isotopes in Greenland. *Journal of Geophysical Research*
116, D20120.
[doi:10.1029/2010JD015517](https://doi.org/10.1029/2010JD015517)

Prentice, I.C. et al. (1992) A global biome model based on plant
physiology and dominance, soil properties and climate. *Journal of
Biogeography* 19, 117-134.

Rivas-Martinez, S., Rivas Saenz, S., Penas, A. (2011) Worldwide
bioclimatic classification system. *Global Geobotany* 1, 1-634.

Saikkonen, K. et al. (2012) Climate change-driven species' range shifts
filtered by photoperiodism. *Nature Climate Change* 2, 239-242.

Sakai, A., Larcher, W. (1987) Frost survival of plants. Springer,
Berlin.

Stephenson, N.L. (1990) Climatic control of vegetation distribution: the
role of the water balance. *American Naturalist* 135, 649-670.

Teeri, J.A., Stowe, L.G. (1976) Climatic patterns and the distribution
of C4 grasses in North America. *Oecologia* 23, 1-12.

UNEP (1992) World atlas of desertification. Edward Arnold, London.

Title, P.O., Bemmels, J.B. (2018) ENVIREM: an expanded set of
bioclimatic and topographic variables increases flexibility and improves
performance of ecological niche modeling. *Ecography* 41, 291-307.
[doi:10.1111/ecog.02880](https://doi.org/10.1111/ecog.02880)

Walter, H., Lieth, H. (1960) Klimadiagramm-Weltatlas. Fischer, Jena.

Wang, T., Hamann, A., Spittlehouse, D.L., Murdock, T.Q. (2012)
ClimateWNA: high-resolution spatial climate data for western North
America. *Journal of Applied Meteorology and Climatology* 51, 16-29.

Way, D.A., Montgomery, R.A. (2015) Photoperiod constraints on tree
phenology, performance and migration in a warming world. *Plant, Cell
and Environment* 38, 1725-1736.

Woodward, F.I. (1987) Climate and plant distribution. Cambridge
University Press.

## Examples

``` r
# a small synthetic grid: warm wet summers in the south, dry in the north
r <- terra::rast(nrows = 10, ncols = 10, xmin = 0, xmax = 10, ymin = 30,
                 ymax = 40, nlyrs = 12)
season <- sin((1:12 - 4) / 12 * 2 * pi)       # warmest in July
lat <- terra::init(r[[1]], "y")
tmax <- terra::rast(lapply(1:12, function(m) 45 - lat + 10 * season[m]))
tmin <- tmax - 12
prec <- terra::rast(lapply(1:12, function(m) 40 + (40 - lat) * 8 *
                               pmax(season[m], 0)))
ci <- climate_indices(tmax, tmin, prec)
ci
#> class       : SpatRaster
#> size        : 10, 10, 52  (nrow, ncol, nlyr)
#> resolution  : 1, 1  (x, y)
#> extent      : 0, 10, 30, 40  (xmin, xmax, ymin, ymax)
#> coord. ref. : lon/lat WGS 84 (CRS84) (OGC:CRS84)
#> source(s)   : memory
#> names       :      vpd,         pet,        cmd,  aridity, heat_stress,         gdd, ...
#> min values  :  0.28751,  661.111396, 268.620607, 0.734771,           0,  332.275496, ...
#> max values  : 0.494875, 1039.284618,  286.96291, 0.748892,           0, 1892.275496, ...
terra::plot(ci)

# only some: by group and by name, with another base temperature
names(climate_indices(tmax, tmin, prec, indices = c("cold", "gdd"),
                      gdd_base = 10))
#> [1] "gdd"           "cold_stress"   "frost_months"  "kira_coldness"
```
