# Names of the climate indices, by group

The indices that
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
can compute, to choose among them: all of them, those of some groups, or
all but some.

## Usage

``` r
climate_index_names(
  groups = NULL,
  drop = NULL,
  table = FALSE,
  flagged = FALSE,
  source = NULL
)
```

## Arguments

- groups:

  Groups to return (default: all).

- drop:

  Indices or groups to leave out.

- table:

  Return a data.frame with the group, meaning, unit, ecological
  relevance, literature source, flag and data source of each index
  instead of the names.

- flagged:

  Include the flagged composite variables?

- source:

  `"monthly"` for indices of
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md),
  `"dem"` for those of
  [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md),
  `"soilgrids"` for the layers of
  [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md),
  or `NULL` (all).

## Value

A character vector of index names, or a data.frame.

## Details

|  |  |
|----|----|
| Group | Indices |
| `water` | `vpd`, `pet`, `cmd`, `aridity`, `dry_months`, `emberger`, `ellenberg` |
| `heat` | `heat_stress`, `gdd`, `kira_warmth`, `continentality` |
| `cold` | `cold_stress`, `frost_months`, `kira_coldness` |
| `season` | `temp_wet_weighted`, `temp_dry_weighted`, `prec_warm_weighted`, `prec_cold_weighted`, `temp_prec_corr`, `lgp`; flagged: `prec_warm_share`, `heat_rain_sync` |
| `light` | `ra`, `ra_gs`, `daylength_start`, `daylength_end`, `daylength_gs`, `daylight_gs`, `daylength_max`, `days_to_solstice` |
| `bioclim` | `bio1` to `bio19`; flagged: `bio8`, `bio9`, `bio18`, `bio19` |
| `terrain` | `slope`, `northness`, `eastness`, `tri`, `tpi`, `dev`, `twi`, `hli`: from an elevation raster with [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md) |
| `soil` | `phh2o`, `soc`, `nitrogen`, `cn`, `cec`, `clay`, `sand`, `silt`, `bdod`, `cfvo`, `ocd`, `bedrock_depth`: from SoilGrids with [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md) |

**Flagged variables.** bio8, bio9, bio18 and bio19 combine temperature
and precipitation over a quarter chosen anew in every cell; where two
quarters are nearly equally wet or warm, neighbouring cells pick
different ones and the variable jumps along lines without climatic
meaning (Booth 2022). `prec_warm_share` (bio18 / bio12) and
`heat_rain_sync` (months of the maxima) share the problem. They are left
out unless `flagged = TRUE`, with a message once per session. Booth
advises to check their maps in the study area rather than to drop them
everywhere; the smooth `temp_wet_weighted`, `temp_dry_weighted`,
`prec_warm_weighted` and `prec_cold_weighted` measure the same contrasts
without choosing a quarter, and `temp_prec_corr` (the correlation of the
monthly cycles of temperature and precipitation) replaces
`heat_rain_sync` without the months of the maxima (our constructions,
not from the literature).
[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
warns if a selected set contains one.

**Former names.** `t_wet`, `t_dry`, `p_warm`, `p_cold`,
`tp_correlation`, `sri` and `synchronicity` (the names until version
2.56) are still accepted in `groups` and `drop`, with a message naming
the new ones; see
[`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md).

## References

Booth, T.H. (2022) Checking bioclimatic variables that combine
temperature and precipitation data before their use in species
distribution models. *Austral Ecology* 47, 1506-1514.
[doi:10.1111/aec.13234](https://doi.org/10.1111/aec.13234)

## Examples

``` r
climate_index_names()
#> Left out: prec_warm_share, heat_rain_sync, bio8, bio9, bio18, bio19. They combine temperature and precipitation over the warmest, coldest, wettest or driest quarter (or month), which can switch between neighbouring cells and create spatial artefacts (Booth 2022). flagged = TRUE includes them; the smooth temp_wet_weighted, temp_dry_weighted, prec_warm_weighted, prec_cold_weighted and temp_prec_corr measure the same contrasts without switching. (Shown once per session.)
#>  [1] "vpd"                "pet"                "cmd"               
#>  [4] "aridity"            "heat_stress"        "gdd"               
#>  [7] "cold_stress"        "frost_months"       "continentality"    
#> [10] "dry_months"         "lgp"                "emberger"          
#> [13] "ellenberg"          "kira_warmth"        "kira_coldness"     
#> [16] "ra"                 "ra_gs"              "daylength_start"   
#> [19] "daylength_end"      "daylength_gs"       "daylight_gs"       
#> [22] "daylength_max"      "days_to_solstice"   "temp_wet_weighted" 
#> [25] "temp_dry_weighted"  "prec_warm_weighted" "prec_cold_weighted"
#> [28] "temp_prec_corr"     "bio1"               "bio2"              
#> [31] "bio3"               "bio4"               "bio5"              
#> [34] "bio6"               "bio7"               "bio10"             
#> [37] "bio11"              "bio12"              "bio13"             
#> [40] "bio14"              "bio15"              "bio16"             
#> [43] "bio17"              "slope"              "northness"         
#> [46] "eastness"           "tri"                "tpi"               
#> [49] "dev"                "twi"                "hli"               
#> [52] "phh2o"              "soc"                "nitrogen"          
#> [55] "cn"                 "cec"                "clay"              
#> [58] "sand"               "silt"               "bdod"              
#> [61] "cfvo"               "ocd"                "bedrock_depth"     
climate_index_names("water")
#> [1] "vpd"        "pet"        "cmd"        "aridity"    "dry_months"
#> [6] "emberger"   "ellenberg" 
climate_index_names(drop = c("light", "emberger"))
#>  [1] "vpd"                "pet"                "cmd"               
#>  [4] "aridity"            "heat_stress"        "gdd"               
#>  [7] "cold_stress"        "frost_months"       "continentality"    
#> [10] "dry_months"         "lgp"                "ellenberg"         
#> [13] "kira_warmth"        "kira_coldness"      "temp_wet_weighted" 
#> [16] "temp_dry_weighted"  "prec_warm_weighted" "prec_cold_weighted"
#> [19] "temp_prec_corr"     "bio1"               "bio2"              
#> [22] "bio3"               "bio4"               "bio5"              
#> [25] "bio6"               "bio7"               "bio10"             
#> [28] "bio11"              "bio12"              "bio13"             
#> [31] "bio14"              "bio15"              "bio16"             
#> [34] "bio17"              "slope"              "northness"         
#> [37] "eastness"           "tri"                "tpi"               
#> [40] "dev"                "twi"                "hli"               
#> [43] "phh2o"              "soc"                "nitrogen"          
#> [46] "cn"                 "cec"                "clay"              
#> [49] "sand"               "silt"               "bdod"              
#> [52] "cfvo"               "ocd"                "bedrock_depth"     
climate_index_names(table = TRUE)
#>                 index   group
#> 1                 vpd   water
#> 2                 pet   water
#> 3                 cmd   water
#> 4             aridity   water
#> 5         heat_stress    heat
#> 6                 gdd    heat
#> 7         cold_stress    cold
#> 8        frost_months    cold
#> 9      continentality    heat
#> 10         dry_months   water
#> 11                lgp  season
#> 12           emberger   water
#> 13          ellenberg   water
#> 14        kira_warmth    heat
#> 15      kira_coldness    cold
#> 16                 ra   light
#> 17              ra_gs   light
#> 18    daylength_start   light
#> 19      daylength_end   light
#> 20       daylength_gs   light
#> 21        daylight_gs   light
#> 22      daylength_max   light
#> 23   days_to_solstice   light
#> 24  temp_wet_weighted  season
#> 25  temp_dry_weighted  season
#> 26 prec_warm_weighted  season
#> 27 prec_cold_weighted  season
#> 28     temp_prec_corr  season
#> 29               bio1 bioclim
#> 30               bio2 bioclim
#> 31               bio3 bioclim
#> 32               bio4 bioclim
#> 33               bio5 bioclim
#> 34               bio6 bioclim
#> 35               bio7 bioclim
#> 36              bio10 bioclim
#> 37              bio11 bioclim
#> 38              bio12 bioclim
#> 39              bio13 bioclim
#> 40              bio14 bioclim
#> 41              bio15 bioclim
#> 42              bio16 bioclim
#> 43              bio17 bioclim
#> 44              slope terrain
#> 45          northness terrain
#> 46           eastness terrain
#> 47                tri terrain
#> 48                tpi terrain
#> 49                dev terrain
#> 50                twi terrain
#> 51                hli terrain
#> 52              phh2o    soil
#> 53                soc    soil
#> 54           nitrogen    soil
#> 55                 cn    soil
#> 56                cec    soil
#> 57               clay    soil
#> 58               sand    soil
#> 59               silt    soil
#> 60               bdod    soil
#> 61               cfvo    soil
#> 62                ocd    soil
#> 63      bedrock_depth    soil
#>                                                                                                                          meaning
#> 1                                                                             mean vapour pressure deficit (dew point from Tmin)
#> 2                                                                               potential evapotranspiration (Hargreaves-Samani)
#> 3                                                               climatic moisture deficit: sum of monthly PET - P where positive
#> 4                                                                        aridity index P / PET (< 0.05 hyper-arid, > 0.65 humid)
#> 5                                                                                   sum over months of Tmax above heat_threshold
#> 6                                                                       growing degree days: monthly Tmean above gdd_base x days
#> 7                                                                                  sum over months of Tmin below frost_threshold
#> 8                                                                               number of months with Tmin below frost_threshold
#> 9                                                                               Tmean of the warmest month - that of the coldest
#> 10                                                           months with P < 2 x Tmean (the dry season of Walter-Lieth diagrams)
#> 11                                                  length of the growing period: months with Tmean >= gdd_base and P >= PET / 2
#> 12                                                     Emberger's pluviothermic quotient 2000 P / (M^2 - m^2), M and m in Kelvin
#> 13                                                            Ellenberg's quotient: Tmean of the warmest month / annual P x 1000
#> 14                                                        Kira's warmth index: sum over months of Tmean - 5 where Tmean > 5 degC
#> 15                                   Kira's coldness index: sum over months of Tmean - 5 where Tmean < 5 degC (zero or negative)
#> 16                                                                 mean extraterrestrial radiation over the year (latitude only)
#> 17                                                      extraterrestrial radiation received in the months with Tmean >= gdd_base
#> 18                                                      day length in the middle of the month in which the growing season starts
#> 19                                                        day length in the middle of the month in which the growing season ends
#> 20                                                                          mean day length of the months with Tmean >= gdd_base
#> 21                                                                        hours of daylight in the months with Tmean >= gdd_base
#> 22                                                          day length on the summer solstice (latitude only; 24 = midnight sun)
#> 23                                 days from the start of the growing season to the summer solstice (negative = it starts later)
#> 24                                                              mean temperature weighted by monthly precipitation (smooth bio8)
#> 25                                                        mean temperature weighted by monthly dryness, max(P) - P (smooth bio9)
#> 26                                                      precipitation weighted by monthly warmth, T - min(T), x 3 (smooth bio18)
#> 27                                                    precipitation weighted by monthly coldness, max(T) - T, x 3 (smooth bio19)
#> 28 correlation of the 12 monthly mean temperatures with the 12 monthly precipitation sums (smooth substitute for heat_rain_sync)
#> 29                                                                                                       annual mean temperature
#> 30                                                                             mean diurnal range: mean of monthly (Tmax - Tmin)
#> 31                                                                                              isothermality: bio2 / bio7 x 100
#> 32                                                                            temperature seasonality: SD of monthly means x 100
#> 33                                                                                      maximum temperature of the warmest month
#> 34                                                                                      minimum temperature of the coldest month
#> 35                                                                                         temperature annual range: bio5 - bio6
#> 36                                                                                       mean temperature of the warmest quarter
#> 37                                                                                       mean temperature of the coldest quarter
#> 38                                                                                                          annual precipitation
#> 39                                                                                            precipitation of the wettest month
#> 40                                                                                             precipitation of the driest month
#> 41                                                           precipitation seasonality: SD(P) / (1 + mean P) x 100 (CV of P + 1)
#> 42                                                                                          precipitation of the wettest quarter
#> 43                                                                                           precipitation of the driest quarter
#> 44                                                                                                                         slope
#> 45                                                                         northness: cos(aspect) x sin(slope), 0 on flat ground
#> 46                                                                          eastness: sin(aspect) x sin(slope), 0 on flat ground
#> 47                                  terrain ruggedness index (Riley): root of the summed squared differences to the 8 neighbours
#> 48                                   topographic position index: elevation minus the mean within a radius (one layer per radius)
#> 49                                       deviation from mean elevation: TPI / SD of elevation within the radius (scale-free TPI)
#> 50                                                  topographic wetness index: ln(specific catchment area / tan(slope)), D8 flow
#> 51                                                   heat load index: potential direct radiation from slope, aspect and latitude
#> 52                                                                                                              soil pH in water
#> 53                                                                                                           soil organic carbon
#> 54                                                                                                                total nitrogen
#> 55                                                                                      carbon to nitrogen ratio, soc / nitrogen
#> 56                                                                                              cation exchange capacity at pH 7
#> 57                                                                                                                  clay content
#> 58                                                                                                                  sand content
#> 59                                                                                                                  silt content
#> 60                                                                                                bulk density of the fine earth
#> 61                                                                                                     coarse fragments (> 2 mm)
#> 62                                                                                                        organic carbon density
#> 63                                                                                                     absolute depth to bedrock
#>              unit
#> 1             kPa
#> 2         mm/year
#> 3         mm/year
#> 4               -
#> 5   degC x months
#> 6     degC x days
#> 7   degC x months
#> 8          months
#> 9            degC
#> 10         months
#> 11         months
#> 12              -
#> 13 degC/mm x 1000
#> 14  degC x months
#> 15  degC x months
#> 16   MJ m-2 day-1
#> 17         MJ m-2
#> 18          hours
#> 19          hours
#> 20          hours
#> 21          hours
#> 22          hours
#> 23           days
#> 24           degC
#> 25           degC
#> 26     mm/quarter
#> 27     mm/quarter
#> 28        -1 to 1
#> 29           degC
#> 30           degC
#> 31              %
#> 32     degC x 100
#> 33           degC
#> 34           degC
#> 35           degC
#> 36           degC
#> 37           degC
#> 38             mm
#> 39             mm
#> 40             mm
#> 41              %
#> 42             mm
#> 43             mm
#> 44        degrees
#> 45        -1 to 1
#> 46        -1 to 1
#> 47              m
#> 48              m
#> 49              -
#> 50              -
#> 51      MJ/cm2/yr
#> 52             pH
#> 53           g/kg
#> 54           g/kg
#> 55              -
#> 56     cmol(c)/kg
#> 57              %
#> 58              %
#> 59              %
#> 60         kg/dm3
#> 61           vol%
#> 62          kg/m3
#> 63             cm
#>                                                                                                                                               relevance
#> 1                                       dryness of the air: stomatal closure and transpiration of plants, desiccation of amphibians, snails and insects
#> 2                                                                      evaporative demand and available energy; plant productivity and species richness
#> 3                                                          drought not met by rain: forest-steppe limits, drought-sensitive trees, C3 versus C4 grasses
#> 4                                                                                        the humid-arid gradient: biome limits, dryland and desert taxa
#> 5                                                exposure to hot months: upper thermal limits of alpine and boreal taxa and of ectotherms; C4 advantage
#> 6                                                        heat sum for growth and development: cold range limits of plants, number of insect generations
#> 7                                                                             winter severity: frost-sensitive plants, survival of overwintering stages
#> 8                                                               duration of frost: evergreen versus deciduous plants, length of dormancy or hibernation
#> 9                                                                                      annual temperature amplitude: oceanic versus continental species
#> 10                                                                   length of the dry season: Mediterranean and savanna taxa, drought-deciduous plants
#> 11                                                          time when both warmth and water allow growth: crops and their wild relatives, annual plants
#> 12                                                                                      Mediterranean bioclimatic stages (arid to humid); lower = drier
#> 13                                                                   humidity gradient of temperate forests: beech dominates below about 30, oaks above
#> 14                                                                     vegetation zones of East Asia (evergreen broad-leaved forest between 85 and 180)
#> 15                                                                                  cold limit of evergreen broad-leaved trees in East Asia (about -10)
#> 16                                                                        light at the top of the atmosphere; in a model a smooth stand-in for latitude
#> 17                                                       light available while it is warm enough to grow: productivity at high latitudes and elevations
#> 18                                                         photoperiod at the onset of growth: bud burst, flowering of long-day plants, end of diapause
#> 19                                                       photoperiod at the end of the season: growth cessation and bud set of trees, start of diapause
#> 20                                                  photoperiod during growth: long-day versus short-day plants, daily activity time of diurnal animals
#> 21                                time for photosynthesis or foraging in the season: a short northern summer with long days against a long southern one
#> 22                                      the longest day: species that need a critical day length to flower or to breed; like ra a stand-in for latitude
#> 23                               share of the season on lengthening days: phenological timing, species whose flowering is triggered before the solstice
#> 24                                                                 temperature when water is available: the contrast of bio8 without switching quarters
#> 25                                                                       temperature of the dry season: the contrast of bio9 without switching quarters
#> 26                                                      rain in the warm season: the contrast of bio18 (and prec_warm_share) without switching quarters
#> 27                                                                            rain in the cold season: the contrast of bio19 without switching quarters
#> 28 rain in the warm season (+1) or the cold season (-1), from the whole cycle: summer-rain versus winter-rain floras without the ties of heat_rain_sync
#> 29                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 30                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 31                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 32                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 33                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 34                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 35                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 36                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 37                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 38                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 39                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 40                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 41                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 42                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 43                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 44                                                                                                  drainage, soil depth, erosion; steep rocky habitats
#> 45                                                                   cool, moist north-facing (south-facing in the south) slopes against warm, dry ones
#> 46                                                                                                                        morning against afternoon sun
#> 47                                                                                                        habitat heterogeneity, rock outcrops, shelter
#> 48                                                           ridges and convex slopes (positive) against valleys and hollows (negative); cold-air pools
#> 49                                                                   position relative to local relief, comparable between flat and mountainous terrain
#> 50                                                                                   water accumulation: wetlands, moist valley floors, drought refugia
#> 51                                                                                          warm and cold slopes: microclimate of plants and ectotherms
#> 52                                                                                            calcicole against calcifuge plants; nutrient availability
#> 53                                                                                                           humus and fertility; peat and forest soils
#> 54                                                                                                                 nitrogen supply: nitrophilous plants
#> 55                                                                                       fertility and litter quality; low C:N = fast nutrient turnover
#> 56                                                                                               capacity to hold nutrient cations: fertility beyond pH
#> 57                                                                                                              water holding and drainage; heavy soils
#> 58                                                                                                      drainage and drought; sand and dune specialists
#> 59                                                                                                                           water holding; loess soils
#> 60                                                                                                                               compaction and rooting
#> 61                                                                                                                       stony and shallow soils, scree
#> 62                                                                                                                              carbon stock per volume
#> 63                                                                                                       rooting depth and water storage; rock outcrops
#>                                                    reference flag    source
#> 1                   Allen et al. 1998; Grossiord et al. 2020        monthly
#> 2                Hargreaves & Samani 1985; Allen et al. 1998        monthly
#> 3                          Stephenson 1990; Wang et al. 2012        monthly
#> 4                                                  UNEP 1992        monthly
#> 5                       this package; Ehleringer et al. 1997        monthly
#> 6                        Woodward 1987; Prentice et al. 1992        monthly
#> 7                        Woodward 1987; Sakai & Larcher 1987        monthly
#> 8                        Woodward 1987; Sakai & Larcher 1987        monthly
#> 9                                 Rivas-Martinez et al. 2011        monthly
#> 10              Bagnouls & Gaussen 1953; Walter & Lieth 1960        monthly
#> 11                                                  FAO 1978        monthly
#> 12                                 Emberger 1955; Daget 1977        monthly
#> 13                     Ellenberg 1963; Fang & Lechowicz 2006        monthly
#> 14                                      Kira 1945; Kira 1991        monthly
#> 15                                      Kira 1945; Kira 1991        monthly
#> 16                                         Allen et al. 1998        monthly
#> 17                           this package; Allen et al. 1998        monthly
#> 18              Koerner & Basler 2010; Way & Montgomery 2015        monthly
#> 19          Bradshaw & Holzapfel 2007; Way & Montgomery 2015        monthly
#> 20                                     Saikkonen et al. 2012        monthly
#> 21                       this package; Saikkonen et al. 2012        monthly
#> 22              Allen et al. 1998; Bradshaw & Holzapfel 2007        monthly
#> 23                       this package; Koerner & Basler 2010        monthly
#> 24                            this package; after Booth 2022        monthly
#> 25                            this package; after Booth 2022        monthly
#> 26                            this package; after Booth 2022        monthly
#> 27                            this package; after Booth 2022        monthly
#> 28              this package; after Paruelo & Lauenroth 1996        monthly
#> 29 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 30 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 31 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 32 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 33 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 34 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 35 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 36 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 37 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 38 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 39 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 40 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 41 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 42 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 43 Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012        monthly
#> 44                                                 Horn 1981            dem
#> 45                    this package; after Guisan et al. 1999            dem
#> 46                    this package; after Guisan et al. 1999            dem
#> 47                                         Riley et al. 1999            dem
#> 48                            Weiss 2001; Guisan et al. 1999            dem
#> 49                                        De Reu et al. 2013            dem
#> 50                                       Beven & Kirkby 1979            dem
#> 51                                        McCune & Keon 2002            dem
#> 52                                        Poggio et al. 2021      soilgrids
#> 53                                        Poggio et al. 2021      soilgrids
#> 54                                        Poggio et al. 2021      soilgrids
#> 55                       Poggio et al. 2021; Roe et al. 2022      soilgrids
#> 56                                        Poggio et al. 2021      soilgrids
#> 57                                        Poggio et al. 2021      soilgrids
#> 58                                        Poggio et al. 2021      soilgrids
#> 59                                        Poggio et al. 2021      soilgrids
#> 60                                        Poggio et al. 2021      soilgrids
#> 61                                        Poggio et al. 2021      soilgrids
#> 62                                        Poggio et al. 2021      soilgrids
#> 63                                     Shangguan et al. 2017      soilgrids
climate_index_names("bioclim", flagged = TRUE)
#>  [1] "bio1"  "bio2"  "bio3"  "bio4"  "bio5"  "bio6"  "bio7"  "bio8"  "bio9" 
#> [10] "bio10" "bio11" "bio12" "bio13" "bio14" "bio15" "bio16" "bio17" "bio18"
#> [19] "bio19"
climate_index_names(source = "dem")
#> [1] "slope"     "northness" "eastness"  "tri"       "tpi"       "dev"      
#> [7] "twi"       "hli"      
```
