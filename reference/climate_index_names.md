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
| `season` | `temp_wet_weighted`, `temp_dry_weighted`, `prec_warm_weighted`, `prec_cold_weighted`, `temp_wet_departure`, `temp_dry_departure`, `prec_warm_departure`, `prec_cold_departure`, `temp_prec_corr`, `temp_prec_angle`, `pet_wet_weighted`, `pet_dry_weighted`, `pet_warm_weighted`, `pet_cold_weighted`, `lgp`; flagged: `prec_warm_share`, `heat_rain_sync` |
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
#>  [1] "vpd"                 "pet"                 "cmd"                
#>  [4] "aridity"             "heat_stress"         "gdd"                
#>  [7] "cold_stress"         "frost_months"        "continentality"     
#> [10] "dry_months"          "lgp"                 "emberger"           
#> [13] "ellenberg"           "kira_warmth"         "kira_coldness"      
#> [16] "ra"                  "ra_gs"               "daylength_start"    
#> [19] "daylength_end"       "daylength_gs"        "daylight_gs"        
#> [22] "daylength_max"       "days_to_solstice"    "temp_wet_weighted"  
#> [25] "temp_dry_weighted"   "prec_warm_weighted"  "prec_cold_weighted" 
#> [28] "temp_wet_departure"  "temp_dry_departure"  "prec_warm_departure"
#> [31] "prec_cold_departure" "temp_prec_corr"      "temp_prec_angle"    
#> [34] "pet_wet_weighted"    "pet_dry_weighted"    "pet_warm_weighted"  
#> [37] "pet_cold_weighted"   "bio1"                "bio2"               
#> [40] "bio3"                "bio4"                "bio5"               
#> [43] "bio6"                "bio7"                "bio10"              
#> [46] "bio11"               "bio12"               "bio13"              
#> [49] "bio14"               "bio15"               "bio16"              
#> [52] "bio17"               "slope"               "northness"          
#> [55] "eastness"            "tri"                 "tpi"                
#> [58] "dev"                 "twi"                 "hli"                
#> [61] "phh2o"               "soc"                 "nitrogen"           
#> [64] "cn"                  "cec"                 "clay"               
#> [67] "sand"                "silt"                "bdod"               
#> [70] "cfvo"                "ocd"                 "bedrock_depth"      
climate_index_names("water")
#> [1] "vpd"        "pet"        "cmd"        "aridity"    "dry_months"
#> [6] "emberger"   "ellenberg" 
climate_index_names(drop = c("light", "emberger"))
#>  [1] "vpd"                 "pet"                 "cmd"                
#>  [4] "aridity"             "heat_stress"         "gdd"                
#>  [7] "cold_stress"         "frost_months"        "continentality"     
#> [10] "dry_months"          "lgp"                 "ellenberg"          
#> [13] "kira_warmth"         "kira_coldness"       "temp_wet_weighted"  
#> [16] "temp_dry_weighted"   "prec_warm_weighted"  "prec_cold_weighted" 
#> [19] "temp_wet_departure"  "temp_dry_departure"  "prec_warm_departure"
#> [22] "prec_cold_departure" "temp_prec_corr"      "temp_prec_angle"    
#> [25] "pet_wet_weighted"    "pet_dry_weighted"    "pet_warm_weighted"  
#> [28] "pet_cold_weighted"   "bio1"                "bio2"               
#> [31] "bio3"                "bio4"                "bio5"               
#> [34] "bio6"                "bio7"                "bio10"              
#> [37] "bio11"               "bio12"               "bio13"              
#> [40] "bio14"               "bio15"               "bio16"              
#> [43] "bio17"               "slope"               "northness"          
#> [46] "eastness"            "tri"                 "tpi"                
#> [49] "dev"                 "twi"                 "hli"                
#> [52] "phh2o"               "soc"                 "nitrogen"           
#> [55] "cn"                  "cec"                 "clay"               
#> [58] "sand"                "silt"                "bdod"               
#> [61] "cfvo"                "ocd"                 "bedrock_depth"      
climate_index_names(table = TRUE)
#>                  index   group
#> 1                  vpd   water
#> 2                  pet   water
#> 3                  cmd   water
#> 4              aridity   water
#> 5          heat_stress    heat
#> 6                  gdd    heat
#> 7          cold_stress    cold
#> 8         frost_months    cold
#> 9       continentality    heat
#> 10          dry_months   water
#> 11                 lgp  season
#> 12            emberger   water
#> 13           ellenberg   water
#> 14         kira_warmth    heat
#> 15       kira_coldness    cold
#> 16                  ra   light
#> 17               ra_gs   light
#> 18     daylength_start   light
#> 19       daylength_end   light
#> 20        daylength_gs   light
#> 21         daylight_gs   light
#> 22       daylength_max   light
#> 23    days_to_solstice   light
#> 24   temp_wet_weighted  season
#> 25   temp_dry_weighted  season
#> 26  prec_warm_weighted  season
#> 27  prec_cold_weighted  season
#> 28  temp_wet_departure  season
#> 29  temp_dry_departure  season
#> 30 prec_warm_departure  season
#> 31 prec_cold_departure  season
#> 32      temp_prec_corr  season
#> 33     temp_prec_angle  season
#> 34    pet_wet_weighted  season
#> 35    pet_dry_weighted  season
#> 36   pet_warm_weighted  season
#> 37   pet_cold_weighted  season
#> 38                bio1 bioclim
#> 39                bio2 bioclim
#> 40                bio3 bioclim
#> 41                bio4 bioclim
#> 42                bio5 bioclim
#> 43                bio6 bioclim
#> 44                bio7 bioclim
#> 45               bio10 bioclim
#> 46               bio11 bioclim
#> 47               bio12 bioclim
#> 48               bio13 bioclim
#> 49               bio14 bioclim
#> 50               bio15 bioclim
#> 51               bio16 bioclim
#> 52               bio17 bioclim
#> 53               slope terrain
#> 54           northness terrain
#> 55            eastness terrain
#> 56                 tri terrain
#> 57                 tpi terrain
#> 58                 dev terrain
#> 59                 twi terrain
#> 60                 hli terrain
#> 61               phh2o    soil
#> 62                 soc    soil
#> 63            nitrogen    soil
#> 64                  cn    soil
#> 65                 cec    soil
#> 66                clay    soil
#> 67                sand    soil
#> 68                silt    soil
#> 69                bdod    soil
#> 70                cfvo    soil
#> 71                 ocd    soil
#> 72       bedrock_depth    soil
#>                                                                                                                                meaning
#> 1                                                                                   mean vapour pressure deficit (dew point from Tmin)
#> 2                                                                                     potential evapotranspiration (Hargreaves-Samani)
#> 3                                                                     climatic moisture deficit: sum of monthly PET - P where positive
#> 4                                                                              aridity index P / PET (< 0.05 hyper-arid, > 0.65 humid)
#> 5                                                                                         sum over months of Tmax above heat_threshold
#> 6                                                                             growing degree days: monthly Tmean above gdd_base x days
#> 7                                                                                        sum over months of Tmin below frost_threshold
#> 8                                                                                     number of months with Tmin below frost_threshold
#> 9                                                                                     Tmean of the warmest month - that of the coldest
#> 10                                                                 months with P < 2 x Tmean (the dry season of Walter-Lieth diagrams)
#> 11                                                        length of the growing period: months with Tmean >= gdd_base and P >= PET / 2
#> 12                                                           Emberger's pluviothermic quotient 2000 P / (M^2 - m^2), M and m in Kelvin
#> 13                                                                  Ellenberg's quotient: Tmean of the warmest month / annual P x 1000
#> 14                                                              Kira's warmth index: sum over months of Tmean - 5 where Tmean > 5 degC
#> 15                                         Kira's coldness index: sum over months of Tmean - 5 where Tmean < 5 degC (zero or negative)
#> 16                                                                       mean extraterrestrial radiation over the year (latitude only)
#> 17                                                            extraterrestrial radiation received in the months with Tmean >= gdd_base
#> 18                                                            day length in the middle of the month in which the growing season starts
#> 19                                                              day length in the middle of the month in which the growing season ends
#> 20                                                                                mean day length of the months with Tmean >= gdd_base
#> 21                                                                              hours of daylight in the months with Tmean >= gdd_base
#> 22                                                                day length on the summer solstice (latitude only; 24 = midnight sun)
#> 23                                       days from the start of the growing season to the summer solstice (negative = it starts later)
#> 24                           mean temperature weighted by monthly precipitation (smooth bio8; precipitation-weighted temperature, PWT)
#> 25                                                              mean temperature weighted by monthly dryness, max(P) - P (smooth bio9)
#> 26                                                            precipitation weighted by monthly warmth, T - min(T), x 3 (smooth bio18)
#> 27                                                          precipitation weighted by monthly coldness, max(T) - T, x 3 (smooth bio19)
#> 28                                      temp_wet_weighted - mean temperature (bio1): the temperature-precipitation covariance / mean P
#> 29                                                temp_dry_weighted - mean temperature (bio1): minus the covariance / mean(max(P) - P)
#> 30                                                               prec_warm_weighted - bio12 / 4: 3 x the covariance / mean(T - min(T))
#> 31                                                         prec_cold_weighted - bio12 / 4: minus 3 x the covariance / mean(max(T) - T)
#> 32       correlation of the 12 monthly mean temperatures with the 12 monthly precipitation sums (smooth substitute for heat_rain_sync)
#> 33 cosine of the angle between the annual vectors of monthly temperature and precipitation: the difference in timing of the two cycles
#> 34                                              mean monthly PET weighted by monthly precipitation (smooth PET of the wettest quarter)
#> 35                                         mean monthly PET weighted by monthly dryness, max(P) - P (smooth PET of the driest quarter)
#> 36                                         mean monthly PET weighted by monthly warmth, T - min(T) (smooth PET of the warmest quarter)
#> 37                                       mean monthly PET weighted by monthly coldness, max(T) - T (smooth PET of the coldest quarter)
#> 38                                                                                                             annual mean temperature
#> 39                                                                                   mean diurnal range: mean of monthly (Tmax - Tmin)
#> 40                                                                                                    isothermality: bio2 / bio7 x 100
#> 41                                                                                  temperature seasonality: SD of monthly means x 100
#> 42                                                                                            maximum temperature of the warmest month
#> 43                                                                                            minimum temperature of the coldest month
#> 44                                                                                               temperature annual range: bio5 - bio6
#> 45                                                                                             mean temperature of the warmest quarter
#> 46                                                                                             mean temperature of the coldest quarter
#> 47                                                                                                                annual precipitation
#> 48                                                                                                  precipitation of the wettest month
#> 49                                                                                                   precipitation of the driest month
#> 50                                                                 precipitation seasonality: SD(P) / (1 + mean P) x 100 (CV of P + 1)
#> 51                                                                                                precipitation of the wettest quarter
#> 52                                                                                                 precipitation of the driest quarter
#> 53                                                                                                                               slope
#> 54                                                                               northness: cos(aspect) x sin(slope), 0 on flat ground
#> 55                                                                                eastness: sin(aspect) x sin(slope), 0 on flat ground
#> 56                                        terrain ruggedness index (Riley): root of the summed squared differences to the 8 neighbours
#> 57                                         topographic position index: elevation minus the mean within a radius (one layer per radius)
#> 58                                             deviation from mean elevation: TPI / SD of elevation within the radius (scale-free TPI)
#> 59                                                        topographic wetness index: ln(specific catchment area / tan(slope)), D8 flow
#> 60                                                         heat load index: potential direct radiation from slope, aspect and latitude
#> 61                                                                                                                    soil pH in water
#> 62                                                                                                                 soil organic carbon
#> 63                                                                                                                      total nitrogen
#> 64                                                                                            carbon to nitrogen ratio, soc / nitrogen
#> 65                                                                                                    cation exchange capacity at pH 7
#> 66                                                                                                                        clay content
#> 67                                                                                                                        sand content
#> 68                                                                                                                        silt content
#> 69                                                                                                      bulk density of the fine earth
#> 70                                                                                                           coarse fragments (> 2 mm)
#> 71                                                                                                              organic carbon density
#> 72                                                                                                           absolute depth to bedrock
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
#> 28           degC
#> 29           degC
#> 30     mm/quarter
#> 31     mm/quarter
#> 32        -1 to 1
#> 33        -1 to 1
#> 34       mm/month
#> 35       mm/month
#> 36       mm/month
#> 37       mm/month
#> 38           degC
#> 39           degC
#> 40              %
#> 41     degC x 100
#> 42           degC
#> 43           degC
#> 44           degC
#> 45           degC
#> 46           degC
#> 47             mm
#> 48             mm
#> 49             mm
#> 50              %
#> 51             mm
#> 52             mm
#> 53        degrees
#> 54        -1 to 1
#> 55        -1 to 1
#> 56              m
#> 57              m
#> 58              -
#> 59              -
#> 60      MJ/cm2/yr
#> 61             pH
#> 62           g/kg
#> 63           g/kg
#> 64              -
#> 65     cmol(c)/kg
#> 66              %
#> 67              %
#> 68              %
#> 69         kg/dm3
#> 70           vol%
#> 71          kg/m3
#> 72             cm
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
#> 28                                                                                    how much warmer the wet months are than the year: use beside bio1
#> 29                                            how much warmer the dry months are than the year (negative where the dry season is cold): use beside bio1
#> 30                                                                        how much more rain falls in the warm months than on average: use beside bio12
#> 31                                                                        how much more rain falls in the cold months than on average: use beside bio12
#> 32 rain in the warm season (+1) or the cold season (-1), from the whole cycle: summer-rain versus winter-rain floras without the ties of heat_rain_sync
#> 33                                          rain peaking with the heat (+1) or six months away (-1), timing only: monsoon versus Mediterranean climates
#> 34                                                                                                          evaporative demand while water is available
#> 35                                                                                                 evaporative demand of the dry season: drought stress
#> 36                                                                                                                evaporative demand of the warm season
#> 37                                                                                                                evaporative demand of the cold season
#> 38                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 39                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 40                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 41                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 42                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 43                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 44                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 45                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 46                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 47                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 48                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 49                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 50                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 51                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 52                                                                            the standard bioclimatic variables, computed from the same monthly layers
#> 53                                                                                                  drainage, soil depth, erosion; steep rocky habitats
#> 54                                                                   cool, moist north-facing (south-facing in the south) slopes against warm, dry ones
#> 55                                                                                                                        morning against afternoon sun
#> 56                                                                                                        habitat heterogeneity, rock outcrops, shelter
#> 57                                                           ridges and convex slopes (positive) against valleys and hollows (negative); cold-air pools
#> 58                                                                   position relative to local relief, comparable between flat and mountainous terrain
#> 59                                                                                   water accumulation: wetlands, moist valley floors, drought refugia
#> 60                                                                                          warm and cold slopes: microclimate of plants and ectotherms
#> 61                                                                                            calcicole against calcifuge plants; nutrient availability
#> 62                                                                                                           humus and fertility; peat and forest soils
#> 63                                                                                                                 nitrogen supply: nitrophilous plants
#> 64                                                                                       fertility and litter quality; low C:N = fast nutrient turnover
#> 65                                                                                               capacity to hold nutrient cations: fertility beyond pH
#> 66                                                                                                              water holding and drainage; heavy soils
#> 67                                                                                                      drainage and drought; sand and dune specialists
#> 68                                                                                                                           water holding; loess soils
#> 69                                                                                                                               compaction and rooting
#> 70                                                                                                                       stony and shallow soils, scree
#> 71                                                                                                                              carbon stock per volume
#> 72                                                                                                       rooting depth and water storage; rock outcrops
#>                                                                             reference
#> 1                                            Allen et al. 1998; Grossiord et al. 2020
#> 2                                         Hargreaves & Samani 1985; Allen et al. 1998
#> 3                                                   Stephenson 1990; Wang et al. 2012
#> 4                                                                           UNEP 1992
#> 5                                                this package; Ehleringer et al. 1997
#> 6                                                 Woodward 1987; Prentice et al. 1992
#> 7                                                 Woodward 1987; Sakai & Larcher 1987
#> 8                                                 Woodward 1987; Sakai & Larcher 1987
#> 9                                                          Rivas-Martinez et al. 2011
#> 10                                       Bagnouls & Gaussen 1953; Walter & Lieth 1960
#> 11                                                                           FAO 1978
#> 12                                                          Emberger 1955; Daget 1977
#> 13                                              Ellenberg 1963; Fang & Lechowicz 2006
#> 14                                                               Kira 1945; Kira 1991
#> 15                                                               Kira 1945; Kira 1991
#> 16                                                                  Allen et al. 1998
#> 17                                                    this package; Allen et al. 1998
#> 18                                       Koerner & Basler 2010; Way & Montgomery 2015
#> 19                                   Bradshaw & Holzapfel 2007; Way & Montgomery 2015
#> 20                                                              Saikkonen et al. 2012
#> 21                                                this package; Saikkonen et al. 2012
#> 22                                       Allen et al. 1998; Bradshaw & Holzapfel 2007
#> 23                                                this package; Koerner & Basler 2010
#> 24 this package, after Booth 2022; as PWT Persson et al. 2011, Bronnimann et al. 2013
#> 25                                                     this package; after Booth 2022
#> 26                                                     this package; after Booth 2022
#> 27                                                     this package; after Booth 2022
#> 28                                                                       this package
#> 29                                                                       this package
#> 30                                                                       this package
#> 31                                                                       this package
#> 32                this package; cf. Madden & Williams 1978, Huang & van den Dool 1993
#> 33                                                   this package; after Markham 1970
#> 34                       this package; smooth ENVIREM variable (Title & Bemmels 2018)
#> 35                       this package; smooth ENVIREM variable (Title & Bemmels 2018)
#> 36                       this package; smooth ENVIREM variable (Title & Bemmels 2018)
#> 37                       this package; smooth ENVIREM variable (Title & Bemmels 2018)
#> 38                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 39                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 40                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 41                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 42                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 43                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 44                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 45                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 46                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 47                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 48                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 49                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 50                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 51                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 52                          Busby 1991; Hijmans et al. 2005; O'Donnell & Ignizio 2012
#> 53                                                                          Horn 1981
#> 54                                             this package; after Guisan et al. 1999
#> 55                                             this package; after Guisan et al. 1999
#> 56                                                                  Riley et al. 1999
#> 57                                                     Weiss 2001; Guisan et al. 1999
#> 58                                                                 De Reu et al. 2013
#> 59                                                                Beven & Kirkby 1979
#> 60                                                                 McCune & Keon 2002
#> 61                                                                 Poggio et al. 2021
#> 62                                                                 Poggio et al. 2021
#> 63                                                                 Poggio et al. 2021
#> 64                                                Poggio et al. 2021; Roe et al. 2022
#> 65                                                                 Poggio et al. 2021
#> 66                                                                 Poggio et al. 2021
#> 67                                                                 Poggio et al. 2021
#> 68                                                                 Poggio et al. 2021
#> 69                                                                 Poggio et al. 2021
#> 70                                                                 Poggio et al. 2021
#> 71                                                                 Poggio et al. 2021
#> 72                                                              Shangguan et al. 2017
#>    flag    source
#> 1         monthly
#> 2         monthly
#> 3         monthly
#> 4         monthly
#> 5         monthly
#> 6         monthly
#> 7         monthly
#> 8         monthly
#> 9         monthly
#> 10        monthly
#> 11        monthly
#> 12        monthly
#> 13        monthly
#> 14        monthly
#> 15        monthly
#> 16        monthly
#> 17        monthly
#> 18        monthly
#> 19        monthly
#> 20        monthly
#> 21        monthly
#> 22        monthly
#> 23        monthly
#> 24        monthly
#> 25        monthly
#> 26        monthly
#> 27        monthly
#> 28        monthly
#> 29        monthly
#> 30        monthly
#> 31        monthly
#> 32        monthly
#> 33        monthly
#> 34        monthly
#> 35        monthly
#> 36        monthly
#> 37        monthly
#> 38        monthly
#> 39        monthly
#> 40        monthly
#> 41        monthly
#> 42        monthly
#> 43        monthly
#> 44        monthly
#> 45        monthly
#> 46        monthly
#> 47        monthly
#> 48        monthly
#> 49        monthly
#> 50        monthly
#> 51        monthly
#> 52        monthly
#> 53            dem
#> 54            dem
#> 55            dem
#> 56            dem
#> 57            dem
#> 58            dem
#> 59            dem
#> 60            dem
#> 61      soilgrids
#> 62      soilgrids
#> 63      soilgrids
#> 64      soilgrids
#> 65      soilgrids
#> 66      soilgrids
#> 67      soilgrids
#> 68      soilgrids
#> 69      soilgrids
#> 70      soilgrids
#> 71      soilgrids
#> 72      soilgrids
climate_index_names("bioclim", flagged = TRUE)
#>  [1] "bio1"  "bio2"  "bio3"  "bio4"  "bio5"  "bio6"  "bio7"  "bio8"  "bio9" 
#> [10] "bio10" "bio11" "bio12" "bio13" "bio14" "bio15" "bio16" "bio17" "bio18"
#> [19] "bio19"
climate_index_names(source = "dem")
#> [1] "slope"     "northness" "eastness"  "tri"       "tpi"       "dev"      
#> [7] "twi"       "hli"      
```
