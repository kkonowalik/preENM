# All filtering tests, in the order they are run

Each record keeps the reason of the *first* test it fails, so the order
matters: the name tests come first (is the record of the target taxon at
all?), then cheap, unambiguous metadata tests, and the climate tests
last. Returned by `filter_tests()`; see
[`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
for what each test does.

## Usage

``` r
filter_tests()
```

## Value

Character vector of test names.

## Examples

``` r
filter_tests()
#>  [1] "name_unmatched"           "name_synonym_conflict"   
#>  [3] "rank_conflict"            "duplicate"               
#>  [5] "grid_cell_centre"         "gbif_issue"              
#>  [7] "basis_of_record"          "establishment_means"     
#>  [9] "coord_uncertainty"        "coarse_decimals"         
#> [11] "garden_text"              "settlement_text"         
#> [13] "locality_is_country"      "too_old"                 
#> [15] "manual_exclude"           "excluded_dataset"        
#> [17] "grid_uncertainty_block"   "lattice_dataset"         
#> [19] "stacked_dataset"          "country_mismatch"        
#> [21] "coordinatecleaner"        "outside_range"           
#> [23] "at_sea"                   "no_climate_data"         
#> [25] "built_up"                 "cropland"                
#> [27] "ghs_dense"                "ghs_building_nearby"     
#> [29] "isolated_climate_outlier" "small_isolated_cluster"  
#> [31] "climate_limit"            "climate_soft_limit"      
```
