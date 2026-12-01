# Koppen-Geiger class labels

Labels of the 31 Koppen-Geiger classes in the order used by the CHELSA
`kg0` map (class 1 = "Af", ..., 31 = "EF"), for
[`m_class_shares()`](https://kkonowalik.github.io/preENM/reference/m_class_shares.md)
and
[`class_polygons()`](https://kkonowalik.github.io/preENM/reference/class_polygons.md).

## Usage

``` r
koppen_geiger_labels()
```

## Value

Character vector of 31 labels.

## Examples

``` r
koppen_geiger_labels()[c(12, 30)]
#> [1] "Csa" "ET" 
```
