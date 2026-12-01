# Calibrate radiocarbon ages with IntCal20

The probability of every calendar age (5-year grid) given a radiocarbon
age and its error, using the IntCal20 curve (package `rintcal`, or a
curve you supply); returns the median and the 95% range.

## Usage

``` r
calibrate_radiocarbon(c14, err, curve = NULL)
```

## Arguments

- c14:

  Radiocarbon ages (14C years BP).

- err:

  Their 1-sigma laboratory errors.

- curve:

  Optional calibration curve: a matrix with calendar age BP, 14C age and
  its 1-sigma error (default `rintcal::ccurve(1)`, IntCal20).

## Value

A data.frame with `age` (median, cal BP), `older` and `younger` (95%
range). Ages of 0 or below (post-bomb) are returned unchanged.

## Details

**Limits.** The default is the Northern Hemisphere curve; supply SHCal20
for the Southern Hemisphere or Marine20 for marine samples as `curve`.
Reservoir effects are not corrected.

## References

Reimer, P.J., Austin, W.E.N., Bard, E., et al. (2020) The IntCal20
Northern Hemisphere radiocarbon age calibration curve (0-55 cal kBP).
*Radiocarbon* 62, 725-757.
[doi:10.1017/RDC.2020.41](https://doi.org/10.1017/RDC.2020.41)

## Examples

``` r
curve <- cbind(0:20000, 0:20000 * 0.9, 20)   # a toy curve
calibrate_radiocarbon(c(9000, 10800), c(50, 100), curve = curve)
#>     age older younger
#> 1 10000 10115    9885
#> 2 12000 12220   11780
```
