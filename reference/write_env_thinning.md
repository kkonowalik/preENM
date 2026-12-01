# Write an environmental thinning to files

Writes `<prefix>.csv` (kept records: lon, lat and, if present, species),
`<prefix>_all_data.csv` (kept records with all columns),
`<prefix>_env_table.csv` (all records with values, axes, bin, block,
`kept` and `keep_reason`), `<prefix>_pca_loadings.csv`,
`<prefix>_checks.csv` (ranges all vs kept), `<prefix>_pca.rds` (to
re-use as `template`) and `<prefix>_check.png`.

## Usage

``` r
write_env_thinning(x, dir, prefix = "presences_envThinned")
```

## Arguments

- x:

  An `env_thinning`.

- dir:

  Output folder.

- prefix:

  File name prefix.

## Value

The paths of the written files, invisibly.

## Examples

``` r
# see ?thin_environment
```
