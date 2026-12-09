# Write a community matrix to CSV files

Writes the matrix (sites x species, with the site ids), the sites (with
their coordinates, completeness and why they were kept), the species
summary and the completeness of every cell.

## Usage

``` r
write_community_matrix(x, dir, prefix = "community")
```

## Arguments

- x:

  A `community_matrix` from
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md).

- dir:

  Output folder (created if needed).

- prefix:

  File name prefix.

## Value

The paths of the written files, invisibly.

## Examples

``` r
# see ?community_matrix
```
