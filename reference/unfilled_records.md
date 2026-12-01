# Records of the whole range in the unfilled part of the niche

The whole-range records that lie in cells of the environmental space
without regional records, with their coordinates, so that they can be
mapped and checked (e.g. taxonomy, coordinates, other subspecies).

## Usage

``` r
unfilled_records(x, all = FALSE)
```

## Arguments

- x:

  Result of
  [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md).

- all:

  Return all records with their category instead.

## Value

A data.frame with `id` (row of the records used), `lon`, `lat`, `pc1`,
`pc2`, `in_region`, `niche_cell` and `category`
(`"elsewhere, available"`: conditions that occur in the region;
`"elsewhere, absent"`: conditions the region lacks).

## Examples

``` r
# see niche_coverage()
```
