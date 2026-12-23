# Citations of the datasets behind the retained records

The datasets that the records retained after filtering (and after later
steps, with `final`) come from, with the number of records from each,
for the reference list and for a GBIF derived dataset: GBIF asks that a
filtered subset of a download be cited through a derived dataset, which
is registered with exactly this table of dataset keys and counts.
Providers whose records were all removed are not listed. With
`fetch = TRUE` and the rgbif package installed, the title, DOI and
citation of each dataset are fetched from GBIF; otherwise (or offline)
the keys and counts are returned alone.

## Usage

``` r
cite_occurrences(x, final = NULL, fetch = TRUE)
```

## Arguments

- x:

  An `occ_filter` object from
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md).

- final:

  Optional records kept after later steps: the result of
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  or
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
  a logical vector over the rows of `x$data`, or the ids (the id column,
  e.g. `gbifID`) of the records kept in the end.

- fetch:

  Fetch titles, DOIs and citations with rgbif.

## Value

A data.frame of class `occurrence_citations`: `datasetKey`, `records`,
and with `fetch` `title`, `doi` and `citation`; ordered by the number of
records.

## Details

occCite (Owens et al. 2021) queries GBIF and BIEN and builds the
citation list of the providers of a download; `cite_occurrences()` does
it after filtering, for the records actually used.

## References

Feng, X., Park, D.S., Walker, C., Peterson, A.T., Merow, C., Papes, M.
(2019) A checklist for maximizing reproducibility of ecological niche
models. *Nature Ecology & Evolution* 3, 1382-1395.
[doi:10.1038/s41559-019-0972-5](https://doi.org/10.1038/s41559-019-0972-5)

Owens, H.L., Merow, C., Maitner, B.S., Kass, J.M., Barve, V., Guralnick,
R.P. (2021) occCite: tools for querying and managing large biodiversity
occurrence datasets. *Ecography* 44, 1228-1235.
[doi:10.1111/ecog.05618](https://doi.org/10.1111/ecog.05618)

## See also

[`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md),
[`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md)

## Examples

``` r
# see ?record_provenance
```
