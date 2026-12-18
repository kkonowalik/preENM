# Download Neotoma samples

Fetches the full downloads of Neotoma datasets (package `neotoma2`) and
returns their samples, one row per sample and taxon, all columns as
text. Find the dataset IDs in the Neotoma Explorer (export, column
`datasetid`). Process the result with
[`neotoma_records()`](https://kkonowalik.github.io/preENM/reference/neotoma_records.md).

## Usage

``` r
download_neotoma(dataset_ids, chunk = 25, cache = NULL)
```

## Arguments

- dataset_ids:

  Neotoma dataset IDs.

- chunk:

  Datasets per request.

- cache:

  Optional `.rds` file that keeps the downloads: datasets it holds are
  read from it, missing ones are downloaded and added (delete it to
  download everything again).

## Value

A data.frame of the samples of `dataset_ids`.

## References

Williams, J.W., Grimm, E.C., Blois, J.L., et al. (2018) The Neotoma
Paleoecology Database, a multiproxy, international, community- curated
data resource. *Quaternary Research* 89, 156-177.
[doi:10.1017/qua.2017.105](https://doi.org/10.1017/qua.2017.105)

## Examples

``` r
if (FALSE) { # \dontrun{
smp <- download_neotoma(c(1435, 1436), cache = "neotoma_downloads.rds")
rec <- neotoma_records(smp, taxon_regex = "^Dryas")
} # }
```
