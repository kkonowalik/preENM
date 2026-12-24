# Download a GBIF recording-effort table

Runs the SQL query of
[`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md)
as a GBIF download (package `rgbif` \>= 3.8). **A GBIF account is
needed**, and its credentials must be stored as environment variables,
never in your scripts: run `file.edit("~/.Renviron")` (or
`usethis::edit_r_environ()`), add the three lines

    GBIF_USER=your_user_name
    GBIF_PWD=your_password
    GBIF_EMAIL=your_email

and restart R. SQL downloads are marked experimental by GBIF; if your
account is refused, download the target-group species normally and count
records per cell instead. Large extents can take an hour or more. If the
connection is lost meanwhile, run the same call again: it goes on with
the download that GBIF already prepares. The function stops when GBIF
returns a table without rows. **Cite the DOI** written to
`effort_download_DOI.txt`.

## Usage

``` r
download_gbif_effort(sql, path, wait = TRUE)
```

## Arguments

- sql:

  Query from
  [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md)
  or
  [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md).

- path:

  Folder for the download and the table (re-used: an existing
  `effort_table.csv` is returned without downloading again, unless the
  `effort_query.sql` saved beside it is another query, which stops).

- wait:

  Wait for GBIF to finish (status checked every minute). With `FALSE`,
  run the same call later with `wait = TRUE` to get the table.

## Value

The path of `effort_table.csv` (or, with `wait = FALSE`, the download
key).

## Details

Queries made with preENM before 2.95.0 ask for
`occurrenceStatus = 'PRESENT'`, which GBIF renamed to `DETECTED` in
November 2026, so they find nothing; they are sent with the new word.

## Examples

``` r
if (FALSE) { # \dontrun{
q <- gbif_effort_sql(c(-32, 75, 34, 82), target = c("Silene acaulis"))
tab <- download_gbif_effort(q, "gbif_effort")
eff <- gbif_effort_rasters(tab, c(-32, 75, 34, 82))
} # }
```
