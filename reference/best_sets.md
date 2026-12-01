# The best variable sets of a selection

The best variable sets of a selection

## Usage

``` r
best_sets(x, n = 5, size = NULL, pareto_only = FALSE)
```

## Arguments

- x:

  A `var_selection` from
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md).

- n:

  Number of sets per size.

- size:

  Optional set size(s).

- pareto_only:

  Only sets on the Pareto front.

## Value

A data.frame of sets ordered by size and mean rank, with their scores.
When no set of a requested size passes the screen, a message says at
which filter the sets of that size were lost, and the data.frame has no
rows for it.

## Examples

``` r
# see ?select_variables
```
