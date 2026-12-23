# Is the niche cut by the climate available today? Niche contiguity in two dimensions

**In plain words.** Suppose a plant is recorded up to the warmest places
that exist on its continent today. Its warm limit may then be set by the
climate available, not by the plant: it might tolerate warmer conditions
if they existed. A model fitted to today's records cannot know, and its
projections to a warmer future, where such conditions appear, may
underestimate where the plant can live. Chevalier et al. (2024) call
such a niche contiguous with the available climate, and found it in
about half of 24,944 species. `niche_contiguity()` checks a species for
it: it places the records and every climate available today in one
two-dimensional climatic space, outlines the niche, and measures how
much of its outline touches the edge of the available climate, and on
which variables. With projected climates, it says whether that edge
faces conditions that will appear (where a pre-adapted species might
expand) or disappear.

## Usage

``` r
niche_contiguity(
  points,
  env,
  projections = NULL,
  vars = NULL,
  grid = 100,
  level = 0.99,
  n = 1e+05,
  coords = NULL,
  points_crs = "EPSG:4326",
  seed = 1
)
```

## Arguments

- points:

  Records: a data.frame, CSV path, `sf` or
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html).
  Results of a filter or thinning are taken as they are (see
  [step_results](https://kkonowalik.github.io/preENM/reference/step_results.md)).

- env:

  Layers of the available climate: everything the species could have
  met, e.g. the continent or the globe
  ([terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or file paths).

- projections:

  Optional named list of rasters with the same layers (other periods or
  scenarios), e.g. `list(ssp585_2070 = env_2070)`; the names label the
  results.

- vars:

  Two layer names to use as the axes instead of principal components;
  with more than two, the components are computed from these layers. The
  result of
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  stands for its best set.

- grid:

  Number of cells per axis of the climatic space.

- level:

  Share of the records within the niche.

- n:

  Number of cells sampled from `env` and from each projection.

- coords:

  Names of the coordinate columns, if not recognised.

- points_crs:

  CRS of the coordinates.

- seed:

  Seed for the cell samples.

## Value

A list of class `niche_contiguity`: `magnitude` (the contiguity
magnitude), `direction` (per variable: the mean change towards the
contiguous perimeter, positive = its high end), `projections` (per
projection: shares of the space appearing and disappearing, share of the
contiguous perimeter facing each, and the projected magnitude), `grid`
(the cells of the space: axis values, `available`, `niche`, `perimeter`,
`contiguous`, and per projection `available_<name>`), `records` and
`available` (scores, the records with `contiguous` for those in
contiguous cells), `pca` (loadings and variance explained, or `NULL`
with `vars`) and `settings`. See
[`plot_niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/plot_niche_contiguity.md).

## Details

[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
asks the related question variable by variable, and for the calibration
area of a model rather than all the climate available.

**Method** (after Chevalier et al. 2024):

1.  The available climate (`env`, sampled at `n` cells) and the records
    are placed in a two-dimensional space: the first two principal
    components of the available climate (on the correlation matrix), or
    two variables named in `vars`.

2.  The space is cut into a `grid` x `grid` lattice; a cell is available
    when at least one sampled cell of `env` falls in it (the grid
    approach of Chevalier et al. 2024, who used 250 x 250 for the
    globe). Gaps of one cell between sampled cells are closed (one
    dilation and one erosion), and holes inside the available space are
    filled, so only its outer limit counts; the printout warns when the
    closing adds more than 10% of the space, a sign that the grid is too
    fine for the sample.

3.  The niche is the region of a Gaussian kernel density of the records
    that contains `level` (99%) of them. The kernel extends slightly
    beyond the records, so the niche can touch or overlap the limit of
    the available climate.

4.  The contiguity magnitude is the share of the niche perimeter (niche
    cells next to non-niche cells) that touches or overlaps the limit of
    the available climate (perimeter cells that are not available, or
    that have an unavailable neighbour). 0 = the niche lies inside the
    available climate; contiguity above 0 means that part of the niche
    limit may be set by the climate available, not by the species.

5.  The direction: for the contiguous part of the perimeter, the
    variables whose high or low end it faces (from the principal
    component loadings).

6.  With `projections` (the same layers in other periods or scenarios),
    the conditions that appear (available in the projection, not today)
    and those that disappear; the share of the contiguous perimeter that
    faces appearing conditions (where a pre-adapted species could
    expand) and that faces disappearing ones; and the contiguity
    magnitude with the projected climate as the available one (the niche
    held fixed). An increase means that the available climate retreats
    from the niche, a decrease that it opens beyond the current limit
    (Chevalier et al. 2024).

**Differences from Chevalier et al. (2024).** They used a multivariate
plug-in bandwidth for the kernel; this function uses the normal
reference bandwidth on axes rescaled to 0-1 (as ecospat and
[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)).
They delimited the niche from range polygons; here it is from records,
so sampling bias in the records shapes the niche (thin them first:
[`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md),
[`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)).

**Limits.** Contiguity shows that the niche *may* be truncated by the
available climate, not that it is: a species may truly end where the
available climate ends. Two axes omit the variation of the others (the
printout gives the variance they explain); repeat with `vars` on the
variables that matter. The magnitude depends on `grid`, on `level` and
on how much of the world `env` covers: the available climate should be
everything the species could have met, and the same `grid` must be used
to compare periods. For one variable at a time, and for the calibration
area of a model, use
[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md).

**Status and what to vary.** Adapted from Chevalier et al. (2024) to
records and to any region. Vary `grid` (e.g. 50, 100, 250), `level` and
the axes (`vars`).

## References

Chevalier, M., Broennimann, O., Guisan, A. (2024) Climate change may
reveal currently unavailable parts of species' ecological niches.
*Nature Ecology & Evolution* 8, 1298-1310.
[doi:10.1038/s41559-024-02426-4](https://doi.org/10.1038/s41559-024-02426-4)

Broennimann, O., Fitzpatrick, M.C., Pearman, P.B., Petitpierre, B.,
Pellissier, L., Yoccoz, N.G., Thuiller, W., Fortin, M.-J., Randin, C.,
Zimmermann, N.E., Graham, C.H., Guisan, A. (2012) Measuring ecological
niche overlap from occurrence and spatial environmental data. *Global
Ecology and Biogeography* 21, 481-497.
[doi:10.1111/j.1466-8238.2011.00698.x](https://doi.org/10.1111/j.1466-8238.2011.00698.x)

## See also

[`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
for one variable at a time and the calibration area.

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
nc <- niche_contiguity(sim$presence, sim$env)
nc
#> Niche contiguity: 100 records in the space of PC1 and PC2 (100 x 100 cells)
#> 
#> IN SHORT
#> - 11% of the niche perimeter touches the limit of the available climate
#>   (contiguity magnitude), facing the low end of env2, the high end of env1.
#>   There the niche limit may be set by the climate available rather than by
#>   the species, so projections towards those conditions may underestimate
#>   it.
#> - Warning: closing the gaps between sampled cells added 32% of the
#>   available space (more than 10%, preENM default, not from the literature):
#>   the grid is fine for the sample. Lower `grid` or raise `n`.
#> 
#> - Contiguity shows that the niche may be truncated by the climate
#>   available, not that it is. The niche holds 99% of the records (Chevalier
#>   et al. 2024); the two axes explain 100% of the variance. The magnitude
#>   depends on the grid, the level and the extent of `env`.
plot_niche_contiguity(nc)
```
