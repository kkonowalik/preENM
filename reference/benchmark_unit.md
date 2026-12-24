# One benchmark unit: a realisation, its prediction and its diagnostics

The building block of
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md).
A unit holds one realisation of one species-landscape scenario: the
known truth (the generating occurrence probability), the observation
realisation drawn from it (records, background, and optionally the
realised occurrence of every cell), the prediction of a model fitted to
that realisation (with any software), and every diagnostic computed for
it.

## Usage

``` r
benchmark_unit(
  scenario,
  truth,
  prediction,
  diagnostics = NULL,
  replicate = 1,
  treatment = "default",
  direction = NULL,
  support = NULL,
  records = NULL,
  background = NULL,
  occurrence = NULL,
  regions = NULL,
  env = NULL,
  prevalence_target = NA_real_,
  pb_ratio = NA_real_,
  control = FALSE,
  cells = NULL,
  seed = 1
)
```

## Arguments

- scenario:

  Name of the species-landscape scenario. All replicates of a scenario
  stay on one side of the development/evaluation split.

- truth:

  The generating occurrence probability (0-1): a
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html)
  or a numeric vector over cells.

- prediction:

  The prediction of the model fitted to this realisation, on the same
  cells (raster or vector, 0-1).

- diagnostics:

  Diagnostics on the same cells: a named list of rasters or vectors, or
  a multi-layer
  [terra::SpatRaster](https://rspatial.github.io/terra/reference/SpatRaster-class.html).

- replicate:

  Replicate number within the scenario.

- treatment:

  Name of the treatment (e.g. a background design).

- direction:

  Per diagnostic, `"higher_worse"` (default; e.g. a dissimilarity index)
  or `"higher_better"` (e.g. local point density).

- support:

  Per diagnostic, what it was built from: `"presence"` (the presences
  alone) or `"all"` (the full training sample); reported separately.
  `NA` when not applicable.

- records, background:

  The presence records and background points of the realisation
  (data.frames), stored for the fingerprint and the bundle.

- occurrence:

  The realised occurrence (0/1) of every cell, drawn from `truth`, for
  the discrimination and achieved prevalence.

- regions:

  Named list of the regions: polygons (`sf`,
  [terra::SpatVector](https://rspatial.github.io/terra/reference/SpatVector-class.html)
  or an M), logical rasters, or one logical value per cell (default: all
  cells, `within`).

- env:

  Predictor values of the cells (raster or matrix), for the response
  recovery.

- prevalence_target:

  The target ecological prevalence of the scenario, if one was set.

- pb_ratio:

  The presence:background ratio of the training sample.

- control:

  `TRUE` for a negative control scenario (see
  [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)).

- cells:

  Optional cell numbers to evaluate (default: all cells with truth and
  prediction).

- seed:

  Seed of the random key that breaks ties between cells when cells are
  ranked (stored, so that it is reproducible elsewhere).

## Value

A list of class `benchmark_unit`.

## Details

**Pairing is enforced by the structure.** All diagnostics to be compared
are stored in the same unit, so they share the sampled records, the
background realisation and the fitted prediction by construction: a
diagnostic computed on another realisation cannot be added to a unit.
Units carry fingerprints (MD5 checksums) of the realisation (records,
background, prediction) and of the evaluation set (truth, cells,
regions);
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
refuses two units of the same scenario, replicate and treatment (their
diagnostics would not be paired) and treatments of one replicate
evaluated on different evaluation sets.

**Regions** are the uses scored separately: e.g. `within` (the sampled
region), `transfer` (the region projected to, outside it) and, for the
truncation scenario set, `omitted` (the projection cells whose
environment lies outside that of the sampled region). With `env`, the
recovery of the response is scored too (see
[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)).

## References

Leroy, B., Meynard, C.N., Bellard, C., Courchamp, F. (2016)
virtualspecies, an R package to generate virtual species distributions.
*Ecography* 39, 599-607.
[doi:10.1111/ecog.01388](https://doi.org/10.1111/ecog.01388)

## See also

[`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md),
[`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md),
[`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)

## Examples

``` r
sim <- simulate_enm_data(seed = 1)
u <- benchmark_unit("sim", truth = sim$truth,
                    prediction = sim$models[["GLM"]],
                    diagnostics = list(noise = terra::init(sim$truth,
                                                           "cell") %% 7))
u
#> Benchmark unit: scenario 'sim', replicate 1, treatment 'default'
#>   4800 cells; regions: within; diagnostics: noise
```
