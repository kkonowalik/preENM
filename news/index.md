# Changelog

## preENM 2.95.1

A second review of version 2.95.0, with all tests, the downloads and the
modelling programs run again. **Results that can change for the same
input** are listed first.

- **CHELSA moved to another server.** Its former address refuses every
  request (“403 Forbidden”), so
  [`chelsa_monthly_urls()`](https://kkonowalik.github.io/preENM/reference/chelsa_monthly_urls.md),
  [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md)
  and
  [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md)
  of all earlier versions no longer work. They now use the address given
  in the data records of EnviDat. Files that you have already are kept
  and are not downloaded again. If a server refuses a request in future,
  the message says so instead of pointing to your connection.
- **Maps in kilometres or feet were read as if they were in metres.**
  Projected maps are mostly in metres, but some national and state grids
  are in US feet. Cell sizes, radii and distances were then wrong by the
  factor between the units (3.3 for feet) in
  [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md),
  [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md),
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md),
  [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md),
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md),
  [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md),
  [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md),
  [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md),
  [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md),
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md),
  [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md),
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  the range buffer and the climate window of
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  the block bootstrap of
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and the `"thickening"`, `"aggregation"` and target-group backgrounds
  of
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md).
  The unit is now read from the CRS. **Maps in metres and in longitude
  and latitude give the same results as before**, but for the two points
  below.
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  says so when the `crs` you give is not in metres.
- **[`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md)
  with a raster of roads or settlements in another projection** still
  marked some cells next to a source and could miss one. A cell is now
  marked when the centre of a source cell lies in it (or, for a coarse
  raster, when its own centre lies in a source cell). Only the part of
  the raster under your grid is read, so a global file no longer takes
  long.
- A radius that is a whole number of cells could lose its outer ring to
  rounding in
  [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md)
  with `radius_unit = "km"`,
  [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  and
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md).
- **An interrupted download was taken for the whole file** by
  [`download_shoreline()`](https://kkonowalik.github.io/preENM/reference/download_shoreline.md)
  and
  [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md),
  which then failed each time until the file was deleted by hand. A file
  now gets its name only when it is complete, and a damaged one is
  downloaded again.
- **Layer names such as those of CHELSA’s files**
  (`CHELSA_bio1_1981-2010_V.2.1`) are not valid names in R, and several
  programs stop at them with an error that does not say so.
  [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  and
  [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  now name the layers and how to change them,
  [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md),
  [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  and
  [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  warn, and
  [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)
  writes a formula that works with them. Maxent takes such names as they
  are.
- [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  names the output folders when it is given the folder above them.
- Points given as `SpatVector` or `sf` without any other column are read
  ([`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
  and others stopped).
- [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
  says when no cell is complete enough and the matrix is empty, and
  [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md)
  stops there with the reason.

## preENM 2.95.0

A review of how the functions work together: maps are now passed from
step to step as records and areas already were, and what one step knows
is no longer lost in the next. **Results that can change for the same
input** are listed first.

- **Months without rain were missing in regions of CHELSA.** CHELSA’s
  files declare a NoData value that their data type cannot hold, and
  GDAL put 0 in its place.
  [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md)
  with `extent` therefore saved 0 mm of precipitation as missing, and
  the indices were missing wherever a month is dry. Temperatures,
  regions with rain in every month and CHELSA-TraCE21k, whose files
  declare no NoData value, were not affected. **If your region has dry
  months, run the download again**, which finds such files and replaces
  them, and then the indices with `overwrite = TRUE`.
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  warns about such files.
- **[`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
  wrote 0 instead of missing outside M** for files with such a NoData
  value, that is the monthly and the bioclim files of CHELSA V2.1
  downloaded whole: 0 mm, or -273.15 deg C for temperatures. If you
  cropped them with `mask = TRUE`, crop them again with
  `overwrite = TRUE`. Files with a usable NoData value, or with none,
  such as those of CHELSA-TraCE21k, were cropped correctly.
- **[`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)
  took buildings from beside a cell, or missed some in it.** The GHS
  file is in the Mollweide projection, where cells of longitude and
  latitude are slanted. The summary of GDAL that the function used reads
  a rectangle between two corners of such a cell. Near Greenwich this is
  about the cell; in Siberia, eastern Asia and South America it reached
  beside the cell (up to several times its area), and in North America
  and Australia it left out part of it: with the real file, the maximum
  was too low in half of the cells around Denver. So
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  could keep a record in a town (`ghs_dense`, `ghs_building_nearby`) or
  remove one beside it. Mean and maximum now come from the cell itself.
  Layers built before are built again when you run the function; run the
  filter again too. Large regions take longer.
- **[`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md)
  with a raster of roads or settlements in another projection** marked
  cells beside the sources in the same way. It now marks the cells that
  hold them. Vector data, such as those of OpenStreetMap, were not
  affected.
- **[`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  ignored the criteria of the evaluation.** After
  `evaluate_models(criteria = c(AUC = "max", MAEbal = "min"))` it still
  built the Pareto front from AUC and MAE, so the two printouts could
  name different best models. It now takes the criteria and the
  tolerance of the evaluation, unless you give others. Nothing changes
  with the default criteria.
- **[`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
  measures an equal-area raster on its own grid.** A raster in EPSG:3035
  or another Lambert azimuthal or Albers equal-area projection was moved
  to a second projection centred on it. Its cells then lay askew, and
  too many AOO cells and locations touched them: a block of 50 x 50 km
  got an AOO of 2604 instead of 2500 km2 and 32 locations instead of 25.
  Rasters in longitude and latitude or in other projections are measured
  as before.
- **Merged records of other sources were lost in the filter.** After
  `merge_occurrences(GBIF = ..., herbarium = ...)`,
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  read only GBIF’s coordinate columns, which are empty for the other
  sources, and removed their records as “invalid_coordinates”. It now
  uses `lon` and `lat` for these rows.
- **Records of absence passed as presences.** GBIF downloads can hold
  records of a species that was looked for and not found.
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  now removes them from presence-only data as `absence_record`; the
  absences of surveys (see `data_type` in
  [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md))
  stay.
- **Files with several layers.**
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  read only the first layer of each file (with a warning) or list
  element (without one). Every layer is now a model, as in
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md);
  biomod2 writes such files.
- **Maxent’s output.**
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  took every grid in the folder for a prediction, also the maps of
  clamping and novelty that Maxent writes beside it and the summaries
  over replicates (`_stddev`, …), so that
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  and
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  treated them as models. They are now left out, and the grids get the
  coordinate system of the layers written by
  [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md),
  or that given in `crs`.
- **[`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  with a novelty map in another coordinate system.** The points of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  were placed on the map as if they were in its coordinates, which
  stopped with “No points with a prediction and a novelty value”, or
  could have read wrong cells where two systems in metres overlap. The
  table now remembers its coordinate system.
- **Maps go from one step to the next.** The results of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md),
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  and
  [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md),
  and named lists of maps, are taken wherever prediction maps are:
  evaluation, range metrics, null models, niche overlap, ignorance maps,
  trends, velocities and design bias. For example,
  `range_metrics(list(present = ens1, future = ens2), thresholds = 0.5)`.
  Evaluation and ensembles take the same files, folders and lists, and
  name the models alike.
- [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  takes the table of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  as it is, one result per model, and the thresholds of
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md).
- [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  takes `sf` and `SpatVector` points, any CSV file and the result of a
  thinning function. Target groups
  ([`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md),
  [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md))
  keep the observer and count columns of `sf` points, and read thinned
  records in the coordinates they were thinned in.
- **[`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  and
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  now work with the program itself.** In a first test with Maxent 3.4.4
  the written script stopped with “Output directory does not exist”, and
  reading the full model together with the folds, as the article does,
  stopped because Maxent reports test records only for the folds.
  [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  now makes the output folders (its scripts make them again when they
  are missing) and checks the shape of the cells before it writes any
  file, and
  [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
  joins the tables. Its `evaluation` no longer counts Maxent’s
  “(average)” row as a run.
- **biomod2.** New
  [`biomod2_cv()`](https://kkonowalik.github.io/preENM/reference/biomod2_cv.md):
  the predictions of the runs at their held-out points, with
  coordinates, for
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
  [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
  and
  [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md).
  `to_biomod2(full_models = TRUE)` adds the full models, which biomod2
  otherwise leaves out when it is given folds.
  `replicate_sufficiency(full_models = "only")` stops when there are
  none instead of using the runs.
  [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  stops when it gets both `absence` and `background`, which biomod2
  itself refuses, and
  [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
  says what to set when biomod2 returned no scores. The article says
  that maxnet, loaded with biomod2, hides
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md):
  write
  [`preENM::thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md);
  and that biomod2 4.3-4-8 can project only when it writes to the
  working directory.
- **[`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)**
  returns the folds of the presences and of the background apart, as
  [`voluModel::maxent_3D()`](https://hannahlowens.github.io/voluModel/reference/maxent_3D.html)
  takes them since voluModel 0.2.4. With the single vector of before it
  fitted nothing and only warned.
- **The other modelling programs.** The code of the articles on other
  programs and on Hmsc was run with the programs themselves, and
  corrected where it failed: the tuning of tidysdm keeps what its
  ensemble needs, and the maps of voluModel are read as they are. The
  articles and
  [`?sdm_software`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
  say which versions were used, and which functions of flexsdm, tidysdm
  and maxnet hide functions of preENM with the same name.
- **[`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)**
  also returned the layers already in the folder when another region was
  asked for, and averaged any GHS file, also the class codes of
  GHS-SMOD. It now stops in both cases and when the file holds no values
  in the region, warns when the cells are not 100 m, shows the region it
  uses, and takes a raster, an `sf` object or named numbers as `extent`,
  so that their order no longer matters. Numbers without names are read
  as before, with a warning, because their order differs from the other
  functions.
- **Downloads of another region.**
  [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md),
  [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md)
  and
  [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md)
  keep files already in the folder, and did so also when these held
  another region than the one now asked for. They now stop and say so,
  as does
  [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md)
  when the table in the folder came from another query.
- **GBIF’s changes of autumn 2026.** GBIF renamed the status `PRESENT`
  to `DETECTED` and `ABSENT` to `NOT_DETECTED`, so the queries of
  [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md)
  and
  [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md)
  found nothing, and the empty table became a map without any recording
  effort. The queries use the new word, also for saved ones,
  [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)
  reads both,
  [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md)
  stops when GBIF returns no rows, and
  [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md)
  warns when no row lies in the region. Names and keys now follow the
  Catalogue of Life:
  [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md)
  takes its keys as text (`c(classKey = "V2")`) and the numbers of the
  old backbone as before.
- **[`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md)
  goes on after an interruption.** When the connection is lost while
  GBIF prepares the table, the same call fetches that download instead
  of asking for a new one, also after `wait = FALSE`.
- **The downloads were run** on small regions: CHELSA, CHELSA-TraCE21k,
  SoilGrids, Neotoma, the GSHHG shoreline and ESA WorldCover. The log
  `preENM_sources.csv` now names the address of the shoreline, and the
  land cover once, in the folder you give. The second address of the
  shoreline no longer exists at NOAA and is now its copy in the Internet
  Archive. A region of the ecoregions is read from the saved file
  without repairing all polygons of the world first, which took minutes.
- **A summary first.** Twelve printouts that began with a table now open
  with “IN SHORT”: those of
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md),
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md),
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md),
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md),
  [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md)
  and
  [`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md).
  They say, for example, whether the folds tell two models apart.
- **One word for one thing** in the help, the manual and the printouts:
  dataset, held-out, recording effort, sampling bias.
- In the articles on biomod2 and on other programs, a piece of code no
  longer overwrites an object that a later one needs (such as `m`), and
  the pilot asks biomod2 for the scores it uses.
- **GBIF downloads by their path.** A GBIF table has tabs between the
  columns although it is called `.csv`, so functions given its path,
  such as `linking_distance("gbif.csv")` or
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
  stopped with “Could not detect coordinate columns”. They now read it,
  also still zipped.
- The calibration intercept was a huge number (such as -4e15) for a
  model that predicts only 0 and 1 and is wrong at some points. It is
  now found for these too; other values stay the same.
- The legend of
  [`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)
  lost a sign in PDF files, and maps with empty columns no longer warn
  that their pixels “will be shifted”; they were drawn in place.
- Clearer messages when an area is given where a raster is needed, when
  the layers of `predictions` are not named as the groups of
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
  when rasters do not share a grid, when
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  is asked for terrain or soil layers, when the `projection` of
  [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md)
  has other variables than the curves, when a table of recording effort
  has no counts, and when the predictions given to a metric are missing
  or of another length (a mistyped column name gave a number or an
  obscure error).
- **The code of the manual was run**, on simulated data and, for
  biomod2, Maxent and the other programs, with the programs. Pieces that
  failed because they used an object of another section, a folder that
  did not exist or a function with other arguments are corrected.
- The regions of
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md),
  [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
  and
  [`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md)
  can be polygons or an M, besides rasters.
- `rmm_table(filter = , object = TRUE)` stopped with an error; it now
  returns the object. A filter that leaves no record no longer stops at
  its summary table.
- The summary of
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  left out the share of records inside M when the records are in groups;
  it now gives it for each group.
- [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  no longer takes a period named “present” or “0ka” for past climate
  because the name of its palaeoclimate dataset stands beside it.

## preENM 2.94.1

- The installed package is smaller: on Linux and Windows below the 5 MB
  above which `R CMD check` reports the size, on macOS 5.4 MB. The logo
  in the help is now stored with 256 colours, a fifth of its former
  size; it looks the same. “Get started” shows two of the simulated
  models instead of four.
- The example of
  [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)
  is faster; it was close to the 5 seconds that CRAN allows. No function
  has changed.

## preENM 2.94.0

The functions now work together without unpacking, and comparing the
breadth of niches known from different numbers of records is more
reliable. **Results that can change for the same input** are listed
first.

- **[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  skipped data sets with a constant variable.** When one variable had a
  single value in a period, product or region (e.g. no snow in a warm
  one), the whole data set was left out of the collinearity screen
  without a word (for a region, the table said so), so two other
  variables strongly correlated only there could pass as compatible. The
  constant variable is now judged from the other data sets and all other
  pairs as usual, with a message. Repeat selections in which a variable
  is constant somewhere.
- **Thresholds and maps on different scales.**
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  writes 0-1, while maps may be on 0-1000.
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  and
  [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
  divided a 0-1 threshold again;
  [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md),
  [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  and
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  compared it with a 0-1000 map as it was. Every function now takes a
  threshold on either scale, and
  [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md)
  has the argument `rescale`.
- **Projected `sf` records.**
  [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md)
  returned their coordinates in metres in columns named `lon` and `lat`,
  [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md)
  returned none, and
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
  found no records. Records given as `sf` now come back as a table with
  `lon` and `lat` in degrees, and
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
  merges inputs in different coordinate systems.
- **The result of one step is the input of the next**: records from
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  and
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md);
  areas from
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
  and
  [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md);
  the linking distance, the block size, the selected predictors and the
  thresholds. The new help page
  [`?step_results`](https://kkonowalik.github.io/preENM/reference/step_results.md)
  lists what each argument takes.
- [`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md) and
  [`removed()`](https://kkonowalik.github.io/preENM/reference/kept.md)
  also work on
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
  and
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md):
  `env[[kept(vs)]]` holds the best set of predictors.
- **[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  compares breadths pair by pair**: `breadth_ratio` with an approximate
  95% interval, at the number of records of the smaller group of each
  pair, and `breadth_adjusted` from all records of a group. One small
  group no longer costs the others their records, as with
  `breadth_equal`, which is kept. In 1440 simulated pairs the
  uncorrected breadth of the smaller group was 2 to 23% too large on
  average, the ratio between 4% too small and 11% too large; the
  interval held the truth in 92%. The printout names the broader niche
  or says that the two cannot be told apart. With `space = "pca"`,
  `vars` was ignored; it now chooses the predictors.
- `delimit_m(method = "buffer", buffer_km = )` and
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  no longer stop for want of a linking distance that the method does not
  use.
- **No verdict where nothing can be judged.**
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md),
  [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
  and
  [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)
  gave a verdict for records that all lie in one or a few cells; they
  now say that there are too few places. In
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  a variable with one value at all records is “cannot be judged” instead
  of truncated or inside M.
- Clearer messages: a layer that is constant over the area is named
  (several functions stopped with an error of
  [`prcomp()`](https://rspatial.github.io/terra/reference/prcomp.html)),
  inputs without records are named or left out, and points without a
  coordinate system are read as longitude and latitude everywhere, or
  refused when they cannot be.

## preENM 2.93.0

Three papers of 2026-2027 are worked into the package, and two errors
found on the way are corrected. **Results that can change for the same
input** are listed first.

- **Samples of large rasters covered too little of the south.** The
  internal function that draws random cells took a few too many, sorted
  them from north to south and kept the first ones, so that on a raster
  without gaps about the southernmost sixth was never sampled. It
  affected rasters with more cells than the sample: the backgrounds of
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  (10,000 cells), the environment of
  [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md),
  and the sampled correlations, weights, quantiles and summaries of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md),
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md),
  [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md),
  [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md),
  [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md),
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md)
  and
  [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md).
  Repeat analyses of large rasters; expect the largest changes in
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  and where conditions differ from north to south.
- **[`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  at the edge of the environment.** The occupancy is the density of
  records over that of the environment. Where the environment ends, the
  second is almost zero, and a group with few records (a wide kernel)
  got its highest occupancy in a few cells outside the environment,
  which distorted D and made its niche look narrow. The environment now
  ends at the lowest density at any background point, as in ecospat.
- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  weights the background by the area of the cells on longitude/latitude
  rasters. Every cell counted alike before, so high latitudes counted
  too much.
- **New:
  [`accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/accuracy_by_novelty.md)**,
  with
  [`plot_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/plot_accuracy_by_novelty.md)
  and
  [`write_accuracy_by_novelty()`](https://kkonowalik.github.io/preENM/reference/write_accuracy_by_novelty.md):
  does the model still work in new conditions? Any metric of
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  in classes of any novelty or coverage layer, after Bennion et
  al. (2027), with bootstrap intervals, one threshold for all classes,
  and “cannot be judged” where points are too few. The map shows where
  the model works or fails; with `taxon`, it counts the species below
  the limit in each cell and the printout names the gaps by species and
  by conditions. Manual: new section 19.4; fossil validation is now
  19.5.
- `extrapolation_risk(survey = )`: the new layer `coverage` says how
  well the conditions of each cell were covered by surveys of any
  species, from 0 (never) over 0.5 (in proportion to how common they
  are). It needs no model.
- `uncertainty_environment(predictor_error = )` sets the error of the
  predictors beside the error that uncertain coordinates cause, and says
  for each record which is larger, after Moudry et al. (2026). It takes
  numbers, rasters of errors or a
  [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md)
  result.
- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md)
  says how far each niche can be trusted: `cells` and `tier` (after
  Rahimi & Jung 2026), `stability` under resampling and `kernel_ratio`.
  `breadth_equal` compares breadths at equal numbers of records: in
  simulations of equal niches, breadths differed by up to 25% with the
  default smoothing and by at most 4% (19% in one case with 10 records)
  with `breadth_equal`. `bandwidth = "common"` smooths all groups alike,
  and `overlap_scenarios(bandwidths = )` compares the choices.
- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
  tests whether the records in the region are a random sample of its
  conditions (`region_D`, `region_D_null`, `region_D_p`); with a range
  map as `region` this shows uneven recording.
- [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md)
  names likely unit differences (powers of ten, kelvin), such as
  isothermality in percent in one product and as a fraction in another.
- Help and manual cite Rahimi & Jung (2026), Moudry et al. (2026) and
  Bennion et al. (2027) where they apply, also in
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md),
  [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md),
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md),
  [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)
  and
  [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md).

## preENM 2.92.1

- Records given as `sf` or `SpatVector` without a coordinate system work
  again in
  [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md),
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md),
  [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md)
  and `delimit_m(survey = )`; they had stopped with “input crs is not
  valid”. An internal helper had been defined twice with different
  behaviour, and the later definition replaced the other. Points without
  a coordinate system are taken to be longitude and latitude, as
  elsewhere in the package.

## preENM 2.92.0

The remaining fixes of a review of the whole package. Most concern
unusual input; **results that can change for ordinary input** are listed
first.

- **Uniform backgrounds follow the area.** On a longitude/latitude
  raster the cells shrink towards the poles.
  `sample_background("uniform")` now draws cells in proportion to their
  area; with every cell equally likely, a global background had a third
  of its points beyond 60 degrees north and south, where 13% of the area
  lies. The same holds for
  [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md),
  and for the random points and cells behind
  [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md),
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md),
  [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md),
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  and the functions that draw a uniform background.
  `area_weighted = FALSE` in
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  and
  [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md)
  brings the earlier draw back; projected rasters are not affected.
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md),
  [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md)
  (new column `area_km2`) and
  [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)
  give shares of the area instead of shares of the cells. Tested on
  virtual species of known density (`validation/validate_defaults.R`):
  models came closer to the truth on wide and global rasters and did not
  differ on a regional one, and a 5% test with
  [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md)
  raised 3% false alarms instead of 39-43%.
- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  says how sure it is. `truncated_*` is as before, but is TRUE for about
  half of the ends of a species that uses M at random. The new
  `verdict_low` and `verdict_high` tell `"truncated"` from
  `"possibly truncated"`, and `"inside M"` from `"probably inside M"`,
  with the number of records taken into account (`conf`). Making the
  strict verdict the default was tested and rejected: it misses most
  real truncation. Layers that are constant in M are left out with a
  message; they had been reported as truncated at both ends.
- [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
  no longer joins two people through their initials: “John Smith” and
  “James Smith” had become one cluster when a “Smith, J.” was present.
  Such a string is now ambiguous.
- [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md)
  counts every kind of synonym (homotypic, heterotypic, pro parte,
  ambiguous), not only names whose status is just “synonym”, and knows
  “provisionally accepted” names. Earlier counts of synonyms may be too
  low.
- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  centres the map of records on both sides of the 180th meridian on them
  instead of on the pole. For records more than 30 degrees from the
  centre of the map it measures links and buffers along the great
  circle: in a range of 190 degrees a 100 km buffer had reached 52 to
  198 km from its records.

Records and points:

- **Rows without coordinates** are reported and no longer shift the
  values of the rows after them.
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)
  and
  [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md)
  return one fold per row of your table, `NA` for such rows;
  [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md)
  drops them from training in every fold, and the indices of
  [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md)
  count the rows of your table.
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  and the functions for other software keep rows, observers and folds
  together.
- Decimal commas, factors, semicolon-separated CSV files and `sf`
  objects are read alike by these functions and by
  [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md),
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md),
  [`record_weights()`](https://kkonowalik.github.io/preENM/reference/record_weights.md),
  [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md),
  [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
  and the niche overlap functions.
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  accepts presences and absences in different coordinate systems; the
  absences had all been lost.
- [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
  stops when the column named in `by` does not exist, and warns when
  there is no `species` but a column that looks like it (all species had
  been thinned as one).
- `thin_km = 0` in
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  and related functions means no thinning; it had kept at most four
  records.
- [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  judges whether a land-cover layer holds fractions or percentages from
  the whole layer, not from the values at the records; `layer_units` in
  [`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md)
  sets it by hand.
- [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md)
  reads the year of full dates; they had been “unknown”.
- [`download_neotoma()`](https://kkonowalik.github.io/preENM/reference/download_neotoma.md)
  fetches the datasets its cache lacks; a cache of other datasets had
  been returned as it was.

Predictors:

- [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md)
  assigns `regions` in the coordinate system of the reference also for
  data sets in another one.
- [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md)
  finds WorldClim names (`wc2.1_30s_tmax_01.tif`).
- [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md)
  names the files it reads instead of computing.

Crashes and misleading messages:

- [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  works with a single model,
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
  with a raster in metres without coordinate system and with a threshold
  rule that leaves no suitable area at the baseline, and
  [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
  with a raster that leaves one size to test.
- [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  and
  [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)
  say that agreement cannot be judged from one run or from ties (they
  had printed `NA` and `Inf`).
  [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)
  ranks the models that all designs share.
- [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)
  explains that records at one place are not enough.
- [`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md),
  [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
  and the benchmarks leave your own random numbers as they were.

Documentation: pages of Thuiller (2004) and volume of Makinen et
al. (2026) corrected;
[`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
says that the presences should be held out from fitting; three help
pages reworded. The download functions have tests that need no network,
and slow tests are skipped on CRAN.

## preENM 2.91.0

- **One prediction scale per model.** Maps on 0-100 or 0-1000 (e.g. from
  biomod2) are brought to 0-1 by their largest value. That value was
  judged for every layer on its own, so a future with little suitable
  area, whose values stayed below 100 on the 0-1000 scale, was divided
  by 100 instead of 1000 and came out ten times too suitable. All maps
  of one model are now judged together and divided by one number.
  **Results computed from maps on 0-100 or 0-1000 with earlier versions
  may change** in
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md),
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md),
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md),
  [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md),
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  and
  [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md):
  run them again if the largest value of one map was below a tenth of
  another’s. Results from maps on 0-1 do not change, unless a map had
  values above 1 (see below).
- [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
  uses one scale per algorithm, read from the column `algorithm` (or
  `model`) of `design`, and one for all layers when there is none.
- [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  puts the null models on the scale of the observed model; each had been
  judged alone, which could inflate the share of the change due to the
  sampling design.
- [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md)
  reads `newdata` on the scale of the withheld predictions, and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  now divides new data by the scale the mapping was fitted on (it had
  used them undivided).
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  is documented and takes `rescale`.
- `rescale` also accepts the scale itself, in every function that has
  it: `rescale = 1000` for biomod2, or one number per model or layer.
- Predictions slightly above 1 are kept: a model with a maximum of 1.02
  had been taken for 0-100 and divided by 100. Up to 1.5 is now read as
  the 0-1 scale (preENM default, not from the literature), with a
  message.
- The scale is judged from the range stored with a raster as well as
  from the cells or points read. Doubtful cases give a warning: maps of
  one model that would be judged differently on their own, and models on
  0-100 beside models on 0-1000.
- [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  divides fixed thresholds on 0-100 or 0-1000 like the predictions (they
  had been compared with rescaled predictions as they were),
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md)
  scores the points on the scale of the maps, and
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
  no longer mixes a rescaled table with raw maps.
- The manual (section 17.3) and the help of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  describe the rules.

## preENM 2.90.1

- [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md):
  the rules now carry their usual abbreviations, as in Liu et
  al. (2013): `equal_ss` is `minDSS` (the smallest difference between
  sensitivity and specificity, “DSS” in Hellegers et al. 2025) and
  `prevalence` is `equalPrev`. The former names, and `DSS`, are still
  accepted, with a message. The manual (section 22) and the help say
  which name each rule has in Liu et al. (2005, 2013), the
  PresenceAbsence package, Maxent and Hellegers et al. (2025); the
  manual had called `equal_ss` “DSS”, which did not match the name on
  the figure.

## preENM 2.90.0

- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  follows up Barbosa (2026, *Biodiversity Informatics* 20, 81-88), whose
  “cluster mean distance” it already offered as `method = "adaptive"`:
  - New methods `"adaptive_width"` (each cluster buffered by half its
    width, the narrowest band holding its records; for elongated
    clusters along coasts, rivers or mountain ranges) and
    `"adaptive_invdist"` (a buffer around every record whose radius
    grows with how close the other records are).
    [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
    compares all three adaptive methods by default.
  - New `barrier` (and `barrier_km`), the “future development” Barbosa
    proposed: records on two sides of a mountain chain, lake, strait,
    city or motorway (or, for aquatic species, of land) are not joined,
    links across a barrier neither link clusters nor carry corridors,
    and the barrier is cut out of M keeping only the parts that hold
    records, so a buffer cannot spill over a barrier onto ground without
    records. It works with every method.
  - New `survey`: M cut to the area a target group shows to be surveyed.
    The adaptive buffers infer survey from the species’ own records,
    which leaves out ground surveyed without finding the species,
    exactly the background that shows where it is absent; the records of
    a target group show survey wherever it happened.
- New
  [`survey_area()`](https://kkonowalik.github.io/preENM/reference/survey_area.md)
  and
  [`plot_survey_area()`](https://kkonowalik.github.io/preENM/reference/plot_survey_area.md):
  the area a target group shows to be surveyed. By default (`"spacing"`)
  every record covers a circle as wide as the distance to its 5th
  nearest record and isolated records only a small circle, so the area
  follows where the group was recorded; Barbosa’s buffers are offered
  too, with a warning that one large cluster makes them reach far beyond
  the records.
- New section on proniche (Barbosa & Tarroso 2026), true presence-only
  models, in the article “preENM with other modelling software”: no
  converter is needed, but its predictions (counts of envelopes,
  similarities, densities) must be brought to 0-1 before preENM’s
  evaluation, ensembles and thresholds, and evaluation without absences
  rests on the Boyce index. Section 15 points to it for species with too
  few records for a background model.

## preENM 2.89.1

- The manual section on
  [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md)
  moves from 21.1 to 15.1, among the final checks before modelling: the
  number of runs and background sets is chosen before the full run, from
  a pilot. It now says what the pilot is (the predictions of the
  individual models of a small run, never an ensemble) and how to get it
  from biomod2, from Maxent and from any other software.
- Plots no longer use `geom_errorbarh()` or the `label.size` of
  `geom_label()`, both deprecated in ggplot2 4.0 (benchmark and velocity
  plots).

## preENM 2.89.0

- New
  [`replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/replicate_sufficiency.md),
  [`plot_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_replicate_sufficiency.md)
  and
  [`write_replicate_sufficiency()`](https://kkonowalik.github.io/preENM/reference/write_replicate_sufficiency.md)
  (manual section 21.1): how many runs and background (pseudo-absence)
  sets are enough? From models already fitted (a pilot), a nested
  analysis of variance splits the noise of the predictions in every cell
  between sets and runs within a set, and the Monte Carlo error of the
  ensemble mean follows for any number of each (Koehler et al. 2009).
  The printout gives the error of the pilot, the cheapest design that
  brings it below a tolerance (with an optional cost of a set relative
  to a run, the optimal allocation of two-stage sampling; Cochran 1977),
  the share of the error due to the sets (more runs cannot reduce it), a
  bootstrap interval of the number of sets needed, and the answer for
  each algorithm, since one algorithm may need many more replicates than
  another. Per-cell variances from a few sets are moderated by empirical
  Bayes (Smyth 2004), without which the 90th percentile of noisy
  estimates overstates the need. Besides the mean map it judges the
  binary map (cells expected to change class), the map of the SD between
  models, variable importance (is the order of the variables resolved?)
  and evaluation scores (is the order of the algorithms resolved?). It
  reads rasters at a sample of cells, matrices and long tables, and
  biomod2’s model names and the tables of
  [`get_evaluations()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)
  and
  [`get_variables_importance()`](https://biomodhub.github.io/biomod2/reference/getters.out.html)
  as they are; the biomod2 article shows a pilot.
- [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
  also reports how different two background sets of the same size are
  (`set_overlap`, `set_difference`): the part of the difference between
  models fitted to different sets that comes from the environment
  sampled, a hint before modelling.

## preENM 2.88.0

- New
  [`suitability_trend()`](https://kkonowalik.github.io/preENM/reference/suitability_trend.md),
  [`plot_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_trend.md)
  and
  [`write_suitability_trend()`](https://kkonowalik.github.io/preENM/reference/write_suitability_trend.md)
  (manual section 23.4): with predictions for many times, the trend of
  each cell shows where suitability rose, fell or hardly changed, as
  Romera-Romera et al. (2026) mapped from the Last Glacial Maximum to
  today. Per cell: the least-squares slope on the actual times, the
  change it implies over the period, the last minus the first
  prediction, and how well a straight line fits (a low r2 with a small
  slope can hide a rise and a fall); cells never above `threshold` are
  left out, and the printout gives the shares of gain, loss and little
  change. It streams through the rasters, so large layers are not read
  at once.

## preENM 2.87.0

- Joint species distribution models (new manual article “Joint species
  distribution models with Hmsc”, written for readers new to Hmsc):
  - New
    [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md),
    [`plot_community_matrix()`](https://kkonowalik.github.io/preENM/reference/plot_community_matrix.md)
    and
    [`write_community_matrix()`](https://kkonowalik.github.io/preENM/reference/write_community_matrix.md):
    the site x species matrix that joint models need, built from
    occurrence records by keeping the cells whose inventory is complete
    enough for a missing species to count as absent (Romera-Romera &
    Nieto-Lugilde 2025, *Ecography* 2025, e07340). It reads and merges
    several sources at once (data frames, CSV files, GBIF downloads),
    counting a record found in more than one source once; completeness
    is the bias-corrected Chao2 of bdvis or one minus the final slope of
    the accumulation curve, from the modelled species or a wider
    reference group. The printout grades the threshold against the 50%
    (niches, distributions) and 75% (residual associations) of
    Romera-Romera & Nieto-Lugilde (2025), flags species with few
    presences, and warns about cells kept for rare species and sites
    where all species are assumed absent; `sensitivity` and the
    threshold plot show the matrix at other thresholds.
  - New
    [`to_hmsc()`](https://kkonowalik.github.io/preENM/reference/to_hmsc.md):
    the arguments of
    [`Hmsc::Hmsc()`](https://rdrr.io/pkg/Hmsc/man/Hmsc.html) (Y,
    predictor values at the sites, formula, a spatial random level in
    km, NNGP or full) and preENM’s folds for
    [`computePredictedValues()`](https://rdrr.io/pkg/Hmsc/man/computePredictedValues.html).
    New
    [`hmsc_grid()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md)
    and
    [`hmsc_maps()`](https://kkonowalik.github.io/preENM/reference/hmsc_grid.md):
    the grid for Hmsc predictions and the predictions back as rasters,
    one per species, for
    [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
    and the rest of preENM. Hmsc in Suggests.
  - The help and the article explain the sampler and convergence, that
    residual associations are not interactions, and that a model with a
    spatial random level carries today’s residual spatial pattern into
    projections to other times, with code to compare it with a model
    without the spatial level.
- [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  points to
  [`community_matrix()`](https://kkonowalik.github.io/preENM/reference/community_matrix.md)
  for the same use of completeness.

## preENM 2.86.0

- Hindcasts can be validated against records that identify only a group
  of species, such as pollen types:
  [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
  takes `types` (which type each species belongs to), merges the
  predictions of the species of each type and scores every record with
  the merged prediction of its own type, one result row per type and
  model. New
  [`combine_taxa()`](https://kkonowalik.github.io/preENM/reference/combine_taxa.md)
  does the merge on any table of predictions, either with the largest
  prediction (`"max"`, the default: the least the chance of “at least
  one” can be, whatever the species do to each other; used by
  Romera-Romera et al. 2026, *Journal of Biogeography* 53, e70440) or
  assuming independence (`"any"`, 1 - product of 1 - p). Manual section
  19.4 explains both and suggests running both.

## preENM 2.85.0

- preENM is archived on Zenodo:
  <https://doi.org/10.5281/zenodo.25007923> (all versions; version 2.84
  is 10.5281/zenodo.25007924). `citation("preENM")` now gives the
  software as well as the paper on the model-selection method, and the
  README and the package help say so.
- New
  [`to_volumodel()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
  presences and background in three dimensions (longitude, latitude,
  depth), sampled in the depth slice nearest to each point as voluModel
  does, with preENM’s folds as `wanted_partition`, for
  [`voluModel::maxent_3D()`](https://hannahlowens.github.io/voluModel/reference/maxent_3D.html)
  (Owens & Rahbek 2023). The new section of the article “preENM with
  other modelling software” says which steps of preENM carry over to
  three dimensions (cleaning, the accessible area, folds, evaluation of
  predicted values) and which do not (thinning by cell, background,
  grain); voluModel in Suggests.
- Badges on the home page: project status, DOI and licence next to
  R-CMD-check; the CRAN and download badges are ready, commented, for
  after acceptance on CRAN.

## preENM 2.84.0

- New
  [`to_enmtools()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
  preENM’s presences and background as an `enmtools.species` of ENMTools
  (Warren et al. 2021), with the accessible area rasterized as its
  range, for ENMTools’ models, niche breadth and identity, background
  and range-breaking tests (new section of the article “preENM with
  other modelling software”; ENMTools in Suggests). ENMTools takes no
  user folds, and the printout says so.
- The website: the Articles menu now shows the section numbers of each
  article (e.g. “Predictors and their selection (4-5)”), so that a
  section can be found by its number; the home page and the package help
  no longer open with the workflow of Kass et al. (2025), which remains
  cited in section 30.1, and name the programs preENM hands its design
  to.

## preENM 2.83.0

- preENM’s data design can now go to the other widely used modelling
  programs, as it already went to biomod2 (new manual article “preENM
  with other modelling software”). Each converter takes the records,
  background points, predictors and folds prepared with preENM and
  returns them in the program’s own format, so that the models use
  exactly the points and folds preENM prepared and audited; the folds
  can be given as a function of the points table and cover the
  background too:
  - [`to_maxent()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md)
    writes the files of the Maxent Java program: presences and
    background as SWD tables, the predictors as ASCII grids, one
    training, test and background file per fold, and a script with the
    command lines;
    [`read_maxent()`](https://kkonowalik.github.io/preENM/reference/read_maxent.md)
    reads the results back (variable importance per run for
    [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md),
    Maxent’s AUCs, the prediction grids);
  - [`to_enmeval()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    the arguments of `ENMevaluate()` with `partitions = "user"`;
  - [`to_predicts()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    coordinates, values and folds for predicts and dismo;
  - [`to_sdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    the arguments of
    [`sdmData()`](https://rdrr.io/pkg/sdm/man/sdmData.html), and one set
    per fold with the held-out fold as independent test data;
  - [`to_flexsdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    `pr_ab` tables with the folds in `.part`, the background apart for
    `fit_max()`;
  - [`to_tidysdm()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    an `sf` table with the `class` factor and the folds as an rsample
    `rset`;
  - [`to_wallace()`](https://kkonowalik.github.io/preENM/reference/sdm_software.md):
    the records, the accessible area and the predictors as the files
    Wallace uploads (Wallace cannot take user folds or background, and
    the printout says so). The converters for ENMeval, flexsdm, sdm and
    tidysdm were run with those programs; the Maxent files follow its
    documented formats. ENMeval, flexsdm, maxnet, rsample and sdm are
    new in Suggests, for the tests.
- [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  shares the internal design with the new converters; its output is
  unchanged.

## preENM 2.82.0

- [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  measures prediction stability across replicates, as Grimmett et
  al. (2020, *Ecological Modelling* 431,
  109194. recommend alongside performance metrics. Where a scenario has
          two or more replicates, the SD of their predictions in each
          cell is added to every unit as the diagnostic `replicate_sd`
          and scored like any other diagnostic; it needs no truth, so it
          can be mapped from your own replicate models. `stability`
          gives the mean pairwise correlation of the replicate maps, the
          mean SD and the mean error per scenario; `stability_test`
          whether a less stable scenario is also a less accurate one
          (Spearman across scenarios, bootstrap interval from 5
          scenarios, a preENM default). The printout says it in one
          sentence; the bundle carries the new diagnostic and its script
          reproduces its scores. `stability = FALSE` turns it off.
          Manual section 28.

## preENM 2.81.0

- New
  [`rmm_table()`](https://kkonowalik.github.io/preENM/reference/rmm_table.md)
  (manual section 30, now “Reporting with ODMAP and RMMS”): the range
  model metadata standards (RMMS; Merow et al. 2019) filled from the
  same workflow objects as
  [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md),
  plus the distance thinning, the predictor layers and the thresholds.
  The cleaning tests of
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  are sorted into the RMMS cleaning fields; evaluation on
  cross-validation folds goes to the testing statistics, on independent
  data to the evaluation statistics. Returns a table of RMMS fields, or
  with `object = TRUE` an RMM object of the rangeModelMetadata package
  (new in Suggests), with numbers as numbers, ready for
  `rmmCheckFinalize()`. Fields of the algorithms can be given in
  `fields`.

## preENM 2.80.0

- New
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md),
  [`plot_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/plot_niche_scaling.md)
  and
  [`write_niche_scaling()`](https://kkonowalik.github.io/preENM/reference/write_niche_scaling.md)
  (manual section 13.1): how the niche the records describe changes with
  the grain of the layers, after Lu & Jetz (2026, *Global Ecology and
  Biogeography* 35, e70350). At each coarser grain the layers are
  averaged over the coarse cells that hold records only, the records
  keep their coordinates and count once per cell, and the niche breadth
  is measured as the generalized variance, split into the variance of
  each variable and the niche shape (the determinant of the correlation
  matrix; Lu et al. 2021). The printout says how many times wider or
  narrower the niche is at the coarsest grain, which variable drives the
  change, whether the shape changes, and whether the change comes from
  the averaging of the climate or from counting the records of a cell
  once (the breadth with duplicates kept is reported alongside). It
  gives the scale variability (coefficient of variation) and scale slope
  of Lu & Jetz, and adds the change per doubling of the cell. With
  `thin_km`, medians and 95% bands over repeated distance thinning, as
  in Lu & Jetz. Graded reading: twofold is the difference Lu & Jetz
  counted; 1.25 and 20% for the shape are preENM defaults, not from the
  literature. Fits no model.
- [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md)
  points to
  [`niche_scaling()`](https://kkonowalik.github.io/preENM/reference/niche_scaling.md);
  the internal GDAL aggregation can now be limited to the coarse cells
  that cover a window, so a regional set of records does not average a
  global layer.

## preENM 2.79.2

- A final check of the review record (seven rounds and the literature
  answers) added the references it recommended that were missing, each
  verified against Crossref and placed where it informs the reader:
  - the package help and README place preENM in the workflow of Kass et
    al. (2025), who catalogue SDM software in sdmverse;
  - new manual section 30.1 maps the four aspects of the standards of
    Araujo et al. (2019) (response variable, predictors, model building,
    evaluation) to the preENM functions that supply the evidence for
    each;
    [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
    cites them and the range model metadata standards (RMMS) of Merow et
    al. (2019);
  - [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
    [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md)
    and
    [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md):
    choosing clamping per variable and tail (Pinilla-Buitrago et al.
    2026), novel combinations of predictors (Zurell et al. 2012), curve
    inspection for extrapolation (Guevara et al. 2018), and the finding
    that unstable response functions mattered more than truncation
    (Hannemann et al. 2016);
  - [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
    and
    [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md):
    transferability tests across groups (Wenger & Olden 2012; Randin et
    al. 2006);
  - [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md):
    virtual-species practice (Meynard et al. 2019; Lotterhos et
    al. 2022), generators and sets (NicheA, Garzon-Lopez et al. 2016,
    MarineSPEED), discrimination and response recovery (Warren et
    al. 2020), and the source of the minimum-records caveat (van
    Proosdij et al. 2016);
  - [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
    (Freeman & Moisen 2008; Nenzen & Araujo 2011; Santini et al. 2021),
    [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
    (AOO as habitat times prevalence, Anderson 2023),
    [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
    (Buisson et al. 2010; Steen et al. 2017),
    [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md)
    (Gaul et al. 2020),
    [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
    (Ranc et al. 2017),
    [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
    (Smith & Santos 2020),
    [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
    (Guentsch et al. 2021),
    [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)
    (Kelling et al. 2015; Johnston et al. 2018) and
    [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md)
    (occCite, Owens et al. 2021).
- Manual 30: a stray paragraph break inside a citation is removed.

## preENM 2.79.1

- Thirteen help pages open with an “In plain words” paragraph, a
  concrete situation and what the function answers, which becomes the
  Description of the page while the technical text follows in Details:
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
  [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md),
  [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md),
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md),
  [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md),
  [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md),
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md),
  [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md),
  [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md),
  [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md),
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md),
  [`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md)
  and
  [`anomaly_climate()`](https://kkonowalik.github.io/preENM/reference/anomaly_climate.md).

## preENM 2.79.0

- New
  [`climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity_sensitivity.md)
  and
  [`plot_climate_velocity_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity_sensitivity.md):
  climate velocity over a range of bins (or widths) from one reading of
  the layers, drawn as Fig. 2 of Hamann et al. (2015): the median
  velocity with its interquartile band, and the shares of the area
  without an analogue and with velocity 0. The printout marks the
  settings with more than 10% of the area without an analogue or more
  than half unchanged, and the range between them. A member of the
  sensitivity family.
- [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
  accepts an unnamed vector of `thresholds` (e.g. `seq(0.1, 0.9, 0.1)`),
  and `plot_biotic_velocity(type = "thresholds")` draws every velocity
  against the threshold.
  `plot_suitability_velocity(type = "convergence")` draws the velocity
  against the number of levels.
- Velocity maps
  ([`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md),
  [`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md),
  `plot_biotic_velocity(type = "map")`) use by default a continuous
  colour bar on a logarithmic scale, as in the maps of Hamann et
  al. (2015), with cells of velocity 0 in light grey and cells without a
  match in black, their numbers in the caption; `style = "classes"`
  keeps the classes with counts in the legend. Panel titles say in words
  what forward and backward mean, and the help pages and manual explain
  them plainly (forward: losing today’s conditions; backward: gaining
  new ones).
- The manual’s climate velocity figure is now a mountainous landscape.

## preENM 2.78.3

- Plainer help and manual:
  [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  and manual 28 now start from the question a user has (does an
  extrapolation or uncertainty warning mark where the map is wrong?) and
  a worked example with a virtual species, explain error prediction,
  decision value, the retained fraction and random exclusion in plain
  words, and call the reference diagnostic of the examples and figure
  “ideal” (the true error) instead of “oracle”.
  [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md),
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md),
  [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md)
  and
  [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
  open with an “In plain words” paragraph.
- [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md):
  every citation of Chevalier et al. gives the year (2024); the plot
  labels the conditions that appear and disappear “in the projected
  climate” and names the projection in the subtitle, instead of using
  the name of the projection in the legend; the printout names the
  projected climate.
- [`mae_score()`](https://kkonowalik.github.io/preENM/reference/mae_score.md),
  [`mae_balanced()`](https://kkonowalik.github.io/preENM/reference/mae_balanced.md),
  [`bias_score()`](https://kkonowalik.github.io/preENM/reference/bias_score.md)
  and
  [`threshold_p10()`](https://kkonowalik.github.io/preENM/reference/threshold_p10.md)
  document their value.

## preENM 2.78.2

- [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md)
  and the bundle’s evaluation script compare local errors and
  diagnostics to 10 significant digits, so differences in the last bits
  (arithmetic, or reading the bundle on another platform) cannot reorder
  cells: on macOS the script’s results differed slightly from the
  package’s.

## preENM 2.78.1

- `plot_niche_contiguity(type = "variables")` no longer fails when no
  record lies in a contiguous cell.

## preENM 2.78.0

- New
  [`benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/benchmark_diagnostics.md):
  a harness that evaluates diagnostics (preENM’s or any other) against
  known truth, with
  [`benchmark_unit()`](https://kkonowalik.github.io/preENM/reference/benchmark_unit.md),
  [`benchmark_truth()`](https://kkonowalik.github.io/preENM/reference/benchmark_truth.md)
  (virtualspecies or
  [`simulate_enm_data()`](https://kkonowalik.github.io/preENM/reference/simulate_enm_data.md)),
  [`negative_control_truth()`](https://kkonowalik.github.io/preENM/reference/negative_control_truth.md),
  [`plot_benchmark_diagnostics()`](https://kkonowalik.github.io/preENM/reference/plot_benchmark_diagnostics.md)
  and
  [`write_benchmark_bundle()`](https://kkonowalik.github.io/preENM/reference/write_benchmark_bundle.md).
  It generates no species and fits no model. Pairing is enforced by the
  structure: a unit holds one realisation, its prediction and all its
  diagnostics, with checksums. Scenarios, not units, are split into
  development and evaluation, and a scenario on both sides is refused.
  Two endpoints are reported separately: error prediction (the Spearman
  correlation with the local error against the truth) and decision value
  at matched retained fractions (against random exclusion of the same
  area). The headline is paired across scenarios with bootstrap
  intervals; a combined layer is tested against the best single
  component chosen on development data, on held-out scenarios. Uses
  (within the sampled region, transfer, response recovery), support
  (presences or the full training sample) and treatments are kept apart;
  negative controls are reported separately; prevalence (target and
  achieved) and the presence:background ratio are separate factors;
  models are scored by Sorensen and Jaccard similarity, not TSS, with
  calibration apart. The bundle holds truth, realisations, predictions,
  diagnostics, split and results with a stand-alone evaluation script in
  base R.
- New
  [`truncation_scenario_set()`](https://kkonowalik.github.io/preENM/reference/truncation_scenario_set.md)
  and
  [`truncation_contrasts()`](https://kkonowalik.github.io/preENM/reference/truncation_contrasts.md):
  the crossed treatments for testing truncation remedies (background
  expansion, occurrence coverage, correction, correction against random
  deletion, proposed against area- and environment-matched polygons,
  each against a full-information fit), fitted with your own `fit`
  function and scored in the omitted environmental segment, the
  projection region and the response separately.
- Manual 28; niche overlap is now 29 and ODMAP 30. virtualspecies is
  suggested.

## preENM 2.77.1

- [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md)
  and
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
  name the periods by `times` when the layers share a name: terra 1.9
  names a layer made with `terra::init(r, "y")` “y”, so layers built
  that way all had the same name, and the maps got layer names that
  could not be found.

## preENM 2.77.0

- New
  [`niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/niche_contiguity.md)
  and
  [`plot_niche_contiguity()`](https://kkonowalik.github.io/preENM/reference/plot_niche_contiguity.md):
  niche contiguity with the climate available today in two dimensions,
  after Chevalier et al. (2024). In the space of the first two principal
  components of the available climate (or two variables), the niche is
  the kernel density region holding 99% of the records, and the
  contiguity magnitude is the share of its limit that touches the limit
  of the available climate; the printout names the variables whose ends
  it faces. With projections, it reports the conditions that appear and
  disappear, whether the contiguous part faces appearing conditions
  (where a pre-adapted species could expand) or disappearing ones, and
  the contiguity with the projected climate. The plot shows the space,
  or each variable against a principal component with the records in
  contiguous cells marked. Gaps of the cell sample are closed so they do
  not count as limits, with a warning when the grid is too fine for the
  sample. Manual 11.

## preENM 2.76.0

- New
  [`suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/suitability_velocity.md)
  and
  [`plot_suitability_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_suitability_velocity.md):
  maps of velocity from continuous predictions, without a threshold. The
  default (`method = "levels"`, a preENM method) gives each cell the
  distance to the nearest cell at least as suitable in the other period,
  forward and backward: the binary velocity of Carroll et al. (2015) at
  every threshold at once. The number of suitability levels is chosen by
  the data (`levels = "auto"`): it is doubled until the weighted median
  and 90th percentile stop changing (`tol`, 2%), and the path is
  returned. `method = "gradient"` gives the bioclimatic velocity of
  Serra-Diaz et al. (2014), the temporal change of suitability over its
  spatial gradient, with its limits on flat suitability stated. Manual
  23.2; climate velocity moves to 23.3.

## preENM 2.75.0

- `biotic_velocity(maps = TRUE)`: maps of the forward and backward
  velocity of every cell, per pair of periods and threshold rule
  (Carroll et al. 2015), with `filename` to write them;
  `plot_biotic_velocity(type = "map")` draws them in classes on a
  logarithmic scale, with cells that stay suitable and cells without a
  suitable cell shown apart, and counts in the legend. Maps need binary
  maps or `thresholds`.
- New
  [`climate_velocity()`](https://kkonowalik.github.io/preENM/reference/climate_velocity.md),
  [`plot_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_climate_velocity.md)
  and
  [`write_climate_velocity()`](https://kkonowalik.github.io/preENM/reference/write_climate_velocity.md):
  the distance-based velocity of climate change of Hamann et al. (2015),
  forward (exposure; infinite where a climate disappears from the
  extent) and backward (colonisation; infinite where a climate is
  novel), from climate layers of two periods. Several layers are matched
  on principal components binned with one width; the printout reports
  medians, 95th percentiles and the shares without an analogue, and
  warns when they suggest bins that are too narrow or too wide. Manual
  23.2.
- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md):
  the help and manual 11 explain truncation by the climate available
  today, the niche contiguity of Chevalier et al. (2024), and how to
  screen for it with a large M.

## preENM 2.74.0

- New
  [`biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/biotic_velocity.md),
  [`plot_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/plot_biotic_velocity.md)
  and
  [`write_biotic_velocity()`](https://kkonowalik.github.io/preENM/reference/write_biotic_velocity.md):
  how fast and in which direction a predicted distribution moves between
  periods, from prediction rasters of any software. Between consecutive
  periods (and from the first to the last) it reports the velocity of
  the centroid in km per year with its bearing, the velocities of the
  southern and northern (or western and eastern) margins separately, and
  with a digital elevation model the velocity of the mean elevation and
  of the elevational margins; with binary maps also the cell-by-cell
  forward and backward velocities of Carroll et al. (2015), after Hamann
  et al. (2015). Binary maps, continuous maps cut at each rule of
  `thresholds`, and suitability-weighted continuous maps are reported
  side by side; the help says how the two weightings differ. The
  printout says when the centroid stands still while the margins move
  apart, when the shift accelerates, and when a margin lies at the edge
  of the extent, and that the velocity is a geometric property of two
  maps, not a dispersal prediction, to be compared within one extent.
  Values are read at a regular grid of cells, the same in every period.
  Manual 23.1;
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
  now shares its parsing of `thresholds` with it.

## preENM 2.73.2

- [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md):
  the help and manual 18.1 explain in plain words, with a worked
  example, what recalibration does (it rewrites the numbers on the map,
  not the ranking of places) and when it matters (when the number itself
  is used: expected counts, probability thresholds, combining
  probabilities, comparing species).

## preENM 2.73.1

- [`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md)
  calls [`stats::predict()`](https://rdrr.io/r/stats/predict.html)
  explicitly (R CMD check note).

## preENM 2.73.0

- New
  [`recalibrate()`](https://kkonowalik.github.io/preENM/reference/recalibrate.md)
  and
  [`plot_recalibrate()`](https://kkonowalik.github.io/preENM/reference/plot_recalibrate.md):
  a mapping from the predicted value to the observed frequency, by
  isotonic regression (Zadrozny & Elkan 2002) or Platt’s logistic
  rescaling (Platt 1999), fitted on withheld records and applied to a
  prediction raster or vector;
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)
  reapplies it to another projection. Fitting and applying on the same
  records is refused; with `folds` the improvement is measured
  out-of-fold. Calibration before and after comes from
  [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md)
  and the Brier decomposition. The help says that AUC does not show
  whether recalibration worked, and that with background points the
  recalibration inherits the sampling bias of the withheld records.
  Manual 18.1.

## preENM 2.72.0

- [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md):
  the qualification levels now follow the definitions of Arino et
  al. (2025, Table S3, from their supplement) instead of preENM’s own: a
  surname with initials is `low` (no ancillary data are consulted), a
  surname with a full first name or two surnames is `medium`, and `full`
  is reserved for names confirmed with the new argument `known` (from
  your listings or curators). Whether a string fits several clusters is
  now a separate column, `ambiguous`.
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md)
  therefore keeps, by default (`confident = "medium"`), names with a
  full first name or two surnames, the exclusion rule of Schmidt et
  al. (2025).

## preENM 2.71.1

- [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md)
  and
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md)
  help checked against the papers: the principal collector and the
  exclusion of initials-only, surname-only and
  first-initial-plus-surname records follow Schmidt et al. (2025), whose
  rule `confident = "full"` reproduces; the level names follow Arino et
  al. (2025), whose definitions rest on manual checks, while preENM
  defines them from the strings alone.

## preENM 2.71.0

- New
  [`resolve_collectors()`](https://kkonowalik.github.io/preENM/reference/resolve_collectors.md):
  collector strings split into principal and associated collectors (GBIF
  `|`, `&`, `;`, “and”, commas between full names), normalised (case,
  punctuation, accents, particles, order of surname and initials) and
  clustered, with qualification levels as in Arino et al. (2025): full,
  medium, low (fitting several clusters, never merged) and very low (a
  surname or initials alone, not resolved). It reports the reduction
  from strings to clusters (to compare with the 41.5% of Arino et al.)
  and the share of records whose collector cannot be resolved.
- New
  [`collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/collector_sensitivity.md)
  and
  [`plot_collector_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_collector_sensitivity.md):
  the observer-weighted background (PW-OOA of Balej et al. 2025, in
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md))
  over `n_rep` plausible identity assignments: the per-cell spread of
  the density, the share of background probability that moves, the
  agreement on records up- or down-weighted, and a confident-only
  scenario with the represented sampling effort compared. The help says
  that this is a sensitivity analysis, not the correction of a known
  bias, that the levels are not probabilities, and that identities
  beyond string clustering need biographical context (Groom et
  al. 2022). Listed in
  [`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md).

## preENM 2.70.0

- New
  [`record_provenance()`](https://kkonowalik.github.io/preENM/reference/record_provenance.md):
  the records submitted, retained and removed per data provider (GBIF
  `datasetKey`, with its institution), the retention, the shares of the
  raw and the final data, and the test at which each provider’s records
  were lost; whether filtering changed the composition of the providers
  (total variation distance; Cramer’s V of provider and fate) and which
  shares changed most; with `group`, the association of provider and
  group among the retained records, the contributor turnover that can
  confound comparisons between periods (Mao et al. 2026); with `final`,
  later steps such as thinning as a further stage.
- New
  [`cite_occurrences()`](https://kkonowalik.github.io/preENM/reference/cite_occurrences.md):
  the datasets of the retained records only, with their counts, and
  their titles, DOIs and citations from GBIF when rgbif is installed and
  online (otherwise keys and counts).
- New
  [`write_provenance()`](https://kkonowalik.github.io/preENM/reference/write_provenance.md):
  the provenance tables, the citations and the table of dataset keys and
  counts that GBIF asks for to register a derived dataset. Manual 1.1.

## preENM 2.69.0

- New
  [`response_stability()`](https://kkonowalik.github.io/preENM/reference/response_stability.md)
  and
  [`plot_response_stability()`](https://kkonowalik.github.io/preENM/reference/plot_response_stability.md):
  do the response curves of models fitted separately to two or more
  regions, periods or folds agree? Per predictor and pair of groups: the
  area between the standardised curves within the support both groups
  sampled, a flag where the direction reverses there, and apart from it
  the range only one group sampled (extrapolation, not instability);
  with reciprocal predictions, the transfer AUC beside the divergence;
  and a ranking of the predictors. Curves can be supplied or derived
  from fitted values by a smoother (said in the output). The help says
  that the function reports instability, not its cause (Osborne et
  al. 2007; Thorson et al. 2023; Pili et al. 2025). Manual 18.5; listed
  in
  [`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md).

## preENM 2.68.1

- The bootstrap example of
  [`boyce_index()`](https://kkonowalik.github.io/preENM/reference/boyce_index.md)
  runs only with `--run-donttest`, so that the examples stay under the
  time limit of CRAN (it took 5.7 s).

## preENM 2.68.0

- New
  [`reliability_report()`](https://kkonowalik.github.io/preENM/reference/reliability_report.md)
  and
  [`plot_reliability_report()`](https://kkonowalik.github.io/preENM/reference/plot_reliability_report.md):
  the sources of uncertainty of a prediction side by side, from the
  results you have of
  [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md),
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md),
  [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  or
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  and
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md).
  The components are aligned to one grid and kept on their own scales,
  with their pairwise rank correlations (reported first: two components
  that tell the same story would be counted twice), summaries over the
  area and a region, and the list of sources not supplied (unknown, not
  zero). On request, a combined index (rank-based, or linear between
  quantiles; equal weights unless given) and the dominant source per
  cell. The help says that the index is a user-defined summary, not a
  validated reliability, that low novelty and disagreement do not
  establish reliability (Chen et al. 2026), and which test, within
  subgroups, would validate it (Tessarolo et al. 2021; Kass et
  al. 2025).
- Manual: new section 27 (all sources of uncertainty); niche overlap is
  now 28 and reporting 29.

## preENM 2.67.1

- [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md):
  the help and the manual (19.3) show how to compute the importance
  profile over distance with your own models (permutation importance
  within classes of distance from the training records, as in Brenning
  2022), with a complete example using one GLM per fold; preENM still
  fits none. `x$points` now gives each record’s row of `data`.

## preENM 2.67.0

- New
  [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
  and
  [`plot_worst_fold()`](https://kkonowalik.github.io/preENM/reference/plot_worst_fold.md):
  an audit of the cross-validation folds from the held-out predictions.
  Discrimination (AUC, TSS, Boyce) and calibration (slope, intercept,
  Brier) per fold, and the worst fold under each; the worst fold under
  the chosen metric, its gap from the mean and the best fold, and
  whether failure is concentrated in it or spread across the folds; what
  distinguishes it (Cohen’s d per predictor against the training folds,
  with direction and the share beyond the training range), its size,
  extent and distance from the training records; error against
  geographical and environmental distance from the training records
  (Brenning 2022), with an importance profile when importance per
  distance is supplied; and, with `strata` and `aoa`, errors per class
  of an external layer inside and outside the area of applicability. The
  help and printout say that a poor fold may test a harder transfer
  rather than expose a defective model (Roberts et al. 2017), and that
  the strata are candidate partitions, not validated regimes (Kass et
  al. 2025; Portes et al. 2026; Chen et al. 2026).
- `plot_folds(highlight = )`: ring one fold, e.g. the worst one of a
  [`worst_fold()`](https://kkonowalik.github.io/preENM/reference/worst_fold.md)
  result.
- Manual: new section 19.3; fossil validation is now 19.4.

## preENM 2.66.0

- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md):
  `outside` gives, for every variable, the share of projected cells
  below and above its reference range, and `detail = TRUE` maps it
  (`<variable>_low`, `<variable>_high`), as the detailed results of the
  extended MOP (Cobos et al. 2024); the printout names the variables
  most often out of range and in which direction.

## preENM 2.65.0

- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  adds, from the training points (`training`, with `obs`), the
  dissimilarity index and area of applicability of Meyer &
  Pebesma (2021) (predictors weighted by importance: `weights`, an
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  result or named numbers; the published threshold, the outlier-removed
  maximum of the cross-validated training dissimilarity, with `folds`),
  the local training data point density of Schumacher et al. (2025), and
  Shape (Velazco et al. 2024, with `shape_threshold`). `support` sets
  the training points that count: presences (default) or presences and
  background, named in the output.
- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md)
  now returns a classed list: the layers are in `x$raster` (until now
  the function returned the raster itself), with `summary` (what each
  method flags, and the share of cells), `disagreement` (where ExDet,
  MOP, AOA and Shape disagree) and a printout that compares them and
  says that they answer different questions. The help says that AOA, LPD
  and Shape describe environmental support, not a validated error domain
  (Chen et al. 2026), and what the extended MOP of Cobos et al. (2024)
  adds to `n_outside` and `most_novel`.
- New
  [`plot_extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/plot_extrapolation_risk.md):
  a map of the cells each method flags.

## preENM 2.64.0

- New
  [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md):
  an approximate taxonomic reliability per record from what a GBIF
  download holds, for
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md),
  when identifier classes (Tessarolo et al. 2021) are unknown:
  verifiability (`basisOfRecord`: specimens 1, observations 0.9, machine
  observations 0.75), GBIF flags of fuzzy or higher-rank name matches
  (0.75, 0.5) and optionally
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md),
  multiplied. All weights are preENM defaults, not from the literature,
  and the proxy is not validated; its printout says so, and that
  expert-coded classes are better.
- `record_ignorance(reliability = )` also takes one value per record
  (e.g. from
  [`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)),
  and its printout says when the reliability is a proxy
  ([`record_reliability()`](https://kkonowalik.github.io/preENM/reference/record_reliability.md)
  or
  [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md));
  `settings$reliability_source` records where it came from.

## preENM 2.63.0

- [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  returns `components`: a map of each component of ignorance
  (completeness, age, reliability, precision; 0-1, 1 = best), aggregated
  and interpolated with the same weights as the ignorance, so that they
  add up to it exactly (`ignorance = 1 - (sum - lo) / span`,
  `settings$scale`); `limiting`, the weakest component in each cell; and
  `source` (records of the species, of the group, interpolated, or
  beyond `radius_km`). The printout says which component is weakest
  where ignorance is high, and `plot_ignorance(x, "components")` maps
  them.
- `record_ignorance(half_life = Inf)` gives every record the same age
  weight (the map of `year = FALSE`); a non-positive `half_life` is now
  an error.
- [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md)
  help: the record-level components of Tessarolo et al.
  2021. need the records, and
        [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
        builds them.

## preENM 2.62.0

- `bias_sensitivity(matched_control = TRUE)`: beside every thinning
  design, the uncorrected records reduced at random to the same number
  (averaged over `n_null` draws), so that what a design adds can be told
  from the records it discards. The control rows are labelled
  `"<design> | random"` in `thinning` and `designs` (column
  `control_of`), the new `matched` table compares design and control
  measure by measure (difference, SD of the draws, verdict), the
  printout says what each design does better or worse than random
  removal and names the designs that removed records without adding
  information, and
  [`plot_bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_bias_sensitivity.md)
  draws the controls as grey crosses joined to their design. This
  implements the comparison of Ten Caten & Dallas (2023), already cited,
  for every measure; until now only the environmental coverage had it
  (`null_coverage`).
- `bias_sensitivity(custom = )`: designs of your own (the records a
  filter or a thinning made elsewhere keeps), compared in the same way.
  [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md),
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
  and
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  point to it.

## preENM 2.61.4

- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
  help: the external data that can supply absent environments come from
  the donor and nested routes, not from extending M (which adds
  background, not records); the preference for extension is one of
  caution and convenience, not performance, and a wider extension may
  cost little since performance saturates with domain size (Feng 2023).

## preENM 2.61.3

- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
  help and article: the known-truth evidence for processing occurrences
  is mixed (Inman et al. 2021; Lamboley & Fourcade
  2024. and concerns environments already sampled; only external data
        (donors, nested design) can supply environments absent from the
        sample.

## preENM 2.61.2

- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md)
  help: a new section “What this can claim” sets out three claims of
  increasing strength (better transfer after truncation; better beyond
  extent and sample-size controls; recovery of the omitted response) and
  says that only the first has evidence against a known truth (Inman et
  al. 2021 for correcting sampling bias; Chevalier et al. 2021 for
  external data under spatial truncation); the third is not established,
  whatever the word “remedy” suggests.
- The advice to extend M rather than seek donors is explained as being
  conservative about accessibility, not as shown to beat a wide enough
  training domain: performance saturates with domain size, and the
  accessible area reaches that saturation (Feng 2023).
- Before accepting a truncation, the help, the article and the printout
  mention the temporal donor: a past climate with records of that period
  can supply the missing conditions; multitemporal calibration did
  better under non-analogous climates (Eduardo et al. 2022).

## preENM 2.61.1

- [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md):
  the spread of the metrics over threshold rules measures sensitivity to
  the rule, not distance from the truth. Against a known AOO simulated
  for five Patagonian raptors, Maxent presence-background AOO correlated
  with the truth at r = 0.09 under every threshold, integrated SDMs at r
  = 0.78 (McCabe et al. 2026): the remedy is the observation model, not
  the threshold. In 148 Swiss plants SDM range sizes mostly did not
  register simulated extinctions of 10-50% of the occurrences, and often
  grew (Breiner et al. 2017). The printout says so when there are
  several rules.
- [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md)
  help and article: the thresholded suitable area that it computes is
  set apart from the expected occupied area (which needs calibrated
  occupancy probabilities) and from an integrated suitability index,
  after Guillera-Arroita et al. (2015); EOO is the envelope of the
  range, not an occupied area.
- Projected change: read the proportional change. Thresholds and the
  default logistic output overstated past range-size change of 354 birds
  and could misplace where ranges expand or contract most (Smith &
  Levine 2025). The printout adds that each change is computed within
  one rule, and that the smallest area under one rule against the
  largest under another is a contrast between methods, not an
  uncertainty interval.
- [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md):
  maxSSS is almost unaffected by the ratio of presences to random
  points, but prevalence estimated from a threshold was almost always
  biased (Liu et al. 2016), so `suitable_share` is not the share
  occupied; `mutation_point` has been evaluated only by its developers.

## preENM 2.61.0

- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  help: PCAm is presented as a choice oriented to the consensus of the
  models, with support that depends on the study. Marmion et al. (2009)
  found the unweighted mean and the weighted average significantly more
  robust than the median of the PCA-selected models, against Zhu et
  al. (2021); no study shows PCAm closer to the true suitability than
  the mean or median. Compare them with
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md).
- `ensemble_models(pc_warn = 0.5)` and `print(x, pc_warn = )`: the share
  of variance of the consensus axis below which the printout warns,
  until now fixed at 50%. A weak axis is now described, in the help and
  in the printout, as a reason to compare the methods, not to drop PCAm:
  in Araujo et al. (2005) the models on a consensus axis of 29.9% still
  projected the range shifts of 116 British birds significantly better.
  No automatic switch, since no rule based on the first axis has been
  validated; a strong axis can coexist with an error the models share.
- Thuiller (2004) cited with the right pages (2220-2227) and its DOI.
- The disagreement layers may not reveal a bias that all models share,
  and no published study relates the spread in a cell to the error
  there; the help and the article say so.

## preENM 2.60.0

- New
  [`weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/weight_sensitivity.md)
  and
  [`plot_weight_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_weight_sensitivity.md):
  how much the smooth seasonal indices, their departures and the PET
  analogues depend on the weights that define “wet”, “dry”, “warm” and
  “cold”. In a sample of cells, the linear weights of
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  are compared with the rank of the month, weights rising steeply
  towards the extreme month (inverse), only the months above or below
  the mean (threshold), or a weight function of your own; per index and
  region it gives the rank correlation with the linear weights, the
  median change, and a grade (robust, moderately robust, sensitive;
  preENM defaults, not from the literature). The printout notes when an
  absolute form looks robust only because the annual mean dominates.
  Listed in
  [`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md).

## preENM 2.59.0

- [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  the four weighted seasonal indices are exactly an annual mean plus one
  temperature-precipitation covariance term (`temp_wet_weighted` = mean
  T + C / mean(P), and so on; written out in the help). In simulated
  climates they correlate above 0.9 with bio1 or bio12, so
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  rarely kept them beside those. New departure forms keep only the
  covariance term and can stand beside bio1 and bio12:
  `temp_wet_departure`, `temp_dry_departure`, `prec_warm_departure` and
  `prec_cold_departure`.
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  names the departure when a weighted index is too correlated with bio1
  or bio12 to share a set.
- New `temp_prec_angle`: the cosine of the angle between the annual
  vectors of monthly temperature and precipitation (after Markham 1970),
  +1 when the rain peaks with the heat, -1 six months later. It measures
  timing only and has no ties; amplitude is in the departures.
- New PET analogues `pet_wet_weighted`, `pet_dry_weighted`,
  `pet_warm_weighted` and `pet_cold_weighted`: the monthly PET weighted
  like the seasonal indices, smooth counterparts of ENVIREM’s PET of the
  wettest, driest, warmest and coldest quarter.
  [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md)
  names them as substitutes.
- References: ENVIREM (Title & Bemmels 2018), whose continentality,
  Emberger’s quotient, growing degree days, aridity and PET preENM also
  computes; precipitation-weighted temperature (PWT) in ice-core
  climatology (Persson et al. 2011; Bronnimann et al. 2013), the same
  quantity as `temp_wet_weighted`; and Madden & Williams (1978) and
  Huang & van den Dool (1993) for `temp_prec_corr`, which was attributed
  to Paruelo & Lauenroth (1996) (their index is `prec_warm_share`). The
  article said 42 indices are computed by default; there were 43, and
  now
  52. 

## preENM 2.58.0

- New
  [`bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/bioclim_quarters.md):
  a check before modelling of where bio8, bio9, bio18 and bio19 switch
  quarters. For each cell it gives the quarter the variable uses and the
  margin by which that quarter won over the best other season; in a
  sample of cells it counts how often neighbouring cells use different
  quarters, how many months apart they are, and how far the variable
  jumps there compared with neighbours on the same quarter, for the
  whole area and per region. Given monthly PET it covers ENVIREM’s PET
  of the wettest, driest, warmest and coldest quarter, which select on
  one quantity and report another. The printout grades the share of
  cells on a boundary and names the smooth substitute.
  [`plot_bioclim_quarters()`](https://kkonowalik.github.io/preENM/reference/plot_bioclim_quarters.md)
  maps the selected quarter with its boundaries and the margin.
  Booth (2022) advises checking these variables by eye in the study
  area; this measures it.

## preENM 2.57.0

- The smooth seasonal indices of
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  have names that say what is averaged and what weights it: `t_wet`,
  `t_dry`, `p_warm` and `p_cold` are now `temp_wet_weighted`,
  `temp_dry_weighted`, `prec_warm_weighted` and `prec_cold_weighted`,
  and `tp_correlation` is `temp_prec_corr`. `t_wet` read as “the
  temperature of the wet period”, which is what bio8 is and what the
  index was built to avoid.
- Two flagged indices were renamed for the same reason: `sri` is now
  `prec_warm_share` (the acronym is also the Standardized Runoff Index
  and the Solar Radiation Index), and `synchronicity` is
  `heat_rain_sync`, as its help already called it.
- The old names still work in `indices` of
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  and in `groups` and `drop` of
  [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md),
  with one message per call naming the new ones; the layers come back
  under the new names.
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  recognises the flagged indices under both names. The old names will be
  removed in a later version.
- `print.importance_stability()` no longer reports a rank correlation of
  `Inf` (with a warning) when the algorithms’ mean ranks tie: it says
  that their agreement cannot be judged.

## preENM 2.56.1

- Website: a new “Learn” menu with the function overview, every function
  on 32 slides in the order of the workflow, to view in the browser or
  download as PDF. Tutorials with real species and videos will be added
  to this menu.

## preENM 2.56.0

- Manual: selecting predictor variables across periods and regions is
  now section 5, at the end of the article on predictors (“Predictors
  and their selection”), right after the predictors are made; it was
  section 11 under “Checking the design”. Sections 5 to 10 became 6 to
  11; sections 12 to 28 keep their numbers. The selection functions
  moved to the “Predictors” group of the function reference.
- The sensitivity analyses were reviewed. Three were missing from the
  table: the extent of M
  ([`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md)),
  the margin that defines the edge of M
  (`niche_truncation(edge_check = )`) and the evaluation points behind
  the ranking of models (`evaluate_models(n_boot = )`). A new paragraph
  says how to judge choices that only fitted models can judge, such as
  the predictor set and model settings.
- Every function in the table now ends its printout by naming the choice
  it tests, when it was run under alternatives (several rules, replicate
  runs, a bootstrap, several margins); a single run does not claim to be
  a sensitivity analysis.
  [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md)
  has a print method that leads with the range of records removed (still
  a data.frame).

## preENM 2.55.1

- R.utils is in Suggests: biomod2 needs it to format the data, so the
  example of
  [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  and its test with biomod2 check for it and are skipped without it
  instead of failing.
- [`plot_climate_sources()`](https://kkonowalik.github.io/preENM/reference/plot_climate_sources.md)
  draws its offset bars with `geom_errorbar()`, as `geom_errorbarh()` is
  deprecated in ggplot2 4.0.

## preENM 2.55.0

- [`to_biomod2()`](https://kkonowalik.github.io/preENM/reference/to_biomod2.md)
  hands preENM’s data design to biomod2: the records and true absences
  as the response, each background set of `sample_background(n_sets = )`
  as a user-defined pseudo-absence set, the predictors, and the folds of
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md),
  [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
  or
  [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md)
  as user-defined cross-validation runs. It returns lists of arguments
  for
  [`BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html)
  and
  [`BIOMOD_Modeling()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_Modeling.html);
  preENM still fits nothing.
- A new article, “preENM with biomod2”, follows the round trip: the data
  design into biomod2, and biomod2’s predictions and variable importance
  back into
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md),
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md)
  and
  [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md).
  biomod2 is in Suggests.

## preENM 2.54.1

- A new logo, on the website, in the README and as favicons.
- Twelve more figures in the articles: link lengths and the stability of
  L, the availability of the records’ conditions in M, bio8 against its
  smooth substitute, terrain indices, coordinate replicates, the target
  group, aggregation across grains, extrapolation maps, the stability of
  variable importance, cross-validation designs and the spread due to
  coordinate error. They are made from simulated data by
  `dev/figures.R`.
- [`plot_m_availability()`](https://kkonowalik.github.io/preENM/reference/plot_m_availability.md):
  axis labels no longer collide between panels, the availability axis is
  in plain numbers, and “1 bin” is singular.

## preENM 2.54.0

- Figure sizes are now in pixels: every function that draws a figure
  takes `width` and `height` in pixels
  (e.g. `width = 2100, height = 1500`; PDF and SVG files get the same
  size at 300 pixels per inch). Values up to 50 are still read as
  inches, the former unit, with a message, so older scripts keep
  working.
- The Description in DESCRIPTION is one paragraph, as CRAN expects; the
  detail is in the package help and on the website.
- The ORCID of the author is in DESCRIPTION and on the website, and the
  name links to the author’s page.
- Website: a switch between light and dark themes; the navigation bar
  stays on top while scrolling; lists render as lists; the Get started
  vignette shows figures (the models, M and its scenarios, thinning,
  truncation, model selection, range metrics) and explains the two
  selection rules and their defaults.
- The installation instructions install preENM alone, or with all
  optional packages (`dependencies = TRUE`).
- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md):
  the help says which arguments matter for which method.
- The full reference of Konowalik (2022) with its DOI, in the article on
  random variables and in
  [`compare_to_random()`](https://kkonowalik.github.io/preENM/reference/compare_to_random.md).

## preENM 2.53.1

The manual moves to a website (review 1 R68, review 2 A4).

- A pkgdown website, <https://kkonowalik.github.io/preENM/>, with the
  manual as nine articles in the order of the workflow (records and the
  accessible area, predictors, sampling bias, design checks, evaluation,
  validation, maps and uncertainty, niche comparison and reporting) plus
  one on the sensitivity analyses, and the function reference grouped by
  step. The section numbers and their order are unchanged.
- A “Get started” vignette that runs a short workflow on simulated data,
  offline and in seconds.
- The README is now the short home page: what preENM does, installation,
  the overview table linking to the articles, the sensitivity analyses,
  testing and citation.
- All examples, including those in `\donttest{}`, run without error in
  `R CMD check --as-cran` (review 4).

## preENM 2.53.0

Review 3 (`dev/review_3_checklist.md`): fixes for small and coarse
inputs, clearer errors, and the EOO of the records.

- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  failed with its defaults on rasters coarser than `radius_km` (e.g. 1
  km accuracy on 5 or 10 km cells), because the window of a record was
  its own cell only. The window now reaches at least the 3 x 3 cells
  around each record, with a message.
- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  no longer fails when a single record is kept (e.g. many records in the
  same place) or when the records’ uncertainties are all equal; with
  fewer than three records it says there is nothing to thin.
- `range_metrics(occurrences = )` also reports the EOO of the records
  themselves (`settings$EOO_records_km2`), the minimum convex polygon of
  the occurrences that IUCN assessments usually use, beside the EOO of
  the predicted suitable area.
- Clearer errors:
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  with `n` below 1;
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  and
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  without presence or without absence/background points.
- Help: in
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md),
  a group of one variable in `require_one_of` forces it into every set;
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  should be given the predictors the models will use.

## preENM 2.52.0

Review 2, item D, and downloads of biogeographic regions.

- The sensitivity analyses are named as one family: the help page
  [`?sensitivity_analyses`](https://kkonowalik.github.io/preENM/reference/sensitivity_analyses.md)
  and a README section list, for each choice the data do not settle
  (filter thresholds, M, climate product, coordinate error, thinning,
  background, grain, importance, folds, ensemble, threshold, study
  design, sources of uncertainty, niche comparison), the function that
  tests it; their printouts end by naming the choice they test.
- [`download_regions()`](https://kkonowalik.github.io/preENM/reference/download_regions.md):
  polygons for `delimit_m(method = "regions")`: RESOLVE Ecoregions 2017
  (the update of the WWF terrestrial ecoregions) and the biomes and
  realms dissolved from it; the four levels of the TDWG World
  Geographical Scheme for Recording Plant Distributions (e.g. botanical
  countries); and HydroBASINS river basins for freshwater taxa. Cropped
  to an extent and logged in `preENM_sources.csv`. The help points to
  sources that cannot be fetched by a script (the original WWF file, the
  zoogeographic regions of Holt et al. 2013, freshwater and marine
  ecoregions).

## preENM 2.51.0

Review 2, batch 3 (`dev/review_2_checklist.md`, B1a, B1b, B1d, B2b).

- `delimit_m(method = "regions")`: M as the biogeographic units that
  hold records (Barve et al. 2011), from any polygons (ecoregions,
  biomes, river basins such as HydroBASINS for freshwater taxa), with
  `region_min` records per unit and an optional cut to
  `region_buffer_km` around the records.
- `range_metrics(eoo_concave = )`: a concave EOO beside the IUCN minimum
  convex polygon, which overstates disjunct and fragmented ranges
  (Burgman & Fox 2003); printed beside it.
- [`accessibility_effort()`](https://kkonowalik.github.io/preENM/reference/accessibility_effort.md):
  recording effort from the proximity to roads and paths, settlements
  and water (Monsarrat et al. 2019), for data without a target group.
  Sources are supplied as vectors or rasters (e.g. an OpenStreetMap
  extract with tracks and paths, or the built-up layer of
  [`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)),
  or the main roads and places of OpenStreetMap are downloaded with
  [`geodata::osm()`](https://rspatial.github.io/geodata/reference/osm.html)
  (`country`) and logged. The result can be passed wherever an effort
  raster is expected.
- References: Cooper & Soberon (2018) on one M per taxon, in
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md)
  with a note on building M per group; Qiao et al. (2017) on M in niche
  comparisons, in
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md).

## preENM 2.50.0

Review 2, batch 2 (`dev/review_2_checklist.md`, B2c, B3a, B3b), and a
choice of closing for the accessible area.

- `sample_background(method = "thickening")`: background thickening of
  Vollering et al. (2019). Each cell is drawn with a probability
  proportional to the number of presences within `thickening_km`; by
  default the radius is the mean range of the semivariograms of the
  layers, as in the paper. No presence is discarded, which suits small
  samples.
- `thin_environment(n_rep = )`: replicate runs in the same space and
  bins with a random record per bin, kept in `replicates`, to see how
  much the predictions depend on which records survived.
- [`record_weights()`](https://kkonowalik.github.io/preENM/reference/record_weights.md):
  weights inversely proportional to the number of records within a
  distance (uniform or Gaussian kernel), scaled to a mean of 1, with the
  effective sample size; a cluster counts about as much as the one
  record thinning would keep, and nothing is discarded.
- `delimit_m(closing_mode = )`: `"generous"` (default, as before) closes
  M as a whole, which also joins clusters whose records are up to about
  2L apart; `"strict"` closes each cluster on its own, so the patches of
  M are the clusters linked at L. The printout states the mode.

## preENM 2.49.0

Review 2, batch 2 (first part; `dev/review_2_checklist.md`, B2a), and a
refinement of the effort test of 2.48.0.

- [`effort_layers()`](https://kkonowalik.github.io/preENM/reference/effort_layers.md):
  recording effort as a covariate, for model-based control of observer
  bias (Warton et al. 2013). It aligns an effort raster to the
  predictors, transforms it (log by default) and returns the layer to
  fit with and a constant layer to predict with (the maximum effort or a
  high quantile), with the correlation of effort with each predictor and
  a warning where the model could not separate the two. No record is
  discarded; preENM fits nothing.
- The gap test of `delimit_m(effort = )` and
  `linking_distance(effort = )` now compares each gap with the records
  per unit of effort around that link (within five typical spacings, or
  the link length), not over the whole range, so that a population
  recorded less per unit of effort is not mistaken for one with real
  gaps.
- Validation (`validation/validate_m.R`): with the gap between two
  populations recorded, effort-aware linking kept them apart in every
  run where sparse records had joined them in 40% of runs; with the gap
  not recorded nothing changed. A recorded habitat gap that dispersal
  crosses is split unless `effort_min_km` is set above the distance
  between records across it; both limits are in the help of
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md).

## preENM 2.48.0

Review 2, batch 1, and a test of gaps against recording effort
(`dev/review_2_checklist.md`, items E1, E2, A1, A2, A3, A5).

- Effort-aware linking:
  [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md),
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  and
  [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md)
  take `effort`, a raster of recording effort (e.g. target-group records
  per cell). Each long spanning-tree link is tested: the records
  expected in the gap along it, if the species occurred there as it does
  around its records per unit of effort, are compared with none recorded
  (Poisson). A gap recorded without the species is taken as real: a
  derived L is lowered below it and no corridor crosses it; a gap nobody
  recorded stays a possible sampling gap. `effort_alpha` and
  `effort_min_km` set the test; the printouts say whether L was lowered,
  and from what.
- [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md):
  thinning so that no two records are closer than a distance, removing
  the most crowded record first as spThin does (Aiello-Lammens et
  al. 2015), with replicate runs (`n_rep`); the run keeping the most
  records is returned and all runs are kept.
  [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md)
  uses the same algorithm for its distance designs, which therefore keep
  slightly more records than before.
- The CRS of input coordinates is now called `points_crs` everywhere. In
  [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md),
  [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md),
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md),
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md),
  [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md),
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md),
  [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md),
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md),
  [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md),
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md)
  and
  [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md)
  it was called `crs`; the old name still works, with a deprecation
  warning. `crs` now names only a working or output projection
  ([`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md),
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md),
  [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md),
  …).
- [`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md)
  names its slots (`records`, `sample_size`, `m`, `truncation`,
  `predictors`, `background`, …), so the signature shows what the report
  can hold; further results still go in `...`.
- References: spThin (Aiello-Lammens et al. 2015) with
  [`thin_distance()`](https://kkonowalik.github.io/preENM/reference/thin_distance.md)
  and
  [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md);
  Burgman & Fox (2003) with
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md),
  whose EOO is a minimum convex polygon and overstates fragmented
  ranges.
- Validation: environmental thinning keeps every record holding the
  minimum or maximum of a variable, geographic thinning loses 7-25% of
  them (`validation/validate_thinning.R`, now in four landscapes and
  bias patterns); effort-aware linking in `validation/validate_m.R`.

## preENM 2.47.0

Review 1, batch 5: validation and robustness
(`dev/review_1_checklist.md`, items R11, R15, R17, R30, R37, R63-R66).

- A validation suite in `validation/` (not part of the package build):
  simulation studies with known truth of the linking-distance M, of
  environmental thinning against geographic thinning and random removal,
  of MOP and ExDet with a clustered reference sample, and of the
  handling of wrong inputs, with their results and the conditions in
  which the methods fail (`validation/README.md`).
- `thin_environment(protect_rare = )`: also keep this share of the
  records with the most isolated combinations of conditions in the full
  environmental space (distance to the fifth-nearest record), since the
  minima, maxima and pairwise hulls do not protect every rare
  multivariate combination. Kept records are marked “isolated”.
- Every download function adds a row per file to `preENM_sources.csv` in
  its folder: source, version, address, extent read, retrieval time
  (UTC) and preENM version, so that the data can be cited exactly.
- Seeds for the cell samples of
  [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md),
  [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md),
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  and
  [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md);
  results no longer depend on what ran before.
- Clear errors for points without coordinates (`as_points()` and the
  functions that use it, `m_prepare()`) and for rasters without a cell
  that has values in every layer
  ([`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)).
- README: a recipe for comparing regional and whole-range (or nested)
  models on independent regional records with
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md);
  the MOP reference should be an even sample of M; a section on how
  preENM is tested.

## preENM 2.46.0

Review 1, batch 4: new diagnostics (`dev/review_1_checklist.md`, items
R28, R31, R45, R46, R54, R57, R58, R61, R62; R59 awaits a decision).

- Cross-validation designs:
  [`group_folds()`](https://kkonowalik.github.io/preENM/reference/group_folds.md)
  (leave one region, population or lineage out),
  [`temporal_folds()`](https://kkonowalik.github.io/preENM/reference/temporal_folds.md)
  (blocks of consecutive years),
  [`buffer_exclusion()`](https://kkonowalik.github.io/preENM/reference/buffer_exclusion.md)
  (training points to drop within a buffer of the test fold) and
  `spatial_folds(shift = TRUE)` (random grid origin, to repeat block
  placement).
- [`cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/cv_sensitivity.md)
  and
  [`plot_cv_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_cv_sensitivity.md):
  how much the metric and the ranking of the same models change between
  cross-validation designs, and whether the best model stays the same.
- [`geographic_null()`](https://kkonowalik.github.io/preENM/reference/geographic_null.md):
  the AUC of predicting by distance to the nearest training presence
  alone (Hijmans 2012) for your folds, which a model must beat;
  computed, not fitted.
- [`importance_stability()`](https://kkonowalik.github.io/preENM/reference/importance_stability.md)
  and
  [`plot_importance_stability()`](https://kkonowalik.github.io/preENM/reference/plot_importance_stability.md):
  mean share and rank of each variable’s importance, how often it ranks
  first, and Kendall’s W of the rankings over runs, per algorithm and
  with groups (regions, scenarios); takes importance tables from any
  software.
- [`sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/sampling_aggregation.md)
  and
  [`plot_sampling_aggregation()`](https://kkonowalik.github.io/preENM/reference/plot_sampling_aggregation.md):
  Morisita’s index of the records at several grains against random
  points in the area, and against a target group to tell uneven
  recording from a fragmented distribution.
- [`assess_enm_data()`](https://kkonowalik.github.io/preENM/reference/assess_enm_data.md):
  one table of the diagnostics run, with the status each function gives,
  the finding and what to do; no overall score.
- `niche_truncation(effort = )`: recording effort in each margin of M
  qualifies the diagnosis (truncation at an intensely recorded margin is
  weaker evidence; a barely recorded margin without records may still be
  truncated).
- `compare_to_random(coordinates = )` and
  [`coordinate_layers()`](https://kkonowalik.github.io/preENM/reference/coordinate_layers.md):
  whether each predictor is more important than geographic position
  itself.
- [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  enumerates only the sets whose pairs are all compatible (cliques of
  the graph of compatible pairs), so the search stays exhaustive with
  many candidates; `max_subsets` now limits the compatible sets, not all
  subsets.

## preENM 2.45.0

Review 1, batch 3: sensitivity extensions (`dev/review_1_checklist.md`,
items R8, R9, R13, R14, R22, R25, R27, R48, R49, R55).

- [`linking_stability()`](https://kkonowalik.github.io/preENM/reference/linking_stability.md)
  and
  [`plot_linking_stability()`](https://kkonowalik.github.io/preENM/reference/plot_linking_stability.md):
  the linking distance L across thinning grains and search ranges, and
  on subsamples that drop records at random or mostly from densely
  recorded areas; graded as stable, moderately stable or unstable
  (within 10% / 25%, preENM defaults).
- `niche_truncation(edge_check = )`: the diagnosis is repeated at
  margins of 1%, 2.5%, 5% and 10%; `edge_stability` and the printout say
  whether a truncated end is found at every margin or only at some.
- [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  `tp_correlation`, the correlation of the monthly cycles of temperature
  and precipitation, a continuous alternative to the flagged
  `synchronicity` (no ties, no switching months).
- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md):
  each record’s environmental uncertainty in bin widths
  (`env_uncertainty`) and, in the printout and `report$uncertainty`, how
  much more gently records in varied surroundings are thinned; the help
  shows how to compare PCA settings with
  [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md).
- [`target_group_check()`](https://kkonowalik.github.io/preENM/reference/target_group_check.md)
  and
  [`plot_target_group()`](https://kkonowalik.github.io/preENM/reference/plot_target_group.md):
  whether a target group was recorded where, when and how the focal
  species was (Phillips et al. 2009), before it is used as background.
- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md):
  PCAm explained mathematically, with the share of variance of the
  consensus axis (`pc_share`, a warning below 50%) and
  [`plot_ensemble_pca()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_pca.md).
  [`ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/ensemble_scenarios.md)
  and
  [`plot_ensemble_scenarios()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble_scenarios.md)
  compare PCAm, median, mean and weighted ensembles on one sample of
  cells (differences, rank correlation, suitable share, AUC at
  independent points).
- `temporal_validation(weight = )` and
  [`age_slice_weights()`](https://kkonowalik.github.io/preENM/reference/age_slice_weights.md):
  each climate slice of a record counts by the probability of the
  record’s age falling in it, from a calendar age and its error or a
  calibrated radiocarbon age.

## preENM 2.44.0

Review 1, batch 2: evaluation statistics (`dev/review_1_checklist.md`,
items R38, R41, R42, R44).

- `evaluate_models(boot_blocks = )`: a block (cluster) bootstrap. Give a
  block size in km, or one block id per evaluation point (e.g.
  `attr(spatial_folds(...), "block")`); whole blocks are resampled, so
  nearby points, which are not independent, move together. A test with
  every point duplicated ten times shows the block bootstrap recovering
  the intervals of the original data while the point bootstrap shrinks
  them about threefold. The printout says which bootstrap was used.
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  keeps the coordinates of the points for this.
- `evaluate_models(data_type = )` and `evaluate_cv(data_type = )`:
  `"background"` (default), `"absence"` or `"pseudo_absence"`. The
  numbers do not change; the printout says what the metrics mean for
  that kind of data (with background points MAE, bias and calibration
  compare models on the same background, not absolute errors).
- `evaluate_models(rank_by = "front")`: ranking by the Pareto front (and
  bootstrap robustness) only, without the compromise distance; models of
  one front share a rank.
- [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md)
  gains `points`, `value` and `transfer_km`: next to the autocorrelation
  range of the predictors it reports the scale over which the records
  are more clustered than random points in the same area (a
  pair-correlation comparison with an envelope of random sets), or the
  variogram range of a column such as model residuals, and the intended
  transfer distance, and suggests the largest. Without them the result
  is unchanged.

## preENM 2.43.3

Review 1, item R71: the gaps found by the function audit are filled.

- Every method’s help now says whether it is an established method, an
  adaptation or a preENM method, what it assumes and where it can
  mislead, and what to vary to test it. New references (all checked
  against Crossref) for the metrics (Hanley & McNeil 1982; Fielding &
  Bell 1997; Lobo et al. 2008; Allouche et al. 2006), cross-validation
  (Roberts et al. 2017; Valavi et al. 2019), Pareto ranking (Deb et
  al. 2002), selection limits (Hosmer & Lemeshow 2000; Landis & Koch
  1977), thinning (Boria et al. 2014; Varela et al. 2014), the
  accessible area (Barve et al. 2011), thresholds (Liu et al. 2005;
  Pearson et al. 2007), radiocarbon calibration (Reimer et al. 2020),
  hindcasting (Nogues-Bravo 2009), the anomaly method (Maraun & Widmann
  2018), collinearity (Dormann et al. 2013), random predictors (Fourcade
  et al. 2018) and the data sources (CHELSA, CHELSA-TraCE21k, Neotoma,
  ESA WorldCover).
- The default criteria of
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md)
  stay AUC and MAE, the pair that agreed best with independent
  verification in Konowalik & Nosol (2021); the help says it is a
  default, not the best pair for every study. The default minimum values
  of
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  stay AUC \>= 0.8 and TSS \>= 0.6; the help and the printout call them
  conventions and point to `min_metrics` to change them.

## preENM 2.43.2

Batch 1 of the first methodological review
(`dev/review_1_checklist.md`): corrections and clearer statements of
what each method assumes.

- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md),
  [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md)
  and
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md):
  when fewer than three spanning-tree links fall within `link_search`,
  they now stop and list the longest links instead of silently using the
  upper end of the search range as L. `link_fallback = "upper"` keeps
  the old behaviour explicitly; the result records where L came from
  (`L_source`: data, user or fallback) and every printout marks a
  fallback. The help and the README say that L is a connectivity
  threshold derived from the records, not a dispersal distance, and
  present the M methods as alternative hypotheses.
- BIO15 is documented in the form of O’Donnell & Ignizio (2012, eq. 16),
  SD(P) / (1 + mean P), which the implementation already computed (as
  the CV of P + 1); Kira’s warmth and coldness indices in Kira’s (1991)
  form, the coldness index negative as Kira defined it. New tests check
  all three against the published equations.
- “Rule of thumb” is replaced everywhere by “preENM default, not from
  the literature”.
- New paragraphs in the help (and the README where it applies) on what
  each result does and does not show: environmental thinning keeps the
  records’ observed environmental coverage, not the niche; variable sets
  pass collinearity limits but are not independent, the VIF is
  rank-based per data set and region, and gradient stability describes
  the data, not the species; background methods represent different
  reference distributions; background coverage is not model convergence;
  nested models can remove real regional limits; environmental novelty
  is not prediction uncertainty, and the ensemble spread is model
  disagreement; MAEbal does not turn background into absences; grid
  locations are a proxy for IUCN locations; the null hypothesis of
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md);
  uncertainty of fossil records; coordinate uncertainty versus grain;
  VPD and Hargreaves-Samani PET as approximations; soil layers are
  continuous and depth intervals are not merged.
- `dev/function_audit.md`: every exported function classified as an
  established, adapted, new or utility method, with the gaps in its
  references, stated limits and sensitivity advice.

## preENM 2.43.1

- README reorganised as a numbered manual in workflow order: every
  section and subsection has its own number (e.g. 4.3, 17.5), the
  overview table lists each once with its stage (records, area,
  predictors, sampling bias, design checks, evaluation, validation,
  maps, projections), and all cross-references were renumbered.
  Evaluation now comes before cross-validation, calibration, Boyce and
  response curves form their own section, and the final sample-size
  checks move to the end of the preparation steps.
- New description and package title, covering preparation, diagnostics
  and evaluation rather than data preparation alone.

## preENM 2.43.0

Soil predictors (Roe et al. 2022, *Journal of Biogeography* 49, 753-766;
Poggio et al. 2021, *SOIL* 7, 217-240):

- [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md):
  SoilGrids 2.0 layers (pH, organic carbon, nitrogen, CEC, clay, sand,
  silt; bulk density, coarse fragments and organic carbon density on
  request) for a region only, at any of the six depth intervals (top 5
  cm by default) and as the mean, median, 5% or 95% quantile or
  uncertainty. Values are converted to conventional units, the C:N ratio
  is added, and the depth to bedrock comes from SoilGrids 2017. With
  `template` the layers are warped onto the climate grid by averaging.
  The server is checked first; failed layers give a warning and are
  fetched again on the next run.
- The layers form the `soil` group of
  `climate_index_names(table = TRUE)` (`source = "soilgrids"`);
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  points to
  [`download_soilgrids()`](https://kkonowalik.github.io/preENM/reference/download_soilgrids.md)
  when asked for them.

## preENM 2.42.0

Three additions to the predictor layer (Booth 2022, *Austral Ecology*
47, 1506-1514; Schwager & Berg 2021, *Basic and Applied Ecology* 54,
1-13; Rodriguez-Rey & Jimenez-Valverde 2024, *Ecological Informatics*
79, 102387):

- [`topo_indices()`](https://kkonowalik.github.io/preENM/reference/topo_indices.md):
  terrain predictors from an elevation raster: slope, northness and
  eastness (0 on flat ground), Riley’s ruggedness index, topographic
  position at user-chosen radii in cells or km (`tpi_<r>`), its
  scale-free form DEV (`dev_<r>`), the topographic wetness index with
  its own D8 flow accumulation (upslope area from true cell areas, so
  correct on longitude/latitude grids) and McCune & Keon’s heat load
  index with each cell’s latitude and aspect folded by hemisphere. They
  form the `terrain` group of `climate_index_names(table = TRUE)`.
- Composite bioclimatic variables flagged: bio8, bio9, bio18 and bio19
  combine temperature and precipitation over a quarter that switches
  between neighbouring cells, which creates artefacts in some regions
  (Booth 2022); `sri` and `synchronicity` share the problem.
  `climate_index_names(table = TRUE)` gains `flag` and `source` columns;
  [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md)
  leaves the flagged variables out unless `flagged = TRUE` and explains
  why;
  [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  warns when a top-ranked set contains one.
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  now also computes bio1-bio19 and four smooth substitutes, `t_wet`,
  `t_dry`, `p_warm` and `p_cold`, which weight every month by how wet,
  dry, warm or cold it is instead of choosing a quarter. By default
  (`"all"`) it computes the unflagged indices.
- [`climate_source_compare()`](https://kkonowalik.github.io/preENM/reference/climate_source_compare.md):
  samples two or more climate products at the records and across M and
  reports per variable Lin’s concordance (graded after McBride 2005),
  Pearson and Spearman correlation, the offset and RMSE, the overlapping
  index of the distributions, the range covered, the Mantel correlation
  of the collinearity structure and the geographic pattern of
  disagreement.
  [`plot_climate_sources()`](https://kkonowalik.github.io/preENM/reference/plot_climate_sources.md)
  draws a summary, a map of the standardised difference with the records
  and the largest disagreements marked, a scatter against the reference
  and the distributions;
  [`write_climate_sources()`](https://kkonowalik.github.io/preENM/reference/write_climate_sources.md)
  writes the tables.

## preENM 2.41.0

Acting on a truncated niche (Chevalier et al. 2021, *Ecological
Applications* 31, e02427; Goicolea et al. 2025, *Ecography* e07328;
Rousseau & Betts 2022, *Ecography* e06060; Liu et al. 2022, *Ecology*
103, e3719; Nguyen & Leung 2022, *Global Ecology and Biogeography* 31,
1051-1065):

- [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md):
  from a
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  result, the records, layers reaching beyond M and M itself, finds for
  each truncated end the missing conditions (a band beyond M’s limit
  with the other variables in the records’ range), proposes an extension
  of M towards them and reports how much larger it is, finds donor
  regions where they occur farther away, and advises per end: extend M
  when the conditions are adjacent, integrate donor regions when they
  are not, accept the truncation when they occur nowhere in the layers.
  It also prepares the parent (whole range, coarser) and child (M)
  datasets of a spatially nested model.
- [`plot_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/plot_truncation_remedy.md)
  maps M, the extension and the donor regions;
  [`write_truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/write_truncation_remedy.md)
  writes the parent and child records, the extents and a README of the
  nested workflow.
- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  and
  [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
  point to each other and to
  [`truncation_remedy()`](https://kkonowalik.github.io/preENM/reference/truncation_remedy.md).

## preENM 2.40.0

- [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md)
  gains `past`, `periods` and `span_ka`: the “changing framework” of
  Machado-Stredel et al. (2021), a glacial cycle of climatic scenarios
  interpolated between the present and a glacial climate (5, 10, 5 and
  10 thousand years by default), with extinction where a scenario is
  unsuitable and dispersal over cells that had values only in the past
  (land bridges); M is the accessed cells with values today, and the
  report counts the others and the replicates in which the species went
  extinct. Without `past` the simulation is unchanged.
- `sample_background(method = "aggregation")`: the aggregation
  background of Xu et al. (2024, *Ecological Informatics* 81, 102604),
  which weights cells by the kernel density of the presences in
  environmental space, each presence weighted by the inverse of its
  geographic distance (`aggregation_k`, `aggregation_r_km`;
  `aggregation_k = 0` gives their similarity background). Uses the
  existing `presences` argument.
- [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md)
  and raster barriers on another grid: fixed the grid comparison
  (`terra::compareGeom(stopOnError = FALSE)`).

## preENM 2.39.0

The calibration area beyond geometry (Machado-Stredel et al. 2021,
*Frontiers of Biogeography* 13, e48814; Rotllan-Puig & Traveset 2021,
*Ecological Modelling* 439, 109353; Jimenez & Soberon 2022, *Ecological
Modelling* 464, 109823; Luna et al. 2024, *Biodiversity Informatics* 18,
43-55):

- [`m_simulate()`](https://kkonowalik.github.io/preENM/reference/m_simulate.md):
  M by simulated dispersal from the records (stable-climate version of
  Machado-Stredel et al.): a niche ellipsoid on the first principal
  components, starting populations from random halves of the records,
  dispersal with a normal kernel over `n_events`, colonisation of
  suitable cells only, barriers that cannot be crossed, and the cells
  accessed most often as M; the cells of all records are always added
  and reported. Large grids are aggregated on disk.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods. Also available as `delimit_m(method = "simulation", env = )`,
  so
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  compares it with the geometric methods.
- [`m_minimal()`](https://kkonowalik.github.io/preENM/reference/m_minimal.md):
  circles growing around the centre of the records in steps of records
  included (MinBAR), and the first extent from which the available
  environment no longer changes (consecutive extents not distinguishable
  by a Kolmogorov-Smirnov test), without fitting models.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods.
- [`m_availability()`](https://kkonowalik.github.io/preENM/reference/m_availability.md)
  and
  [`plot_m_availability()`](https://kkonowalik.github.io/preENM/reference/plot_m_availability.md):
  per predictor, how much of the records’ range M offers evenly and how
  much thinly, with gaps and evenness, flagging variables for which M
  gives a distorted view of availability; `m_report(env = )` attaches
  it.
- The documentation and README recommend
  [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md)
  as the default practice for choosing M.

## preENM 2.38.0

Bias-correction decision support (Lamboley & Fourcade 2024, *Journal of
Biogeography* 51, 1783-1794; Ten Caten & Dallas 2023, *Ecosphere* 14,
e4703; Inman et al. 2021, *Ecosphere* 12, e03422; Baker et al. 2024,
*Diversity and Distributions* 30, e13802):

- [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md):
  applies a grid of corrections (no thinning, one record per cell,
  spatial filtering at several distances, environmental thinning at
  several bin widths; background strategies and sizes) and reports how
  each changes the data, without fitting a model: records kept, coverage
  of the environmental bins of M and of the records’ own bins, the
  coverage of random subsets of the same size (is thinning better than
  random removal?), Clark-Evans ratio, range kept and gaps to the limits
  of M (as
  [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)),
  shift from the uncorrected records, and for backgrounds their
  coverage, shift from uniform and overlap with the records. The
  printout names the choices that change the design most and least, and
  the thinning designs that leave the niche intact.
- [`plot_bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_bias_sensitivity.md):
  the designs on any two of these measures.
- Internal: the environmental binning of
  [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md)
  is shared with
  [`bias_sensitivity()`](https://kkonowalik.github.io/preENM/reference/bias_sensitivity.md).

## preENM 2.37.0

Target-group background, background sufficiency and adaptive M (Barber
et al. 2021, *Diversity and Distributions* 28, 128-141; Balej et
al. 2025, *Ecography* e08202; Whitford et al. 2024, *Ecological
Modelling* 488, 110604; Rausell-Moreno et al. 2025, *Ecological
Modelling* 507, 111177; Barbosa 2026, *Biodiversity Informatics* 20,
81-88):

- `sample_background(method = "target_group")`: background weighted by
  the records of a target group (`target`: records or a raster of
  counts), per cell (`target_bandwidth_km = 0`, the classic target-group
  background) or smoothed by a Gaussian kernel (TGOB+ of Balej et al.);
  with `target_observer` and `presences`, each observer’s normalised
  density weighted by their share of the focal species’ records
  (PW-OOA); `target_stratify = TRUE` combines it with the environmental
  bins of `"enveffort"`. Densities are computed only at a random pool of
  cells, so global layers stay within memory.
- [`gbif_target_group_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_target_group_sql.md):
  the GBIF SQL download of a genus, family or other group without the
  focal species, record by record (with `recordedBy`) or counted per
  cell; run with
  [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md).
- [`background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/background_sufficiency.md):
  draws the background (any method) at an increasing series of `n` and
  returns the saturation curve of the coverage of the environmental
  space of M (bins and area) and of the largest Kolmogorov-Smirnov
  distance of the marginal distributions; the printout recommends the
  `n` at which coverage saturates and says whether the curve saturated
  within the range tested.
  [`plot_background_sufficiency()`](https://kkonowalik.github.io/preENM/reference/plot_background_sufficiency.md).
- `delimit_m(method = "adaptive")`: spatially adaptive buffers for
  unevenly surveyed areas (Barbosa’s cluster mean distance), with
  `adaptive_mult`, `adaptive_weight` and `adaptive_min_km`.

## preENM 2.36.0

Preparing data for integrated species distribution models (Zulian et al.
2021, *Diversity and Distributions* 27, 2498-2509; Morera-Pujol et al.
2023, *Ecography* e06451; Mostert et al. 2025, *Ecology and Evolution*
15, e71029; Gueguen et al. 2026, *Ecography* e08588; Makinen et
al. 2026, *Diversity and Distributions* e70157):

- [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)
  gains `data_type` (per source: `"presence_only"`,
  `"presence_absence"`, `"abundance"` or a label of your own) and
  `response`; the new columns `data_type` and `response` are read from
  `occurrenceStatus`, `present`, `individualCount` or a named column.
  Presence-only records with status `ABSENT` are reported.
- [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md)
  accepts a list of settings named by data type (and `default`),
  filtering each type with its own tests and thresholds. Absences are
  exempt from the presence-plausibility tests (range, isolation, climate
  limits) and are not duplicates of presences at the same place.
- [`filter_report()`](https://kkonowalik.github.io/preENM/reference/filter_report.md)
  gives one column per data type,
  [`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md)
  the data type and response, the printout a summary per type, and
  [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md)
  the removals per type.
- [`export_integrated()`](https://kkonowalik.github.io/preENM/reference/export_integrated.md):
  one dataset per data type (or source) in the input structure of intSDM
  (`$addStructured()` arguments), PointedSDMs (`sf` datasets with
  `present` / `counts`, and the matching `startISDM()` arguments) or
  biomod2
  ([`BIOMOD_FormatingData()`](https://biomodhub.github.io/biomod2/reference/BIOMOD_FormatingData.html)
  arguments with `data.type`), without depending on those packages;
  warns about presence-absence data without absences, extreme prevalence
  and small datasets.
  [`write_integrated()`](https://kkonowalik.github.io/preENM/reference/write_integrated.md)
  writes them to CSV.

## preENM 2.35.0

Propagating coordinate uncertainty (Gabor et al. 2023, *Ecography*
e06358; Wu et al. 2026, *Environmental Modelling & Software* 204,
107096):

- [`jitter_uncertainty()`](https://kkonowalik.github.io/preENM/reference/jitter_uncertainty.md):
  `n` replicate datasets in which every record is moved to a random
  point within its own uncertainty circle (uniform over its area),
  optionally only inside M, on land and in cells with values in every
  layer; records with an uncertainty of 0 do not move, records without
  one stay fixed or get `na_uncertainty`. Reports how much the
  environment at each record changes across the replicates, relative to
  the niche breadth (the scale of
  [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md)),
  and says whether propagating is worth the extra model runs.
  `propagate = "variable"` moves only records whose environment varies
  within the radius. With
  [`plot_jitter()`](https://kkonowalik.github.io/preENM/reference/plot_jitter.md)
  and
  [`write_jitter()`](https://kkonowalik.github.io/preENM/reference/write_jitter.md).
- [`coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/coordinate_spread.md):
  from one prediction per replicate, the per-cell mean, standard
  deviation and coefficient of variation due to coordinate error alone,
  computed as the disagreement layer of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  and optionally compared with it;
  [`plot_coordinate_spread()`](https://kkonowalik.github.io/preENM/reference/plot_coordinate_spread.md).
- [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md)
  adds `unc_action`: `"keep"` (uniform environment), `"propagate"` (it
  varies) or `"drop"` (radius above `max_radius_km`).

## preENM 2.34.0

Taxonomic name matching (Fuehrding-Potschkat et al. 2022, *Ecology and
Evolution* 12, e9168; Van Eupen et al. 2021, *Ecological Modelling* 444,
109453; Lipinski 2026, *Conservation* 6, 40):

- [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md):
  resolves the scientific names of occurrence records against GBIF
  (rgbif), a ChecklistBank dataset (by default the Catalogue of Life) or
  a local Darwin Core table (e.g. the World Flora Online backbone,
  without internet). Adds the matched and accepted name, the accepted
  species, rank, status, match type (exact, fuzzy, higher rank, none),
  confidence and flags for synonyms, hybrids, aggregates, higher-rank
  and fuzzy matches. Each distinct name is looked up once; results are
  cached for the session and optionally in a file.
- Three name tests run first in
  [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md):
  `name_unmatched` (not resolved, or only above the genus; optionally
  fuzzy matches and low confidence), `name_synonym_conflict` (resolves
  to an accepted name other than `target_taxon`; hybrid names) and
  `rank_conflict` (identified only to a coarser rank than `target_rank`,
  an infraspecific taxon out of scope, or optionally an aggregate). New
  settings: `target_taxon`, `target_rank`, `infraspecific_include`,
  `infraspecific_exclude`, `aggregates_in_scope`, `hybrids_in_scope`,
  `accept_fuzzy`, `min_name_confidence`. Without the columns of
  [`match_names()`](https://kkonowalik.github.io/preENM/reference/match_names.md)
  the tests are skipped and reported as such.
- [`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md)
  shows the queried and accepted name, match type and rank.
- jsonlite added to Suggests (for ChecklistBank).

## preENM 2.33.0

- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md):
  new `truncate` option computes D, I and breadth from densities set to
  0 outside the occupied envelope (`marginal_records`), as ecospat does
  with `th.sp`; the tests use the same choice. It is off by default: in
  simulations with known overlap it lowered D in every case (true D 0.5
  estimated as 0.40 instead of 0.48 with 200 records per group) and only
  brought fully separate niches from 0.007 to exactly 0.
- [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md):
  `limits = "available"` (default, all available environments),
  `"niches"` (zoom to the occupied envelopes of the pair) or
  `c(xmin, xmax, ymin, ymax)`, with a `margin` around the automatic
  windows.

## preENM 2.32.0

Grain sensitivity (Henderson et al. 2023, *Forest Ecology and
Management* 529, 120741; Brambilla et al. 2023, *Ecology* 105, e4224;
Ferrer-Ferrando et al. 2025, *Ecography* e07766):

- [`grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/grain_sensitivity.md):
  aggregates the predictor layers to a series of coarser grains, on disk
  with GDAL and one grain at a time, and repeats cell thinning,
  environmental thinning, the coordinate-uncertainty check and the
  variable selection at each. It reports the records kept, the share of
  records too uncertain for the grain, the collinear pairs and the
  change of Spearman rho, the selected variable set and its Jaccard
  agreement with the finest grain, and says up to which grain the
  selected set stays the same. Ties for the top rank are flagged, with
  the agreement of all passing sets as the safer measure there.
- [`plot_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/plot_grain_sensitivity.md)
  and
  [`write_grain_sensitivity()`](https://kkonowalik.github.io/preENM/reference/write_grain_sensitivity.md).

## preENM 2.31.1

- [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md)
  uses the ColorBrewer diverging palette RdYlBu: the niche of the first
  group only in blue, of the second only in red, the shared niche in
  yellow, and the legend in that order.

## preENM 2.31.0

Niche overlap between groups (Broennimann et al. 2012, *Global Ecology
and Biogeography* 21, 481-497; Warren et al. 2008, *Evolution* 62,
2868-2883; Warren et al. 2021, *Ecography* 44, 504-511; Rodder and
Engler 2011, *Global Ecology and Biogeography* 20, 915-927; Guisan et
al. 2014, *Trends in Ecology & Evolution* 29, 260-269; Lo Parrino et
al. 2023, *Ecography* e06432):

- [`niche_overlap()`](https://kkonowalik.github.io/preENM/reference/niche_overlap.md):
  two or more groups of records (a grouping column, e.g. lineages or
  cytotypes, or a named list) in a shared PCA (or raw) environmental
  space built from their pooled backgrounds; kernel densities of records
  and environments; Schoener’s D and the corrected Hellinger I, graded
  with the classes of Rodder and Engler; Levins’ breadth; expansion,
  stability and unfilling; equivalency and similarity tests (in both
  directions) with null distributions, p-values and standardised effect
  sizes; with `predictions`, D, I and rank correlation of model
  predictions in geographic space.
- [`overlap_scenarios()`](https://kkonowalik.github.io/preENM/reference/overlap_scenarios.md):
  the same over a grid of choices (background, space, thinning, grid
  size), saying whether each verdict holds in every scenario or which
  choice changes it.
- [`plot_niche_overlap()`](https://kkonowalik.github.io/preENM/reference/plot_niche_overlap.md):
  the niches of a pair in the shared space with the available
  environments;
  [`prediction_overlap()`](https://kkonowalik.github.io/preENM/reference/prediction_overlap.md):
  overlap of suitability rasters (ENMTools).

Ignorance maps (requested):

- [`taxon_complexity()`](https://kkonowalik.github.io/preENM/reference/taxon_complexity.md):
  the number of synonyms and of subspecies and varieties of each species
  in World Flora Online (WorldFlora package, now in Suggests) or another
  Darwin Core backbone, as a reliability weight for
  [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md);
  a rule of thumb, not a published weighting.
- `record_ignorance(env = )`: empty cells interpolated with the
  spatio-environmental distance of Tessarolo et al. (2021); cells with
  records of the focal species carry half of the weight, as in their
  method.

## preENM 2.30.0

Range metrics for conservation assessment (Curd et al. 2023, *Global
Change Biology* 29, 631-647; Dauby et al. 2017, *Ecology and Evolution*
7, 11292-11303; Omar and Elgamal 2021, *Kew Bulletin* 76, 477-496;
Auffret et al. 2024, *Diversity and Distributions* 30, e13834):

- [`range_metrics()`](https://kkonowalik.github.io/preENM/reference/range_metrics.md):
  from binary maps, or continuous maps with the result of
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
  under every threshold rule: suitable area, extent of occurrence
  (minimum convex polygon), area of occupancy on the IUCN 2 x 2 km grid
  and the number of locations on a grid of the size of one threat (both
  in an equal-area projection, with the grid placed to give the fewest
  cells, as in ConR), and the landscape structure of the range: number
  and sizes of patches, largest patch index, edge density, distance to
  the nearest patch and mean suitability per patch. With several
  projections, the change of every metric from the baseline. The
  printout says when the threshold rule changes the Red List threshold
  met (the category would then depend on the rule), notes that projected
  changes are uncertain in both directions (Auffret et al. 2024) and
  that the suitable area is larger than the occupied area;
  `occupied = TRUE` keeps only the patches with records.
- [`plot_range_metrics()`](https://kkonowalik.github.io/preENM/reference/plot_range_metrics.md):
  a metric under each rule with the criterion-B thresholds;
  [`write_range_metrics()`](https://kkonowalik.github.io/preENM/reference/write_range_metrics.md)
  writes the tables and the plot.

Requested additions:

- The scale check (0-1, 0-100, 0-1000) now also covers
  [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md),
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
  (pool divided like the data),
  [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
  and
  [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  (thresholds given on the model’s scale divided alike).
- [`record_ignorance()`](https://kkonowalik.github.io/preENM/reference/record_ignorance.md):
  maps of biogeographical ignorance from occurrence records (e.g. a GBIF
  download of the reference group), with the components of Tessarolo et
  al. (2021): completeness of each cell’s inventory (from the species
  accumulation curve), age of the records, optional taxonomic
  reliability weights and the precision of the coordinates; the best
  record of the focal species per cell, and interpolation of empty
  cells.
- [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md)
  and the manual explain which response shapes are plausible for direct,
  resource and indirect gradients and for a niche covered on one side
  only, and that a curve should follow how much more often the species
  occurs at a value than the value is available, not the distribution of
  the raster.

## preENM 2.29.0

Plausibility of response curves (Fiorentino et al. 2025, *Ecological
Modelling* 508, 111207; Chollet Ramampiandra et al. 2023, *Ecological
Modelling* 481, 110353; Allyn et al. 2025, *Diversity and Distributions*
31, e70036; Yau et al. 2026, *Ecological Informatics* 99, 104008;
Broussin et al. 2024, *Ecological Modelling* 498, 110865):

- [`response_check()`](https://kkonowalik.github.io/preENM/reference/response_check.md):
  for the response curves exported by any modelling software (or binned
  from raw predictions), per variable, model and run: the shape
  (increasing, decreasing, unimodal, U-shaped, irregular, flat), the
  number of turning points, a wiggliness measure, the optimum and its
  position in the calibrated range, and whether the curve is still
  rising at an edge of that range. With records (and background) it says
  whether each curve follows the records along the gradient; with a
  projection, how much of it lies beyond a rising edge. For binned
  curves, reversals within the sampling noise of the bins are not
  counted. The printout names the implausible curves first.
- [`plot_response_check()`](https://kkonowalik.github.io/preENM/reference/plot_response_check.md):
  the curves with their shapes, the calibrated range and the density of
  records beneath; `file` saves it.

## preENM 2.28.0

Projection uncertainty and maps of ignorance (Wilson et al. 2024,
*Ecological Informatics* 80, 102537; Tessarolo et al. 2021, *Ecography*
44, 1743-1755):

- [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md):
  splits, in every cell, the variance of a set of projections among
  factors such as GCM, scenario, algorithm and run (an analysis of
  variance with the factors as main effects; interactions and residual
  as the rest). Returns a share map per factor, the total variance and
  the dominant source of each cell, and the shares pooled over the area
  and an optional `region`, each cell weighted by its variance. Warns
  when the design is unbalanced (shares then depend on the order of the
  factors) and notes that the share of scenarios depends on which
  scenarios were chosen. Rasters are processed block by block on disk.
- [`plot_partition()`](https://kkonowalik.github.io/preENM/reference/plot_partition.md):
  the dominant-source map next to a stacked bar of the pooled shares;
  `file` saves it.
- [`ignorance_map()`](https://kkonowalik.github.io/preENM/reference/ignorance_map.md):
  turns a recording-effort raster (e.g. from
  [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md))
  into a score of biogeographical ignorance from 0 (well recorded) to 1
  (nothing recorded), with the half-ignorance, log-normalised or
  normalised algorithms of Ruete (2015), optionally from records per
  species and with effort counting within a radius. With a suitability
  raster it adds the suitability where ignorance is low and a joint map
  (suitable or not, known or ignorant).
  [`plot_ignorance()`](https://kkonowalik.github.io/preENM/reference/plot_ignorance.md)
  draws both.

Prediction scales and ensembles:

- Algorithms write predictions on different scales (0-1, 0-100, 0-1000).
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md),
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md),
  [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md),
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  and
  [`partition_uncertainty()`](https://kkonowalik.github.io/preENM/reference/partition_uncertainty.md)
  now recognise the scale of each model from its largest value and, with
  `rescale = TRUE` (default), divide models on 0-100 or 0-1000 by 100 or
  1000, with a message naming them; `rescale = FALSE` keeps the values
  and warns. Unrecognised scales (negative values or above 1000,
  e.g. raw Maxent output) are left as they are, with a warning. Before,
  only a pooled warning about values outside 0-1 was given.
- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  now uses PCAm by default (the median of the models closest to their
  common trend; Zhu et al. 2021); with fewer than three models it falls
  back to the median, with a message. **Results of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  with the default method change.**
- The figures of the manual (README) are no longer built into the
  package, which kept the installed size above 5 MB; they stay on
  GitHub.

## preENM 2.27.1

The manual is reordered to follow the workflow:

- “How the selection works” is now section 18, before the full workflow
  (now section 19), which uses it.
- The subsections of the full workflow follow its steps: auditing the
  folds, fossil (temporal) validation, plotting, ensembles, and
  thresholds (moved from section 14, as a binary map is usually made
  from the final ensemble; a new step 8 says so).
- The overview table follows the order of the manual, and every internal
  link is checked (one link to “Choosing which metrics to compare” was
  broken).
- A test of
  [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md)
  compared file paths literally and failed on macOS, where temporary
  files lie under `/private/var`; it now compares normalised paths.

## preENM 2.27.0

Ensembles and the disagreement between models (Zhu et al. 2021,
*Ecological Modelling* 448, 109502):

- [`ensemble_models()`](https://kkonowalik.github.io/preENM/reference/ensemble_models.md):
  combines the prediction rasters of the selected models
  ([`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md))
  or of the Pareto front
  ([`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md));
  dominated or unselected models are left out. Methods: median
  (default), unweighted mean, PCAm (the median of the half of the models
  closest to the first principal component of the predictions,
  recommended by Zhu et al.) and the mean weighted by the compromise
  score of the evaluation. The help page explains why the weighted mean
  is not the default. Returns the ensemble with the standard deviation
  and coefficient of variation between models per cell; the printout
  says how much and where the models disagree (by level of the ensemble
  prediction, the area above levels of disagreement, the model that
  departs most). Rasters are read from files or folders and combined
  block by block; large stacks keep every intermediate layer on disk.
- [`plot_ensemble()`](https://kkonowalik.github.io/preENM/reference/plot_ensemble.md):
  the ensemble and the disagreement side by side; `file` saves it.

## preENM 2.26.1

Completing the audit against Table 1 of Stock et al. (2023):

- [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md)
  gains `time`: the share of training records dated after the earliest
  test record, per fold. For a model to be projected forward in time,
  folds should be ordered in time; for a model of one period it does not
  matter, so it is reported, not called leakage. `evaluate_cv(time = )`
  passes a column of dates or years to the audit.
- `fold_report(env = )` names predictors that look like coordinates or
  time (`lon`, `lat`, `x`, `y`, `year`, `doy`, …), which let a model
  learn where and when records were made rather than the response to the
  environment. Only the names are checked.
- [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md)
  and the manual say that, when models are cross-validated, the test
  should be run on the training records of each fold: selecting
  predictors on all records is feature selection on the response before
  cross-validation, a form of data leakage.
- The year of Yoo and Koo is 2025 (*Cartography and Geographic
  Information Science* 52, 596-609), not 2024.

## preENM 2.26.0

Auditing cross-validation folds (Stock et al. 2023, *Nature Ecology &
Evolution* 7, 1743-1745; Yoo and Koo 2025; Koldasbayeva and Zaytsev
2025; Hijmans 2012, *Ecology* 93, 679-688):

- [`fold_report()`](https://kkonowalik.github.io/preENM/reference/fold_report.md):
  checks a fold assignment for leakage (records with the same
  coordinates, or in the same raster cell, in more than one fold) and
  reports per fold the numbers of training and testing records, the
  distance from test to nearest training records against the block size
  and the spacing of the records, the overlap of the predictor
  distributions between training and testing, the share of test records
  outside the training range, and the spatial sorting bias. The printout
  says plainly whether leakage was found and in which folds.
- [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  gains `coords` (and `env`, `block_size`, `audit`): the folds are
  audited alongside the metrics, the audit is printed with them, and a
  warning is given when leakage is found. The metrics themselves do not
  change.
- [`environmental_folds()`](https://kkonowalik.github.io/preENM/reference/environmental_folds.md):
  folds by k-means clustering in the environmental space of
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md),
  as a complement to
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md).
- [`spatial_sorting_bias()`](https://kkonowalik.github.io/preENM/reference/spatial_sorting_bias.md):
  Hijmans’ SSB (mean distance from test presences to the nearest
  training presence divided by that from test background) and a
  background sample matched by pairwise distance, so that a corrected
  evaluation can be run.
- [`plot_folds()`](https://kkonowalik.github.io/preENM/reference/plot_folds.md):
  map of the folds with the leaking records marked; `file` saves it.
- Distances are great-circle distances for longitude/latitude, computed
  by nearest-neighbour search (fast for tens of thousands of records).
- Internal: the PCA of
  [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md)
  is now a shared helper; its results do not change.

## preENM 2.25.0

Smoothed Boyce index (Liu et al. 2024, *Ecography* 2025, e07218):

- [`boyce_index()`](https://kkonowalik.github.io/preENM/reference/boyce_index.md)
  gains `smooth`: besides the moving window (`"none"`, the default,
  unchanged, so existing results do not change), the P/E curve can be
  estimated by a penalised logistic regression spline (`"spline"`,
  without extra packages), the thin plate spline of Liu et al. (`"gam"`,
  needs mgcv, now in Suggests) or loess (`"loess"`). With few presences
  the smoothed index is much less variable and not underestimated.
- `n_boot` gives a bootstrap confidence interval of the index (presences
  and background resampled separately) and, for smoothed curves, a band
  around the P/E curve. With `n_boot > 0` or `details = TRUE` the result
  is a `boyce_index` object with the P/E curve, the interval and a test
  of a flat curve; the printout says in plain words how the frequency of
  presences changes with the prediction, and warns when a smoothed curve
  is not distinguishable from flat (its index can then be anywhere
  between -1 and 1) and when the moving window has fewer than 50
  presences.
- [`plot_boyce()`](https://kkonowalik.github.io/preENM/reference/plot_boyce.md):
  the P/E curve with its bootstrap band; `file` saves it.
- `Boyce_smooth`: optional metric for
  [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  and
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
  (`metrics = "Boyce_smooth"` or a criterion), next to the moving-window
  `Boyce`.
- Why the default stays: in simulated random models with 50 presences
  the smoothed index was 0.9 or more in a third of the runs (the moving
  window never), and good models often score exactly 1 and tie.

## preENM 2.24.0

Calibration diagnostics (Silva Filho et al. 2023, *Machine Learning*
112, 3211-3260), completing the evaluation with discrimination,
calibration and ranking:

- [`calibration_curve()`](https://kkonowalik.github.io/preENM/reference/calibration_curve.md):
  the reliability diagram of one model or of every model in an
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  table, with bins of equal width or equal count, the observed frequency
  against the mean prediction of each bin and binomial (Clopper-Pearson)
  intervals; plus the calibration slope and intercept with confidence
  intervals. The printout says in plain words whether a model is over-
  or under-confident and whether its predictions are too high or too low
  on average, and says when the slope is not different from 0, so
  calibration cannot be judged.
- [`brier_decompose()`](https://kkonowalik.github.io/preENM/reference/brier_decompose.md):
  the Brier score split into reliability, resolution and uncertainty,
  with the two within-bin terms of Stephenson et al.
  2008. that make the sum exact.
        [`brier_score()`](https://kkonowalik.github.io/preENM/reference/brier_score.md):
        the Brier score.
- [`plot_calibration()`](https://kkonowalik.github.io/preENM/reference/plot_calibration.md):
  the reliability diagram with the 1:1 line, one panel per model; `file`
  saves it.
- [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
  [`evaluate_cv()`](https://kkonowalik.github.io/preENM/reference/evaluate_cv.md)
  and
  [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md)
  accept `calibration_slope`, `calibration_intercept` and `brier` as
  optional metrics, computed when named in `criteria` or in `metrics`
  (e.g. `metrics = "brier"`), so they can be Pareto criteria.
- New criterion direction `"one"` (closer to 1 is better), for the
  calibration slope; also in
  [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
  `pareto_rank(one = )` and the plots (dotted reference line at 1).
- The help pages note that with background instead of absences these
  values compare models evaluated on the same background only
  (Jimenez-Valverde 2025, 2026).

## preENM 2.23.0

Thresholds under several rules (Hellegers et al. 2025, *Diversity and
Distributions* 31, e70019; Yu et al. 2024, *Ecology and Evolution* 14,
e11208):

- [`thresholds()`](https://kkonowalik.github.io/preENM/reference/thresholds.md):
  the threshold of a continuous prediction under nine rules (maxSSS,
  maxTSS, equal sensitivity and specificity, maxMCC, maxF, prevalence,
  fixed sensitivity, p10 and the mutation point of the P/E curve found
  by threshold regression, BTQR), with sensitivity, specificity, TSS,
  MCC, F and the predicted-suitable share of each. Takes two vectors or
  the table of
  [`extract_predictions()`](https://kkonowalik.github.io/preENM/reference/extract_predictions.md)
  for several models at once; `rules` restricts the set. The printout
  says how much the mapped range varies between the most and the least
  inclusive rule.
- [`threshold_agreement()`](https://kkonowalik.github.io/preENM/reference/threshold_agreement.md):
  for a prediction raster, the number of rules that call each cell
  suitable, and the area suitable under all rules, under most and under
  at least one.
- [`plot_thresholds()`](https://kkonowalik.github.io/preENM/reference/plot_thresholds.md):
  the predicted-suitable share under each rule, or the map of the
  agreement.

## preENM 2.22.1

- [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md):
  the subtitle of the map is shorter and wrapped, so it fits in the
  panel; shares below 1% in the legends get one decimal (e.g. 245 of
  49501 records: 0.5%, not 0%).

## preENM 2.22.0

[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md):

- **Much less memory and time** with large rasters: values are read only
  at the records and at random locations in the region, and whether a
  record lies in the region is a point-in-polygon test. Before, the
  region was rasterized onto the whole grid and every valid cell was
  listed, which could fail with `std::bad_alloc` on global 30 arc-second
  layers. In a test with 200 million cells: peak memory 9.3 GB -\> 0.6
  GB, 67 s -\> 2 s, identical result.
- **Graded advice**: small, moderate, large and very large gap
  (`limits = c(0.1, 0.25, 0.5)`; two limits as before are still
  accepted). Only the last limit is from Goicolea et al. (2025); the
  printout says so.
- **Automatic grid**: `n_bins = "auto"` (20 x 20, coarser with fewer
  than about 1,200 records). The unfilling is also given for a coarser
  and a finer grid, and the printout sums up the range over grids and
  `min_records` (“19% to 36%: from a moderate to a large gap”).
- The note on what a nested model adds now explains its main use,
  regional projections (future conditions of the region that the species
  occupies elsewhere), and its assumption (no strong local adaptation).
- Figure for papers: no advice in the subtitle; legends with counts and
  percentages; the region in ColorBrewer green on grey land, its outline
  drawn above the records.

## preENM 2.21.0

[`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
extended after its first use on a real circumpolar species:

- **How serious is the gap?** A bootstrap 95% interval of `unfilling`
  (`n_boot`) and a null comparison: the unfilling that a random sample
  of the whole-range records of the size of the regional records would
  leave (`n_null`), with SES and p-value. A large SES means the region
  lacks conditions of the niche; a small one that the gap is about what
  the number of regional records alone would leave.
- **Robustness:** the unfilling for `min_records` = 1, 2, 3 and 5, with
  a note when the advice changes (sparse, remote records can decide it).
- [`unfilled_records()`](https://kkonowalik.github.io/preENM/reference/unfilled_records.md):
  the whole-range records in unfilled niche cells, with coordinates, to
  map and check them.
- [`classify_points()`](https://kkonowalik.github.io/preENM/reference/classify_points.md)
  (and
  [`predict()`](https://rspatial.github.io/terra/reference/predict.html)):
  places new points (the region under another climate, evaluation or
  fossil sites) in the fitted niche space and grid, in seven categories
  (filled; occupied elsewhere with the conditions available in the
  region or absent from it; region only; available but unoccupied;
  unoccupied inside the space; outside it), with the regional record
  density of each point’s cell. With `predicted` it counts the misses
  per category, i.e. whether a nested model could help. Unit guard:
  warns when points land far beyond the whole range in the niche space
  or a variable’s median is far from that of the records (e.g. Kelvin
  against degrees Celsius).
- `log_vars`: variables log-transformed before the PCA (`"auto"` for
  bioclim precipitation amounts).
- Per niche cell (`bins`): records, regional records, regional density
  percentile and category; the advice text mentions the sensitivity to
  sparse records and when a nested model helps.
- [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md)
  draws the niche space **and a map** of the whole-range records
  coloured by their niche cell, with the region outlined
  (`type = "both"`, `"pca"` or `"map"`).

## preENM 2.20.0

- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md):
  **`unfilling` and `not_available` now count cells of environmental
  space, not records.** Each cell occupied by the species counts once,
  however many records it holds. Before, they were shares of records,
  which can never exceed the share of records outside the region: with a
  well-sampled region (often 90% or more of the records) a large part of
  the niche known from few records elsewhere hardly counted, and the
  advice could wrongly say that a regional model is enough. The
  record-based shares are still given (`unfilling_records`,
  `not_available_records`) for comparison. New `min_records` (records a
  cell needs to count) and `bins` (one row per niche cell).
- [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md)
  frames the niche cells without regional records in red, with their
  number in the legend; regional records are drawn smaller so the
  records below stay visible.
- The printout explains why the per-variable shares are smaller than
  those of the niche (single variables against combinations of
  conditions).

## preENM 2.19.0

- **Every plotting function can save its figure**: `file = "fig.pdf"`
  (PNG, JPEG, TIFF, SVG by extension), several files at once
  (`c("fig.png", "fig.pdf")`), or a name without extension for PNG and
  PDF; `width` and `height` in inches. Added to
  [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md),
  [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md),
  the [`plot()`](https://rspatial.github.io/terra/reference/plot.html)
  methods of selections and evaluations (both panels),
  [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md)
  (static plots too),
  [`plot_env_thinning()`](https://kkonowalik.github.io/preENM/reference/plot_env_thinning.md),
  [`plot_m_area()`](https://kkonowalik.github.io/preENM/reference/plot_m_area.md),
  [`plot_linking()`](https://kkonowalik.github.io/preENM/reference/plot_linking.md),
  [`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md),
  [`plot_variable_tree()`](https://kkonowalik.github.io/preENM/reference/plot_variable_tree.md),
  [`plot_correlation()`](https://kkonowalik.github.io/preENM/reference/plot_correlation.md),
  [`plot_transfer_bias()`](https://kkonowalik.github.io/preENM/reference/plot_transfer_bias.md),
  [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md);
  [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md)
  accepts several files.
- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md):
  - reports records that lie outside the layers (they were left out
    silently) and warns when all remaining records lie in the region:
    the region then trivially contains their niche, and the advice is
    now “cannot be judged” instead of “regional model sufficient”;
  - `region_points`: a separate regional data set (e.g. a national
    survey), compared with the records of the whole range and drawn as
    crosses;
  - `file` saves the plot directly;
  - clearer printout (plain sentences, definitions at the end) and plot
    (legend with the numbers of records, “whole-range records inside /
    outside the region”).

## preENM 2.18.0

- [`niche_coverage()`](https://kkonowalik.github.io/preENM/reference/niche_coverage.md)
  and
  [`plot_niche_coverage()`](https://kkonowalik.github.io/preENM/reference/plot_niche_coverage.md):
  for a widespread species modelled in one region (e.g. a country), how
  much of its niche the region contains: `unfilling` (share of the
  whole-range niche without regional records, as in Goicolea et
  al. 2025, *Ecography* e07328), the share in conditions the region
  lacks, per-variable coverage, and advice on whether a spatially nested
  (hierarchical) model is needed. Manual section 10 explains nested
  models and when to use them.
- [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md):
  `sizes` shows only some set sizes (e.g. `sizes = 2:3`), `n = "all"`
  shows every passing set, and `file` saves the plot (PDF, PNG, SVG, …
  by extension; height from the number of rows). The legend and subtitle
  of the score card now say what the shading means: darker = better,
  i.e. the lowest value where lower is better and the highest where
  higher is better.
- `write_variable_selection(format = )`: figures as PNG, PDF or both.

## preENM 2.17.0

How large is a design bias?
[`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
now measures how far the change predicted from the real records is from
that of random points, and how much of it the design produces:

- `ses`: standardised effect size, (observed - null mean) / null SD. Not
  limited by the number of null models, unlike the p-value, so “just
  outside” and “far outside” the null interval can be told apart, and
  comparable between projections and metrics.
- `design_share`: the part of the predicted change that random points
  reproduce (1 = all of it; above 1 they predict more change than the
  records; below 0 the opposite direction).
- `prob_exceed`: probability that a model of the real records predicts a
  change beyond that of a model of random points. `observed` can now be
  a list of models of the real records (e.g. cross-validation runs),
  whose variation then enters this probability.
- A fourth verdict, **design-dominated**: outside the null interval, but
  random points reproduce at least `dominance` (default half) of the
  change, or more. **Changed:** such results were called “data-driven”
  before; a prediction whose change random points reproduce (or exceed)
  is not evidence about the species even when it differs from them.
- [`plot_transfer_bias()`](https://kkonowalik.github.io/preENM/reference/plot_transfer_bias.md)
  labels each projection with its SES and design share and colours the
  point by the verdict; the printed summary explains each projection in
  these terms.

## preENM 2.16.0

Design bias of projections, after Warren et al. (2021, *Methods in
Ecology and Evolution* 12, 985-995) and Warren et al. (2026, *Ecography*
e08559):

- [`transfer_bias_test()`](https://kkonowalik.github.io/preENM/reference/transfer_bias_test.md)
  asks whether a projected change (to another period, scenario or
  region) is driven by the records or by the study design. It compares
  the change predicted from the real records with the change predicted
  by the same models fitted to random points, for the mean change of
  suitability, the share of cells with falling suitability and the
  change of suitable area, for the whole area and an optional region. It
  returns a verdict per projection (design-driven, not distinguishable,
  data-driven), a summary in plain words and maps of the mean and spread
  of the change across the null models. The predictions can come from
  any software (rasters or files), or from your own fitting function.
  [`plot_transfer_bias()`](https://kkonowalik.github.io/preENM/reference/plot_transfer_bias.md)
  draws the result.
- [`null_occurrences()`](https://kkonowalik.github.io/preENM/reference/null_occurrences.md)
  draws the random point sets: uniformly, in proportion to recording
  effort (`method = "bias"`, the remedy of Warren et al. 2026 for the
  inflated false positive rates of null models that ignore sampling
  bias) or by moving and turning the real point pattern
  (`method = "pattern"`), which keeps its clustering.
- [`environment_shift()`](https://kkonowalik.github.io/preENM/reference/environment_shift.md)
  is a check before modelling: per projection and variable, the share of
  present conditions that disappear and the share of projected
  conditions that are new (Williams et al. 2007), with the design bias
  to expect.

## preENM 2.15.0

Variable selection
([`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md),
[`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)):

- The printed selection leads with the result: the best sets of every
  size, then a summary in plain words (“IN SHORT”), then the details
  (clusters, filter counts, regions).
  [`recommend_sets()`](https://kkonowalik.github.io/preENM/reference/recommend_sets.md)
  returns the summary: the suggested set and its scores, close
  alternatives, the sizes for which nothing passes and why, variables
  shared by the good sets or never passing, correlations that change
  between data sets, and the regions in which pairs are excluded only by
  the regional screen.
- `best_sets(vs, size = k)` no longer returns `NULL` when no set of that
  size passes: it returns a table without rows and says at which filter
  the sets were lost.
- Masks for single data sets: `sample_environment(exclude = , keep = )`
  leaves out cells (e.g. the ice sheet of a period) or restricts a data
  set (e.g. to the land of a period), with polygons or rasters in any
  CRS. `select_variables(skip_regions = )` leaves a region out of the
  regional screen, in all data sets or in one (`"LGM | Scandes"`). Data
  sets that look like past periods and have no mask give a warning,
  because palaeoclimate layers usually have values under the ice and
  over the sea (`options(preENM.past_warning = FALSE)` switches it off).
- A misplaced argument such as `bounds = list(fix_scale = TRUE)` is now
  reported instead of being ignored silently; `bounds` and `ratio_vars`
  without anomalies give a note.
- [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md)
  draws a score card by default: the best sets as rows, the scores as
  columns, shaded by how good each value is among the passing sets. The
  scatter (`type = "scatter"`) labels the best sets with their rank and
  gives the key below the plot, and chooses the two scores with the most
  distinct values, so the points no longer fall on lines.
- [`plot_variable_tree()`](https://kkonowalik.github.io/preENM/reference/plot_variable_tree.md)
  shows the best sets of each size as rows of dots below the tree and
  shades the clusters of collinear variables; several sets, e.g. your
  own next to the best, can be given.
- [`write_variable_selection()`](https://kkonowalik.github.io/preENM/reference/write_variable_selection.md)
  also writes `_best_sets.csv`, `_summary.txt` and `_sets_scatter.png`.

## preENM 2.14.0

- Five new day-length indices in
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  (25 in total), all in the `light` group and computed from latitude and
  the temperature season, without extra data: `daylength_end`
  (photoperiod when the growing season ends), `daylength_gs` (mean day
  length of the season), `daylight_gs` (hours of daylight in the
  season), `daylength_max` (the longest day) and `days_to_solstice`
  (days from the start of the season to the summer solstice, with the
  start interpolated between monthly means).
- `climate_index_names(table = TRUE)` and the index table of the manual
  now give, for every index, its group, what it is useful for and its
  source in the literature; indices defined here are marked “this
  package”. The references of
  [`?climate_indices`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  are complete for all indices.
- [`download_chelsa_trace21k()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_trace21k.md),
  [`trace21k_urls()`](https://kkonowalik.github.io/preENM/reference/trace21k_urls.md),
  [`trace21k_time()`](https://kkonowalik.github.io/preENM/reference/trace21k_time.md):
  CHELSA-TraCE21k (monthly layers and bioclimatic variables of any
  century of the last 22,000 years), for a region only if wanted, so the
  climate indices can be computed for the past.
  [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md)
  also finds months written without a leading zero.
- [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
  reports the regions explicitly: the printed summary lists every region
  of every data set with its cells, strongest correlation and pair;
  [`correlation_by_region()`](https://kkonowalik.github.io/preENM/reference/correlation_by_region.md)
  gives the same table for all variables or for a chosen set; sets carry
  `regional_maxr` and `worst_region`, pairs `regional_driver`; regions
  too small to be screened are listed as such.
  [`write_variable_selection()`](https://kkonowalik.github.io/preENM/reference/write_variable_selection.md)
  writes both tables.
- `variable_relevance(null = "noise")`: the classic random variable
  without spatial structure, as an option. The default is unchanged.
- The manual (README) is reordered into the steps of a project:
  installation, an overview table with links, the steps before
  modelling, the steps after modelling. One index table instead of two,
  generic examples (three periods instead of names from one study), new
  figures.

## preENM 2.13.0

Are the selected predictors better than random variables? The
elimination procedure of Konowalik (2022, Scientific Reports 12, 16443),
before modelling and inside the models:

- [`variable_relevance()`](https://kkonowalik.github.io/preENM/reference/variable_relevance.md):
  a test that needs no model. For each layer, the Kolmogorov-Smirnov
  distance between the values at the records and in the calibration area
  is compared with the same distance for random layers with the same
  spatial structure: smooth random surfaces with the layer’s
  autocorrelation range (`null = "field"`) or the layer itself shifted
  around the raster (`null = "shift"`, torus translation). White noise
  is not used as the null, because any smooth layer beats it at
  clustered records.
- [`random_variables()`](https://kkonowalik.github.io/preENM/reference/random_variables.md):
  random layers for any modelling software. Each has exactly the values
  and empty cells of a real layer, arranged in smooth random patches of
  the same size (`method = "field"`) or cell by cell
  (`method = "shuffle"`, the classic random variable).
- [`compare_to_random()`](https://kkonowalik.github.io/preENM/reference/compare_to_random.md):
  summary of variable importance from models with random variables, over
  algorithms and runs: the share of runs in which each predictor beats
  the random variables, and `keep`, which drops a predictor only when
  most algorithms do not support it.

## preENM 2.12.0

Six additions around the model, all working with any modelling software:

- [`extrapolation_risk()`](https://kkonowalik.github.io/preENM/reference/extrapolation_risk.md):
  maps where a projection (period, scenario or region) leaves the
  calibration conditions: ExDet novelty of single variables (`nt1`) and
  of their combinations (`nt2`, Mahalanobis distance), mobility-oriented
  parity (`mop`), the number of variables outside their range and the
  most novel variable.
- [`null_model_test()`](https://kkonowalik.github.io/preENM/reference/null_model_test.md):
  significance of AUC, MAEbal or any metric against a null model in
  which the presences are random locations, drawn uniformly or in
  proportion to recording effort. With effort, a model that only
  predicts where people record is no longer significant.
- [`suggest_block_size()`](https://kkonowalik.github.io/preENM/reference/suggest_block_size.md):
  a block size for
  [`spatial_folds()`](https://kkonowalik.github.io/preENM/reference/spatial_folds.md)
  from the range of spatial autocorrelation of the predictors (empirical
  semivariograms, median range over the layers), without further
  packages.
- [`check_sample_size()`](https://kkonowalik.github.io/preENM/reference/check_sample_size.md):
  the number of records (as occupied cells) against the minimum numbers
  of van Proosdij et al. (2016), records per predictor and records per
  fold.
- [`match_climate_period()`](https://kkonowalik.github.io/preENM/reference/match_climate_period.md):
  labels records collected within, before or after the period of the
  climate data.
- [`odmap_table()`](https://kkonowalik.github.io/preENM/reference/odmap_table.md):
  the ODMAP protocol (Zurell et al. 2020) with the entries on cleaning,
  clipping (M), thinning, background, predictors, collinearity, novelty,
  partitioning, performance and selection written from the objects of
  your workflow; your own entries through `fields`; the rest left empty
  to fill. Optionally written to CSV.

## preENM 2.11.0

Two new data-preparation checks and five more climate indices:

- [`uncertainty_environment()`](https://kkonowalik.github.io/preENM/reference/uncertainty_environment.md):
  judges coordinate uncertainty in environmental terms. For each record
  it measures how much every predictor varies among the cells that the
  uncertainty circle touches, relative to the breadth of the species’
  niche on that predictor, and marks as usable (`unc_ok`) the records
  whose true conditions cannot be far from the recorded ones. Imprecise
  records on flat terrain are kept; precise-looking ones on steep
  gradients can be dropped.
- [`niche_truncation()`](https://kkonowalik.github.io/preENM/reference/niche_truncation.md)
  and
  [`plot_niche_truncation()`](https://kkonowalik.github.io/preENM/reference/plot_niche_truncation.md):
  before modelling, reports for each predictor whether the records are
  still frequent where the conditions of the calibration area (M) end (a
  truncated response), how far the records stay from the limits of M,
  and which share of each projection (period, scenario or region) lies
  beyond M and beyond the records. Truncated ends that a projection goes
  beyond are flagged.
- [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  Kira’s warmth and coldness indices (`kira_warmth`, `kira_coldness`),
  extraterrestrial radiation over the year and over the growing season
  (`ra`, `ra_gs`) and the day length at the start of the growing season
  (`daylength_start`).
- [`climate_index_names()`](https://kkonowalik.github.io/preENM/reference/climate_index_names.md):
  lists the twenty indices, by group (`water`, `heat`, `cold`, `season`,
  `light`), with `drop` to leave some out and `table = TRUE` for their
  meaning and units. `indices` in
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  also accepts group names, e.g. `indices = c("cold", "gdd")`.
- **Changed default:**
  [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md)
  now computes all indices (before: the seven of version 2.9.0). For the
  previous result use `indices = climate_index_names()[1:7]`.

## preENM 2.10.0

New climate indices and faster computation (results unchanged):

- `climate_indices(indices = "all")` adds eight indices of limits shared
  by many organisms: growing degree days (`gdd`, base `gdd_base`), frost
  severity and duration (`cold_stress`, `frost_months`, below
  `frost_threshold`), `continentality`, the Bagnouls-Gaussen dry season
  (`dry_months`), the FAO length of the growing period (`lgp`), and the
  Emberger and Ellenberg quotients. The default remains the seven
  indices of 2.9.0.
- Faster, with identical results:
  - Pareto fronts
    ([`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md),
    [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md),
    [`pareto_rank()`](https://kkonowalik.github.io/preENM/reference/pareto_rank.md),
    [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md)
    and their bootstraps): dominance is computed once in blocks instead
    of once per point and per front (about 10 times faster for 300
    models on two criteria).
  - [`boyce_index()`](https://kkonowalik.github.io/preENM/reference/boyce_index.md):
    windows counted by binary search on sorted values (about 14 times
    faster with 100,000 background points), which also speeds up
    bootstraps with `boot_metrics = "all"`.
  - [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md):
    nearest kept record found with a k-d tree
    ([`dbscan::kNN()`](https://michael.hahsler.net/dbscan/reference/kNN.html))
    instead of a full distance matrix, and bins named in one vectorised
    step (about 6 times faster for 30,000 records).
  - [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md):
    the novelty (MESS) of each candidate set is computed on the distinct
    patterns of novel variables instead of on every sampled cell (about
    20 times faster for that step with thousands of candidate sets).
- Fixed: with `tol > 0`, three or more models could dominate each other
  in a circle (each better than the next by more than `tol` on one
  criterion), and the Pareto ranking then never finished. Such models
  now share a front.

## preENM 2.9.0

Derived climate variables, generalised from the C3/C4 workflow:

- [`climate_indices()`](https://kkonowalik.github.io/preENM/reference/climate_indices.md):
  vapour pressure deficit, potential evapotranspiration
  (Hargreaves-Samani, FAO-56), climatic moisture deficit, aridity index,
  heat stress, summer rain index and heat-rain synchronicity from
  monthly Tmax, Tmin, (Tmean) and precipitation; any CRS (latitude per
  cell); written to files and resumable; temperature units checked
  (Kelvin converted, values divided by 10 by mistake detected).
- [`download_chelsa_monthly()`](https://kkonowalik.github.io/preENM/reference/download_chelsa_monthly.md):
  CHELSA V2.1 monthly climatologies for the present or any future
  period, GCM and scenario, optionally only for a region (read remotely
  with GDAL, values, scale and offset kept exactly), resumable.
  [`chelsa_monthly_urls()`](https://kkonowalik.github.io/preENM/reference/chelsa_monthly_urls.md)
  finds the files on the CHELSA server.
- [`monthly_files()`](https://kkonowalik.github.io/preENM/reference/monthly_files.md):
  the 12 monthly files of a variable in a folder, in order, optionally
  filtered by GCM, scenario or period.

## preENM 2.8.0

- [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md)
  reports selected models that are far worse than the other selected
  models on a criterion without a required value (e.g. a model with good
  AUC and fossil AUC but much higher MAEbal) and suggests the
  `max_metrics`/`min_metrics` to add (`attr(x, "outliers")`). Criteria
  only decide the Pareto front and the ranking; models pass through the
  required values.
- Error bars in
  [`plot_selection()`](https://kkonowalik.github.io/preENM/reference/plot_selection.md),
  [`plot_pareto()`](https://kkonowalik.github.io/preENM/reference/plot_pareto.md),
  [`plot()`](https://rspatial.github.io/terra/reference/plot.html) and
  [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md):
  drawn in a distinct colour (`bar_colour`, default red) so they no
  longer blend with grid and reference lines; taken from the bootstrap
  interval (`_lower`, `_upper`) or else +/- 1 SD (`_sd`) for any metric
  on either axis; `error_bars = FALSE` hides them. The subtitle says
  which kind each axis shows.
- `evaluate_models(boot_metrics = "all")`: bootstrap intervals for every
  metric (MAE, MAEbal, bias, TSS, Boyce), not only the criteria.

## preENM 2.7.0

- [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md):
  **paired record bootstrap** (`n_boot`, `conf`, `seed`). The records
  are resampled and the same resampled records are scored for every
  model. Every metric gets a percentile interval, and the `compare`
  metric (default: the first `combine` group) gets the gap to the best
  model with a paired interval, `_p_best`, `_p_worse` and `_worse` (the
  gap exceeds `margin`). Replicates in `attr(x, "bootstrap")`.
- `select_models(max_metrics =)`: upper limits for “lower is better”
  metrics, e.g. `c(MAEbal = 0.3)`, so one rule can require
  discrimination and calibration. Shown in the printout and as dashed
  lines in plots.
- Documentation: the background strategies are presented as choices to
  compare, not with a recommended winner.

## preENM 2.6.0

Improvements to model selection, prompted by a comparison with the
*Dryas octopetala* algorithm selection:

- [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md):
  out-of-fold records are now **pooled across runs** (new `pool`,
  default: pooled when no record is scored by more than one run of a
  model). Before, the run values were averaged, so a few records in a
  small fold weighed as much as many records in a large one; with
  unevenly sized folds this lowered e.g. the deep fossil AUC by about
  0.04. `pool = FALSE` gives the previous values. Per-record scores are
  in `attr(x, "records")`.
- New built-in metric **`MAEbal`**
  ([`mae_balanced()`](https://kkonowalik.github.io/preENM/reference/mae_balanced.md)):
  the MAE averaged over presences and background, independent of the
  number of background points. A user metric with a built-in name now
  replaces it (with a message) instead of being an error.
- [`select_models()`](https://kkonowalik.github.io/preENM/reference/select_models.md):
  `rule = "both"` (minimum values and Pareto front); documentation on
  when the Pareto front is the right tool (best single models) and when
  minimum values are (ensembles); `plot = interactive()` draws the
  selection.
- **Zoom**: `plot_selection(zoom = TRUE)` and `plot_pareto(zoom = TRUE)`
  show the region of the best models (or given limits) and name the
  models outside it; `plot(sel)` / `plot(evaluation)` draw the full view
  and the zoom side by side. Selected models are drawn on top of the
  others, bars are lighter in the zoom, and a `"zero"` metric (bias)
  gets a reference line.
- New
  [`plot_models()`](https://kkonowalik.github.io/preENM/reference/plot_models.md):
  any two or three metrics of a selection, evaluation or plain table;
  static (`ggplot`) or interactive and 3-D (`plotly`, opens in the
  viewer or browser, saved as one HTML file with `file`).
- [`evaluate_models()`](https://kkonowalik.github.io/preENM/reference/evaluate_models.md):
  models with missing predictions are evaluated on their own points
  (also in the bootstrap); the printout lists models with fewer points.
  Rows with an `NA` in one model should not be dropped.

## preENM 2.5.0

Environmental thinning and background strategies, generalised from the
*Dryas octopetala* workflow and its background experiments:

- [`thin_environment()`](https://kkonowalik.github.io/preENM/reference/thin_environment.md):
  thins presence records in a PCA (or standardised) environmental space.
  The bin width is not arbitrary: it is the median environmental
  uncertainty of a record (the range of each axis within the record’s
  positional accuracy, `radius_km`). One record per occupied bin is
  kept, so density is evened out while every removed record has a kept
  neighbour within one bin. Always kept: protected records (e.g. genetic
  samples), the minimum and maximum of every layer, convex-hull vertices
  of every pair of axes, and a geographic quota per equal-area block, so
  the niche is not truncated environmentally or geographically.
  Templates re-use the same space for subsets.
  [`plot_env_thinning()`](https://kkonowalik.github.io/preENM/reference/plot_env_thinning.md),
  [`write_env_thinning()`](https://kkonowalik.github.io/preENM/reference/write_env_thinning.md),
  [`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md)/[`removed()`](https://kkonowalik.github.io/preENM/reference/kept.md)
  (now generics).
- [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  gains `method`: `"uniform"` (default, unchanged), `"envstrat"` (even
  coverage of environmental bins), `"effort"` (proportional to recording
  effort, a target-group-like background) and `"enveffort"`
  (environmental bins with effort-weighted cells inside each bin; the
  best combination for *Dryas*, reducing the sampling bias).
- [`gbif_effort_sql()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_sql.md),
  [`download_gbif_effort()`](https://kkonowalik.github.io/preENM/reference/download_gbif_effort.md),
  [`gbif_effort_rasters()`](https://kkonowalik.github.io/preENM/reference/gbif_effort_rasters.md):
  recording-effort layers (records, species, target group per cell) from
  one aggregated GBIF SQL download. Credentials are read from
  `~/.Renviron` (`GBIF_USER`, `GBIF_PWD`, `GBIF_EMAIL`), never from
  scripts.
- [`download_neotoma()`](https://kkonowalik.github.io/preENM/reference/download_neotoma.md),
  [`neotoma_records()`](https://kkonowalik.github.io/preENM/reference/neotoma_records.md),
  [`calibrate_radiocarbon()`](https://kkonowalik.github.io/preENM/reference/calibrate_radiocarbon.md)
  (IntCal20 via ‘rintcal’),
  [`trace21k_id()`](https://kkonowalik.github.io/preENM/reference/trace21k_id.md),
  [`fossil_site_bins()`](https://kkonowalik.github.io/preENM/reference/fossil_site_bins.md),
  [`site_bin_slices()`](https://kkonowalik.github.io/preENM/reference/site_bin_slices.md):
  dated fossil records with their own age windows, flags and time
  slices, ready for
  [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md).
- [`temporal_validation()`](https://kkonowalik.github.io/preENM/reference/temporal_validation.md)
  with `thresholds` also gives the predicted area (`_area`) and `_lift`
  = sensitivity / area, so a model cannot score well by predicting
  everything as suitable.

## preENM 2.4.1

- Fix:
  [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md)
  failed for every file with recent GDAL versions (“Failed to parse ’ 2’
  as number”), because numbers passed to GDAL were padded with spaces.
  Affected 2.3.0 and 2.4.0 on Linux and Windows.

## preENM 2.4.0

Selection of predictor variables across periods, scenarios and regions,
generalised from the correlation workflow for *Dryas octopetala*:

- [`sample_environment()`](https://kkonowalik.github.io/preENM/reference/sample_environment.md):
  area-proportional random cells from several data sets (present, past
  periods, future scenarios), cells common to all, anomaly (“delta”)
  data sets built at those cells, regions from polygons or tiles, layers
  matched by name, rasters read block by block, and a check for
  variables stored x 10 in one data set.
- [`select_variables()`](https://kkonowalik.github.io/preENM/reference/select_variables.md):
  systematic search of every variable subset: a pair and VIF screen in
  every data set and region, optional required groups (e.g. temperature
  and moisture), and scores for novelty (MESS), gradient stability,
  agreement between data sources and VIF. Results: the Pareto front,
  mean rank, variable frequencies, reference sets, a pair table (rho per
  data set, driver, sign changes), consistency between data sources, and
  the union dendrogram.
- [`best_sets()`](https://kkonowalik.github.io/preENM/reference/best_sets.md),
  [`plot_variable_tree()`](https://kkonowalik.github.io/preENM/reference/plot_variable_tree.md),
  [`plot_correlation()`](https://kkonowalik.github.io/preENM/reference/plot_correlation.md),
  [`plot_variable_sets()`](https://kkonowalik.github.io/preENM/reference/plot_variable_sets.md),
  [`write_variable_selection()`](https://kkonowalik.github.io/preENM/reference/write_variable_selection.md)
  (CSV, Newick tree, PNG).

## preENM 2.3.0

- [`crop_rasters()`](https://kkonowalik.github.io/preENM/reference/crop_rasters.md):
  batch cropping and masking of raster files (e.g. all CHELSA-TraCE21k
  time slices) to M or any polygon, file to file with GDAL (low memory),
  skipping finished files on re-runs, selecting variables by name, and
  continuing past failing files. Raw values, data type, scale/offset and
  NoData are kept exactly on the input grid; reading scaled integer
  rasters into R and writing them back in their integer type can
  silently round them and drop the scale and offset.

## preENM 2.2.0

Delimitation of the accessible area (M), generalised from the M-area
workflow for *Dryas octopetala*:

- [`delimit_m()`](https://kkonowalik.github.io/preENM/reference/delimit_m.md):
  M from the records with a data-derived linking distance L (minimum
  spanning tree / single-linkage clustering). Methods `"delaunay"`
  (default: Delaunay triangles with edges up to L plus L/2 buffers,
  closed by L/2, holes filled), `"cluster_hull"` (convex or concave),
  `"convex_hull"` and `"buffer"`. Expert intervention: added polygons
  and sites, corridors up to a second linking distance L2, exclusions,
  extent, land trimming, manual
  12. 
- [`linking_distance()`](https://kkonowalik.github.io/preENM/reference/linking_distance.md)
  and
  [`plot_linking()`](https://kkonowalik.github.io/preENM/reference/plot_linking.md):
  the connectivity diagnostics.
- [`m_scenarios()`](https://kkonowalik.github.io/preENM/reference/m_scenarios.md):
  several M variants compared (area, records inside per group, overlap
  and Jaccard with a reference).
- [`plot_m_area()`](https://kkonowalik.github.io/preENM/reference/plot_m_area.md),
  [`m_report()`](https://kkonowalik.github.io/preENM/reference/m_report.md),
  [`m_class_shares()`](https://kkonowalik.github.io/preENM/reference/m_class_shares.md)
  (e.g. Koppen-Geiger shares, with
  [`koppen_geiger_labels()`](https://kkonowalik.github.io/preENM/reference/koppen_geiger_labels.md)),
  [`class_polygons()`](https://kkonowalik.github.io/preENM/reference/class_polygons.md),
  [`write_m_area()`](https://kkonowalik.github.io/preENM/reference/write_m_area.md)
  (GeoPackage, CSV, PNG) and
  [`crop_to_m()`](https://kkonowalik.github.io/preENM/reference/crop_to_m.md).
- The spanning tree is computed from the Delaunay triangulation
  (identical to single linkage on the full distance matrix, but with
  memory growing linearly), and buffers of many points are merged tile
  by tile, so tens of thousands of records are handled in seconds with
  modest memory.
- [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md)
  repairs text that is not valid UTF-8 (`encoding`).
- `sf` is now imported.

## preENM 2.1.0

Point filtering, one point per cell and background points, generalised
from a complete GBIF workflow for *Dryas octopetala*:

- [`filter_occurrences()`](https://kkonowalik.github.io/preENM/reference/filter_occurrences.md):
  rule-based filtering of occurrence records, designed especially for
  GBIF downloads. 29 tests in a fixed order (each record keeps the first
  one it fails), each optional, with adjustable thresholds: duplicates,
  atlas grid cell centres, GBIF issues, basis of record, establishment
  means, coordinate uncertainty and decimals, garden and settlement
  text, country names as localities, record year, manual lists, gridded
  datasets (uncertainty blocks, lattices, stacked datasets),
  CoordinateCleaner tests, range polygon, distance to the shoreline,
  water, climate, built-up, cropland and GHS settlement layers,
  isolation and climate limits with a refuge rule.
- [`filter_settings()`](https://kkonowalik.github.io/preENM/reference/filter_settings.md)
  with the presets `"strict"` and `"lenient"`;
  [`filter_layers()`](https://kkonowalik.github.io/preENM/reference/filter_layers.md)
  for the optional layers;
  [`filter_tests()`](https://kkonowalik.github.io/preENM/reference/filter_tests.md).
- Results:
  [`kept()`](https://kkonowalik.github.io/preENM/reference/kept.md),
  [`removed()`](https://kkonowalik.github.io/preENM/reference/kept.md),
  [`filter_report()`](https://kkonowalik.github.io/preENM/reference/filter_report.md),
  [`filter_sensitivity()`](https://kkonowalik.github.io/preENM/reference/filter_sensitivity.md),
  [`record_fate()`](https://kkonowalik.github.io/preENM/reference/record_fate.md),
  [`write_filter_results()`](https://kkonowalik.github.io/preENM/reference/write_filter_results.md).
- [`read_gbif()`](https://kkonowalik.github.io/preENM/reference/read_gbif.md)
  reads GBIF downloads (`.csv` or `.zip`) keeping coordinates as
  written.
- [`merge_occurrences()`](https://kkonowalik.github.io/preENM/reference/merge_occurrences.md),
  [`thin_by_cell()`](https://kkonowalik.github.io/preENM/reference/thin_by_cell.md)
  (one record per raster cell, with source priority, centred in the
  cell) and
  [`sample_background()`](https://kkonowalik.github.io/preENM/reference/sample_background.md)
  (random background sets from cells valid in all layers).
- Optional download helpers:
  [`download_shoreline()`](https://kkonowalik.github.io/preENM/reference/download_shoreline.md)
  (GSHHG),
  [`download_landcover()`](https://kkonowalik.github.io/preENM/reference/download_landcover.md)
  (via geodata) and
  [`aggregate_ghs()`](https://kkonowalik.github.io/preENM/reference/aggregate_ghs.md)
  (GHS-BUILT-S).
- `dbscan` is now imported; CoordinateCleaner, countrycode, geodata,
  readr, rnaturalearth and stringi are suggested.

## preENM 2.0.0

- The package is renamed from `ENMselect` to **`preENM`** and the
  repository moved to <https://github.com/kkonowalik/preENM>. The
  package will grow into a toolkit for data preparation for ENM/SDM
  (point filtering, background point selection, environmental thinning,
  correlation analysis); the existing evaluation and model-selection
  functions are unchanged. Replace
  [`library(ENMselect)`](https://rdrr.io/r/base/library.html) with
  [`library(preENM)`](https://kkonowalik.github.io/preENM/).
- New hex logo.
- Horizontal error bars use `geom_errorbar(orientation = "y")` instead
  of `geom_errorbarh()`, which is deprecated in ggplot2 4.0.
- `Metrics` is declared in Suggests (used only in a test that checks
  AUC, MAE and bias against it).
