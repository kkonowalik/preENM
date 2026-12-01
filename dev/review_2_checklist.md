# Review 2 (preENM 2.47.0): checklist

Source: `preENM_review_v247.md` (review of 2.47.0, November 2026). Every
claim was checked against the code and every reference against Crossref
before it was listed. Status: `todo`, `done (version)`, `decide` (needs the
maintainer's decision), `no` (not adopted, with reason).

Also in this round, at the maintainer's request: effort-aware linking for
the linking-distance M (E1) and a test of the niche limits kept by
thinning (E2).

| Item | Review point | Check of the claim | Plan | Batch | Status |
|---|---|---|---|---|---|
| E1 | (maintainer) Gaps between records that were recorded without finding the species should not be bridged by L | Validation R11: sparse records join populations 120 km apart in 40% of runs | `effort` in `delimit_m()`, `linking_distance()`, `m_scenarios()`, `linking_stability()`: Poisson test of each long link, a derived L lowered below the shortest surveyed gap, no corridors across it | 0 | done (2.48.0) |
| E2 | (maintainer) Does environmental thinning keep the niche limits? | Validation R17 measured coverage, not the limits | Extremes kept and range kept in `validate_thinning.R` | 0 | done (2.48.0) |
| A1 | `crs` means the CRS of input coordinates in 15 functions and the working/output projection in 6 others; `points_crs` is used in 26 | Confirmed: `crs` only in 15 exports (`fold_report`, `spatial_sorting_bias`, `evaluate_models`, `evaluate_cv`, `spatial_folds`, `extract_predictions`, `buffer_exclusion`, `range_metrics`, `sample_background`, `niche_overlap`, `geographic_null`, `ensemble_scenarios`, `environmental_folds`, `record_ignorance`, `overlap_scenarios`); both in 6 | `points_crs` for input coordinates everywhere; `crs` only for a working or output projection; old name accepted with a deprecation warning | 1 | done (2.48.0) |
| A2 | `thin_distance()` is internal although `bias_sensitivity()` recommends distance designs | Confirmed (`R/bias.R`, internal, km matrix input) | Export a user-level `thin_distance(points, dist_km, ...)` with the documentation standard of `thin_environment()` | 1 | done (2.48.0) |
| A3 | Aiello-Lammens et al. 2015 (spThin) and Burgman & Fox 2003 uncited; 47 exports without `@references` | Confirmed: neither name occurs; DOIs verified | Cite spThin with `thin_distance()` and `bias_sensitivity()`, Burgman & Fox with `range_metrics()`; one pass over the functions without references (`dev/function_audit.md`: the 46 without are utilities on no data source or method; no gaps) | 1 | done (2.48.0) |
| A4 | README too long (183 KB); split into a pkgdown site with workflow articles | Agree (open R68) | Deferred by the maintainer to the end, with the website (kkonowalik.github.io/preENM) | end | decide |
| A5 | `assess_enm_data(...)` and `cv_sensitivity(...)` have bare-dots signatures | Confirmed | Named slots in `assess_enm_data()` after `...` (named in full; positional results still go in `...`); `cv_sensitivity(...)` keeps bare dots, since its arguments are designs the user names | 1 | done (2.48.0) |
| B1a | M from biogeographic regions containing records (Barve et al. 2011); basins for freshwater taxa | Confirmed: only through `add =` by hand | `delimit_m(method = "regions", regions = , region_min = )` | 3 | done (2.51.0) |
| B1b | Alpha hull between convex and cluster hulls; alternative EOO | Partly done: `cluster_hull` already takes `hull_ratio < 1` (concave hull) | A concave EOO beside the convex one in `range_metrics()` (`hull_ratio`), citing Burgman & Fox 2003 | 3 | done (2.51.0) |
| B1c | Cost-distance M as a cheap middle ground | `simulation` exists; least-cost spread needs a resistance surface | Not now; reconsider if the simulation is too slow in practice | – | no |
| B1d | Cite Cooper & Soberon 2017 (`delimit_m(group = )`) and Qiao et al. 2017 (`niche_overlap(background = )`) | Confirmed uncited; DOIs verified. The review's premise is wrong in part: `group` thins and reports groups but builds one M, so the help now says to build one M per group | Add the references | 3 | done (2.51.0) |
| B2a | Model-based control of observer bias (Warton et al. 2013; Stolar & Nielsen 2014): effort as a covariate, predicted at a constant | Confirmed absent | `effort_layers()` in the style of `coordinate_layers()`: aligned effort covariate and the value to predict at; recipe and assumptions in the help; compare with design-based corrections | 2 | done (2.49.0) |
| B2b | Effort from accessibility where no GBIF effort exists (Fernandez & Nakamura 2015; Monsarrat et al. 2018) | GHS settlements and shorelines are downloaded; no roads | `accessibility_effort()` from user-supplied roads, paths, settlements, water (vector or raster) or OpenStreetMap via `geodata::osm()`; straight-line distances, terrain not included | 4 | done (2.51.0) |
| B2c | Bunched background (Vollering et al. 2019) | Confirmed absent | A further method of `sample_background()` after reading the paper's method | 2 | done (2.50.0) |
| B3a | Replicate thinning to show the arbitrariness within a design | `thin_environment(pick = "random")` gives one solution | `n_rep` in `thin_distance()` (2.48.0) and `thin_environment()`, replicate datasets for the uncertainty machinery | 2 | done (2.50.0) |
| B3b | Weights inversely proportional to record density instead of removal | Confirmed absent | `record_weights()` | 2 | done (2.50.0) |
| C | What not to add (environmental_coverage, thresholds, indices, connectivity, occupancy, deep learning, ensembles) | Agree | – | – | no |
| D | Name the sensitivity family (11 functions) with a shared section, print idiom and vignette | Agree | README section and package help naming the family; common closing line in the printouts; vignette with the website | 4 | done (2.52.0) |

## Batches

0. Requested now: E1, E2.
1. API and credit: A1, A2, A3, A5.
2. Bias corrections: B2a, B2c, B3a, B3b.
3. Accessible area: B1a, B1b, B1d.
4. Documentation and decisions: D, B2b.
End. Website and vignettes: A4 (R68).

## References (checked against Crossref)

Aiello-Lammens et al. 2015 *Ecography* 38, 541-545, 10.1111/ecog.01132;
Burgman & Fox 2003 *Animal Conservation* 6, 19-28,
10.1017/S1367943003003044; Cooper & Soberon 2018 *Global Ecology and
Biogeography* 27, 156-165, 10.1111/geb.12678; Qiao, Escobar & Peterson 2017
*Scientific Reports* 7, 1213, 10.1038/s41598-017-01313-2; Warton, Renner &
Ramp 2013 *PLoS ONE* 8, e79168, 10.1371/journal.pone.0079168; Stolar &
Nielsen 2015 *Diversity and Distributions* 21, 595-608, 10.1111/ddi.12279;
Renner & Warton 2013 *Biometrics* 69, 274-281,
10.1111/j.1541-0420.2012.01824.x; Renner et al. 2015 *Methods in Ecology
and Evolution* 6, 366-379, 10.1111/2041-210X.12352; Fernandez & Nakamura
2015 *Ecological Modelling* 299, 147-155,
10.1016/j.ecolmodel.2014.12.017; Monsarrat, Boshoff & Kerley 2019
*Ecography* 42, 125-136, 10.1111/ecog.03944; Vollering et al. 2019
*Ecography* 42, 1717-1727, 10.1111/ecog.04503.

Note: Crossref dates Cooper & Soberon and Stolar & Nielsen by their
online versions (2017, 2014); the volumes are 2018 and 2015.

Also in 2.52.0, at the maintainer's request: `download_regions()`
(ecoregions, biomes, realms, TDWG plant regions, HydroBASINS) for M from
regions.

Also in 2.50.0, at the maintainer's request: `delimit_m(closing_mode =
"strict")`, so that the closing does not join clusters that L separates
(the default stays generous).
