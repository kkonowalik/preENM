# Validation: input checks (R66)

Run 2026-11-30, preENM 2.46.0.

| function | wrong input | verdict | message |
|---|---|---|---|
| delimit_m | empty | clear | No records with coordinates. |
| delimit_m | no_coordinates | clear | Could not detect coordinate columns. Please supply `coords = c("<x/longitude column>", "<y/latitude column>")` |
| delimit_m | one_record | clear | Only 0 spanning-tree link(s) lie between 100 and 600 km, too few to find a jump (3 are needed), so L cannot be |
| thin_by_cell | empty | ran | (no error) |
| thin_by_cell | no_coordinates | clear | Could not detect coordinate columns. Please supply `coords = c("<x/longitude column>", "<y/latitude column>")` |
| thin_by_cell | raster_without_crs | clear | [project] output crs is not valid |
| thin_environment | empty | clear | Fewer than 2 records with values in all layers. |
| thin_environment | all_na | clear | Fewer than 2 records with values in all layers. |
| niche_truncation | empty | clear | Fewer than 10 records with values in all layers. |
| niche_truncation | all_na | clear | Fewer than 10 records with values in all layers. |
| sample_background | all_na | clear | No cell of `raster` has values in all layers: nothing to sample. |
| evaluate_models | empty | clear | No points with coordinates (0 row(s) given, none with both coordinates). |
| evaluate_models | one_presence | clear | At least two presence and two absence points are required. |
| check_sample_size | empty | ran | (no error) |
| sampling_aggregation | empty | clear | No points with coordinates (0 row(s) given, none with both coordinates). |
| sampling_aggregation | all_na | clear | `area` has no cells with values. |
| target_group_check | empty | clear | No points with coordinates (0 row(s) given, none with both coordinates). |
| suggest_block_size | all_na | clear | Fewer than 30 cells with values. |
| extrapolation_risk | other_grid | clear | `projection` lacks layer(s) of the reference: env2 |
| climate_indices | wrong_layers | clear | `tmax` must be 12 monthly layers (January to December). |
