# Validation: linking-distance M (R11)

Run 2026-12-01, preENM 2.49.0, 20 replicates per design. Dispersal 30 km. Landscape near: A and B 50 km apart (one accessible unit); far: 120 km apart (two units). C is 400 km away in both (separate). "A/B correct" = joined in near, separate in far, as clusters linked at L and as parts of the M polygon. Effort: none; gap recorded (whole landscape recorded evenly); the same with effort_min_km = 80 (links shorter than 80 km not tested: records across a gap the species crosses lie farther apart than its edges); gap not recorded (only the populations recorded).

| landscape | design | records A/B/C | effort | failed | median L (km) | C separated | A/B correct (clusters) | A/B correct (M polygon) | median Jaccard with true area |
|---|---|---|---|---|---|---|---|---|---|
| near | even | 200/60/50 | none | 0 | 61 | 100% | 100% | 100% | 0.92 |
| near | even | 200/60/50 | gap recorded | 0 | 25 | 100% | 0% | 70% | 0.61 |
| near | even | 200/60/50 | gap recorded, min 80 km | 0 | 61 | 100% | 100% | 100% | 0.92 |
| near | even | 200/60/50 | gap not recorded | 0 | 61 | 100% | 100% | 100% | 0.92 |
| near | uneven | 280/15/15 | none | 0 | 69 | 100% | 100% | 100% | 0.87 |
| near | uneven | 280/15/15 | gap recorded | 0 | 38 | 100% | 0% | 90% | 0.65 |
| near | uneven | 280/15/15 | gap recorded, min 80 km | 0 | 69 | 100% | 95% | 95% | 0.87 |
| near | uneven | 280/15/15 | gap not recorded | 0 | 62 | 100% | 70% | 90% | 0.85 |
| near | sparse | 40/12/10 | none | 0 | 88 | 100% | 100% | 100% | 0.84 |
| near | sparse | 40/12/10 | gap recorded | 0 | 69 | 100% | 70% | 80% | 0.78 |
| near | sparse | 40/12/10 | gap recorded, min 80 km | 0 | 69 | 100% | 70% | 80% | 0.78 |
| near | sparse | 40/12/10 | gap not recorded | 0 | 88 | 100% | 100% | 100% | 0.84 |
| far | even | 200/60/50 | none | 0 | 25 | 100% | 100% | 100% | 0.60 |
| far | even | 200/60/50 | gap recorded | 0 | 25 | 100% | 100% | 100% | 0.60 |
| far | even | 200/60/50 | gap recorded, min 80 km | 0 | 25 | 100% | 100% | 100% | 0.60 |
| far | even | 200/60/50 | gap not recorded | 0 | 25 | 100% | 100% | 100% | 0.60 |
| far | uneven | 280/15/15 | none | 0 | 40 | 100% | 90% | 90% | 0.66 |
| far | uneven | 280/15/15 | gap recorded | 0 | 40 | 100% | 100% | 100% | 0.66 |
| far | uneven | 280/15/15 | gap recorded, min 80 km | 0 | 40 | 100% | 100% | 100% | 0.66 |
| far | uneven | 280/15/15 | gap not recorded | 0 | 40 | 100% | 90% | 90% | 0.66 |
| far | sparse | 40/12/10 | none | 0 | 58 | 100% | 60% | 60% | 0.62 |
| far | sparse | 40/12/10 | gap recorded | 0 | 54 | 100% | 100% | 100% | 0.63 |
| far | sparse | 40/12/10 | gap recorded, min 80 km | 0 | 54 | 100% | 100% | 100% | 0.63 |
| far | sparse | 40/12/10 | gap not recorded | 0 | 58 | 100% | 60% | 60% | 0.62 |

Reading: L follows the spacing of the records, not dispersal; M
separates populations when their gap is clearly longer than the
links within them, whatever the true dispersal distance.
