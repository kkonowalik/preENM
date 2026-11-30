# Validation: linking-distance M (R11)

Run 2026-11-30, preENM 2.46.0, 20 replicates per design. Dispersal 30 km. Landscape near: A and B 50 km apart (one accessible unit); far: 120 km apart (two units). C is 400 km away in both (separate). "A/B correct" = joined in near, separate in far.

| landscape | design | records A/B/C | failed | median L (km) | C separated | A/B correct | median Jaccard with true area |
|---|---|---|---|---|---|---|---|
| near | even | 200/60/50 | 0 | 61 | 100% | 100% | 0.92 |
| near | uneven | 280/15/15 | 0 | 69 | 100% | 100% | 0.87 |
| near | sparse | 40/12/10 | 0 | 88 | 100% | 100% | 0.84 |
| far | even | 200/60/50 | 0 | 25 | 100% | 100% | 0.60 |
| far | uneven | 280/15/15 | 0 | 40 | 100% | 90% | 0.66 |
| far | sparse | 40/12/10 | 0 | 58 | 100% | 60% | 0.62 |

Reading: L follows the spacing of the records, not dispersal; M
separates populations when their gap is clearly longer than the
links within them, whatever the true dispersal distance.
