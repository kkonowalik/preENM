# Validation: environmental thinning (R15, R17)

Run 2026-11-30, preENM 2.46.0, 10 replicates of 600 biased records (one corner recorded 10x more). Geographic thinning and random removal keep about as many records as environmental thinning.

| method | records kept | niche coverage | rare combinations kept | centroid bias (SD) | geographic coverage |
|---|---|---|---|---|---|
| all records | 600 | 0.71 | 1.00 | 0.44 | 1.00 |
| environmental | 237 | 0.60 | 0.60 | 0.40 | 0.82 |
| environmental + protect_rare 0.05 | 240 | 0.60 | 0.63 | 0.39 | 0.82 |
| geographic | 238 | 0.58 | 0.58 | 0.41 | 0.85 |
| random | 237 | 0.53 | 0.41 | 0.44 | 0.63 |

Niche coverage is counted on a 25 x 25 grid of the two variables,
finer than the bins of thin_environment(), so a thinned set covers
fewer of these cells than all records even though every occupied
bin of its own grid keeps a record.
