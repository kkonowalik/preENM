# Validation: environmental thinning (R15, R17)

Run 2026-11-30, preENM 2.47.0, 10 replicates of 600 biased records per scenario. Landscape smooth: both variables change gradually with position; rugged: both also follow an elevation-like field varying over 15-40 km. Bias corner: one corner recorded 10x more; bias environment: the lowest third of variable a relative to its trend (e.g. valleys) recorded 10x more. Geographic thinning and random removal keep about as many records as environmental thinning.

| landscape | bias | method | records kept | niche coverage | extremes kept | range kept | rare combinations kept | centroid bias (SD) | geographic coverage |
|---|---|---|---|---|---|---|---|---|---|
| smooth | corner | all records | 600 | 0.71 | 1.00 | 1.000 | 1.00 | 0.44 | 1.00 |
| smooth | corner | environmental | 237 | 0.60 | 1.00 | 1.000 | 0.60 | 0.40 | 0.82 |
| smooth | corner | environmental + protect_rare 0.05 | 240 | 0.60 | 1.00 | 1.000 | 0.63 | 0.39 | 0.82 |
| smooth | corner | geographic | 238 | 0.58 | 0.93 | 0.997 | 0.58 | 0.41 | 0.85 |
| smooth | corner | random | 237 | 0.53 | 0.35 | 0.916 | 0.41 | 0.44 | 0.63 |
| smooth | environment | all records | 600 | 0.56 | 1.00 | 1.000 | 1.00 | 0.23 | 1.00 |
| smooth | environment | environmental | 163 | 0.48 | 1.00 | 1.000 | 0.86 | 0.24 | 0.82 |
| smooth | environment | environmental + protect_rare 0.05 | 164 | 0.48 | 1.00 | 1.000 | 0.98 | 0.23 | 0.82 |
| smooth | environment | geographic | 166 | 0.45 | 0.88 | 0.990 | 0.79 | 0.23 | 0.86 |
| smooth | environment | random | 163 | 0.36 | 0.25 | 0.837 | 0.34 | 0.23 | 0.57 |
| rugged | corner | all records | 600 | 0.98 | 1.00 | 1.000 | 1.00 | 0.17 | 1.00 |
| rugged | corner | environmental | 246 | 0.93 | 1.00 | 1.000 | 0.59 | 0.11 | 0.84 |
| rugged | corner | environmental + protect_rare 0.05 | 248 | 0.93 | 1.00 | 1.000 | 0.53 | 0.12 | 0.83 |
| rugged | corner | geographic | 250 | 0.93 | 0.75 | 0.967 | 0.56 | 0.14 | 0.85 |
| rugged | corner | random | 246 | 0.88 | 0.30 | 0.888 | 0.43 | 0.20 | 0.66 |
| rugged | environment | all records | 600 | 0.90 | 1.00 | 1.000 | 1.00 | 0.33 | 1.00 |
| rugged | environment | environmental | 205 | 0.83 | 1.00 | 1.000 | 0.52 | 0.37 | 0.83 |
| rugged | environment | environmental + protect_rare 0.05 | 208 | 0.86 | 1.00 | 1.000 | 0.54 | 0.36 | 0.84 |
| rugged | environment | geographic | 206 | 0.80 | 0.75 | 0.970 | 0.53 | 0.38 | 0.87 |
| rugged | environment | random | 205 | 0.75 | 0.33 | 0.872 | 0.34 | 0.31 | 0.60 |

Niche coverage is counted on a 25 x 25 grid of the two variables,
finer than the bins of thin_environment(), so a thinned set covers
fewer of these cells than all records even though every occupied
bin of its own grid keeps a record.
