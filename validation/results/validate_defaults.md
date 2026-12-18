# Validation of the defaults of sample_background() and niche_truncation()

preENM 2.92.0; 200 species per case in A, 400 in B, 1000 in C

## A. Uniform background: error against the truth

old = every cell equally likely, new = in proportion to area; low
and high: 95% interval of the difference

| records | extent | algorithm | measure | runs | old | new | difference | low | high | new_better_pct | result |
|---|---|---|---|---|---|---|---|---|---|---|---|
| per area | global | GLM | rmse | 200 | 0.315 | 0.215 | -0.100 | -0.112 | -0.087 | 86 | new better |
| per area | global | GLM | change | 200 | 2.027 | 1.134 | -0.893 | -1.103 | -0.683 | 74.500 | new better |
| per area | global | GLM | opt | 200 | 2.164 | 1.013 | -1.151 | -1.367 | -0.935 | 77.500 | new better |
| per area | global | Maxent | rmse | 200 | 0.288 | 0.226 | -0.062 | -0.075 | -0.050 | 73.500 | new better |
| per area | global | Maxent | change | 200 | 2.121 | 1.196 | -0.925 | -1.140 | -0.711 | 79 | new better |
| per area | regional | GLM | rmse | 200 | 0.217 | 0.216 | -0.002 | -0.004 | 0.000 | 51 | no clear difference |
| per area | regional | GLM | change | 200 | 3.577 | 3.484 | -0.093 | -0.204 | 0.018 | 56.500 | no clear difference |
| per area | regional | GLM | opt | 200 | 0.370 | 0.368 | -0.002 | -0.014 | 0.010 | 51.500 | no clear difference |
| per area | regional | Maxent | rmse | 200 | 0.223 | 0.221 | -0.002 | -0.004 | -0.000 | 56.500 | new better |
| per area | regional | Maxent | change | 200 | 3.706 | 3.606 | -0.100 | -0.213 | 0.014 | 53.500 | no clear difference |
| per area | wide | GLM | rmse | 200 | 0.340 | 0.221 | -0.119 | -0.132 | -0.107 | 89.500 | new better |
| per area | wide | GLM | change | 200 | 3.448 | 1.807 | -1.641 | -2.003 | -1.279 | 77 | new better |
| per area | wide | GLM | opt | 200 | 1.456 | 0.632 | -0.824 | -0.959 | -0.690 | 83 | new better |
| per area | wide | Maxent | rmse | 200 | 0.321 | 0.224 | -0.097 | -0.110 | -0.085 | 86.500 | new better |
| per area | wide | Maxent | change | 200 | 3.559 | 1.861 | -1.698 | -2.058 | -1.338 | 75.500 | new better |
| per cell | global | GLM | rmse | 200 | 0.227 | 0.373 | 0.145 | 0.128 | 0.162 | 14.500 | old better |
| per cell | global | GLM | change | 200 | 1.104 | 2.045 | 0.941 | 0.715 | 1.167 | 24 | old better |
| per cell | global | GLM | opt | 200 | 1.010 | 4.285 | 3.275 | 2.665 | 3.885 | 13.500 | old better |
| per cell | global | Maxent | rmse | 200 | 0.232 | 0.372 | 0.140 | 0.127 | 0.152 | 6 | old better |
| per cell | global | Maxent | change | 200 | 1.190 | 2.079 | 0.890 | 0.644 | 1.135 | 26 | old better |
| per cell | regional | GLM | rmse | 200 | 0.223 | 0.223 | -0.000 | -0.002 | 0.002 | 48.500 | no clear difference |
| per cell | regional | GLM | change | 200 | 3.584 | 3.603 | 0.019 | -0.091 | 0.130 | 52 | no clear difference |
| per cell | regional | GLM | opt | 200 | 0.334 | 0.334 | 0.000 | -0.012 | 0.013 | 47 | no clear difference |
| per cell | regional | Maxent | rmse | 200 | 0.223 | 0.223 | -0.000 | -0.002 | 0.002 | 50.500 | no clear difference |
| per cell | regional | Maxent | change | 200 | 3.710 | 3.695 | -0.015 | -0.120 | 0.091 | 55.500 | no clear difference |
| per cell | wide | GLM | rmse | 200 | 0.210 | 0.354 | 0.143 | 0.128 | 0.158 | 9.500 | old better |
| per cell | wide | GLM | change | 200 | 1.757 | 3.495 | 1.738 | 1.370 | 2.106 | 27 | old better |
| per cell | wide | GLM | opt | 200 | 0.669 | 2.010 | 1.342 | 1.120 | 1.564 | 15 | old better |
| per cell | wide | Maxent | rmse | 200 | 0.225 | 0.344 | 0.119 | 0.107 | 0.131 | 9 | old better |
| per cell | wide | Maxent | change | 200 | 1.773 | 3.499 | 1.727 | 1.335 | 2.118 | 28.000 | old better |
| saturated | global | GLM | rmse | 200 | 0.418 | 0.395 | -0.023 | -0.038 | -0.007 | 57.500 | new better |
| saturated | global | GLM | change | 200 | 2.104 | 1.514 | -0.590 | -0.911 | -0.270 | 64 | new better |
| saturated | global | GLM | opt | 200 | 2.592 | 2.418 | -0.173 | -0.658 | 0.311 | 62 | no clear difference |
| saturated | global | Maxent | rmse | 200 | 0.479 | 0.468 | -0.010 | -0.024 | 0.003 | 53 | no clear difference |
| saturated | global | Maxent | change | 200 | 2.146 | 1.488 | -0.658 | -0.971 | -0.345 | 66 | new better |
| saturated | regional | GLM | rmse | 200 | 0.399 | 0.398 | -0.001 | -0.003 | 0.001 | 52 | no clear difference |
| saturated | regional | GLM | change | 200 | 4.764 | 4.776 | 0.012 | -0.136 | 0.161 | 45 | no clear difference |
| saturated | regional | GLM | opt | 200 | 0.525 | 0.551 | 0.027 | -0.002 | 0.055 | 44.500 | no clear difference |
| saturated | regional | Maxent | rmse | 200 | 0.461 | 0.460 | -0.000 | -0.002 | 0.001 | 52 | no clear difference |
| saturated | regional | Maxent | change | 200 | 4.914 | 4.899 | -0.015 | -0.172 | 0.142 | 47.500 | no clear difference |
| saturated | wide | GLM | rmse | 200 | 0.415 | 0.374 | -0.041 | -0.057 | -0.025 | 63.500 | new better |
| saturated | wide | GLM | change | 200 | 3.289 | 1.986 | -1.303 | -1.758 | -0.848 | 65.500 | new better |
| saturated | wide | GLM | opt | 200 | 1.525 | 1.540 | 0.016 | -0.483 | 0.514 | 68.500 | no clear difference |
| saturated | wide | Maxent | rmse | 200 | 0.476 | 0.445 | -0.031 | -0.046 | -0.017 | 62 | new better |
| saturated | wide | Maxent | change | 200 | 3.453 | 2.007 | -1.445 | -1.887 | -1.004 | 69 | new better |

## B. False alarms (%) of a test at the 5% level

Records at random over the land, 95% interval in parentheses

| extent | runs | old_pct | new_pct |
|---|---|---|---|
| global | 400 | 38.5 (33.7-43.5) | 3.0 (1.6-5.2) |
| regional | 400 | 2.0 (0.9-3.9) | 2.0 (0.9-3.9) |
| wide | 400 | 43.2 (38.3-48.3) | 3.2 (1.7-5.5) |

## C. Truncation rules

| rule | truncated_found | inside_flagged | balanced_accuracy | indifferent_flagged | error_if_not_flagged |
|---|---|---|---|---|---|
| flag, edge >= 1 (default) | 41.069 | 3.055 | 69.007 | 49.269 | 0.050 |
| strict, verdict "truncated" | 14.303 | 1.733 | 56.285 | 7.512 | 0.083 |
| edge >= 1.5 | 20.584 | 1.991 | 59.297 | 15.013 | 0.073 |
| edge >= 0.5 | 67.473 | 5.766 | 80.853 | 83.612 | 0.026 |
| edge >= 0.25 | 82.060 | 10.726 | 85.667 | 90.806 | 0.019 |
| any verdict but "inside M" | 80.360 | 30.582 | 74.889 | 92.969 | 0.011 |

By number of records:

| records | rule | truncated_found | inside_flagged | balanced_accuracy | indifferent_flagged | error_if_not_flagged |
|---|---|---|---|---|---|---|
| 30 | flag, edge >= 1 (default) | 38.730 | 3.244 | 67.743 | 43.625 | 0.084 |
| 30 | strict, verdict "truncated" | 6.042 | 1.551 | 52.245 | 2.300 | 0.131 |
| 30 | edge >= 1.5 | 20.991 | 2.116 | 59.438 | 19.550 | 0.110 |
| 30 | edge >= 0.5 | 65.840 | 8.181 | 78.830 | 75.725 | 0.046 |
| 30 | edge >= 0.25 | 65.840 | 8.181 | 78.830 | 75.725 | 0.046 |
| 30 | any verdict but "inside M" | 100 | 100 | 50 | 100 | NA |
| 60 | flag, edge >= 1 (default) | 46.437 | 3.862 | 71.288 | 56.475 | 0.053 |
| 60 | strict, verdict "truncated" | 10.448 | 1.465 | 54.492 | 5.225 | 0.097 |
| 60 | edge >= 1.5 | 22.698 | 2.064 | 60.317 | 20.875 | 0.082 |
| 60 | edge >= 0.5 | 65.612 | 5.992 | 79.810 | 77.150 | 0.033 |
| 60 | edge >= 0.25 | 84.668 | 14.447 | 85.110 | 92.900 | 0.012 |
| 60 | any verdict but "inside M" | 84.668 | 14.447 | 85.110 | 92.900 | 0.012 |
| 150 | flag, edge >= 1 (default) | 39.337 | 2.439 | 68.449 | 46.275 | 0.042 |
| 150 | strict, verdict "truncated" | 16.413 | 1.672 | 57.370 | 8.125 | 0.065 |
| 150 | edge >= 1.5 | 19.376 | 1.742 | 58.817 | 12.050 | 0.063 |
| 150 | edge >= 0.5 | 70.331 | 4.669 | 82.831 | 88.350 | 0.017 |
| 150 | edge >= 0.25 | 89.201 | 11.498 | 88.851 | 96.800 | 0.005 |
| 150 | any verdict but "inside M" | 79.610 | 6.481 | 86.565 | 93.475 | 0.010 |
| 500 | flag, edge >= 1 (default) | 39.913 | 2.649 | 68.632 | 50.700 | 0.021 |
| 500 | strict, verdict "truncated" | 24.407 | 2.242 | 61.082 | 14.400 | 0.033 |
| 500 | edge >= 1.5 | 19.304 | 2.038 | 58.633 | 7.575 | 0.037 |
| 500 | edge >= 0.5 | 68.078 | 4.280 | 81.899 | 93.225 | 0.008 |
| 500 | edge >= 0.25 | 88.805 | 8.628 | 90.089 | 97.800 | 0.002 |
| 500 | any verdict but "inside M" | 56.804 | 3.668 | 76.568 | 85.500 | 0.011 |

What the verdicts mean:

| verdict | ends | truly_truncated_pct | projection_error |
|---|---|---|---|
| inside M | 6043 | 33.063 | 0.011 |
| probably inside M | 5601 | 71.362 | 0.092 |
| possibly truncated | 2800 | 97.250 | 0.222 |
| truncated | 1556 | 93.509 | 0.147 |
