# Validation: extrapolation diagnostics with a clustered reference (R37)

Run 2026-11-30, preENM 2.46.0, 5 replicates; 2000 reference points, even or clustered (20x denser in one corner); projection 2.5 degrees warmer.

| measure | mean over replicates |
|---|---|
| mop_spearman | 0.789 |
| mop_mean_even | 0.569 |
| mop_mean_clustered | 1.035 |
| novel_even | 0.164 |
| novel_clustered | 0.180 |
| novel_agreement | 0.976 |

Reading: MOP measures similarity to the nearest tenth of the
reference, so a clustered reference makes cells far from the
cluster look less similar; ExDet flags novelty against the range
and covariance of the reference, which a clustered sample narrows.
Use the background points (an even sample of M) as the reference,
not only the records, when the records are clustered.
