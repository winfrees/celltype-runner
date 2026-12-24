# Checks on real KPMP data

Run on 24 December 2026 with version 0.1.0, on 4 shared processor cores and no GPU. Times are approximate, because other work was running.

## Labelling the cells of a donor the method has not seen

3,711 single cells of KPMP participant 30-10018 (AKI), typed with a reference of 19,425 cells from six other participants. The comparison is with the labels published with the kidney cell state atlas (GSE183276), at its broadest level of 16 types.

| | `singler` | `rctd` | `rctd_py` |
|---|---|---|---|
| Same label as published | 84.6% | 81.8% | 81.8% |
| Mean recall over types with 20 cells or more | 0.85 | 0.85 | 0.85 |
| Left unassigned | 0.1% | 1.6% | 1.6% |
| Time | 22 s | 11 min (R, 2 cores) | 41 s |

- **`rctd` and `rctd_py` gave the same label and the same class for all 3,711 cells.**
- `singler` and `rctd` agree on 89% of cells. Where they agree, 89% match the published label. Where they differ, `singler` matches for 51% and `rctd` for 26%.
- **The largest error in both is proximal tubule cells called parietal epithelium** (134 with `singler`, 257 with `rctd`). All but a few are cells the atlas calls adaptive or maladaptive proximal tubule, so this affects injured tissue most.
- Connecting tubule is weak in both (recall 0.53 and 0.32).

`singler` was run with `aggregate=true`, the default. Without it, the same run was stopped unfinished after about 9 minutes.

## Visium

1,266 spots of participant 164-1 (reference tissue), with a reference of the same six donors. `rctd` and `rctd_py` gave the same proportions: the largest difference in any spot was 0.0000002. Times were about 8 minutes and 44 seconds. There are no published proportions to compare with, so this shows only that the two versions agree.

## Limits of these checks

- One donor, one disease and one technology. It does not show which method is best for Xenium or snRNA-seq.
- The published labels came from clustering and expert review, not from an independent measurement.
- All seven donors were labelled together in one atlas, which makes agreement easier.

## Test suite

Invented data with known types. All three methods label at least 27 of 30 cells correctly. Both RCTD versions estimate the 50:50 mixtures within the test's limits.
