# Checks on real data

Run on 24 December 2026 with version 0.1.0 (`singler`, `rctd`, `rctd_py`) and 0.2.0 (`celesta`, `tacit`), on 4 shared processor cores and no GPU. Times are approximate, because other work was running.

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

## Protein images with expert labels

2,434 cells of a colorectal cancer CODEX image (Schürch et al. 2020), which comes with the CELESTA package, along with its marker table and thresholds. 2,200 cells have an expert label that is also a type in the table.

| | `celesta`, default settings | `celesta`, its authors' thresholds | `tacit` |
|---|---|---|---|
| Same label as the experts | 54% | 52% | 71% |
| Mean recall over the 9 types with 20 cells or more | 0.42 | 0.54 | 0.49 |
| Left unassigned | 17% | 18% | 2% |
| Time | 3 s | 3 s | 68 s |

- **Neither is accurate enough to use unchecked.** TACIT's higher score comes from the common types. It called most CD8 T cells and regulatory T cells CD4 memory T cells.
- Both wrappers give the same labels as calling the packages directly, for all 2,434 cells, and the same labels each time.

## KPMP CODEX

Participants 30-10868 (7,635 cells) and 32-10003 (6,333 cells), with a 14-type kidney marker table written for this test and not reviewed by a kidney expert. **There are no published labels for these cells, so this shows plausibility and not accuracy.**

| | 30-10868 | 32-10003 |
|---|---|---|
| Left unassigned: `celesta`, `tacit` | 36%, 11% | 25%, 3% |
| Same label, among cells both typed | 72% | 76% |

- In 32-10003, `celesta` types stand out in their own markers. `tacit` called 935 cells neutrophils that have no more CD45 than average, and found 3 podocytes where `celesta` found 470.
- In 30-10868, `celesta` found 3 proximal tubule cells and `tacit` 489. LRP2 is hardly stained there: three quarters of the cells are below 2.2 on a scale of 255.
- Look at the mean of each marker in each type before using a result. That showed all of these.

## Things found in the packages

- CELESTA's results change slightly between runs, because Rmixmod takes its seed from the clock. The wrapper fixes the seed.
- CELESTA's own summary compares cells with the parents of a level position by position, which can lose subtypes when a level has several parents. The wrapper reads the levels itself.
- TACIT (commit faf623a) does not install, because it lists three functions it no longer has. `install` drops those three names.
- TACIT breaks ties by the types' names, so renaming types can change a few labels (37 of 2,434 in one test).

## Limits of these checks

- One donor, one disease and one technology. It does not show which method is best for Xenium or snRNA-seq.
- The published labels came from clustering and expert review, not from an independent measurement.
- All seven donors were labelled together in one atlas, which makes agreement easier.

## Test suite

Invented data with known types. The reference methods label at least 27 of 30 cells correctly, and the marker methods at least 540 of 600. Both RCTD versions estimate the 50:50 mixtures within the test's limits.
