# Study 3 UOB: trials to remove and gait cycles remaining

**Rule:** if any stride of a trial is an outlier in any variable (L, R or pelvis), the whole trial is removed: all of its L, R and pelvis strides, in every variable.
Exact duplicate strides are dropped as copies; they aren't treated as outliers.
**Target:** at least 10 gait cycles on the left **and** at least 10 on the right for every participant.

Re-run from `study3_UOB/qc/` (the QC run must come first):

```bash
python3 run_qc.py --conds UOB --out uob && python3 trial_removal.py
```

## How trials were identified

The V3D export joins the strides of all trials together and holds no trial names, so `trials.py` recovers trial membership from the data:

* **Consecutive strides of one trial join exactly.** The last frame of stride *k* equals the first frame of stride *k*+1 in every variable (0.00°).
  A new trial starts where that join breaks; the jumps are 2–30°.
* **Left and right strides can't be linked by their values,** so the L and R trial sequences are matched by order and stride count.
  In 21 of 24 participants both sides split into identical trial sizes. P010, P015 and P025 needed one segment merged.
* **Pelvis strides follow the right-side events** and fall on the same breaks.
* **Two edge cases:** P013 trial 5 is the copied WU trial, and the UOB pelvis export doesn't contain it. P011's repeated exports leave its trials fragmented (10 "trials" of 1–4 strides), so its trial grouping is the least certain.

125 trials were found in total (3–10 per participant), including the copied WU trial. The mapping for every stride is in `results/trial_map.csv`.
**Please spot-check a few participants against the trial list in Visual3D**, because the stride numbers below are column positions in the export.

## Three outlier definitions (lenient → strict)

| | Removes a trial if any stride has … | Trials removed | Participants with < 10 L or R |
|---|---|---|---|
| **A: gross errors only (suggested)** | RMSD > 15° from the participant median in any variable, an angle jump, the same stride flagged in ≥ 3 variables, or a copied trial | 18 / 125 | **3**: P006 (9 L / 10 R), P010 (8 / 9), P015 (7 / 7) |
| B: any major outlier | A, plus RMSD > 8° in a single variable | 43 / 125 | 11 |
| C: any outlier | B, plus minor flags (robust z > 4 and RMSD > 3°) | 67 / 125 | 19 |

![cycles remaining](figures/cycles_remaining.jpg)

Removing a whole trial costs 3–4 cycles per side, and UOB has only 11–20 unique cycles per side per participant.
Under B and C a single stride that is 8–10° off in one rotation variable removes a whole trial; markerless hip, ankle and foot rotation show deviations that large fairly often.
That's why **A is the suggested list**. Use B or C only if a stricter criterion is needed and some participants can be lost.

### Suggested trials to remove (A)

Stride numbers are 1-based positions in the export, with V3D mean/SD columns removed and duplicates included. A ⚠ marks a participant left with < 10 cycles on a side.

| Participant | Trial | L strides | R strides | Pelvis strides | Reason | L / R left after A |
|---|---|---|---|---|---|---|
| P006 | 3 | 7 8 9 10 | 7 8 9 10 | 7 8 9 10 | R10 whole stride (6 variables) | 9 / 10 ⚠ |
| P008 | 4 | 12 13 14 15 | 12 13 14 15 | 12 13 14 15 | L15 Hip Rotation (L) RMSD 15.32° | 11 / 11 |
| P010 | 3 | 7 8 9 | 7 8 9 | 7 8 9 | P7 Pelvis Rotation RMSD 17.36° | 8 / 9 ⚠ |
| P010 | 4 | 10 11 12 | 10 11 13 | 10 11 13 | L12 Foot Progression (L) RMSD 18.38°; P11 Pelvis Rotation RMSD 34.50°; P13 Pelvis Rotation RMSD 60.22° | 8 / 9 ⚠ |
| P011 | 1 | 1 2 6 | 1 2 4 6 | 1 2 4 6 | R1 whole stride (4 variables) | 13 / 13 |
| P012 | 2 | 4 5 6 | 4 5 6 | 4 5 6 | R6 whole stride (3 variables) | 12 / 12 |
| P013 | 2 | 4 5 6 7 | 4 5 6 7 | 4 5 6 7 | P7 Pelvis Rotation RMSD 18.79° | 12 / 12 |
| P013 | 5 | 15 16 | 15 16 | 15 16 | copied WU trial (identical to WU strides) | 12 / 12 |
| P014 | 5 | 16 17 18 19 | 16 17 18 19 | 16 17 18 19 | L17 Foot Progression (L) RMSD 16.26°; P16 Pelvis Rotation RMSD 30.00°; P17 Pelvis Rotation RMSD 31.59°; P18 Pelvis Rotation RMSD 41.60° | 15 / 15 |
| P015 | 2 | 4 5 6 7 | 4 5 6 7 | 4 5 6 7 | L7 whole stride (4 variables) | 7 / 7 ⚠ |
| P015 | 4 | 12 13 14 15 | 12 13 14 17 | 12 13 14 17 | L15 whole stride (6 variables) | 7 / 7 ⚠ |
| P018 | 4 | 7 8 9 10 | 7 8 9 10 | 7 8 9 10 | R10 whole stride (3 variables) | 10 / 10 |
| P021 | 4 | 12 13 14 15 | 12 13 14 15 | 12 13 14 15 | P12 Pelvis Rotation RMSD 23.67° | 15 / 15 |
| P022 | 1 | 1 | 1 | 1 | R1 whole stride (3 variables) | 12 / 12 |
| P022 | 7 | 14 15 16 17 | 14 15 16 17 | 14 15 16 17 | L14 whole stride (3 variables); P17 Pelvis Rotation RMSD 15.58° | 12 / 12 |
| P023 | 1 | 1 2 | 1 2 | 1 2 | L1 whole stride (3 variables); R2 whole stride (3 variables) | 13 / 13 |
| P028 | 4 | 6 | 6 | 6 | P6 Pelvis Anterior Tilt RMSD 18.77° | 12 / 12 |
| P028 | 5 | 7 | 7 | 7 | P7 Pelvis Anterior Tilt RMSD 18.26° | 12 / 12 |

Six of the 18 trials are removed only because of **pelvis rotation** drift: P010 trials 3–4, P013 trial 2, P014 trial 5 (partly), P021 trial 4 and P022 trial 7 (partly).
These strides drift 15–60° steadily, which looks like walking a curve or turning at the end of the walkway rather than tracking error.
If pelvis rotation isn't an outcome, or the drift is accepted, those trials could be kept.

### Participants below 10 cycles under A

* **P006** (9 L / 10 R): loses trial 3 because R10 is off in 6 variables. It's one left cycle short.
  Options: remove only stride R10 instead of the trial, or check Visual3D for an extra trial.
* **P010** (8 L / 9 R): loses trials 3 and 4, both because of pelvis-rotation drift (plus L12 foot progression at 18°).
  Keeping trial 3 (pelvis drift only) gives 11 L / 12 R.
* **P015** (7 L / 7 R): loses trials 2 and 4. L7 is off in 4 variables and L15 in 6; both are genuine whole-stride errors.
  It needs extra trials or must be excluded.

### Additional trials removed under B (RMSD > 8° in one variable)

| Participant | Trial | L strides | R strides | Reason (RMSD > 8°) |
|---|---|---|---|---|
| P005 | 5 | 14 | 14 | P14 Pelvis Rotation RMSD 14.89° |
| P006 | 4 | 11 12 13 14 | 11 12 13 14 | R11 Hip Rotation (R) RMSD 8.55° |
| P009 | 1 | 1 2 3 4 | 1 2 3 4 | R1 Foot Progression (R) RMSD 8.35°; R1 Hip Rotation (R) RMSD 9.57° |
| P009 | 2 | 5 6 7 8 | 5 6 7 8 | L8 Hip Rotation (L) RMSD 10.49° |
| P009 | 3 | 9 10 11 | 9 10 11 | L9 Knee Flexion (L) RMSD 8.29°; L9 Knee Varus (L) RMSD 9.19° |
| P011 | 10 | 21 22 23 | 21 22 23 | L21 Foot Progression (L) RMSD 8.39° |
| P012 | 1 | 1 2 3 | 1 2 3 | P3 Pelvis Rotation RMSD 11.57° |
| P014 | 3 | 8 9 10 11 | 8 9 10 11 | L8 Hip Flexion (L) RMSD 10.43° |
| P016 | 1 | 1 2 3 4 | 1 2 3 4 | R1 Foot Progression (R) RMSD 9.83° |
| P016 | 2 | 5 6 7 8 | 5 6 7 8 | L8 Hip Rotation (L) RMSD 8.86° |
| P016 | 4 | 13 14 15 16 | 13 14 15 16 | L16 Ankle Rotation (L) RMSD 10.18°; L16 Foot Progression (L) RMSD 9.05° |
| P017 | 5 | 14 15 16 | 14 15 16 | P15 Pelvis Rotation RMSD 9.22° |
| P019 | 4 | 9 10 11 12 | 9 10 11 12 | R11 Ankle Rotation (R) RMSD 9.35° |
| P022 | 6 | 11 12 13 | 11 12 13 | P13 Pelvis Rotation RMSD 9.19° |
| P023 | 3 | 7 8 | 7 8 | L8 Knee Flexion (L) RMSD 8.94° |
| P024 | 4 | 13 14 15 16 | 13 14 15 16 | L16 Hip Adduction (L) RMSD 8.35°; R16 Hip Adduction (R) RMSD 9.74°; R16 Knee Flexion (R) RMSD 9.55° |
| P024 | 5 | 17 18 19 20 | 17 18 19 20 | L20 Knee Flexion (L) RMSD 8.36° |
| P025 | 3 | 4 5 6 7 | 5 6 7 8 | P5 Pelvis Rotation RMSD 11.01°; R8 Hip Rotation (R) RMSD 9.82° |
| P026 | 1 | 1 2 | 1 2 | L1 Hip Adduction (L) RMSD 8.35° |
| P026 | 5 | 12 13 14 15 | 12 13 14 15 | L12 Hip Adduction (L) RMSD 9.34°; R12 Hip Rotation (R) RMSD 8.86° |
| P027 | 2 | 4 5 6 7 | 4 5 6 7 | L7 Foot Progression (L) RMSD 8.28° |
| P027 | 5 | 13 14 15 16 | 13 14 15 16 | L13 Hip Flexion (L) RMSD 10.66° |
| P028 | 1 | 1 2 3 | 1 2 3 | L1 Hip Adduction (L) RMSD 9.66° |
| P028 | 3 | 5 | 5 | R5 Foot Progression (R) RMSD 12.91° |
| P029 | 5 | 13 14 15 16 | 13 14 15 16 | L13 Hip Flexion (L) RMSD 8.43°; P16 Pelvis Rotation RMSD 12.38° |

## Cycles per participant

Unique cycles are shown before removal and after each rule; ⚠ means < 10 on a side.

| Participant | Trials | L / R unique | A: L / R kept | B: L / R kept | C: L / R kept |
|---|---|---|---|---|---|
| P005 | 5 | 11 / 13 | 11 / 13 | 10 / 12 | 10 / 12 |
| P006 | 4 | 13 / 14 | 9 / 10 ⚠ | 5 / 6 ⚠ | 2 / 2 ⚠ |
| P007 | 5 | 12 / 13 | 12 / 13 | 12 / 13 | 5 / 6 ⚠ |
| P008 | 4 | 15 / 15 | 11 / 11 | 11 / 11 | 8 / 8 ⚠ |
| P009 | 3 | 11 / 11 | 11 / 11 | 0 / 0 ⚠ | 0 / 0 ⚠ |
| P010 | 5 | 14 / 15 | 8 / 9 ⚠ | 8 / 9 ⚠ | 8 / 9 ⚠ |
| P011 | 10 | 16 / 17 | 13 / 13 | 10 / 10 | 10 / 10 |
| P012 | 5 | 15 / 15 | 12 / 12 | 9 / 9 ⚠ | 6 / 6 ⚠ |
| P013 | 6 | 18 / 18 | 12 / 12 | 12 / 12 | 9 / 9 ⚠ |
| P014 | 5 | 19 / 19 | 15 / 15 | 11 / 11 | 7 / 7 ⚠ |
| P015 | 4 | 15 / 15 | 7 / 7 ⚠ | 7 / 7 ⚠ | 7 / 7 ⚠ |
| P016 | 5 | 19 / 19 | 19 / 19 | 7 / 7 ⚠ | 4 / 4 ⚠ |
| P017 | 5 | 16 / 16 | 16 / 16 | 13 / 13 | 10 / 10 |
| P018 | 5 | 14 / 14 | 10 / 10 | 10 / 10 | 3 / 3 ⚠ |
| P019 | 4 | 12 / 12 | 12 / 12 | 8 / 8 ⚠ | 8 / 8 ⚠ |
| P021 | 5 | 19 / 19 | 15 / 15 | 15 / 15 | 12 / 12 |
| P022 | 7 | 17 / 17 | 12 / 12 | 9 / 9 ⚠ | 5 / 5 ⚠ |
| P023 | 5 | 15 / 15 | 13 / 13 | 11 / 11 | 11 / 11 |
| P024 | 5 | 20 / 20 | 20 / 20 | 12 / 12 | 8 / 8 ⚠ |
| P025 | 6 | 15 / 16 | 15 / 16 | 11 / 12 | 0 / 0 ⚠ |
| P026 | 5 | 15 / 15 | 15 / 15 | 9 / 9 ⚠ | 5 / 5 ⚠ |
| P027 | 5 | 16 / 16 | 16 / 16 | 8 / 8 ⚠ | 3 / 3 ⚠ |
| P028 | 7 | 14 / 14 | 12 / 12 | 8 / 8 ⚠ | 8 / 8 ⚠ |
| P029 | 5 | 16 / 16 | 16 / 16 | 12 / 12 | 8 / 8 ⚠ |


## Not handled by trial removal

* **P005:** processed with a different model (knee rotation isn't constrained, ankle rotation is offset). It needs re-processing, not trial removal.
* **P028:** high variability in almost every variable, so some trials may stay noisy after removal. Check the participant page.
* **P011:** repeated strides suggest the export itself is faulty. Re-exporting it may recover the trial structure.

## Files

* `results/trials_to_remove.csv`: every trial flagged under A, B or C, with its strides, the tier that removes it, and the reasons.
* `results/cycles_remaining.csv`: cycles per participant before removal and after A, B and C, plus trial sizes.
* `results/trial_map.csv`: the trial number of every L, R and pelvis stride, with a duplicate flag.
* `figures/cycles_remaining.jpg`: the figure above.
