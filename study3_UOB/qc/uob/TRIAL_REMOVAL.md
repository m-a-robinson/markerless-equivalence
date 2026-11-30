# Study 3 UOB: cycles and trials to remove, gait cycles remaining

> **Interactive review:** the UOB Trial Review artifact (https://claude.ai/artifact/Jb1G15Qo8yPV3CA5qjfgnB) shows every cycle by trial and keeps the shared list of excluded cycles.
> This page is the automated suggestion to start from.

**Rule:** if any cycle of a trial is an outlier in any variable (L, R or pelvis), the whole trial is removed: all of its L, R and pelvis cycles, in every variable.
Exact duplicate cycles are dropped as copies; they aren't treated as outliers.
**Target:** at least 10 gait cycles on the left **and** at least 10 on the right for every participant.

Re-run from `study3_UOB/qc/`:

```bash
python3 run_qc.py --conds UOB --out uob && python3 trial_removal.py && python3 build_review_data.py
```

## Cycle-level exclusion (current approach)

Exclusions are now made **per gait cycle, not per trial**, in the UOB Trial Review artifact.
A cycle is identified by participant, side, trial and its position within that trial in the export.
V3D's own `G<k>` labels repeat within a trial for P011 and P015, so they can't serve as the ID.
Excluding a right cycle also excludes the pelvis cycle cut from the same right-side events.

Removing only the QC-flagged cycles costs far less than removing whole trials:

| Cycles removed if flagged as … | L+R cycles removed | Participants with < 10 L or R |
|---|---|---|
| **A: gross error (suggested)** | 28 | 0 |
| B: major or worse | 64 | 1: P009 |
| C: any flag | 129 | 3: P007, P009, P027 |

| Participant | L / R unique | A: L / R kept | B: L / R kept | C: L / R kept |
|---|---|---|---|---|
| P005 | 11 / 13 | 11 / 13 | 11 / 12 | 10 / 12 |
| P006 | 13 / 14 | 13 / 13 | 13 / 12 | 13 / 10 |
| P007 | 12 / 13 | 12 / 13 | 12 / 13 | 9 / 10 ⚠ |
| P008 | 15 / 15 | 14 / 15 | 14 / 15 | 14 / 14 |
| P009 | 11 / 11 | 11 / 11 | 9 / 10 ⚠ | 7 / 8 ⚠ |
| P010 | 14 / 15 | 13 / 12 | 13 / 12 | 11 / 12 |
| P011 | 16 / 17 | 16 / 16 | 14 / 16 | 13 / 15 |
| P012 | 15 / 15 | 15 / 14 | 15 / 13 | 11 / 13 |
| P013 | 18 / 18 | 16 / 15 | 16 / 15 | 15 / 15 |
| P014 | 19 / 19 | 18 / 16 | 16 / 16 | 16 / 14 |
| P015 | 15 / 15 | 13 / 15 | 13 / 14 | 12 / 14 |
| P016 | 19 / 19 | 19 / 19 | 17 / 18 | 17 / 15 |
| P017 | 16 / 16 | 16 / 16 | 16 / 15 | 12 / 14 |
| P018 | 14 / 14 | 14 / 13 | 14 / 13 | 12 / 11 |
| P019 | 12 / 12 | 12 / 12 | 12 / 11 | 11 / 11 |
| P021 | 19 / 19 | 19 / 18 | 19 / 18 | 18 / 17 |
| P022 | 17 / 17 | 16 / 15 | 15 / 14 | 15 / 11 |
| P023 | 15 / 15 | 14 / 14 | 12 / 13 | 12 / 13 |
| P024 | 20 / 20 | 20 / 20 | 18 / 19 | 18 / 15 |
| P025 | 15 / 16 | 15 / 16 | 15 / 14 | 12 / 12 |
| P026 | 15 / 15 | 15 / 15 | 13 / 14 | 12 / 13 |
| P027 | 16 / 16 | 16 / 16 | 14 / 16 | 9 / 13 ⚠ |
| P028 | 14 / 14 | 14 / 12 | 12 / 11 | 12 / 11 |
| P029 | 16 / 16 | 16 / 16 | 15 / 15 | 15 / 13 |

The artifact's **Exclude the gross-error cycles (A)** button applies suggestion A for one participant at a time.
`results/cycles_suggested.csv` holds the table above.
The trial-level analysis below is kept for reference.

## Raw data check (`study3_UOB/Raw Text UOB/`)

* **Same data as the `.mat` import.** The same 24 participants, and every cycle of all 23 files matches `uob_data` exactly (including the V3D SD column).
  The `.mat` import is therefore a faithful copy, and all earlier QC results stand.
* **Trials are named in the raw files.** Row 1 of each file gives each cycle's source c3d (`…\UOB\0148\pose_filt_0.c3d`), and cycles 2, 3, … of a trial carry a ` G2`, ` G3` suffix.
  In every participant, every file of a side has the same trial/cycle labels, and L, R and pelvis have the same trial list.
  The one exception is P013, whose pelvis export lacks trial `0321`.
  **115 trials** in total, 3–6 per participant.
* **The earlier data-derived trial grouping held up.** No inferred trial ever mixed two real trials.
  Four real trials had been split into pieces (P011 `0273` and `0275`, P022 `0575`, P025 `0641`, P028 `0710` and `0711`), so some earlier removals covered only part of a trial.
  All results below now use the real labels.
* **Duplicate cycles are repeats within one trial** (e.g. P011 `0272` cycles 2 = 3 = 4, P015 `0371` R cycles 1 = 2 = 3).
  That points to duplicated gait events in Visual3D, not a trial loaded twice.
* **P013 `0320/pose_filt_0`** is the trial whose 2 cycles are identical to WU P013 strides 1–2: a warm-up trial in the UOB folder.
  The P013 trial missing from the pelvis export is a different one, `0321/pose_filt_1`.
  (An earlier version of this report mixed the two up.)
* **`pose_filt_1` trials** (the second person file Theia writes) are used for P005 `0152`, P011 `0276`, P012 `0295`, P013 `0321`, P019 `0490`, P024 `0620`, P025 `0645` and P028 `0713`, usually the participant's last trial.
  Worth confirming that the right person was tracked in those.

## Three outlier definitions (lenient → strict)

| | Removes a trial if any cycle has … | Trials removed | Participants with < 10 L or R |
|---|---|---|---|
| **A: gross errors only (suggested)** | RMSD > 15° from the participant median in any variable, an angle jump, the same cycle flagged in ≥ 3 variables, or the copied WU trial | 17 / 115 | **4**: P006, P010, P015, P022 |
| B: any major outlier | A, plus RMSD > 8° in a single variable | 42 / 115 | 11 |
| C: any outlier | B, plus minor flags (robust z > 4 and RMSD > 3°) | 65 / 115 | 19 |

![cycles remaining](figures/cycles_remaining.jpg)

Removing a whole trial costs 2–4 cycles per side, and UOB has only 11–20 unique cycles per side per participant.
Under B and C a single cycle that is 8–10° off in one rotation variable removes a whole trial; markerless hip, ankle and foot rotation show deviations that large fairly often.
That's why **A is the suggested starting point**. Final decisions are made in the review artifact.

### Suggested trials to remove (A)

A ⚠ marks a participant left with < 10 cycles on a side. Cycle labels such as R4 mean the 4th right cycle of that trial.

| Participant | Trial | L cycles | R cycles | Reason | L / R left after A |
|---|---|---|---|---|---|
| P006 | 0212/pose_filt_0 | 4 | 4 | R10 whole stride (6 variables) | 9 / 10 ⚠ |
| P008 | 0190/pose_filt_0 | 4 | 4 | L15 Hip Rotation (L) RMSD 15.32° | 11 / 11 |
| P010 | 0251/pose_filt_0 | 3 | 3 | P7 Pelvis Rotation RMSD 17.36° | 8 / 9 ⚠ |
| P010 | 0252/pose_filt_0 | 3 | 3 | L12 Foot Progression (L) RMSD 18.38°; P11 Pelvis Rotation RMSD 34.50°; P13 Pelvis Rotation RMSD 60.22° | 8 / 9 ⚠ |
| P011 | 0272/pose_filt_0 | 3 | 4 | R1 whole stride (4 variables) | 13 / 13 |
| P012 | 0291/pose_filt_0 | 3 | 3 | R6 whole stride (3 variables) | 12 / 12 |
| P013 | 0316/pose_filt_0 | 4 | 4 | P7 Pelvis Rotation RMSD 18.79° | 12 / 12 |
| P013 | 0320/pose_filt_0 | 2 | 2 | copied WU trial (identical to WU strides) | 12 / 12 |
| P014 | 0343/pose_filt_0 | 4 | 4 | L17 Foot Progression (L) RMSD 16.26°; P16 Pelvis Rotation RMSD 30.00°; P17 Pelvis Rotation RMSD 31.59°; P18 Pelvis Rotation RMSD 41.60° | 15 / 15 |
| P015 | 0369/pose_filt_0 | 4 | 4 | L7 whole stride (4 variables) | 7 / 7 ⚠ |
| P015 | 0371/pose_filt_0 | 4 | 4 | L15 whole stride (6 variables) | 7 / 7 ⚠ |
| P018 | 0455/pose_filt_0 | 4 | 4 | R10 whole stride (3 variables) | 10 / 10 |
| P021 | 0545/pose_filt_0 | 4 | 4 | P12 Pelvis Rotation RMSD 23.67° | 15 / 15 |
| P022 | 0575/pose_filt_0 | 4 | 4 | R1 whole stride (3 variables) | 9 / 9 ⚠ |
| P022 | 0579/pose_filt_0 | 4 | 4 | L14 whole stride (3 variables); P17 Pelvis Rotation RMSD 15.58° | 9 / 9 ⚠ |
| P023 | 0600/pose_filt_0 | 2 | 2 | L1 whole stride (3 variables); R2 whole stride (3 variables) | 13 / 13 |
| P028 | 0711/pose_filt_0 | 2 | 2 | P6 Pelvis Anterior Tilt RMSD 18.77°; P7 Pelvis Anterior Tilt RMSD 18.26° | 12 / 12 |

Several of these trials are removed only or mainly because of **pelvis rotation** drift of 15–60°.
That looks like walking a curve or turning at the end of the walkway rather than tracking error, so these are the first candidates to keep if pelvis rotation is not an outcome.

### Additional trials removed under B (RMSD > 8° in one variable)

| Participant | Trial | L cycles | R cycles | Reason (RMSD > 8°) |
|---|---|---|---|---|
| P005 | 0152/pose_filt_1 | 1 | 1 | P14 Pelvis Rotation RMSD 14.89° |
| P006 | 0213/pose_filt_0 | 4 | 4 | R11 Hip Rotation (R) RMSD 8.55° |
| P009 | 0228/pose_filt_0 | 4 | 4 | R1 Foot Progression (R) RMSD 8.35°; R1 Hip Rotation (R) RMSD 9.57° |
| P009 | 0229/pose_filt_0 | 4 | 4 | L8 Hip Rotation (L) RMSD 10.49° |
| P009 | 0232/pose_filt_0 | 3 | 3 | L9 Knee Flexion (L) RMSD 8.29°; L9 Knee Varus (L) RMSD 9.19° |
| P011 | 0276/pose_filt_1 | 3 | 3 | L21 Foot Progression (L) RMSD 8.39° |
| P012 | 0290/pose_filt_0 | 3 | 3 | P3 Pelvis Rotation RMSD 11.57° |
| P014 | 0341/pose_filt_0 | 4 | 4 | L8 Hip Flexion (L) RMSD 10.43° |
| P016 | 0393/pose_filt_0 | 4 | 4 | R1 Foot Progression (R) RMSD 9.83° |
| P016 | 0394/pose_filt_0 | 4 | 4 | L8 Hip Rotation (L) RMSD 8.86° |
| P016 | 0397/pose_filt_0 | 4 | 4 | L16 Ankle Rotation (L) RMSD 10.18°; L16 Foot Progression (L) RMSD 9.05° |
| P017 | 0424/pose_filt_0 | 3 | 3 | P15 Pelvis Rotation RMSD 9.22° |
| P019 | 0490/pose_filt_1 | 4 | 4 | R11 Ankle Rotation (R) RMSD 9.35° |
| P022 | 0578/pose_filt_0 | 3 | 3 | P13 Pelvis Rotation RMSD 9.19° |
| P023 | 0602/pose_filt_0 | 2 | 2 | L8 Knee Flexion (L) RMSD 8.94° |
| P024 | 0619/pose_filt_0 | 4 | 4 | L16 Hip Adduction (L) RMSD 8.35°; R16 Hip Adduction (R) RMSD 9.74°; R16 Knee Flexion (R) RMSD 9.55° |
| P024 | 0620/pose_filt_1 | 4 | 4 | L20 Knee Flexion (L) RMSD 8.36° |
| P025 | 0642/pose_filt_0 | 4 | 4 | P5 Pelvis Rotation RMSD 11.01°; R8 Hip Rotation (R) RMSD 9.82° |
| P026 | 0666/pose_filt_0 | 2 | 2 | L1 Hip Adduction (L) RMSD 8.35° |
| P026 | 0670/pose_filt_0 | 4 | 4 | L12 Hip Adduction (L) RMSD 9.34°; R12 Hip Rotation (R) RMSD 8.86° |
| P027 | 0688/pose_filt_0 | 4 | 4 | L7 Foot Progression (L) RMSD 8.28° |
| P027 | 0691/pose_filt_0 | 4 | 4 | L13 Hip Flexion (L) RMSD 10.66° |
| P028 | 0709/pose_filt_0 | 3 | 3 | L1 Hip Adduction (L) RMSD 9.66° |
| P028 | 0710/pose_filt_0 | 2 | 2 | R5 Foot Progression (R) RMSD 12.91° |
| P029 | 0739/pose_filt_0 | 4 | 4 | L13 Hip Flexion (L) RMSD 8.43°; P16 Pelvis Rotation RMSD 12.38° |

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
| P011 | 5 | 16 / 17 | 13 / 13 | 10 / 10 | 10 / 10 |
| P012 | 5 | 15 / 15 | 12 / 12 | 9 / 9 ⚠ | 6 / 6 ⚠ |
| P013 | 6 | 18 / 18 | 12 / 12 | 12 / 12 | 9 / 9 ⚠ |
| P014 | 5 | 19 / 19 | 15 / 15 | 11 / 11 | 7 / 7 ⚠ |
| P015 | 4 | 15 / 15 | 7 / 7 ⚠ | 7 / 7 ⚠ | 7 / 7 ⚠ |
| P016 | 5 | 19 / 19 | 19 / 19 | 7 / 7 ⚠ | 4 / 4 ⚠ |
| P017 | 5 | 16 / 16 | 16 / 16 | 13 / 13 | 10 / 10 |
| P018 | 5 | 14 / 14 | 10 / 10 | 10 / 10 | 3 / 3 ⚠ |
| P019 | 4 | 12 / 12 | 12 / 12 | 8 / 8 ⚠ | 8 / 8 ⚠ |
| P021 | 5 | 19 / 19 | 15 / 15 | 15 / 15 | 12 / 12 |
| P022 | 5 | 17 / 17 | 9 / 9 ⚠ | 6 / 6 ⚠ | 2 / 2 ⚠ |
| P023 | 5 | 15 / 15 | 13 / 13 | 11 / 11 | 11 / 11 |
| P024 | 5 | 20 / 20 | 20 / 20 | 12 / 12 | 8 / 8 ⚠ |
| P025 | 5 | 15 / 16 | 15 / 16 | 11 / 12 | 0 / 0 ⚠ |
| P026 | 5 | 15 / 15 | 15 / 15 | 9 / 9 ⚠ | 5 / 5 ⚠ |
| P027 | 5 | 16 / 16 | 16 / 16 | 8 / 8 ⚠ | 3 / 3 ⚠ |
| P028 | 5 | 14 / 14 | 12 / 12 | 7 / 7 ⚠ | 7 / 7 ⚠ |
| P029 | 5 | 16 / 16 | 16 / 16 | 12 / 12 | 8 / 8 ⚠ |

## Not handled by trial removal

* **P005:** processed with a different model (knee rotation isn't constrained, ankle rotation is offset). It needs re-processing.
* **P028:** high variability in almost every variable. Check it in the review artifact.

## Files

* `results/trials_to_remove.csv`: each flagged trial (label, cycles, the tier that removes it, reasons).
* `results/cycles_remaining.csv`: cycles per participant before and after A, B and C.
* `results/trial_map.csv`: the trial of every L, R and pelvis cycle.
* `figures/cycles_remaining.jpg`: the figure above.
* `review/`: the artifact page and its data (`build_review_data.py`).
