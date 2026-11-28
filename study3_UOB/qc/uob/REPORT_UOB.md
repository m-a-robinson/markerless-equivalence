# Study 3 raw-data quality check: UOB only (markerless, left and right)

> **Trial-level removal** (remove every trial that contains an outlier, and the L/R cycles that remain): see `TRIAL_REMOVAL.md`.

Source: `study3_UOB/20261113_WU_UOB_Import.mat`, `uob_data`. Re-run from `study3_UOB/qc/` with:

```bash
python3 run_qc.py --conds UOB --out uob && python3 make_report_table.py uob/results > uob/results/participant_summary.md
```

WU is still loaded, but only to detect WU trials that were copied into UOB.
Every other check, the group mean ± SD bands and all figures use UOB only.

**Data:** 24 participants (P005–P029; P020 missing) × 23 variables (L/R hip, knee, ankle X/Y/Z, L/R foot progression, pelvis X/Y/Z).
11–23 strides per side; 765 L+R strides exported, 741 of them unique.

## 1. Fix before analysis

| # | Participant | Problem | Action |
|---|---|---|---|
| 1 | **P011** | Duplicate strides: L 1=3=5, 2=4, 8=10, 12=13, 16=18=19; R and pelvis 2=3=5, 8=10, 12=13, 16=18=19. Only 16/23 L and 17/23 R strides are unique. | Re-export (duplicate events or trials loaded twice). |
| 2 | **P013** | UOB strides 15 and 16 are identical, in all 23 files, to WU P013 strides 1 and 2. A warm-up trial is in the UOB folder. | Remove that trial from UOB. |
| 3 | **P013** | Pelvis has 16 strides, but the right side has 18, and the V3D SD column doesn't match the pelvis strides. | Check pelvis events / export. |
| 4 | **P005** | Processed with a **different model**: knee rotation is 0 for the other 23 participants but 4–18° for P005. Ankle rotation is also offset +8° (L) and +10° (R) from the group. | Re-process P005 with the same model and re-check all its variables. |
| 5 | Other duplicates | P005 L 1=2, 6=7, 10=11 and R/pelvis 1=2; P006 L 3=4; P007 L 5=6; P010 L 12=13, 15=16 and R/pelvis 11=12; P015 R/pelvis 13=15=16. | Copies are excluded from all stats here. Exclude them in the analysis too. |
| 6 | Import script | Columns 1–2 of each file are the V3D mean and SD, not strides. Pelvis files have an all-zero row 1, and their column 1 is the SD (the mean column was dropped). | Drop them before analysis (`s3common.load()` does this). |
| 7 | Knee rotation | No signal (constrained DOF) except P005. | Exclude the variable. |

## 2. Participant-level flags (check, may be genuine)

* **P028:** much higher stride-to-stride variability than anyone else in 10 variables: L/R ankle DF, L/R knee flexion, L/R hip flexion, R knee varus, R foot progression and pelvis tilt.
  Pelvis tilt strides 6–7 sit about +10° while the rest sit about −6°, so two different pelvis definitions or trials are mixed. Mean ankle DF curves also have an unusual shape (r = 0.3–0.4 with the group shape).
  This is the poorest-quality participant in UOB. Check every trial.
* **P010:** pelvis rotation strides 7, 11 and 13 drift steadily to −20…−60° (heading/turning or a lab-frame issue). They pull the participant mean off by about 8°.
  Removing those strides fixes it. P010 R ankle DF and R foot progression are also variable.
* **P014:** pelvis rotation strides 16–18 drift (RMSD 30–42°), as does R foot progression.
* **P019:** right foot progression is −11° from the group (shape r = 0.61). Check the right foot segment / static.
* **P013:** knee varus is about −4.5° on both sides (consistent, so probably the model or genuine).
* **P009:** high knee-varus variability on both sides.
* **P023:** high variability in L hip rotation, R hip adduction and R ankle DF.
* **P016:** knee flexion is +3.3° higher on the left than the right (L–R RMSD 5.2° vs a group median of 2.2°).
* **P006:** R ankle DF shape differs from the group.

Pelvis rotation produces most of the pelvis stride flags: P010, P013, P014, P021 and P022 all have strides drifting tens of degrees.
That pattern fits curved walking or a turn at the end of the walkway rather than tracking error. It's worth checking whether the walkway or the start/end strides are the cause.

## 3. Stride outliers

Each participant × variable is compared with that participant's median curve, excluding exact copies.
A stride is flagged when its RMSD is a robust z > 4 above the participant's other strides **and** > 3° (and > 2× the participant median). It is **major** when RMSD > 8°.
There are 88 major and 115 minor variable-level flags; no frame-to-frame jumps were found.
Flags are combined per stride in `results/stride_recommendations.csv` and `results/stride_actions.md`:

* **REMOVE stride from all variables** (flagged in ≥ 3 variables, or RMSD > 15° in any): 13 L/R strides and 11 pelvis strides.
* **Remove from the flagged variable(s) / inspect** (1–2 variables with a major flag): 31 L/R and 9 pelvis.
* **Inspect** (minor flags only): 63 L/R and 11 pelvis.

The table below shows the strides recommended for removal.
These are a screen, so confirm each one on the participant pages (`figures/subjects_UOB.pdf`) or the close-ups (`figures/flagged_strides.pdf`) before excluding it.

| Participant | Side | Stride (of n) | Variables flagged (RMSD from participant median, °) |
|---|---|---|---|
| P006 | right | 10 (14) | Ankle Dorsiflexion (R) (4.6); Ankle Rotation (R) (11.2); Foot Progression (R) (8.1); Hip Adduction (R) (8.7); Hip Rotation (R) (8.0); Knee Varus (R) (5.2) |
| P008 | left | 15 (15) | Hip Rotation (L) (15.3); Knee Varus (L) (6.5) |
| P010 | left | 12 (16) | Ankle Rotation (L) (12.8); Foot Progression (L) (18.4) |
| P010 | pelvis | 7 (16) | Pelvis Rotation (17.4) |
| P010 | pelvis | 11 (16) | Pelvis Rotation (34.5) |
| P010 | pelvis | 13 (16) | Pelvis Obliquity (5.0); Pelvis Rotation (60.2) |
| P011 | right | 1 (23) | Hip Flexion (R) (9.6); Hip Adduction (R) (8.4); Hip Rotation (R) (8.8); Knee Flexion (R) (8.8) |
| P012 | right | 6 (15) | Ankle Rotation (R) (6.7); Hip Flexion (R) (8.1); Hip Rotation (R) (8.7) |
| P013 | pelvis | 7 (16) | Pelvis Anterior Tilt (4.3); Pelvis Rotation (18.8) |
| P014 | left | 17 (19) | Ankle Rotation (L) (9.9); Foot Progression (L) (16.3) |
| P014 | pelvis | 16 (19) | Pelvis Rotation (30.0) |
| P014 | pelvis | 17 (19) | Pelvis Rotation (31.6) |
| P014 | pelvis | 18 (19) | Pelvis Rotation (41.6) |
| P015 | left | 7 (15) | Ankle Dorsiflexion (L) (4.4); Hip Flexion (L) (4.7); Hip Rotation (L) (7.4); Knee Varus (L) (5.7) |
| P015 | left | 15 (15) | Ankle Dorsiflexion (L) (5.1); Ankle Rotation (L) (11.0); Hip Flexion (L) (7.6); Hip Rotation (L) (8.3); Knee Flexion (L) (6.2); Knee Varus (L) (5.5) |
| P018 | right | 10 (14) | Ankle Rotation (R) (6.7); Hip Flexion (R) (5.8); Hip Rotation (R) (6.7) |
| P021 | pelvis | 12 (19) | Pelvis Rotation (23.7) |
| P022 | left | 14 (17) | Foot Progression (L) (6.8); Hip Flexion (L) (4.8); Knee Varus (L) (5.1) |
| P022 | pelvis | 17 (17) | Pelvis Rotation (15.6) |
| P022 | right | 1 (17) | Ankle Rotation (R) (6.1); Hip Flexion (R) (7.2); Hip Adduction (R) (6.9) |
| P023 | left | 1 (15) | Ankle Rotation (L) (10.9); Hip Flexion (L) (14.7); Knee Flexion (L) (12.2) |
| P023 | right | 2 (15) | Ankle Dorsiflexion (R) (8.6); Ankle Inversion (R) (6.3); Knee Flexion (R) (13.7) |
| P028 | pelvis | 6 (14) | Pelvis Anterior Tilt (18.8) |
| P028 | pelvis | 7 (14) | Pelvis Anterior Tilt (18.3) |


The "remove from flagged variable(s) / inspect" list is in `results/stride_actions.md`.

## 4. Per-participant summary

| Participant | Cond | Strides L, R, pelvis (unique/exported) | Strides to remove from all variables | Participant-level flags |
|---|---|---|---|---|
| P005 | UOB | 11/14, 13/14, 13/14 | – | **different model (knee rot)**; duplicate strides (left); duplicate strides (pelvis); duplicate strides (right); mean outlier: Ankle Rotation (L); mean outlier: Ankle Rotation (R) |
| P006 | UOB | 13/14, 14, 14 | R10 | duplicate strides (left); mean outlier: Ankle Dorsiflexion (R) |
| P007 | UOB | 12/13, 13, 13 | – | duplicate strides (left) |
| P008 | UOB | 15, 15, 15 | L15 | – |
| P009 | UOB | 11, 11, 11 | – | high variability: Knee Varus (L); high variability: Knee Varus (R) |
| P010 | UOB | 14/16, 15/16, 15/16 | L12, P7, P11, P13 | duplicate strides (left); duplicate strides (pelvis); duplicate strides (right); high variability: Ankle Dorsiflexion (R); high variability: Foot Progression (R); high variability: Pelvis Rotation; mean outlier: Pelvis Rotation |
| P011 | UOB | 16/23, 17/23, 17/23 | R1 | duplicate strides (left); duplicate strides (pelvis); duplicate strides (right) |
| P012 | UOB | 15, 15, 15 | R6 | – |
| P013 | UOB | 18, 18, 16 | P7 | **trial copied between conditions**; mean outlier: Knee Varus (L); mean outlier: Knee Varus (R); pelvis export mismatch |
| P014 | UOB | 19, 19, 19 | L17, P16, P17, P18 | high variability: Foot Progression (R); high variability: Pelvis Rotation |
| P015 | UOB | 15, 15/17, 15/17 | L7, L15 | duplicate strides (pelvis); duplicate strides (right) |
| P016 | UOB | 19, 19, 19 | – | L-R asymmetry: Knee Flexion |
| P017 | UOB | 16, 16, 16 | – | – |
| P018 | UOB | 14, 14, 14 | R10 | – |
| P019 | UOB | 12, 12, 12 | – | mean outlier: Foot Progression (R) |
| P021 | UOB | 19, 19, 19 | P12 | – |
| P022 | UOB | 17, 17, 17 | L14, R1, P17 | – |
| P023 | UOB | 15, 15, 15 | L1, R2 | high variability: Ankle Dorsiflexion (R); high variability: Hip Adduction (R); high variability: Hip Rotation (L) |
| P024 | UOB | 20, 20, 20 | – | – |
| P025 | UOB | 15, 16, 16 | – | – |
| P026 | UOB | 15, 15, 15 | – | – |
| P027 | UOB | 16, 16, 16 | – | – |
| P028 | UOB | 14, 14, 14 | P6, P7 | high variability: Ankle Dorsiflexion (L); high variability: Ankle Dorsiflexion (R); high variability: Foot Progression (R); high variability: Hip Flexion (L); high variability: Hip Flexion (R); high variability: Knee Flexion (L); high variability: Knee Flexion (R); high variability: Knee Varus (R); high variability: Pelvis Anterior Tilt; mean outlier: Ankle Dorsiflexion (L); mean outlier: Ankle Dorsiflexion (R) |
| P029 | UOB | 16, 16, 16 | – | – |

## 5. Files

**Figures** (`figures/`):
* `subjects_UOB.pdf`: one page per participant, every stride (L red, R blue, pelvis grey). The participant mean is drawn with L solid and R dashed, on the UOB group mean ± 1 SD band. Flagged strides are bold and numbered, and duplicates are dotted.
* `overview_UOB.jpg`: all participant means on the group band, with outlying participants labelled.
* `flagged_strides.pdf`: a close-up of each variable with a major stride flag, showing the mean with and without the flagged strides.

**Results** (`results/`):
* `qc_issues.csv` has one row per issue: subject, side, joint, file, stride, check, severity, metric, value and description.
* `stride_recommendations.csv` lists every flagged stride, the variables it's flagged in, and the recommendation.
* `stride_actions.md` is the same list as markdown tables.
* `stride_metrics.csv` has every stride's RMSD from the participant median, its robust z, max jump and duplicate status.
* `stride_counts.csv` has exported and unique strides per participant and file.

Stride *k* is column *k* + 2 of the imported `rawdata{kk}` array (column *k* + 1 for pelvis files).
