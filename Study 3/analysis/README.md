# Study 3: first view of the kinematics (before QC)

Run with `python3 01_kinematics_first_view.py --speed NP` (needs numpy and matplotlib).
`--speed` sets the speed block used for ML and MLMB (`NP`, `VS`, `S`, `N`, `F`, `VF` or `ALL`).
Outputs exist for `NP` and `N`.

`s3data.py` reads the Visual3D text exports straight from the four folders, so it doesn't use the old `.mat` import:

| Condition | Folder | Files used |
|---|---|---|
| UOB, unobserved | `Text UOB 3DOF/Pxxx/` | `*V.txt` |
| WU, unobserved warm-up | `Text WU 3DOF/Pxxx/` | `*V.txt` |
| ML, observed markerless | `Text Observe ML/Pxxx/<speed>/` | `*.txt` |
| MLMB, observed with markers on | `Text MLMB Dec25/Pxxx/<speed>/ML/` | `*.txt` (MB = `/MB/`, the same trials with the marker-based model) |

Processing is kept to a minimum. The V3D mean and SD columns are dropped, UOB/WU pelvic tilt and obliquity are sign-flipped, and exact duplicate strides and strides containing NaN are removed.
Each participant's mean is the mean of their strides, and the group mean ± SD is taken across participant means.
The figures and the summary table use the **23 participants who are in all four conditions** (P005–P029, minus P020, which has no UOB/WU, and P026, which has no MLMB).

## Speed

There's **no speed folder in the repository** (all branches were checked).
Push the speed folder and the speed-by-participant × condition summary can be added.

## What the first view shows (NP, right side; `results/kinematics_summary_NP.csv`)

1. **Pelvis sign convention.** The raw UOB/WU pelvis export (`DERIVED / PELVIS_ANGLE`) has tilt and obliquity with the opposite sign to the ML/MLMB link-model pelvic angles.
   **UOB/WU pelvic tilt and obliquity are multiplied by −1 on load** (`s3data.SIGN_FLIP`); pelvis rotation is unchanged.
   After the flip, the group-mean RMSD vs UOB is 0.8 (WU), 1.8 (ML) and 1.2° (MLMB) for tilt, and 0.3, 1.0 and 2.2° for obliquity.
   The UOB/WU pelvis files still have fewer strides than the hip/knee/ankle files, and their V3D mean column doesn't match the exported strides (a QC item).
2. **UOB vs WU** (both unobserved, same pipeline) agree closely. The group-mean RMSD is ≤ 1.6° in every variable.
3. **The observed conditions differ from UOB by about 1–4° in several variables.** The largest group-mean differences vs UOB (ML / MLMB) are:
   * hip flexion, 2.5 / 2.8° RMSD (more flexion in early stance, ROM 49 vs 44°);
   * knee rotation, 3.8 / 3.4°;
   * ankle dorsiflexion, 2.2 / 3.6° (around initial contact);
   * MLMB only: hip adduction (2.7°), knee flexion (2.8°), ankle inversion (3.1°) and pelvis obliquity (2.2°, larger mid-swing drop).

   Foot progression, hip adduction (ML), knee varus and knee flexion (ML) are within about 1°.
   **Caution:** UOB/WU were processed through a different pipeline (`3DOF 8HZ … pose_filt_0.c3d`) from ML/MLMB (Theia sessions).
   Some of these differences may come from processing rather than from being observed.
4. **MLMB ML vs MB** (`figures/means_sd_MLMB_ML_vs_MB_NP.jpg`) reproduces the Study 2 means figure, which is a useful check on the loader.

## Items for QC (`results/file_checks_*.csv`, `results/stride_inventory_*.csv`)

* Duplicate strides are still present. WU: P024 (every stride ×4), P011, P005, P008, P009, P006. UOB: P011, P005, P010, P015, P006, P007.
* In UOB, the pelvis and foot-progression V3D means don't match the exported strides (95 UOB files, 24 WU files).
* MLMB-MB P024 left side has strides containing NaN.
* ML P005 NP has 6 strides in some files and 7 in others.
* `Text WU 3DOF/` has 5 stray files at the top level (RHX, RHY, RHZ, RKX, RKY) that don't belong to any participant.

## SPM: UOB vs MLMB and UOB vs ML (`02_spm_UOB_vs_observed.py --vs MLMB|ML`)

Run `python3 02_spm_UOB_vs_observed.py --vs MLMB` (or `--vs ML`) after `01_…`. It needs **spm1d 0.4.x** (`pip install "spm1d<0.5"`; 0.5 changed the API).
The test is an spm1d paired t-test (MLMB − UOB), two-tailed, with α = 0.05/12 as in the Study 2 paper; paired n = 23.
The black bar under each panel marks where p < α.
Outputs are `figures/spm_UOB_vs_MLMB_{R,L}_NP.jpg` and `results/spm_UOB_vs_MLMB_NP.csv` (significant intervals and cluster p-values).

Right side, % of the cycle significant: pelvis rotation and foot progression 0 %; pelvis tilt 10 %; knee varus 11 %; hip adduction 38 %;
knee flexion 40 %; hip flexion 43 %; hip rotation 50 %; ankle dorsiflexion 52 %; pelvis obliquity 80 %; knee rotation 88 %; ankle inversion 100 %.
Many differences are small (1–4°) but consistent across participants. They are before QC and confounded by the different UOB/WU vs Theia processing pipelines.

UOB vs ML (paired n = 24; P026 is included because it has ML data), right side, % of the cycle significant: hip adduction, pelvis rotation and foot progression 0 %;
knee flexion 7 %; knee varus 20 %; pelvis obliquity 30 %; hip rotation 38 %; ankle dorsiflexion 46 %; pelvis tilt 50 %; hip flexion 58 %;
ankle inversion 98 %; knee rotation 100 %.
Compared with UOB vs MLMB, ML is closer to UOB in hip adduction, knee flexion and pelvis obliquity. Wearing markers may itself change those.

## Walking speed (`03_walking_speed.py`)

Data are in `STUDY 3/Text Walking Speed/` (note the capitalised folder name). The data are Visual3D `StepSpeedR/L` values, one value per step, in m/s.
Steps appear more than once in the export (overlapping or duplicated gait cycles), so each step is counted once per trial and side.
Participant speed is the mean of their unique steps, with L and R pooled. The comparison uses the 24 participants with all four conditions (P020 has no UOB/WU).

| Condition | Speed (m/s), mean ± SD |
|---|---|
| UOB | 1.34 ± 0.15 |
| WU | 1.22 ± 0.18 |
| ML NP | 1.43 ± 0.19 |
| MLMB NP | 1.48 ± 0.18 |

The repeated-measures ANOVA gives F(3,69) = 36.6, p < 0.001, partial η² = 0.61.

Paired differences (95 % CI, Holm-corrected p):

* ML − UOB +0.10 m/s [0.04, 0.15] (+7 %), p = 0.003; 17/24 participants faster when observed.
* MLMB − UOB +0.14 m/s [0.08, 0.21] (+11 %), p < 0.001; 20/24 participants faster.
* WU − UOB −0.12 m/s [−0.18, −0.05] (−9 %), p = 0.003. The warm-up is slower than unobserved gait.
* MLMB − ML +0.05 m/s [0.00, 0.09], p = 0.06. This is the only pair equivalent within ±0.10 m/s (TOST).

None of the observed vs unobserved pairs is equivalent at ±0.05 or ±0.10 m/s, so **unobserved walking is not the same speed as observed walking.**
Participants walked faster at the observed preferred pace.
Among the observed speed blocks, ML N (1.39 m/s) and NP (1.43 m/s) are closest to UOB on average. Per participant, the block closest to their own UOB speed varies (ML: N for 10, NP 5, S 5, VS 3, VF 1).
Speed is therefore a likely contributor to the UOB vs ML/MLMB kinematic differences (for example, more hip flexion at initial contact). Speed-matched trials or speed as a covariate should be considered.

Outputs: `results/speed_by_participant.csv` (and `_wide.csv`), `speed_summary.csv`, `speed_paired_tests.csv`, `speed_steps.csv`, and `figures/walking_speed.jpg`.

## Speed-adjusted SPM (`04_spm_speed_ancova.py --vs MLMB|ML`)

spm1d 0.5.1 has `spm1d.stats.ancova`, but it is a one-way **between-groups** ANCOVA. The 0.5 `formula()` interface refuses covariates when `subject=` is given, so neither handles this paired design.
With two conditions the within-subject ANCOVA is a regression of each participant's difference curve on their speed difference:
`d_i(q) = obs_i(q) − UOB_i(q) = b0(q) + b1(q)·Δv_i`, where `Δv_i = speed_obs − speed_UOB` (NP block).
b0 is the observed − unobserved difference **at equal speed**; b1 is the change per m/s.
Both are tested with `spm1d.stats.glm` (works in 0.4.x), two-tailed, α = 0.05/12. The figures show the unadjusted paired t bar (black) above the speed-adjusted bar (purple).

% of the cycle significant, right side (paired t → speed-adjusted):

| Variable | UOB vs MLMB | UOB vs ML |
|---|---|---|
| Pelvis tilt | 10 → 5 | 50 → 36 |
| Pelvis obliquity | 80 → 80 | 30 → 16 |
| Pelvis rotation | 0 → 16 | 0 → 0 |
| Hip flexion | 43 → 13 | 58 → 28 |
| Hip adduction | 38 → 30 | 0 → 0 |
| Hip rotation | 50 → 28 | 38 → 38 |
| Knee flexion | 40 → 17 | 7 → 7 |
| Knee varus | 11 → 0 | 20 → 0 |
| Knee rotation | 88 → 75 | 100 → 100 |
| Ankle dorsiflexion | 52 → 31 | 46 → 26 |
| Ankle inversion | 100 → 100 | 98 → 65 |
| Foot progression | 0 → 0 | 0 → 0 |

Adjusting for speed removes roughly half to two thirds of the hip flexion, knee flexion and ankle dorsiflexion differences, and all of the knee varus differences.
The constant offsets (knee rotation, ankle inversion, MLMB pelvis obliquity) remain, which is consistent with a processing or model difference rather than speed.
The slope b1 is significant in almost no region (≤ 9 % of the cycle). Between-participant speed differences span only about ±0.15 m/s, so the covariate is weakly estimated.
Some of the reduction in significance therefore comes from lost power (extrapolating to Δv = 0) rather than from an estimated speed effect.
The within-participant speed blocks (VS–VF) give a much better-estimated speed–kinematics relationship for a curve-correction approach.

## Speed-block overview (`05_speed_blocks_overview.py`)

`figures/speed_blocks_{ML,MLMB}_{R,L}.jpg` show the group mean of each observed speed block (VS, S, N, NP, F, VF).
Blocks are shaded light → dark by measured speed, with NP dashed, against UOB mean ± 1 SD. The participants are the same in every line (ML n = 24, MLMB n = 23).
The `ALL` folder pools the six blocks, so it isn't shown separately.
This needs `participant_means_<block>.npz` for every block (`01_kinematics_first_view.py --speed <block>`).

How the overview splits the UOB vs observed differences:
* **They scale with speed**, and UOB falls inside the speed family: knee flexion in loading response, hip flexion around initial contact and at hip extension, and the timing of ankle push-off.
* **UOB sits outside every speed block**, so the difference isn't speed: knee rotation (about 3–4°), ankle dorsiflexion in late swing, and pelvis tilt (about 2°).
  For MLMB only, this also covers pelvis obliquity and hip adduction in swing, and ankle inversion. These point to processing, model or marker-wearing effects rather than walking speed.

## Speed-matched curve correction (`06_speed_matched_correction.py --vs MLMB|ML [--degree 2]`)

For each participant, variable and gait-cycle point, the angle is regressed on walking speed across that participant's own six observed speed blocks.
The fit is linear, with a quadratic option, using block mean curves against block mean step speed.
It is evaluated at the participant's own UOB speed, which gives the observed curve "as if walked at the unobserved speed".
UOB vs speed-matched is then tested with the spm1d paired t-test (α = 0.05/12). The figures show UOB vs NP (black) above UOB vs speed-matched (purple).

**Checks.**
* UOB speed lies within the participant's own block speed range for all but 2 participants (MLMB: P022, P024; ML: P022, P026). For those 2 the fit extrapolates slightly.
* Leave-NP-out validation: the NP curve is predicted from the other five blocks and compared with the measured NP curve. The median RMSE is 0.3–1.4° across variables, so the speed model predicts a held-out speed well.
* Linear and quadratic fits give almost the same results (see the `_quad` outputs).
* The speed model's own uncertainty isn't carried into the SPM test.

% of the cycle significant, right side (vs NP → vs speed-matched):

| Variable | UOB vs MLMB | UOB vs ML |
|---|---|---|
| Pelvis tilt | 10 → 8 | 50 → 43 |
| Pelvis obliquity | 80 → 78 | 30 → 31 |
| Pelvis rotation | 0 → 12 | 0 → 0 |
| Hip flexion | 43 → 24 | 58 → 40 |
| Hip adduction | 38 → 40 | 0 → 0 |
| Hip rotation | 50 → 55 | 38 → 41 |
| Knee flexion | 40 → 18 | 7 → 0 |
| Knee varus | 11 → 11 | 20 → 13 |
| Knee rotation | 88 → 86 | 100 → 98 |
| Ankle dorsiflexion | 52 → 41 | 46 → 49 |
| Ankle inversion | 100 → 100 | 98 → 81 |
| Foot progression | 0 → 0 | 0 → 0 |

Speed matching explains part of the hip and knee flexion differences. The group-mean RMSD vs UOB falls 2.8 → 2.1° (hip) and 2.8 → 1.8° (knee) for MLMB, and 2.5 → 1.7° and 1.2 → 0.5° for ML.
The ML knee flexion difference disappears entirely.
Hip flexion differences remain in loading and terminal swing, and the ankle dorsiflexion, knee rotation, ankle inversion, pelvis tilt/obliquity and MLMB hip adduction differences are barely changed. Walking speed doesn't explain these.
The correction is small because UOB is only 0.09 (ML) to 0.14 m/s (MLMB) slower than NP.
Compared with the between-participant ANCOVA (`04_…`), it removes a similar amount for hip and knee flexion. It does so from a well-estimated, within-participant speed slope, and without the loss of power from extrapolating to Δv = 0.
