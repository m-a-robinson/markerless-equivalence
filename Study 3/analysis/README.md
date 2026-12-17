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

Processing is kept to a minimum. The V3D mean and SD columns are dropped, and exact duplicate strides and strides containing NaN are removed.
Each participant's mean is the mean of their strides, and the group mean ± SD is taken across participant means.
The figures and the summary table use the **23 participants who are in all four conditions** (P005–P029, minus P020, which has no UOB/WU, and P026, which has no MLMB).

## Speed

There's **no speed folder in the repository** (all branches were checked).
Push the speed folder and the speed-by-participant × condition summary can be added.

## What the first view shows (NP, right side; `results/kinematics_summary_NP.csv`)

1. **The pelvis in UOB/WU uses a different definition from ML/MLMB.** Pelvis tilt is about −8° in UOB/WU vs +9° in ML/MLMB (23 of 24 participants are negative in UOB, none in ML).
   UOB pelvis tilt and obliquity match the *negated* ML curves (RMSD 1.7° and 1.0°), while pelvis rotation matches without negation (r = 0.99).
   That's the pattern you'd expect from a pelvis or lab frame rotated 180° about the vertical axis.
   The UOB/WU pelvis files are also a different V3D variable (`DERIVED / PELVIS_ANGLE / THETA_X_DEG`) from ML (`LINK_MODEL_BASED / Right Pelvic Angles`).
   Their V3D mean column doesn't reproduce the exported strides, and they have fewer strides than the hip/knee/ankle files.
   **Re-export the UOB/WU pelvis with the same definition before comparing.**
2. **UOB vs WU** (both unobserved, same pipeline) agree closely. The group-mean RMSD is ≤ 1.6° in every variable.
3. **The observed conditions differ from UOB by about 1–4° in several variables.** The largest group-mean differences vs UOB (ML / MLMB) are:
   * hip flexion, 2.5 / 2.8° RMSD (more flexion in early stance, ROM 49 vs 44°);
   * knee rotation, 3.8 / 3.4°;
   * ankle dorsiflexion, 2.2 / 3.6° (around initial contact);
   * MLMB only: hip adduction (2.7°), knee flexion (2.8°) and ankle inversion (3.1°).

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
