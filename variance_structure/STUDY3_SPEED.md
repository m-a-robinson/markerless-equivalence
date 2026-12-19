# Study 3 speed analyses: does markerless kinematics follow a real change?

Script: `study3_speed.py`. Tables: `results/study3_speed/`. Figures: `figures/study3_speed/`.

## Why speed is useful

ML and MB recorded the same strides at five walking speeds. Markers stayed in place, so any MB
placement error is a fixed offset for each person at every speed. Walking speed is measured
independently, and changing it produces a known, real change in each person's kinematics. That
lets us check each system's response to a real change *within a person* (its "gain"), which the
between-person data in Study 2 could not separate from MB error:

- **λ_w** = within-person slope of ML on speed ÷ within-person slope of MB on speed
  (fixed effects: speed and angles centred within each participant).
- If ML shrinks everything toward a template (proportional shrinkage, ML = μ + λ(true − μ)),
  then λ_w ≈ λ_b < 1.
- If ML compresses only the *static* person-specific component (template blindness to bony
  alignment), or the between-person gap comes from MB placement error, then λ_w ≈ 1 while
  the between-person SD ratio is < 1.

## Data

- 24 participants (P005–P029, no P026). Blocks VS, S, N, NP (normal pace, 8 trials), F, VF.
  One right stride per trial. ML and MB strides were paired by trial name: 770 pairs.
- Trial speed = mean of that trial's step speeds (`STUDY 3/Text Walking Speed/MLMB`).
- Block means (m/s): VS 1.08, S 1.24, N 1.46, NP 1.47, F 1.63, VF 1.84.
- Exclusions, using the Study 2 gross-error rule applied within each participant × block:
  51 strides (6.6%), each removed from both systems.
  - 37 were flagged in MB only (one of them also lacked speed). Eleven were flagged in both systems, which points to unusual
    real strides rather than measurement error.
  - 1 was flagged in ML only, and 2 had NaNs.
  - P024 accounts for 17 of the MB-only exclusions (foot progression and ankle, across all
    blocks; probably a foot-marker problem). It keeps only 1 NP stride.
  - Log: `excluded_strides.csv`.
- **Study 2 = the NP block.** Participant mean knee flexion matched to 1e-14° wherever no stride
  was excluded (`check_study2_vs_NP.csv`). Study 3 is therefore the same participants and
  session as Study 2, with four more speeds.
- 719 strides analysed. Bootstrap CIs resample participants (1000 resamples).

## T1. The ML–MB difference is a fixed offset for each person

Per variable, D = ML − MB for every stride and node, split into:
- a **static person offset** (the person's mean D),
- a **person × speed** part (the person's own linear slope of D on speed),
- the **stride residual**.

| Variable | RMS ML−MB (°) | static % | speed % | residual % | ICC of offset across blocks |
|---|---|---|---|---|---|
| Pelvic tilt | 6.1 | 97.7 | 0.8 | 1.5 | 0.98 |
| Pelvic obliquity | 2.9 | 94.2 | 2.0 | 3.8 | 0.93 |
| Pelvic rotation | 4.0 | 91.6 | 3.0 | 5.5 | 0.98 |
| Hip flexion | 6.8 | 95.3 | 1.6 | 3.1 | 0.97 |
| Hip adduction | 4.5 | 95.7 | 1.4 | 2.9 | 0.97 |
| Hip rotation | 8.1 | 90.3 | 2.4 | 7.3 | 0.89 |
| Knee flexion | 4.0 | 89.4 | 3.2 | 7.5 | 0.98 |
| Knee varus | 4.2 | 89.2 | 2.9 | 7.9 | 0.88 |
| Foot progression | 6.7 | 94.1 | 3.3 | 2.6 | 0.94 |
| Ankle dorsiflexion | 4.7 | 93.7 | 2.4 | 4.0 | 0.96 |
| Ankle inversion | 9.3 | 90.9 | 3.5 | 5.6 | 0.90 |
| Ankle rotation | 10.0 | 94.7 | 1.9 | 3.4 | 0.94 |

- **89–98% of the ML–MB disagreement is a fixed offset for each person.**
- That offset is almost perfectly reproducible across a 0.8 m/s range of speeds
  (ICC 0.88–0.98).
- Speed-dependent disagreement is ≤3.5% of the mean square.
- The group-mean bias does change with speed in places (`group_bias_slope_*` in
  `T1_difference_decomposition.csv`; dashed curves in Fig A), mainly near toe-off in the ankle
  and foot variables. It is small next to the static offsets.
- Interpretation: the disagreement behaves like a **model/segment-definition difference fixed
  per person** (MB marker placement and/or the ML template), not like random measurement noise.

## T2. Within-person gain vs between-person compression

### Whole waveforms

Each system's within-person speed-response curve is β(t) in deg per m/s (Fig A). The gain is
the slope of the ML curve regressed on the MB curve through the origin.

| Variable | gain_w [95% CI] | shape r | between-person SD ratio (NP) |
|---|---|---|---|
| Pelvic tilt | 0.70 [0.55, 0.89] | 0.81 | **0.35** |
| Pelvic obliquity | 0.53 [0.38, 0.67] | 0.85 | 0.96 |
| Pelvic rotation | 0.56 [0.45, 0.67] | 0.89 | 0.71 |
| **Hip flexion** | **0.98 [0.90, 1.04]** | 0.96 | **0.53** |
| Hip adduction | 0.82 [0.68, 0.93] | 0.90 | 0.66 |
| Hip rotation | −0.10 [−0.38, 0.17] | 0.03 | 0.25 |
| **Knee flexion** | **1.12 [1.07, 1.19]** | 0.95 | 0.90 |
| Knee varus | 0.05 [−0.20, 0.24] | −0.02 | 0.60 |
| Foot progression | 0.60 [0.28, 1.04] | 0.92 | 0.57 |
| **Ankle dorsiflexion** | **0.90 [0.85, 0.97]** | 0.96 | 0.82 |
| Ankle inversion | −0.02 [−0.05, 0.04] | −0.32 | 0.26 |
| Ankle rotation | 0.50 [0.20, 0.62] | 0.76 | 0.44 |

### Features (`T2_speed_gain_features.csv`, Fig B)

| Feature | λ_w [95% CI] | between SD ratio [CI] | r of person speed slopes ML vs MB |
|---|---|---|---|
| Hip flexion ROM | 1.14 [1.07, 1.20] | 0.94 [0.84, 1.10] | 0.91 |
| Hip flexion at IC | 1.03 [0.93, 1.16] | **0.45 [0.30, 0.64]** | 0.47 |
| Hip peak extension | 1.39 [1.18, 1.68] | **0.56 [0.39, 0.78]** | 0.21 |
| Knee loading peak | 1.06 [1.00, 1.12] | 1.14 [0.86, 1.57] | 0.98 |
| Knee swing peak | 0.88 [0.62, 1.14] | 0.81 [0.59, 1.18] | 0.96 |
| Ankle push-off PF | 0.74 [0.55, 1.03] | 0.52 [0.38, 0.83] | 0.78 |
| Pelvic rotation ROM | 0.62 [0.51, 0.75] | 0.75 [0.54, 1.09] | 0.51 |
| Pelvic obliquity ROM | 0.43 [0.29, 0.60] | 0.81 [0.56, 1.16] | 0.12 |
| Hip adduction ROM | 0.37 [0.19, 0.57] | 0.77 [0.50, 1.07] | 0.09 |
| Hip rotation ROM | 0.11 [−0.17, 0.55] | 0.54 [0.35, 0.74] | 0.07 |
| Ankle inversion ROM | −0.01 [−0.07, 0.02] | 0.06 [0.04, 0.11] | 0.03 |

### What T2 shows

1. **Sagittal hip, knee and ankle: ML follows the real change in full** (gain 0.90–1.12).
   - It also follows each person's *individual* speed response (r of person slopes 0.91–0.98
     for knee and hip ROM).
   - Yet hip flexion between-person SD is roughly halved in ML (0.53; at IC 0.45).
   - Hip peak extension is the clearest case: ML exaggerates the within-person change
     (λ_w 1.39) and compresses between-person differences (0.56).
   - So the ML compression is **not proportional shrinkage of the whole signal**. It is confined
     to the static, person-specific component. This rejects the scalar-scaling model from a
     second, independent direction.
2. **Pelvis and frontal-plane hip: ML follows speed at about half gain** (0.4–0.7), and person
   slopes are barely related (r 0.09–0.51). Here ML does attenuate real dynamic change, or MB's
   speed response contains artefact that grows with speed. Pelvic tilt compresses both, but
   between-person much more (0.35 vs 0.70).
3. **Hip rotation, knee varus, ankle inversion: ML does not respond to speed at all** (gain ≈ 0),
   while MB does.
   - The MB ankle inversion response is a sharp 16°/(m/s) peak at ~65% GC (toe-off). This is
     probably an MB foot-segment artefact during push-off, but it could also be real supination
     that ML's foot model cannot represent.
   - MB knee varus speed response does not look like knee-flexion crosstalk (shape r 0.04; within-stride r 0.05).
   - With speed as the only reference, we cannot tell "ML is template-locked" from "MB artefact
     scales with speed" for these variables. That is the job of the simulation (H-tests) or a
     third reference (e.g. biplanar video or bone pins).

## T3. Event timing

- The ML knee/hip waveforms are shifted **earlier** than MB by 1.28 ± 0.69% GC (knee) and
  1.89 ± 0.73% (hip).
- The shift grows with speed: knee −0.95% (VS) → −1.63% (VF), slope −0.80 %GC per m/s
  [−1.08, −0.53].
- Within each block, the mean shift alone explains **89–95% of the shape of the knee flexion
  bias**, at every speed.
- Person shifts are moderately stable from VS to VF (r 0.59 knee, 0.47 hip).
- Knee flexion's gain > 1 (1.12) is partly the timing shift growing with speed. Around steep
  swing slopes, a larger shift looks like a larger speed response.
- Stride durations would allow the shift to be expressed in ms. That would show whether this
  is a constant time offset (event detection) or a phase difference.

## T4. Variance at each speed (`T4_variance_by_speed.csv`, Fig D)

- **Stride-to-stride SD ratio (ML/MB):**
  - sagittal hip/knee: about 1.0–1.1;
  - pelvis, foot progression, ankle DF: 0.75–0.93;
  - hip rotation: 0.5–0.7;
  - ankle inversion: about 0.3.
- **Shared stride correlation:**
  - pelvic rotation, knee flexion, foot progression, ankle DF: 0.8–0.94;
  - hip rotation and knee varus: 0.2–0.3;
  - ankle inversion: about 0.
- Both measures are flat across speed: no U-shape.
- Both systems' stride SDs rise at VF (e.g. knee 1.6 → 1.9–2.0°), as expected for real
  variability.
- **Between-person SD ratio:**
  - also flat across speed (hip flexion 0.49–0.55; pelvic tilt 0.30–0.40; hip rotation
    0.23–0.28);
  - foot progression drifts down from 0.66 (VS) to 0.48 (VF).
- The Study 2 level-dependent pattern (between-person compressed much more than stride-level)
  therefore holds at every speed. It is a property of the systems, not of the normal-pace condition.

## Implications for the outline / hypotheses

- **Scalar-scaling null rejected again, independently.** Hip flexion: within-person gain 0.98
  vs between-person ratio 0.53. One scale factor cannot describe the ML–MB relation.
- **Supports level-specific mechanisms.** The ML–MB gap is mainly a person-specific constant
  (static offset, ICC ~0.97 across speeds). That matches MB placement error and/or ML template
  blindness to individual alignment.
  - Proportional shrinkage of the movement itself would also have reduced the sagittal speed
    gain, and it did not.
- **Speed cannot apportion the static offset between MB placement and ML template.** Both are
  constant within a person. Options:
  - reapply markers between sessions (MB placement error then varies, ML template error does not);
  - use a static-trial / anatomical reference (e.g. imaging) for bony alignment.
- **Out-of-sagittal variables need an external reference.** ML gain ≈ 0 for hip rotation, knee
  varus and ankle inversion. Either ML is insensitive to real change there, or MB artefact scales
  with speed. For a practitioner, either way, ML cannot currently be used to detect within-person
  change in these angles.
- **Practical message:**
  - For within-person change in sagittal kinematics (speed, interventions, fatigue), ML and MB
    give the same answer.
  - For between-person comparisons and absolute values, they do not; the difference sits in a
    stable per-person offset.

## Caveats

- Speed comes from the Visual3D speed export, with ML trial names. If it was computed from the
  ML model, its error should still be independent of joint-angle error. Even so, the gain
  should be repeated with MB-derived speed.
- λ_w uses MB as the reference. Gain < 1 means "ML responds less than MB", not "less than truth".
- Linear speed effects only; feature windows were fixed a priori (see `features()`).
- Bootstrap CIs resample participants. Ratios are unstable where the MB speed slope is near 0
  (KneeFlex ROM, KneeVar ROM, FootProg mean; omitted from Fig B).

## T5. Equivalence of absolute values vs within-person change (H9)

Script: `study3_change_equivalence.py`. Table: `T5_change_score_equivalence.csv`. Figures: `figF_change_vs_absolute_equivalence.png`, `figG_change_equivalence_curves.png`.

**Method**
- Per participant and block: the stride-mean waveform for each system, requiring ≥2 clean strides.
- **Absolute:** ML vs MB person means within a block.
- **Change:** ML change vs MB change between blocks. VF−VS is the primary contrast (n = 23, mean speed change ≈ 0.77 m/s).
- Same method as the Study 2 manuscript: spm1d paired 90% CI (RFT), equivalent where the CI lies inside the bound.
- **Check:** absolute equivalence in the NP block reproduces Study 2 Table 1 exactly.

**The MDC bound is too lenient for change scores.** The MB speed change exceeds the MDC in only 0–31% of the cycle. So "equivalent within ±MDC" is close to automatic wherever little changes. Fixed bounds of ±2° and ±1° are also reported.

| Variable | absolute NP ±MDC | change VF−VS ±MDC | absolute NP ±2° | change VF−VS ±2° | change ±1° | SD of diff, abs → change (°) | r of individual changes |
|---|---|---|---|---|---|---|---|
| Pelvic tilt | 49 | 100 | 0 | 88 | 0 | 5.5 → 1.9 | 0.81 |
| Pelvic obliquity | 31 | 85 | 31 | 89 | 34 | 1.7 → 1.4 | 0.75 |
| Pelvic rotation | 92 | 100 | 5 | 30 | 2 | 2.9 → 1.8 | 0.79 |
| Hip flexion | 69 | 100 | 0 | 34 | 0 | 6.0 → 2.7 | 0.98 |
| Hip adduction | 18 | 100 | 5 | 77 | 6 | 2.9 → 1.8 | 0.78 |
| Hip rotation | 59 | 100 | 0 | 0 | 0 | 7.4 → 3.8 | 0.64 |
| Knee flexion | 91 | 100 | 21 | 50 | 10 | 2.9 → 1.6 | 0.94 |
| Knee varus | 56 | 100 | 19 | 59 | 14 | 3.7 → 2.0 | 0.68 |
| Foot progression | 0 | 88 | 0 | 84 | 49 | 2.9 → 5.0 | 0.21 |
| Ankle dorsiflexion | 63 | 94 | 0 | 63 | 25 | 2.3 → 1.9 | 0.77 |
| Ankle inversion | 8 | 85 | 0 | 69 | 28 | 4.9 → 5.2 | 0.23 |
| Ankle rotation | 3 | 81 | 0 | 0 | 0 | 6.1 → 5.1 | 0.67 |

*Values are % of the gait cycle equivalent. "r of individual changes" is the cycle-mean correlation of ΔML with ΔMB across participants.*

**Findings**

1. **The static offset cancels in change scores, so H9 is supported.**
   - At ±2°, agreement on change is far better than on absolute values. Pelvic tilt goes from 0 to 88% of the cycle, foot progression 0 to 84%, ankle dorsiflexion 0 to 63%, hip adduction 5 to 77%, and hip flexion 0 to 34%.
   - The between-person SD of the ML−MB difference roughly halves for the pelvis, hip and knee (e.g. hip flexion 6.0° → 2.7°).
   - This follows directly from T1: most of the disagreement is a fixed per-person offset.
2. **Where agreement on change still fails, it is in specific phases, each with a known cause.**
   - **Hip flexion around 40–60% GC:** ML shows a larger increase in peak extension (λ_w 1.39, T2).
   - **Knee flexion in swing (60–90%) and ankle at push-off (55–70%):** the ML–MB timing shift grows with speed (T3), so a timing difference becomes a difference in change.
   - **Foot progression, ankle inversion and ankle rotation around toe-off (60–70%):** MB's speed-dependent spike (T2) drives a very wide CI.
3. **Equivalent mean change ≠ agreement on individuals.**
   - Hip rotation and ankle rotation are never equivalent at ±2° (individual-change SD of differences 3.8° and 5.1°).
   - They "pass" at ±MDC only because neither system changes much.
   - The correlation of individual changes is 0.94–0.98 for hip and knee flexion, but 0.21–0.23 for foot progression and ankle inversion.
4. **Practical message:**
   - For sagittal and pelvic within-person designs, ML and MB agree on change much better than on absolute values. Remaining differences are concentrated in timing-sensitive phases, so aligning events (common force-plate events) should improve agreement further.
   - The equivalence bound for change must be set against the size of change that matters, not the between-session MDC.
   - Out of plane (hip and ankle rotation, ankle inversion), ML and MB do not agree on individual change.
