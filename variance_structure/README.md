# Variance-structure analyses (ML vs MB)

Preliminary analyses supporting the draft study outline in [`STUDY_OUTLINE.md`](STUDY_OUTLINE.md).

```bash
pip install numpy scipy pandas matplotlib spm1d
python variance_structure.py      # ~5 min; writes results/ and figures/
```

* `load_data.py` reads `../stydy2data_20260226_withMDC.mat` into arrays (subject × variable × 101 × stride) for the 12 right-side variables, in manuscript order.
* `variance_structure.py` runs everything twice: `primary_clean` (flagged strides removed; by default the exclusions are read from the shared `../python_analysis/outlier_selection.csv`, so this analysis uses exactly the same trials as the ML-vs-MB equivalence and LoA analyses; the applied exclusions are logged in `results/gross_error_log.csv`; `--exclusions detect` re-derives them with the fixed gross-error rule instead) and `sensitivity_all` (all data, as in the Chapter 5 equivalence analysis, whose Table 1 it reproduces).

| Output | Content |
|---|---|
| `variance_components_summary.csv` | between-/within-subject SDs, ML:MB ratios, shared vs specific variance, ICCs, bootstrap CIs |
| `temporal_proportionality_test.csv` | permutation test that the ML:MB stride-SD ratio is flat over the gait cycle |
| `fpca_structure.csv` | participation ratio, PC1 share, roughness, kurtosis, Krzanowski subspace similarity |
| `interjoint_coupling.csv` | pooled within-stride correlations between all variable pairs, MB vs ML |
| `difference_variance_decomposition.csv` | Var(ML−MB) split into SD mismatch and decorrelation; equivalence under counterfactuals |
| `event_timing.csv`, `timing_explained_bias.csv`, `registration_sensitivity.csv` | relative ML/MB gait-event timing and its effect |

## Simulation

`simulate_systems.py` measures one simulated ground-truth movement with a direct-kinematics (marker-based) pipeline and an inverse-kinematics (markerless-like) pipeline, then applies the same statistics. See [`SIMULATION.md`](SIMULATION.md).

## Study 3 speed analyses

`study3_speed.py` reads the Study 3 ML/MB text exports (`../Study 3/Text MLMB Dec25`) and step speeds (`../STUDY 3/Text Walking Speed/MLMB`) for five walking speeds with markers left in place. It tests whether ML follows a real within-person change (speed gain) as fully as MB, splits the ML−MB difference into static/speed-dependent/residual parts, and tracks timing shifts and variance components across speeds (~3 min; no spm1d needed). Results and interpretation: [`STUDY3_SPEED.md`](STUDY3_SPEED.md).
`study3_change_equivalence.py` compares equivalence of absolute values with equivalence of within-person change (VF−VS etc.), using the Study 2 spm1d method (needs spm1d 0.4.x); results in `STUDY3_SPEED.md` (T5).
