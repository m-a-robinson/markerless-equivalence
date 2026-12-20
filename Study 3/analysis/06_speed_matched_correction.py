#!/usr/bin/env python3
"""Study 3: speed-matched observed curves, then paired SPM against unobserved gait (UOB).

For each participant, observed condition (ML or MLMB), variable and gait-cycle node q, the participant's own
relationship between joint angle and walking speed is fitted across their six observed speed blocks
(VS, S, N, NP, F, VF; block mean curve vs block mean step speed):

    y_b(q) = a(q) + c(q) * v_b            (``--degree 2`` adds a quadratic term)

and evaluated at the participant's own UOB speed, giving a **speed-matched observed curve** - what the observed
condition would look like at the speed the participant walked unobserved.  UOB vs speed-matched is then tested with
an spm1d paired t-test (two-tailed, alpha 0.05/12, as in the Study 2 paper), next to the unadjusted UOB vs NP test.

Checks written to the CSV:
* extrapolation: how many participants' UOB speed lies outside the range of their own block speeds;
* leave-NP-out validation: the NP curve predicted from the other five blocks at the NP speed vs the measured NP
  curve (RMSE per participant, median over participants) - how well the speed model predicts a held-out block.

Limitation: the speed model's own uncertainty is not carried into the SPM test (the speed-matched curve is treated
as observed data).

Inputs: ``results/participant_means_<block>.npz`` (``01_kinematics_first_view.py --speed <block>``) and
``results/speed_by_participant_wide.csv`` (``03_walking_speed.py``).
Outputs: ``figures/spm_speedmatched_UOB_vs_<cond>_<side>.jpg``, ``results/spm_speedmatched_UOB_vs_<cond>.csv``,
``results/speedmatched_curves_<cond>.npz``.

Usage:  python3 06_speed_matched_correction.py [--vs MLMB|ML] [--degree 1|2]
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import spm1d
from matplotlib.lines import Line2D

import s3data as S

HERE = Path(__file__).resolve().parent
FIG, RES = HERE / 'figures', HERE / 'results'
BLOCKS = ['VS', 'S', 'N', 'NP', 'F', 'VF']
UOB_COL, PURPLE = '#257de0', '#6a4ce2'
COL = {'MLMB': '#b3261e', 'ML': '#f47230'}
LABEL = {'MLMB': 'MLMB', 'ML': 'ML'}
PANELS = ['PEX', 'PEY', 'PEZ', 'HX', 'HY', 'HZ', 'KX', 'KY', 'KZ', 'AX', 'AY', 'FP']
YLIM = [(-10, 30), (-15, 15), (-30, 30), (-30, 60), (-30, 30), (-30, 30), (-10, 70), (-30, 30), (-30, 30),
        (-30, 30), (-30, 30), (-30, 30)]


def runs(mask):
    out, start = [], None
    for i, v in enumerate(list(mask) + [False]):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i - 1)); start = None
    return out


def predict(v, Y, v0, degree):
    """Fit Y (blocks x 101) on speeds v (blocks,) per node; return the curve at speed v0."""
    coef = np.polyfit(v, Y, degree)                 # (degree+1, 101)
    return np.array([np.polyval(coef[:, q], v0) for q in range(Y.shape[1])])


def paired_spm(b, a, alpha):
    t = spm1d.stats.ttest_paired(b, a).inference(alpha, two_tailed=True, interp=True)
    return np.abs(np.asarray(t.z)) > t.zstar, float(t.zstar)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--vs', default='MLMB', choices=['MLMB', 'ML'])
    ap.add_argument('--degree', type=int, default=1, choices=[1, 2])
    ap.add_argument('--alpha', type=float, default=0.05 / 12)
    args = ap.parse_args()
    B, deg = args.vs, args.degree
    tag = f'{B}' + ('' if deg == 1 else '_quad')
    Z = {b: np.load(RES / f'participant_means_{b}.npz') for b in BLOCKS}
    spd = {r['subject']: r for r in csv.DictReader(open(RES / 'speed_by_participant_wide.csv'))}

    subs = sorted(s for s in spd if spd[s]['UOB'] and all(spd[s][f'{B}_{b}'] for b in BLOCKS)
                  and all(f'{B}__{s}__{f}' in Z[b].files for b in BLOCKS for f in S.FILES)
                  and all(f'UOB__{s}__{f}' in Z['NP'].files for f in S.FILES))
    vb = {s: np.array([float(spd[s][f'{B}_{b}']) for b in BLOCKS]) for s in subs}
    vu = {s: float(spd[s]['UOB']) for s in subs}
    outside = [s for s in subs if not (vb[s].min() <= vu[s] <= vb[s].max())]
    i_np = BLOCKS.index('NP'); keep = [i for i in range(len(BLOCKS)) if i != i_np]
    print(f'{B}: n = {len(subs)}; degree {deg}; UOB speed outside own block range: {outside or "none"}')
    print(f'  mean speed: UOB {np.mean(list(vu.values())):.2f}, NP {np.mean([vb[s][i_np] for s in subs]):.2f} m/s')

    x = np.arange(101)
    rows, store = [], {}
    for side in 'RL':
        fig = plt.figure(figsize=(6.6, 8.8))
        outer = fig.add_gridspec(4, 3, hspace=0.42, wspace=0.3, left=0.12, right=0.975, top=0.872, bottom=0.055)
        for k, p in enumerate(PANELS):
            f = p if p.startswith('PE') else side + p
            uob = np.array([Z['NP'][f'UOB__{s}__{f}'] for s in subs])
            npc = np.array([Z['NP'][f'{B}__{s}__{f}'] for s in subs])
            Yb = {s: np.array([Z[b][f'{B}__{s}__{f}'] for b in BLOCKS]) for s in subs}
            matched = np.array([predict(vb[s], Yb[s], vu[s], deg) for s in subs])
            store[f] = matched
            # leave-NP-out validation
            loo = np.array([predict(vb[s][keep], Yb[s][keep], vb[s][i_np], deg) for s in subs])
            rmse = np.sqrt(((loo - npc) ** 2).mean(1))
            sig_np, _ = paired_spm(npc, uob, args.alpha)
            sig_m, zs = paired_spm(matched, uob, args.alpha)
            if side == 'R' or not p.startswith('PE'):
                rows.append(dict(
                    variable=S.title(f), file=f, n=len(subs), degree=deg,
                    pct_sig_NP=round(100 * sig_np.mean(), 1), pct_sig_speed_matched=round(100 * sig_m.mean(), 1),
                    intervals_NP='; '.join(f'{a}-{b}' for a, b in runs(sig_np)),
                    intervals_speed_matched='; '.join(f'{a}-{b}' for a, b in runs(sig_m)),
                    max_abs_diff_NP=round(float(np.abs((npc - uob).mean(0)).max()), 2),
                    max_abs_diff_speed_matched=round(float(np.abs((matched - uob).mean(0)).max()), 2),
                    rmsd_NP_vs_UOB=round(float(np.sqrt(((npc - uob).mean(0) ** 2).mean())), 2),
                    rmsd_matched_vs_UOB=round(float(np.sqrt(((matched - uob).mean(0) ** 2).mean())), 2),
                    leaveNPout_rmse_median=round(float(np.median(rmse)), 2),
                    leaveNPout_rmse_max=round(float(rmse.max()), 2),
                    t_star=round(zs, 3)))

            r, c = divmod(k, 3)
            inner = outer[r, c].subgridspec(3, 1, height_ratios=[10, 0.7, 0.7], hspace=0.12)
            ax = fig.add_subplot(inner[0])
            for yy, colr, ls, lw, al in ((uob, UOB_COL, '-', 1.8, 0.15), (matched, PURPLE, '-', 1.8, 0.15)):
                m, sd = yy.mean(0), yy.std(0, ddof=1)
                ax.fill_between(x, m - sd, m + sd, color=colr, alpha=al, lw=0)
                ax.plot(x, m, color=colr, lw=lw, ls=ls)
            ax.plot(x, npc.mean(0), color=COL[B], lw=1.1, ls=(0, (3, 1.5)))
            ax.axhline(0, color='0.6', lw=0.6, zorder=0)
            ax.set_title(S.TITLES[p], fontsize=7, fontweight='bold', pad=4)
            ax.set_xlim(0, 100); ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.set_ylim(*YLIM[k])
            ax.tick_params(labelsize=6.5, labelbottom=False)
            for sp in ('top', 'right'):
                ax.spines[sp].set_visible(False)
            if c == 0:
                ax.set_ylabel('Angle (°)', fontsize=7)
            for j, (sig, lab, colr) in enumerate(((sig_np, f'vs {B} NP', 'k'), (sig_m, 'vs matched', PURPLE))):
                axb = fig.add_subplot(inner[1 + j])
                axb.set_ylim(0, 1); axb.set_yticks([]); axb.set_xlim(0, 100)
                for s0, e0 in runs(sig):
                    axb.axvspan(max(s0 - 0.5, 0), min(e0 + 0.5, 100), color=colr, lw=0)
                for sp in ('top', 'right', 'left'):
                    axb.spines[sp].set_visible(False)
                last = j == 1
                axb.set_xticks([0, 20, 40, 60, 80, 100])
                axb.tick_params(labelsize=6.5, length=2 if last else 0, labelbottom=last)
                if not last:
                    axb.spines['bottom'].set_visible(False)
                if c == 0:
                    axb.set_ylabel(lab, fontsize=5.8, rotation=0, ha='right', va='center')
                if last and r == 3:
                    axb.set_xlabel('Gait Cycle (%)', fontsize=7)

        fig.legend(handles=[Line2D([0], [0], color=UOB_COL, lw=1.8, label=f'UOB, unobserved ± 1 SD'),
                            Line2D([0], [0], color=PURPLE, lw=1.8,
                                   label=f'{B} speed-matched to UOB speed ± 1 SD'),
                            Line2D([0], [0], color=COL[B], lw=1.1, ls=(0, (3, 1.5)), label=f'{B} NP (measured)'),
                            Line2D([0], [0], color='k', lw=5, label=f'SPM UOB vs {B} NP'),
                            Line2D([0], [0], color=PURPLE, lw=5, label=f'SPM UOB vs speed-matched {B}')],
                   loc='upper center', ncol=3, frameon=False, fontsize=6.3, bbox_to_anchor=(0.5, 0.997),
                   handlelength=2.4)
        fig.text(0.5, 0.922, f'Speed-matched = each participant\'s {"linear" if deg == 1 else "quadratic"} fit across '
                 f'their 6 speed blocks, evaluated at their UOB speed\nn = {len(subs)}; paired t, '
                 f'p < {args.alpha:.4f} (0.05/12); {"right" if side == "R" else "left"} side; before QC',
                 ha='center', va='center', fontsize=6.3, color='0.3', linespacing=1.4)
        out = FIG / f'spm_speedmatched_UOB_vs_{tag}_{side}.jpg'
        fig.savefig(out, dpi=300); plt.close(fig)
        print('  wrote', out)

    np.savez_compressed(RES / f'speedmatched_curves_{tag}.npz', subjects=np.array(subs),
                        **{f: v for f, v in store.items()})
    with open(RES / f'spm_speedmatched_UOB_vs_{tag}.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"  {'variable':24s} %sig NP -> matched   RMSD NP -> matched   leave-NP-out RMSE (median/max)")
    for r in rows:
        print(f"  {r['variable']:24s} {r['pct_sig_NP']:5.1f} -> {r['pct_sig_speed_matched']:5.1f}     "
              f"{r['rmsd_NP_vs_UOB']:4.2f} -> {r['rmsd_matched_vs_UOB']:4.2f}         "
              f"{r['leaveNPout_rmse_median']:.2f} / {r['leaveNPout_rmse_max']:.2f}   {r['intervals_speed_matched']}")


if __name__ == '__main__':
    main()
