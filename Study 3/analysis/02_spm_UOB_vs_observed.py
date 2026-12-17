#!/usr/bin/env python3
"""Study 3: UOB vs MLMB (or ML, ``--vs ML``) group mean +/- 1 SD with an spm1d paired t-test bar under each panel (before QC).

* participant means from ``results/participant_means_<speed>.npz`` (written by ``01_kinematics_first_view.py``;
  UOB/WU pelvic tilt and obliquity already sign-flipped);
* participants with both UOB and the compared condition for the variable (paired);
* spm1d paired t-test, two-tailed, RFT family-wise control across the gait cycle; alpha Bonferroni-corrected for the
  12 variables (0.05/12), as in the Study 2 equivalence paper; ``--alpha 0.05`` for the uncorrected test;
* black bar under the panel where |t| exceeds the critical threshold.

Outputs: ``figures/spm_UOB_vs_<vs>_<side>_<speed>.jpg`` and ``results/spm_UOB_vs_<vs>_<speed>.csv``
(per variable and side: n, t*, % of cycle significant, significant intervals, cluster p-values).

Usage:  python3 02_spm_UOB_vs_observed.py [--vs MLMB|ML] [--speed NP] [--alpha 0.0041667]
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
A, B = 'UOB', 'MLMB'
COL = {'UOB': '#257de0', 'MLMB': '#b3261e', 'ML': '#f47230'}
LS = {'UOB': '-', 'MLMB': (0, (4, 1.5)), 'ML': (0, (4, 1.5))}
LABEL = {'UOB': 'UOB (unobserved)', 'MLMB': 'MLMB (observed, markers on)', 'ML': 'ML (observed)'}
PANELS = ['PEX', 'PEY', 'PEZ', 'HX', 'HY', 'HZ', 'KX', 'KY', 'KZ', 'AX', 'AY', 'FP']
YLIM = [(-10, 30), (-15, 15), (-30, 30), (-30, 60), (-30, 30), (-30, 30), (-10, 70), (-30, 30), (-30, 30),
        (-30, 30), (-30, 30), (-30, 30)]


def runs(mask):
    """[(start, end)] node indices of consecutive True runs."""
    out, start = [], None
    for i, v in enumerate(list(mask) + [False]):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i - 1)); start = None
    return out


def paired(z, f):
    subs = sorted({k.split('__')[1] for k in z.files if k.startswith(f'{A}__') and k.endswith(f'__{f}')}
                  & {k.split('__')[1] for k in z.files if k.startswith(f'{B}__') and k.endswith(f'__{f}')})
    return (np.array([z[f'{A}__{s}__{f}'] for s in subs]), np.array([z[f'{B}__{s}__{f}'] for s in subs]), subs)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--speed', default='NP')
    ap.add_argument('--vs', default='MLMB', choices=['MLMB', 'ML'], help='observed condition compared with UOB')
    ap.add_argument('--alpha', type=float, default=0.05 / 12, help='default 0.05/12 (Bonferroni, 12 variables)')
    args = ap.parse_args()
    global B
    B = args.vs
    z = np.load(RES / f'participant_means_{args.speed}.npz')
    x = np.arange(101)
    rows = []
    alpha_txt = f'{args.alpha:.4f}' + (' (0.05/12)' if abs(args.alpha - 0.05 / 12) < 1e-9 else '')

    for side in 'RL':
        fig = plt.figure(figsize=(6.6, 8.2))
        outer = fig.add_gridspec(4, 3, hspace=0.42, wspace=0.3, left=0.1, right=0.975, top=0.895, bottom=0.06)
        for k, p in enumerate(PANELS):
            f = p if p.startswith('PE') else side + p
            a, b, subs = paired(z, f)
            spm = spm1d.stats.ttest_paired(b, a).inference(args.alpha, two_tailed=True, interp=True)
            sig = np.abs(np.asarray(spm.z)) > spm.zstar
            iv = runs(sig)
            clusters = '; '.join(f'{c.endpoints[0]:.0f}-{c.endpoints[1]:.0f}% p={c.P:.2g}' for c in spm.clusters) \
                if spm.h0reject else ''
            if side == 'R' or not p.startswith('PE'):
                rows.append(dict(variable=S.title(f), file=f, n=len(subs), alpha=round(args.alpha, 5),
                                 t_star=round(float(spm.zstar), 3), pct_cycle_significant=round(100 * sig.mean(), 1),
                                 significant_intervals='; '.join(f'{s}-{e}' for s, e in iv),
                                 clusters=clusters,
                                 max_abs_mean_diff_vs_minus_UOB=round(float(np.abs((b - a).mean(0)).max()), 2)))

            r, c = divmod(k, 3)
            inner = outer[r, c].subgridspec(2, 1, height_ratios=[10, 0.7], hspace=0.12)
            ax, axb = fig.add_subplot(inner[0]), fig.add_subplot(inner[1])
            for cond, d in ((A, a), (B, b)):
                m, sd = d.mean(0), d.std(0, ddof=1)
                ax.fill_between(x, m - sd, m + sd, color=COL[cond], alpha=0.15, lw=0)
                ax.plot(x, m, color=COL[cond], lw=1.8, ls=LS[cond])
            ax.axhline(0, color='0.6', lw=0.6, zorder=0)
            ax.set_title(S.TITLES[p], fontsize=7, fontweight='bold', pad=4)
            ax.set_xlim(0, 100); ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.set_ylim(*YLIM[k])
            ax.tick_params(labelsize=6.5, labelbottom=False)
            for sp in ('top', 'right'):
                ax.spines[sp].set_visible(False)
            if c == 0:
                ax.set_ylabel('Angle (°)', fontsize=7)
            axb.set_ylim(0, 1); axb.set_yticks([])
            for s0, e0 in iv:
                axb.axvspan(max(s0 - 0.5, 0), min(e0 + 0.5, 100), color='k', lw=0)
            for sp in ('top', 'right', 'left'):
                axb.spines[sp].set_visible(False)
            axb.set_xlim(0, 100); axb.set_xticks([0, 20, 40, 60, 80, 100])
            axb.tick_params(labelsize=6.5, length=2)
            if r == 3:
                axb.set_xlabel('Gait Cycle (%)', fontsize=7)
            if c == 0:
                axb.set_ylabel('SPM', fontsize=6.5, rotation=0, ha='right', va='center')

        n = sorted({rw['n'] for rw in rows})
        fig.legend(handles=[Line2D([0], [0], color=COL[c], lw=1.8, ls=LS[c], label=LABEL[c]) for c in (A, B)]
                   + [Line2D([0], [0], color='k', lw=5, label='SPM paired t-test, p < α')],
                   loc='upper center', ncol=3, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 0.99),
                   handlelength=2.6)
        fig.text(0.5, 0.935, f'Group mean ± 1 SD; paired n = {"/".join(map(str, n))}; {B} speed block {args.speed}; '
                 f'α = {alpha_txt}; {"right" if side == "R" else "left"} side; before QC',
                 ha='center', fontsize=6.5, color='0.3')
        out = FIG / f'spm_UOB_vs_{B}_{side}_{args.speed}.jpg'
        fig.savefig(out, dpi=300); plt.close(fig)
        print('wrote', out)

    with open(RES / f'spm_UOB_vs_{B}_{args.speed}.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for rw in rows:
        print(f"{rw['variable']:24s} n={rw['n']} t*={rw['t_star']:.2f} sig={rw['pct_cycle_significant']:5.1f}%  "
              f"{rw['significant_intervals']}")


if __name__ == '__main__':
    main()
