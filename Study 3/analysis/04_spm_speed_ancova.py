#!/usr/bin/env python3
"""Study 3: UOB vs observed (MLMB or ML) kinematics, adjusted for walking speed (paired SPM ANCOVA).

Why not ``spm1d.stats.ancova``?  In spm1d 0.5 ``ancova`` is a one-way *between-groups* ANCOVA (independent groups),
and the 0.5 formula interface refuses covariates when ``subject=`` is given.  UOB and MLMB/ML are the same people, so
the paired form is used.  With two conditions the within-subject ANCOVA is a regression of each participant's
difference curve on their speed difference:

    d_i(q) = observed_i(q) - UOB_i(q) = b0(q) + b1(q) * dv_i + e_i(q),     dv_i = speed_obs_i - speed_UOB_i

* b0(q) is the condition effect at equal speed (dv = 0): the speed-adjusted observed - unobserved difference;
* b1(q) is the change in the difference per m/s of speed difference.
Both are tested with ``spm1d.stats.glm`` (t contrasts [1, 0] and [0, 1]), two-tailed, RFT over the gait cycle, alpha
0.05/12 as in the Study 2 paper.  Without the covariate (b1 = 0) b0 is the ordinary paired t-test, which is drawn too.
Works in spm1d 0.4.x (``glm(Y, X, c)``).

Speed is the participant mean step speed from ``03_walking_speed.py`` (``results/speed_by_participant_wide.csv``);
the observed block is ``--speed`` (default NP) for both the kinematics and the speed.

Outputs: ``figures/spm_ancova_UOB_vs_<vs>_<side>_<speed>.jpg`` and ``results/spm_ancova_UOB_vs_<vs>_<speed>.csv``.

Usage:  python3 04_spm_speed_ancova.py [--vs MLMB|ML] [--speed NP]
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
A = 'UOB'
COL = {'UOB': '#257de0', 'MLMB': '#b3261e', 'ML': '#f47230'}
LABEL = {'UOB': 'UOB (unobserved)', 'MLMB': 'MLMB (observed, markers on)', 'ML': 'ML (observed)'}
PANELS = ['PEX', 'PEY', 'PEZ', 'HX', 'HY', 'HZ', 'KX', 'KY', 'KZ', 'AX', 'AY', 'FP']
YLIM = [(-10, 30), (-15, 15), (-30, 30), (-30, 60), (-30, 30), (-30, 30), (-10, 70), (-30, 30), (-30, 30),
        (-30, 30), (-30, 30), (-30, 30)]
BARS = [('t', 'Paired t', 'k'), ('adj', 'Speed-adj.', '#6a4ce2')]


def runs(mask):
    out, start = [], None
    for i, v in enumerate(list(mask) + [False]):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i - 1)); start = None
    return out


def spm_glm(d, X, c, alpha):
    t = spm1d.stats.glm(d, X, np.asarray(c, float)).inference(alpha, two_tailed=True)
    return np.abs(np.asarray(t.z)) > t.zstar, float(t.zstar)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--vs', default='MLMB', choices=['MLMB', 'ML'])
    ap.add_argument('--speed', default='NP')
    ap.add_argument('--alpha', type=float, default=0.05 / 12)
    args = ap.parse_args()
    B = args.vs
    z = np.load(RES / f'participant_means_{args.speed}.npz')
    spd = {r['subject']: r for r in csv.DictReader(open(RES / 'speed_by_participant_wide.csv'))}
    col_obs = f'{B}_{args.speed}'
    x = np.arange(101)
    rows = []

    for side in 'RL':
        fig = plt.figure(figsize=(6.6, 8.8))
        outer = fig.add_gridspec(4, 3, hspace=0.42, wspace=0.3, left=0.12, right=0.975, top=0.9, bottom=0.055)
        for k, p in enumerate(PANELS):
            f = p if p.startswith('PE') else side + p
            subs = sorted(s for s in spd if f'{A}__{s}__{f}' in z.files and f'{B}__{s}__{f}' in z.files
                          and spd[s]['UOB'] and spd[s][col_obs])
            a = np.array([z[f'{A}__{s}__{f}'] for s in subs])
            b = np.array([z[f'{B}__{s}__{f}'] for s in subs])
            dv = np.array([float(spd[s][col_obs]) - float(spd[s]['UOB']) for s in subs])
            d = b - a
            X1, X2 = np.ones((len(d), 1)), np.c_[np.ones(len(d)), dv]
            sig = {}
            sig['t'], zt = spm_glm(d, X1, [1], args.alpha)
            sig['adj'], za = spm_glm(d, X2, [1, 0], args.alpha)
            sig['slope'], zs = spm_glm(d, X2, [0, 1], args.alpha)
            beta = np.linalg.lstsq(X2, d, rcond=None)[0]           # (2, 101): b0 (adjusted diff), b1 (deg per m/s)
            if side == 'R' or not p.startswith('PE'):
                rows.append(dict(
                    variable=S.title(f), file=f, n=len(subs), mean_dv=round(dv.mean(), 3),
                    pct_sig_paired_t=round(100 * sig['t'].mean(), 1),
                    pct_sig_speed_adjusted=round(100 * sig['adj'].mean(), 1),
                    pct_sig_speed_slope=round(100 * sig['slope'].mean(), 1),
                    intervals_paired_t='; '.join(f'{s}-{e}' for s, e in runs(sig['t'])),
                    intervals_speed_adjusted='; '.join(f'{s}-{e}' for s, e in runs(sig['adj'])),
                    intervals_speed_slope='; '.join(f'{s}-{e}' for s, e in runs(sig['slope'])),
                    max_abs_mean_diff=round(float(np.abs(d.mean(0)).max()), 2),
                    max_abs_adjusted_diff=round(float(np.abs(beta[0]).max()), 2),
                    t_star_paired=round(zt, 3), t_star_adjusted=round(za, 3)))

            r, c = divmod(k, 3)
            inner = outer[r, c].subgridspec(3, 1, height_ratios=[10, 0.7, 0.7], hspace=0.12)
            ax = fig.add_subplot(inner[0])
            for cond, yy, ls in ((A, a, '-'), (B, b, (0, (4, 1.5)))):
                m, sd = yy.mean(0), yy.std(0, ddof=1)
                ax.fill_between(x, m - sd, m + sd, color=COL[cond], alpha=0.15, lw=0)
                ax.plot(x, m, color=COL[cond], lw=1.8, ls=ls)
            ax.axhline(0, color='0.6', lw=0.6, zorder=0)
            ax.set_title(S.TITLES[p], fontsize=7, fontweight='bold', pad=4)
            ax.set_xlim(0, 100); ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.set_ylim(*YLIM[k])
            ax.tick_params(labelsize=6.5, labelbottom=False)
            for sp in ('top', 'right'):
                ax.spines[sp].set_visible(False)
            if c == 0:
                ax.set_ylabel('Angle (°)', fontsize=7)
            for j, (key, lab, colr) in enumerate(BARS):
                axb = fig.add_subplot(inner[1 + j])
                axb.set_ylim(0, 1); axb.set_yticks([]); axb.set_xlim(0, 100)
                for s0, e0 in runs(sig[key]):
                    axb.axvspan(max(s0 - 0.5, 0), min(e0 + 0.5, 100), color=colr, lw=0)
                for sp in ('top', 'right', 'left'):
                    axb.spines[sp].set_visible(False)
                last = j == len(BARS) - 1
                axb.set_xticks([0, 20, 40, 60, 80, 100])
                axb.tick_params(labelsize=6.5, length=2 if last else 0, labelbottom=last)
                if not last:
                    axb.spines['bottom'].set_visible(False)
                if c == 0:
                    axb.set_ylabel(lab, fontsize=5.8, rotation=0, ha='right', va='center')
                if last and r == 3:
                    axb.set_xlabel('Gait Cycle (%)', fontsize=7)

        ns = sorted({rw['n'] for rw in rows})
        fig.legend(handles=[Line2D([0], [0], color=COL[A], lw=1.8, label=LABEL[A]),
                            Line2D([0], [0], color=COL[B], lw=1.8, ls=(0, (4, 1.5)), label=LABEL[B]),
                            Line2D([0], [0], color='k', lw=5, label='Paired t-test'),
                            Line2D([0], [0], color=BARS[1][2], lw=5, label='Speed-adjusted (paired ANCOVA)')],
                   loc='upper center', ncol=2, frameon=False, fontsize=6.5, bbox_to_anchor=(0.5, 0.995),
                   handlelength=2.6)
        fig.text(0.5, 0.932, f'Group mean ± 1 SD; paired n = {"/".join(map(str, ns))}; {B} block {args.speed}; '
                 f'bars: p < {args.alpha:.4f} (0.05/12); {"right" if side == "R" else "left"} side; before QC',
                 ha='center', fontsize=6.3, color='0.3')
        out = FIG / f'spm_ancova_UOB_vs_{B}_{side}_{args.speed}.jpg'
        fig.savefig(out, dpi=300); plt.close(fig)
        print('wrote', out)

    with open(RES / f'spm_ancova_UOB_vs_{B}_{args.speed}.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    print(f"{'variable':24s} n   dv    %t   %adj  %slope  adjusted intervals")
    for rw in rows:
        print(f"{rw['variable']:24s} {rw['n']}  {rw['mean_dv']:+.2f} {rw['pct_sig_paired_t']:5.1f} "
              f"{rw['pct_sig_speed_adjusted']:5.1f} {rw['pct_sig_speed_slope']:5.1f}   {rw['intervals_speed_adjusted']}")


if __name__ == '__main__':
    main()
