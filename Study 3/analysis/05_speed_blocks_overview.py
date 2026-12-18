#!/usr/bin/env python3
"""Study 3: visual overview of the kinematics across the observed speed blocks, with unobserved gait as reference.

For ML (observed markerless) and MLMB (observed, markers on; markerless model), one 4 x 3 figure (paper layout) per
side: the group mean curve of each speed block (VS, S, N, NP, F, VF), ordered and shaded light -> dark by the block's
measured group mean walking speed, plus the UOB group mean +/- 1 SD (blue) for comparison.

Participants: those with kinematics in UOB and in all six blocks of the condition (so every line is the same people).
Speeds: participant mean step speed (``results/speed_by_participant_wide.csv`` from ``03_walking_speed.py``),
averaged over the same participants.  Needs ``results/participant_means_<block>.npz`` for every block
(``01_kinematics_first_view.py --speed <block>``).  Before QC.

Outputs: ``figures/speed_blocks_<cond>_<side>.jpg``.
Usage:  python3 05_speed_blocks_overview.py
"""
from __future__ import annotations

import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import s3data as S

HERE = Path(__file__).resolve().parent
FIG, RES = HERE / 'figures', HERE / 'results'
BLOCKS = ['VS', 'S', 'N', 'NP', 'F', 'VF']
BLOCK_NAME = {'VS': 'Very slow', 'S': 'Slow', 'N': 'Normal', 'NP': 'Preferred (NP)', 'F': 'Fast', 'VF': 'Very fast'}
RAMP = {'ML': plt.get_cmap('Oranges'), 'MLMB': plt.get_cmap('Reds')}
UOB_COL = '#257de0'
TITLE = {'ML': 'ML (observed, markerless)', 'MLMB': 'MLMB (observed, markers on; markerless model)'}
PANELS = ['PEX', 'PEY', 'PEZ', 'HX', 'HY', 'HZ', 'KX', 'KY', 'KZ', 'AX', 'AY', 'FP']
YLIM = [(-10, 30), (-15, 15), (-30, 30), (-30, 70), (-30, 30), (-30, 30), (-10, 80), (-30, 30), (-30, 30),
        (-30, 30), (-30, 30), (-30, 30)]


def main():
    Z = {b: np.load(RES / f'participant_means_{b}.npz') for b in BLOCKS}
    spd = {r['subject']: r for r in csv.DictReader(open(RES / 'speed_by_participant_wide.csv'))}
    x = np.arange(101)
    for cond in ('ML', 'MLMB'):
        subs = sorted(s for s in spd
                      if all(f'{cond}__{s}__{f}' in Z[b].files for b in BLOCKS for f in S.FILES)
                      and all(f'UOB__{s}__{f}' in Z['NP'].files for f in S.FILES)
                      and spd[s]['UOB'] and all(spd[s][f'{cond}_{b}'] for b in BLOCKS))
        v = {b: np.mean([float(spd[s][f'{cond}_{b}']) for s in subs]) for b in BLOCKS}
        v_uob = np.mean([float(spd[s]['UOB']) for s in subs])
        order = sorted(BLOCKS, key=v.get)
        shade = dict(zip(order, np.linspace(0.38, 0.95, len(order))))
        for side in 'RL':
            fig, axes = plt.subplots(4, 3, figsize=(6.8, 8.0))
            fig.subplots_adjust(left=0.1, right=0.975, top=0.855, bottom=0.06, hspace=0.45, wspace=0.3)
            for k, (ax, p) in enumerate(zip(axes.ravel(), PANELS)):
                f = p if p.startswith('PE') else side + p
                u = np.array([Z['NP'][f'UOB__{s}__{f}'] for s in subs])
                m, sd = u.mean(0), u.std(0, ddof=1)
                ax.fill_between(x, m - sd, m + sd, color=UOB_COL, alpha=0.15, lw=0, zorder=1)
                for b in order:
                    g = np.array([Z[b][f'{cond}__{s}__{f}'] for s in subs]).mean(0)
                    ax.plot(x, g, color=RAMP[cond](shade[b]), lw=1.3 if b != 'NP' else 1.9, zorder=2,
                            ls='-' if b != 'NP' else (0, (4, 1.2)))
                ax.plot(x, m, color=UOB_COL, lw=1.9, zorder=3)
                ax.axhline(0, color='0.6', lw=0.6, zorder=0)
                ax.set_title(S.TITLES[p], fontsize=7, fontweight='bold', pad=4)
                ax.set_xlim(0, 100); ax.set_xticks([0, 20, 40, 60, 80, 100]); ax.set_ylim(*YLIM[k])
                ax.tick_params(labelsize=6.5)
                for sp in ('top', 'right'):
                    ax.spines[sp].set_visible(False)
                if k % 3 == 0:
                    ax.set_ylabel('Angle (°)', fontsize=7)
                if k >= 9:
                    ax.set_xlabel('Gait Cycle (%)', fontsize=7)
            handles = [Line2D([0], [0], color=UOB_COL, lw=2, label=f'UOB, unobserved ({v_uob:.2f} m/s) ± 1 SD')]
            handles += [Line2D([0], [0], color=RAMP[cond](shade[b]), lw=1.3 if b != 'NP' else 1.9,
                               ls='-' if b != 'NP' else (0, (4, 1.2)), label=f'{BLOCK_NAME[b]} ({v[b]:.2f} m/s)')
                        for b in order]
            fig.legend(handles=handles, loc='upper center', ncol=4, frameon=False, fontsize=6.3,
                       bbox_to_anchor=(0.5, 0.985), handlelength=2.4, columnspacing=1.2)
            fig.text(0.5, 0.895, f'{TITLE[cond]}: group mean per speed block, light → dark = slow → fast; '
                     f'n = {len(subs)}; {"right" if side == "R" else "left"} side; before QC',
                     ha='center', fontsize=6.5, color='0.3')
            out = FIG / f'speed_blocks_{cond}_{side}.jpg'
            fig.savefig(out, dpi=300); plt.close(fig)
            print('wrote', out, f'(n = {len(subs)}; speeds', {b: round(v[b], 2) for b in order}, f'UOB {v_uob:.2f})')


if __name__ == '__main__':
    main()
