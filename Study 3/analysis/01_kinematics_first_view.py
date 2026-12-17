#!/usr/bin/env python3
"""Study 3 first view of the gait kinematics in the four conditions, before quality control.

Conditions (see ``s3data.py``)
    UOB   unobserved gait                    WU    unobserved warm-up
    ML    observed, markerless only          MLMB  observed, markerless with markers on (markerless model)
ML and MLMB use the speed block given by ``--speed`` (default NP, the preferred-pace walk).
The marker-based model of the MLMB trials (MB) is summarised too, as the Study 2 reference.

Processing (deliberately minimal - this is not the QC):
* the V3D mean / SD columns are dropped; only stride columns are used;
* UOB/WU pelvis tilt and obliquity are multiplied by -1 (``s3data.SIGN_FLIP``) to match the ML/MLMB convention;
* exact duplicate strides (export artefacts) are dropped; strides with any NaN are dropped;
* participant mean = mean of that participant's strides; group mean +/- SD = across participant means (N - 1);
* the comparison figure and the table use only participants present in all four conditions.

Outputs (``figures/`` and ``results/`` beside this script)
    stride_inventory.csv               strides exported / unique / used, per condition x participant x file
    file_checks.csv                    files whose V3D mean does not reproduce the exported strides, NaN strides
    participant_means_<speed>.npz      participant mean curves, every condition and file
    kinematics_summary_<speed>.csv     per variable x condition: group mean +/- SD of cycle mean, min, max, ROM,
                                       and the difference to UOB (group-mean RMSD, max |diff|, median participant RMSD)
    means_sd_R_<speed>.jpg / _L_       group mean +/- 1 SD, 4 conditions, paper layout (4 x 3)
    means_sd_MLMB_ML_vs_MB_<speed>.jpg ML vs MB in the MLMB trials (the Study 2 figure, for reference)

Usage:  python3 01_kinematics_first_view.py [--speed NP]
"""
from __future__ import annotations

import argparse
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
MAIN = ['UOB', 'WU', 'ML', 'MLMB']
ALL = MAIN + ['MLMB-MB']
# cool hues = unobserved, warm hues = observed (palette checked with the dataviz validator, all pairs pass CVD);
# line style is the secondary encoding.  MB is only plotted against MLMB (red vs blue, as in the Study 2 figure).
COL = {'UOB': '#257de0', 'WU': '#00b894', 'ML': '#f47230', 'MLMB': '#b3261e', 'MLMB-MB': '#257de0'}
LS = {'UOB': '-', 'WU': (0, (1.2, 1.2)), 'ML': '-', 'MLMB': (0, (4, 1.5)), 'MLMB-MB': '-'}
SHORT = {'UOB': 'UOB (unobserved)', 'WU': 'WU (unobserved warm-up)', 'ML': 'ML (observed)',
         'MLMB': 'MLMB (observed, markers on)', 'MLMB-MB': 'Marker-based'}

# paper panel order (python_analysis/common.py ANALYSED) and its y-limits
PANELS = ['PEX', 'PEY', 'PEZ', 'HX', 'HY', 'HZ', 'KX', 'KY', 'KZ', 'AX', 'AY', 'FP']
YLIM = [(-10, 30), (-15, 15), (-30, 30), (-30, 60), (-30, 30), (-30, 30), (-10, 70), (-30, 30), (-30, 30),
        (-30, 30), (-30, 30), (-30, 30)]


def panel_file(p, side):
    return p if p.startswith('PE') else side + p


def load_all(speed):
    """means[cond][subject][file] -> 101 curve; inventory rows; check rows."""
    means, inv, checks = {c: {} for c in ALL}, [], []
    for c in ALL:
        for subj in S.participants(c):
            means[c][subj] = {}
            for f in S.FILES:
                p = S.path(c, subj, f, speed)
                if not p.exists():
                    checks.append(dict(cond=c, subject=subj, file=f, issue='file missing', value=''))
                    continue
                cv = S.read_file(p)
                st = cv.strides * S.sign(c, f)        # UOB/WU pelvis tilt and obliquity flipped (see s3data.SIGN_FLIP)
                dup = S.duplicate_mask(st)
                nan = np.isnan(st).any(0)
                use = ~dup & ~nan
                inv.append(dict(cond=c, speed=speed if c.startswith('MLMB') or c == 'ML' else '', subject=subj,
                                file=f, exported=st.shape[1], duplicates=int(dup.sum()), nan_strides=int(nan.sum()),
                                used=int(use.sum())))
                if cv.mean_mismatch > 0.01:
                    checks.append(dict(cond=c, subject=subj, file=f, issue='V3D mean column != mean of exported strides',
                                       value=f'{cv.mean_mismatch:.2f} deg'))
                if nan.any():
                    checks.append(dict(cond=c, subject=subj, file=f, issue='strides containing NaN', value=int(nan.sum())))
                if use.any():
                    means[c][subj][f] = st[:, use].mean(1)
    return means, inv, checks


def stack(means, cond, f, subjects):
    return np.array([means[cond][s][f] for s in subjects if f in means[cond].get(s, {})])


def write_csv(path, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)


def figure(means, subjects, conds, side, out, title_note):
    x = np.arange(101)
    fig, axes = plt.subplots(4, 3, figsize=(6.6, 7.4))
    fig.subplots_adjust(left=0.1, right=0.975, top=0.885, bottom=0.065, hspace=0.45, wspace=0.3)
    for k, (ax, p) in enumerate(zip(axes.ravel(), PANELS)):
        f = panel_file(p, side)
        for c in conds:
            a = stack(means, c, f, subjects)
            m, sd = a.mean(0), a.std(0, ddof=1)
            ax.fill_between(x, m - sd, m + sd, color=COL[c], alpha=0.12, lw=0)
            ax.plot(x, m, color=COL[c], lw=1.6, ls=LS[c])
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
    handles = [Line2D([0], [0], color=COL[c], lw=1.8, ls=LS[c], label=SHORT[c]) for c in conds]
    fig.legend(handles=handles, loc='upper center', ncol=min(len(conds), 4), frameon=False, fontsize=6.5,
               bbox_to_anchor=(0.5, 0.985), handlelength=2.6)
    fig.text(0.5, 0.925, title_note, ha='center', fontsize=6.5, color='0.3')
    fig.savefig(out, dpi=300)
    plt.close(fig)


def summary_rows(means, subjects, speed):
    rows = []
    for f in S.FILES:
        ref = stack(means, 'UOB', f, subjects)
        for c in ALL:
            a = stack(means, c, f, subjects)
            if not len(a):
                continue
            g = a.mean(0)
            r = dict(variable=S.title(f), file=f, condition=c, speed=speed if c not in ('UOB', 'WU') else '', n=len(a))
            for name, v in (('cycle_mean', a.mean(1)), ('min', a.min(1)), ('max', a.max(1)),
                            ('ROM', a.max(1) - a.min(1))):
                r[f'{name}_mean'] = round(float(v.mean()), 2)
                r[f'{name}_sd'] = round(float(v.std(ddof=1)), 2)
            if c != 'UOB':
                d = g - ref.mean(0)
                r['groupmean_RMSD_vs_UOB'] = round(float(np.sqrt((d ** 2).mean())), 2)
                r['groupmean_max_absdiff_vs_UOB'] = round(float(np.abs(d).max()), 2)
                r['at_%cycle'] = int(np.abs(d).argmax())
                pr = np.sqrt(((a - ref) ** 2).mean(1)) if len(a) == len(ref) else np.array([np.nan])
                r['participant_RMSD_vs_UOB_median'] = round(float(np.median(pr)), 2)
                q1, q3 = np.percentile(pr, [25, 75])
                r['participant_RMSD_vs_UOB_IQR'] = f'{q1:.1f}-{q3:.1f}'
            else:
                for k in ('groupmean_RMSD_vs_UOB', 'groupmean_max_absdiff_vs_UOB', 'at_%cycle',
                          'participant_RMSD_vs_UOB_median', 'participant_RMSD_vs_UOB_IQR'):
                    r[k] = ''
            rows.append(r)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--speed', default='NP', choices=S.SPEEDS + ['ALL'])
    args = ap.parse_args()
    FIG.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)
    sp = args.speed

    means, inv, checks = load_all(sp)
    write_csv(RES / f'stride_inventory_{sp}.csv', inv)
    write_csv(RES / f'file_checks_{sp}.csv', checks)
    np.savez_compressed(RES / f'participant_means_{sp}.npz',
                        **{f'{c}__{s}__{f}': v for c in ALL for s, d in means[c].items() for f, v in d.items()})

    # participants with every one of the 23 files in all four main conditions
    common = sorted(set.intersection(*[{s for s, d in means[c].items() if len(d) == len(S.FILES)} for c in MAIN]))
    present = {c: sorted(means[c]) for c in MAIN}
    print('participants per condition:', {c: len(v) for c, v in present.items()})
    print(f'in all four conditions: n = {len(common)}  (missing: '
          + ', '.join(f'{c}: {sorted(set().union(*present.values()) - set(v))}' for c, v in present.items()) + ')')

    note = f'Group mean ± 1 SD of participant means; n = {len(common)} in every condition; ML/MLMB speed block {sp}; before QC'
    for side in 'RL':
        figure(means, common, MAIN, side, FIG / f'means_sd_{side}_{sp}.jpg',
               note + f'; {"right" if side == "R" else "left"} side')
    mb_subj = sorted(s for s in means['MLMB-MB'] if len(means['MLMB-MB'][s]) == len(S.FILES)
                     and len(means['MLMB'].get(s, {})) == len(S.FILES))
    figure(means, mb_subj, ['MLMB', 'MLMB-MB'], 'R', FIG / f'means_sd_MLMB_ML_vs_MB_{sp}.jpg',
           f'MLMB trials, markerless vs marker-based model; n = {len(mb_subj)}; speed block {sp}; right side; before QC')

    rows = summary_rows(means, common, sp)
    write_csv(RES / f'kinematics_summary_{sp}.csv', rows)
    print(f'wrote {len(rows)} summary rows, {len(inv)} inventory rows, {len(checks)} file checks')


if __name__ == '__main__':
    main()
