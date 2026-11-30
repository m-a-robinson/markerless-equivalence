"""Suggest whole trials to remove (UOB) and count the L and R gait cycles that remain.

Rule: if any stride of a trial is an outlier in any variable (L, R or pelvis), the whole trial is removed - all its
L, R and pelvis strides in every variable.  Exact duplicate strides are dropped (copies, not outliers).  The WU trial
that was copied into UOB (P013) is removed as well.

Three outlier definitions, lenient to strict (from the stride checks of run_qc.py, uob/results/qc_issues.csv):
    gross        RMSD > 15 deg from the participant median in any variable, an angle jump > 10 deg/%, or the same
                 stride flagged in >= 3 variables (any severity)
    major        any 'major' stride flag: RMSD > 8 deg, angle jump, or >= 3 variables
    strict       any stride flag, also 'minor' (robust z > 4 and RMSD > 3 deg)

Trial membership comes from the trial labels in the raw text export (rawtext.py, trials.real_trial_map).  Run run_qc.py --conds UOB --out uob first.
Usage: python3 trial_removal.py
Writes uob/results/trial_map.csv, trials_to_remove.csv, cycles_remaining.csv and uob/figures/cycles_remaining.jpg
"""
from __future__ import annotations

import csv
from collections import defaultdict

import matplotlib
import numpy as np

matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import s3common as c  # noqa: E402
import rawtext as rt  # noqa: E402
import trials as T  # noqa: E402

COND = 'UOB'
OUT = c.HERE / 'uob'
MIN_CYCLES = 10
SIDE_OF = {'L': 'L', 'R': 'R', '-': 'P'}
TIERS = ('gross', 'major', 'strict')


def load_flags():
    """(subject, side L/R/P, stride0) -> list of (level, text)."""
    flags = defaultdict(list)
    copied = defaultdict(set)
    for r in csv.DictReader(open(OUT / 'results' / 'qc_issues.csv')):
        if r['check'] == 'stride' and r['stride']:
            side = SIDE_OF.get(r['side'], r['side'])
            if 'jump' in r['metric'] or 'files flagged' in r['metric'] or float(r['value']) > 15:
                lvl = 'gross'
            else:
                lvl = 'major' if r['severity'] == 'major' else 'minor'
            what = (r['joint'] if r['joint'] != 'multiple' else 'whole stride') + \
                (f' RMSD {r["value"]}°' if r['metric'].startswith('RMSD') else
                 f' jump {r["value"]}°/%' if 'jump' in r['metric'] else f' ({r["value"]} variables)')
            flags[(r['subject'], side, int(r['stride']) - 1)].append((lvl, what))
        if r['check'] == 'duplicate' and 'across conditions' in r['metric']:
            for part in r['description'].split(';'):
                for tok in part.split('='):
                    tok = tok.strip()
                    if tok.startswith(COND + ' '):
                        _, s, _, t = tok.split()[:4]
                        copied[s].add(int(t) - 1)
    return flags, copied


def main():
    cells, info = c.load()
    files = info['files']
    flags, copied = load_flags()
    subjects = info['subjects'][COND]
    map_rows, remove_rows, count_rows, notes_all = [], [], [], {}

    for subj in subjects:
        tmap, trials, seg, keep, notes = T.real_trial_map(rt.load_subject(subj), files)
        notes_all[subj] = notes
        nexp = {s: cells[(COND, subj, T.side_files(files, s)[0])].strides.shape[1] for s in 'LRP'}
        for s in 'LRP':
            for t in range(nexp[s]):
                map_rows.append(dict(subject=subj, side=s, stride=t + 1,
                                     trial=tmap[s].get(t, ''), duplicate=int(t not in keep[s])))
        # which trials are hit, per level
        hit = {'gross': defaultdict(list), 'major': defaultdict(list), 'minor': defaultdict(list)}
        for (s_, side, t), lst in flags.items():
            if s_ != subj:
                continue
            k = tmap[side].get(t)
            if k is None:
                notes.append(f'flagged {side} stride {t + 1} has no trial')
                continue
            for lvl, what in lst:
                hit[lvl][k].append(f'{side}{t + 1} {what}')
        copied_trials = {tmap['R'].get(t) or tmap['L'].get(t) for t in copied.get(subj, ())} - {None}
        for k in copied_trials:
            hit['gross'][k].append('copied WU trial (identical to WU strides)')
        tiers = {'gross': set(hit['gross'])}
        tiers['major'] = tiers['gross'] | set(hit['major'])
        tiers['strict'] = tiers['major'] | set(hit['minor'])
        for tr in trials:
            k = tr['trial']
            if k in tiers['strict']:
                remove_rows.append(dict(
                    subject=subj, trial=k, trial_label=tr['label'],
                    removed_from_tier='gross' if k in tiers['gross'] else 'major' if k in tiers['major'] else 'strict',
                    L_strides=' '.join(str(t + 1) for t in tr['L']), R_strides=' '.join(str(t + 1) for t in tr['R']),
                    pelvis_strides=' '.join(str(t + 1) for t in tr['P']),
                    n_L=len(tr['L']), n_R=len(tr['R']),
                    reason_gross='; '.join(hit['gross'].get(k, [])),
                    reason_major='; '.join(hit['major'].get(k, [])),
                    reason_minor='; '.join(hit['minor'].get(k, []))))
        nL = sum(len(tr['L']) for tr in trials)
        nR = sum(len(tr['R']) for tr in trials)
        row = dict(subject=subj, n_trials=len(trials), L_exported=nexp['L'], R_exported=nexp['R'],
                   L_unique=nL, R_unique=nR)
        for name, rm in tiers.items():
            row[f'trials_removed_{name}'] = len(rm)
            row[f'L_{name}'] = sum(len(tr['L']) for tr in trials if tr['trial'] not in rm)
            row[f'R_{name}'] = sum(len(tr['R']) for tr in trials if tr['trial'] not in rm)
            row[f'ok_{name}'] = int(min(row[f'L_{name}'], row[f'R_{name}']) >= MIN_CYCLES)
        row['trial_sizes_L/R'] = ' '.join(f'{len(tr["L"])}/{len(tr["R"])}' for tr in trials)
        row['trials_removed_gross_labels'] = ' '.join(tr['label'] for tr in trials if tr['trial'] in tiers['gross'])
        row['notes'] = '; '.join(notes)
        count_rows.append(row)

    for name, rows in (('trial_map.csv', map_rows), ('trials_to_remove.csv', remove_rows),
                       ('cycles_remaining.csv', count_rows)):
        with open(OUT / 'results' / name, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)
    plot(count_rows)
    for name in TIERS:
        bad = [r['subject'] for r in count_rows if not r[f'ok_{name}']]
        print(f'{name:12s} trials removed {sum(r[f"trials_removed_{name}"] for r in count_rows):3d}; '
              f'participants < {MIN_CYCLES} L or R: {", ".join(bad) or "none"}')


def plot(rows):
    LC, RC = c.SIDE_COL['L'], c.SIDE_COL['R']
    tint = {LC: '#f2c4bf', RC: '#bfd2ef'}
    subj = [r['subject'] for r in rows]
    y = np.arange(len(subj))[::-1]
    h = 0.36
    fig, axes = plt.subplots(1, 3, figsize=(15, 9.5), sharey=True)
    fig.subplots_adjust(left=0.06, right=0.985, top=0.86, bottom=0.07, wspace=0.1)
    fig.suptitle('Study 3 UOB - gait cycles remaining after removing every trial that contains an outlier stride',
                 fontsize=11.5, fontweight='bold', y=0.985)
    titles = {'gross': 'A  Gross errors only\n(RMSD > 15°, angle jump, ≥ 3 variables, copied trial)',
              'major': 'B  Any major outlier\n(A + any stride with RMSD > 8° in one variable)',
              'strict': 'C  Any outlier\n(B + minor flags: robust z > 4 and RMSD > 3°)'}
    xmax = max(max(r['L_unique'], r['R_unique']) for r in rows) + 2
    for ax, name in zip(axes, TIERS):
        for off, side, col in ((h / 2, 'L', LC), (-h / 2, 'R', RC)):
            keep = np.array([r[f'{side}_{name}'] for r in rows])
            tot = np.array([r[f'{side}_unique'] for r in rows])
            ax.barh(y + off, tot, height=h * 0.9, color=tint[col], edgecolor='white', linewidth=0.8, zorder=2)
            ax.barh(y + off, keep, height=h * 0.9, color=col, edgecolor='white', linewidth=0.8, zorder=3)
            for yi, k, t in zip(y + off, keep, tot):
                ax.text(t + 0.3, yi, f'{k}' + (f' / {t}' if k != t else ''), va='center', fontsize=6.5,
                        color='#b2182b' if k < MIN_CYCLES else '0.25',
                        fontweight='bold' if k < MIN_CYCLES else 'normal')
        ax.axvline(MIN_CYCLES, color='0.15', lw=1.2, ls='--', zorder=4)
        ax.text(MIN_CYCLES, len(subj) - 0.35, f' {MIN_CYCLES} cycles', fontsize=7.5, va='bottom', color='0.15')
        bad = [r['subject'] for r in rows if not r[f'ok_{name}']]
        nrm = sum(r[f'trials_removed_{name}'] for r in rows)
        ntr = sum(r['n_trials'] for r in rows)
        ax.set_title(titles[name] + f'\n{nrm} of {ntr} trials removed;  {len(bad)} participants < {MIN_CYCLES} L or R',
                     fontsize=8.5, loc='left')
        for yi, r in zip(y, rows):
            if not r[f'ok_{name}']:
                ax.axhspan(yi - 0.5, yi + 0.5, color='#fde0dc', zorder=0, lw=0)
        ax.set_xlim(0, xmax + 4)
        ax.set_xlabel('Gait cycles (unique strides)', fontsize=8.5)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(labelsize=7.5)
        ax.grid(axis='x', color='0.9', lw=0.6, zorder=0)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(subj)
    axes[0].set_ylim(-0.6, len(subj) - 0.1)
    fig.legend(handles=[Patch(color=LC, label='Left cycles kept'), Patch(color=tint[LC], label='Left cycles removed'),
                        Patch(color=RC, label='Right cycles kept'), Patch(color=tint[RC], label='Right cycles removed'),
                        Line2D([0], [0], color='0.15', ls='--', label=f'Minimum {MIN_CYCLES} cycles per side')],
               loc='upper center', ncol=5, fontsize=8, frameon=False, bbox_to_anchor=(0.5, 0.95))
    fig.savefig(OUT / 'figures' / 'cycles_remaining.jpg', dpi=200)
    plt.close(fig)


if __name__ == '__main__':
    main()
