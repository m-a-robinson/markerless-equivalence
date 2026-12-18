#!/usr/bin/env python3
"""Study 3 walking speed: is unobserved walking (UOB, WU) as fast as observed walking (ML, MLMB)?

Data: ``STUDY 3/Text Walking Speed/<COND>/Pxxx[/<SPEED>]/speed.txt`` (Visual3D metric export).
Every column is one step speed (m/s): header row 1 = trial path (+ " G2", " G3" ... for later gait cycles of the
trial), row 2 = StepSpeedR / StepSpeedL, then one row per step (a cycle can hold more than one step of a side).

Steps are exported more than once (the same step falls in overlapping cycles, and some cycles are duplicated), so
step speeds are de-duplicated within trial and side (identical value to 5 decimals = the same step).
Participant speed = mean of their unique steps (L and R pooled).

Conditions: UOB, WU; ML and MLMB at the preferred-pace block NP (``--speed``); the other ML/MLMB speed blocks
(VS, S, N, F, VF) are summarised too, to show which instructed speed matches unobserved walking.

Statistics (participants with all four conditions): one-way repeated-measures ANOVA; for each pair, the paired mean
difference with 95 % CI, paired t-test (Holm-corrected over the 6 pairs) and TOST equivalence at +/-0.05 and
+/-0.10 m/s (equivalent when the 90 % CI lies inside the bound).

Outputs (``results/`` and ``figures/`` beside this script):
    speed_steps.csv                    every unique step: condition, block, participant, trial, side, speed
    speed_by_participant.csv           participant x condition (and block): mean, SD, n steps, n trials
    speed_by_participant_wide.csv      one row per participant: UOB, WU, ML_NP, MLMB_NP, ... (m/s)
    speed_summary.csv                  condition: n, mean, SD, min, max
    speed_paired_tests.csv             pairwise differences, t-tests, TOST
    walking_speed.jpg                  paired participant speeds + ML/MLMB speed blocks vs UOB

Usage:  python3 03_walking_speed.py [--speed NP]
"""
from __future__ import annotations

import argparse
import csv
import re
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

HERE = Path(__file__).resolve().parent
REPO = HERE.parent.parent
FIG, RES = HERE / 'figures', HERE / 'results'
CANDIDATES = [REPO / 'STUDY 3' / 'Text Walking Speed', REPO / 'Study 3' / 'Text Walking Speed']
FOLDER = {'UOB': 'UOB', 'WU': 'WU', 'ML': 'OB ML', 'MLMB': 'MLMB'}
BLOCKS = ['VS', 'S', 'NP', 'N', 'F', 'VF']
MAIN = ['UOB', 'WU', 'ML', 'MLMB']
COL = {'UOB': '#257de0', 'WU': '#00b894', 'ML': '#f47230', 'MLMB': '#b3261e'}
LABEL = {'UOB': 'UOB\n(unobserved)', 'WU': 'WU\n(unobs. warm-up)', 'ML': 'ML\n(observed)',
         'MLMB': 'MLMB\n(observed,\nmarkers on)'}


def speed_root() -> Path:
    for c in CANDIDATES:
        if c.is_dir():
            return c
    raise SystemExit('speed folder not found: ' + ' or '.join(map(str, CANDIDATES)))


def trial_id(h: str) -> str:
    s = h.replace('\\', '/').strip()
    s = re.sub(r'\s+G\d+$', '', s)                      # later gait cycles of the same trial
    parts = s.split('/')
    return '/'.join(parts[-2:]).replace('.c3d', '')


def read_speed(p: Path):
    """[(trial, side, speed)] for every unique step in the file."""
    lines = p.read_text(errors='replace').splitlines()
    head, var = lines[0].split('\t'), lines[1].split('\t')
    data = [ln.split('\t') for ln in lines[5:] if ln.strip()]
    seen, out = set(), []
    for j in range(1, len(var)):
        side = var[j].strip()[-1]
        tr = trial_id(head[j]) if j < len(head) else '?'
        for row in data:
            if j < len(row) and row[j].strip():
                v = float(row[j])
                key = (tr, side, row[j].strip())
                if key not in seen:
                    seen.add(key); out.append((tr, side, v))
    return out


def tost(d, bound):
    """90 % CI of the mean of d and whether it lies inside +/-bound; TOST p (max of the two one-sided p)."""
    n, m, se = len(d), d.mean(), d.std(ddof=1) / np.sqrt(len(d))
    t90 = stats.t.ppf(0.95, n - 1)
    lo, hi = m - t90 * se, m + t90 * se
    p = max(stats.t.sf((m + bound) / se, n - 1), stats.t.sf((bound - m) / se, n - 1))
    return lo, hi, p, (lo > -bound) and (hi < bound)


def rm_anova(Y):
    """One-way repeated-measures ANOVA, Y = participants x conditions.  Returns F, df1, df2, p, partial eta^2,
    Greenhouse-Geisser epsilon and GG-corrected p."""
    n, k = Y.shape
    gm = Y.mean()
    ss_c = n * ((Y.mean(0) - gm) ** 2).sum()
    ss_s = k * ((Y.mean(1) - gm) ** 2).sum()
    ss_e = ((Y - gm) ** 2).sum() - ss_c - ss_s
    df1, df2 = k - 1, (k - 1) * (n - 1)
    F = (ss_c / df1) / (ss_e / df2)
    S = np.cov(Y, rowvar=False)
    C = np.eye(k) - 1 / k                                 # double-centred covariance for GG epsilon
    Sc = C @ S @ C
    eps = np.trace(Sc) ** 2 / ((k - 1) * (Sc ** 2).sum())
    return F, df1, df2, stats.f.sf(F, df1, df2), ss_c / (ss_c + ss_e), eps, stats.f.sf(F, df1 * eps, df2 * eps)


def holm(p):
    p = np.asarray(p); o = np.argsort(p); out = np.empty_like(p); run = 0
    for r, i in enumerate(o):
        run = max(run, min(1, p[i] * (len(p) - r))); out[i] = run
    return out


def write_csv(path, rows):
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--speed', default='NP', help='ML/MLMB speed block used as the observed condition')
    args = ap.parse_args()
    FIG.mkdir(exist_ok=True); RES.mkdir(exist_ok=True)
    root = speed_root()

    steps, per = [], {}                                     # per[(cond, block)][subject] -> speeds
    for cond, folder in FOLDER.items():
        for sd in sorted(d for d in (root / folder).iterdir() if d.is_dir()):
            blocks = [None] if cond in ('UOB', 'WU') else BLOCKS
            for b in blocks:
                p = sd / 'speed.txt' if b is None else sd / b / 'speed.txt'
                if not p.exists():
                    continue
                for tr, side, v in read_speed(p):
                    steps.append(dict(condition=cond, block=b or '', subject=sd.name, trial=tr, side=side, speed=v))
                    per.setdefault((cond, b), {}).setdefault(sd.name, []).append((tr, v))
    write_csv(RES / 'speed_steps.csv', steps)

    rows, mean = [], {}
    for (cond, b), d in per.items():
        for s, lst in sorted(d.items()):
            v = np.array([x[1] for x in lst])
            mean[(cond, b, s)] = v.mean()
            rows.append(dict(condition=cond, block=b or '', subject=s, mean_speed=round(v.mean(), 3),
                             sd=round(v.std(ddof=1), 3) if len(v) > 1 else '', n_steps=len(v),
                             n_trials=len({x[0] for x in lst})))
    rows.sort(key=lambda r: (MAIN.index(r['condition']), BLOCKS.index(r['block']) if r['block'] else -1, r['subject']))
    write_csv(RES / 'speed_by_participant.csv', rows)

    key = {'UOB': ('UOB', None), 'WU': ('WU', None), 'ML': ('ML', args.speed), 'MLMB': ('MLMB', args.speed)}
    subjects = sorted({s for (_, _, s) in mean})
    wide_cols = [('UOB', None), ('WU', None)] + [(c, b) for c in ('ML', 'MLMB') for b in BLOCKS]
    wide = []
    for s in subjects:
        r = {'subject': s}
        for c, b in wide_cols:
            v = mean.get((c, b, s))
            r[c if b is None else f'{c}_{b}'] = '' if v is None else round(v, 3)
        wide.append(r)
    write_csv(RES / 'speed_by_participant_wide.csv', wide)

    complete = [s for s in subjects if all((*key[c], s) in mean for c in MAIN)]
    Y = np.array([[mean[(*key[c], s)] for c in MAIN] for s in complete])

    summ = []
    for c, b in wide_cols:
        v = np.array([mean[(c, b, s)] for s in subjects if (c, b, s) in mean])
        vc = np.array([mean[(c, b, s)] for s in complete if (c, b, s) in mean])
        summ.append(dict(condition=c, block=b or '', n=len(v), mean=round(v.mean(), 3), sd=round(v.std(ddof=1), 3),
                         min=round(v.min(), 3), max=round(v.max(), 3),
                         n_complete=len(vc), mean_complete=round(vc.mean(), 3), sd_complete=round(vc.std(ddof=1), 3)))
    write_csv(RES / 'speed_summary.csv', summ)

    F, df1, df2, p, eta, eps, pgg = rm_anova(Y)
    tests = []
    pairs = list(combinations(range(4), 2))
    for i, j in pairs:
        d = Y[:, j] - Y[:, i]
        t, pt = stats.ttest_rel(Y[:, j], Y[:, i])
        ci = stats.t.interval(0.95, len(d) - 1, d.mean(), d.std(ddof=1) / np.sqrt(len(d)))
        r = dict(comparison=f'{MAIN[j]} - {MAIN[i]}', n=len(d), mean_diff=round(d.mean(), 3),
                 sd_diff=round(d.std(ddof=1), 3), ci95_lo=round(ci[0], 3), ci95_hi=round(ci[1], 3),
                 pct_diff=round(100 * d.mean() / Y[:, i].mean(), 1), t=round(t, 2), p=pt,
                 dz=round(d.mean() / d.std(ddof=1), 2), n_faster=int((d > 0).sum()))
        for bnd in (0.05, 0.10):
            lo, hi, ptost, eq = tost(d, bnd)
            r[f'ci90_lo'], r[f'ci90_hi'] = round(lo, 3), round(hi, 3)
            r[f'TOST_p_{bnd:.2f}'] = ptost
            r[f'equivalent_{bnd:.2f}'] = eq
        tests.append(r)
    for r, ph in zip(tests, holm([r['p'] for r in tests])):
        r['p_holm'] = ph
    for r in tests:
        for k in ('p', 'p_holm', 'TOST_p_0.05', 'TOST_p_0.10'):
            r[k] = float(f'{r[k]:.3g}')
    write_csv(RES / 'speed_paired_tests.csv', tests)

    # ---- report
    print(f'speed folder: {root.relative_to(REPO)}')
    print('participants:', {c: len({s for (cc, b, s) in mean if (cc, b) == key[c]}) for c in MAIN},
          f'complete (all four) n = {len(complete)}; missing: {sorted(set(subjects) - set(complete))}')
    for r in summ:
        print(f"  {r['condition']:5s} {r['block']:3s} n={r['n']:2d}  {r['mean']:.3f} ± {r['sd']:.3f} m/s "
              f"(range {r['min']:.2f}-{r['max']:.2f})")
    print(f'RM ANOVA (n={len(complete)}): F({df1},{df2}) = {F:.2f}, p = {p:.3g}, partial eta2 = {eta:.2f}, '
          f'GG eps = {eps:.2f}, p_GG = {pgg:.3g}')
    for r in tests:
        print(f"  {r['comparison']:12s} diff {r['mean_diff']:+.3f} m/s [{r['ci95_lo']:+.3f}, {r['ci95_hi']:+.3f}] "
              f"({r['pct_diff']:+.1f}%), p_holm = {r['p_holm']:.3g}, dz = {r['dz']}, faster {r['n_faster']}/{r['n']}; "
              f"90% CI [{r['ci90_lo']:+.3f}, {r['ci90_hi']:+.3f}] equiv ±0.05: {r['equivalent_0.05']}, "
              f"±0.10: {r['equivalent_0.10']}")
    # which observed block is closest to each participant's UOB speed
    for c in ('ML', 'MLMB'):
        best = []
        for s in complete:
            d = {b: abs(mean[(c, b, s)] - mean[('UOB', None, s)]) for b in BLOCKS if (c, b, s) in mean}
            best.append(min(d, key=d.get))
        print(f'  {c} block closest to own UOB speed:', {b: best.count(b) for b in BLOCKS if best.count(b)})

    # ---- figure
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.6, 4.6), gridspec_kw=dict(width_ratios=[1, 1.25]))
    fig.subplots_adjust(left=0.08, right=0.985, top=0.86, bottom=0.2, wspace=0.28)
    x = np.arange(4)
    for row in Y:
        a1.plot(x, row, color='0.75', lw=0.7, zorder=1)
    for k, c in enumerate(MAIN):
        a1.scatter(np.full(len(Y), k), Y[:, k], s=16, color=COL[c], zorder=2, edgecolor='white', lw=0.5)
        m, sd = Y[:, k].mean(), Y[:, k].std(ddof=1)
        a1.errorbar(k + 0.22, m, yerr=sd, fmt='o', color='k', ms=5, capsize=3, lw=1.2, zorder=3)
        a1.text(k + 0.3, m, f'{m:.2f}', fontsize=7, va='center')
    a1.set_xticks(x); a1.set_xticklabels([LABEL[c] for c in MAIN], fontsize=7)
    a1.set_xlim(-0.4, 3.7)
    a1.set_ylabel('Walking speed (m/s)', fontsize=8)
    a1.set_title(f'Participant mean step speed (n = {len(complete)})\nobserved conditions: {args.speed} block',
                 fontsize=8, fontweight='bold')
    a1.text(0.98, 0.99, f'RM ANOVA F({df1},{df2}) = {F:.1f}, p{"<0.001" if p < 0.001 else f" = {p:.3f}"}',
            transform=a1.transAxes, fontsize=7, color='0.3', ha='right', va='top')

    # panel 2: speed blocks
    xb = np.arange(len(BLOCKS))
    ub = Y[:, 0]
    a2.axhspan(ub.mean() - ub.std(ddof=1), ub.mean() + ub.std(ddof=1), color=COL['UOB'], alpha=0.12, lw=0)
    a2.axhline(ub.mean(), color=COL['UOB'], lw=1.6, label=f'UOB mean ± SD ({ub.mean():.2f} m/s)')
    wu = Y[:, 1]
    a2.axhline(wu.mean(), color=COL['WU'], lw=1.4, ls=(0, (1.2, 1.2)), label=f'WU mean ({wu.mean():.2f} m/s)')
    for off, c in ((-0.12, 'ML'), (0.12, 'MLMB')):
        ms, ss = [], []
        for b in BLOCKS:
            v = np.array([mean[(c, b, s)] for s in complete if (c, b, s) in mean])
            ms.append(v.mean()); ss.append(v.std(ddof=1))
        a2.errorbar(xb + off, ms, yerr=ss, fmt='o-' if c == 'ML' else 's--', color=COL[c], ms=5, capsize=3,
                    lw=1.3, label=f'{c} (observed{"" if c == "ML" else ", markers on"})')
    a2.set_xticks(xb); a2.set_xticklabels(['Very slow', 'Slow', 'Preferred\n(NP)', 'Normal', 'Fast', 'Very fast'],
                                          fontsize=7)
    a2.set_ylabel('Walking speed (m/s)', fontsize=8)
    a2.set_title('Observed speed blocks vs unobserved walking (mean ± SD)', fontsize=8, fontweight='bold')
    a2.legend(fontsize=6.5, frameon=False, loc='upper left')
    for a in (a1, a2):
        a.tick_params(labelsize=7)
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    fig.savefig(FIG / 'walking_speed.jpg', dpi=300)
    print('wrote', FIG / 'walking_speed.jpg')


if __name__ == '__main__':
    main()
