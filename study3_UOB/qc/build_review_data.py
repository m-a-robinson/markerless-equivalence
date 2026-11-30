"""Build the data files for the UOB trial-review artifact (uob/review/).

Reads the raw text export (rawtext.py), the stride QC (uob/results/qc_issues.csv from run_qc.py --conds UOB --out uob)
and writes
    uob/review/data/index.json     participants, trial summaries with QC suggestions, UOB group mean +/- SD per variable
    uob/review/data/<subject>.json every cycle of every variable (1-decimal degrees) with its trial, cycle number,
                                   duplicate and QC-flag status
Usage: python3 build_review_data.py
"""
from __future__ import annotations

import csv
import json
from collections import defaultdict

import numpy as np

import rawtext as rt
import s3common as c
import trials as T

OUT = c.HERE / 'uob' / 'review' / 'data'
FLAT = {'LKZV', 'RKZV'}
# panel order: joint code -> files (pelvis has one, side-less)
JOINTS = [('PEX', 'Pelvis Anterior Tilt'), ('PEY', 'Pelvis Obliquity'), ('PEZ', 'Pelvis Rotation'),
          ('HX', 'Hip Flexion'), ('HY', 'Hip Adduction'), ('HZ', 'Hip Rotation'),
          ('KX', 'Knee Flexion'), ('KY', 'Knee Varus'), ('KZ', 'Knee Rotation'),
          ('AX', 'Ankle Dorsiflexion'), ('AY', 'Ankle Inversion'), ('AZ', 'Ankle Rotation'),
          ('FP', 'Foot Progression')]
TIER_RANK = {'A': 0, 'B': 1, 'C': 2}


def flags_by_stride():
    """(subject, file, stride0) -> 'A' | 'B' | 'C' (same tiers as trial_removal.py), plus per-trial reasons."""
    f = {}
    multi = defaultdict(set)    # (subject, side, stride0) flagged in >= 3 variables
    for r in csv.DictReader(open(c.HERE / 'uob' / 'results' / 'qc_issues.csv')):
        if r['check'] != 'stride' or not r['stride']:
            continue
        t = int(r['stride']) - 1
        if 'files flagged' in r['metric']:
            multi[(r['subject'], r['side'], t)].add(r['value'])
            continue
        if 'jump' in r['metric'] or float(r['value']) > 15:
            tier = 'A'
        else:
            tier = 'B' if r['severity'] == 'major' else 'C'
        key = (r['subject'], r['file'], t)
        if key not in f or TIER_RANK[tier] < TIER_RANK[f[key][0]]:
            f[key] = (tier, r['joint'], r['value'], 'jump' in r['metric'])
    return f, multi


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cells, info = c.load()
    files = info['files']
    flags, multi = flags_by_stride()
    copied = {}
    for r in csv.DictReader(open(c.HERE / 'uob' / 'results' / 'qc_issues.csv')):
        if r['check'] == 'duplicate' and 'across conditions' in r['metric']:
            copied[r['subject']] = r['description'].split(' - ')[0]
    subjects = rt.subjects()
    group_means = defaultdict(list)
    index = dict(subjects=[], variables=[], group={}, min_cycles=10)
    for code, title in JOINTS:
        index['variables'].append(dict(code=code, title=title, pelvis=code.startswith('PE'),
                                       flat=code == 'KZ'))
    for subj in subjects:
        raw = rt.load_subject(subj)
        # sanity: identical to the .mat import
        for f in files:
            assert np.abs(raw[f].strides - cells[('UOB', subj, f)].strides).max() < 1e-4, (subj, f)
        tmap, trials, _, keep, notes = T.real_trial_map(raw, files)
        tinfo = []
        for tr in trials:
            tinfo.append(dict(label=tr['label'], folder=tr['label'].split('/')[0], file=tr['label'].split('/')[1],
                              nL=len(tr['L']), nR=len(tr['R']), nP=len(tr['P']),
                              dupL=sum(1 for t, k in tmap['L'].items() if k == tr['trial'] and t not in keep['L']),
                              dupR=sum(1 for t, k in tmap['R'].items() if k == tr['trial'] and t not in keep['R']),
                              tier=None, reasons=[]))
        if subj in copied:
            # the UOB cycles identical to WU cycles belong to one trial
            lab = raw['LKXV'].trial[int(copied[subj].split('UOB ' + subj + ' stride ')[1].split()[0]) - 1]
            k = [t['label'] for t in tinfo].index(lab)
            tinfo[k]['tier'] = 'A'
            tinfo[k]['reasons'].append(dict(tier='A', text='Identical to WU ' + subj + ' cycles (warm-up trial copied into UOB)'))
        sub = dict(subject=subj, trials=tinfo, vars={}, notes=notes)
        for code, _ in JOINTS:
            sides = {'P': code + 'V'} if code.startswith('PE') else {'L': 'L' + code + 'V', 'R': 'R' + code + 'V'}
            out = {}
            for side, f in sides.items():
                r = raw[f]
                cyc, trl, num, dup, flg = [], [], [], [], []
                for t in range(r.strides.shape[1]):
                    k = tmap[side][t] - 1
                    cyc.append([round(float(v), 1) for v in r.strides[:, t]])
                    trl.append(k)
                    num.append(r.cycle[t])
                    dup.append(int(t not in keep[side]))
                    fl = flags.get((subj, f, t))
                    flg.append(fl[0] if fl else '')
                    if fl:
                        tier, joint, val, jump = fl
                        txt = (f'{side}{r.cycle[t]} {joint}: ' if side != 'P' else f'{joint} c{r.cycle[t]}: ') + \
                            (f'{float(val):.0f}°/% jump' if jump else f'RMSD {float(val):.1f}° from participant median')
                        tinfo[k]['reasons'].append(dict(tier=tier, text=txt))
                        if tinfo[k]['tier'] is None or TIER_RANK[tier] < TIER_RANK[tinfo[k]['tier']]:
                            tinfo[k]['tier'] = tier
                    if t in keep[side]:
                        group_means[f]  # ensure key
                out[side] = dict(c=cyc, t=trl, n=num, d=dup, f=flg)
                kept = [tt for tt in range(r.strides.shape[1]) if tt in keep[side]]
                group_means[f].append(r.strides[:, kept].mean(1))
            sub['vars'][code] = out
        for (s_, side, t), vals in multi.items():
            if s_ != subj:
                continue
            sd = {'L': 'L', 'R': 'R'}.get(side, side)
            k = tmap[sd][t] - 1
            cyc = raw['LKXV' if sd == 'L' else 'RKXV'].cycle[t]
            tinfo[k]['reasons'].append(dict(tier='A', text=f'{sd}{cyc} is an outlier in {max(vals)} variables'))
            tinfo[k]['tier'] = 'A'
        for t in tinfo:      # strongest reasons first, no repeats
            seen, rs = set(), []
            for r_ in sorted(t['reasons'], key=lambda x: TIER_RANK[x['tier']]):
                if r_['text'] not in seen:
                    seen.add(r_['text'])
                    rs.append(r_)
            t['reasons'] = rs
        (OUT / f'{subj}.json').write_text(json.dumps(sub, separators=(',', ':')))
        index['subjects'].append(dict(
            subject=subj, trials=[dict(label=t['label'], nL=t['nL'], nR=t['nR'], tier=t['tier']) for t in tinfo],
            L=sum(t['nL'] for t in tinfo), R=sum(t['nR'] for t in tinfo), notes=notes))
    for f, ms in group_means.items():
        M = np.array(ms)
        index['group'][f] = dict(m=[round(float(v), 2) for v in M.mean(0)],
                                 s=[round(float(v), 2) for v in M.std(0, ddof=1)])
    (OUT / 'index.json').write_text(json.dumps(index, separators=(',', ':')))
    sizes = sorted((p.stat().st_size for p in OUT.glob('P*.json')))
    print(len(index['subjects']), 'participants;', sum(len(s['trials']) for s in index['subjects']), 'trials;',
          f'files {sizes[0] // 1024}-{sizes[-1] // 1024} KB, total {sum(sizes) // 1024} KB')


if __name__ == '__main__':
    main()
