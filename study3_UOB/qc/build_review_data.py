"""Build the data files for the UOB review artifact (uob/review/), at gait-cycle level.

A gait cycle is identified by participant, side (L/R), trial and its position within that trial in the export
(V3D's own 'G<k>' labels are not unique in every participant).  Pelvis cycles are cut at right-side events and follow
the right cycles one-to-one (same trial and position), so excluding a right cycle also excludes its pelvis cycle.

Reads the raw text export (rawtext.py) and the stride QC (uob/results/qc_issues.csv from run_qc.py --conds UOB
--out uob) and writes
    uob/review/data/index.json        participants, unique-cycle ids per side, QC-suggested cycles,
                                      UOB group mean +/- SD per variable
    uob/review/data/<subject>.json    every cycle of every variable (1-decimal degrees) + per-cycle QC flags
    uob/results/cycles_suggested.csv  cycles left per participant when the QC-flagged cycles (A / B / C) are removed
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
JOINTS = [('PEX', 'Pelvis Anterior Tilt'), ('PEY', 'Pelvis Obliquity'), ('PEZ', 'Pelvis Rotation'),
          ('HX', 'Hip Flexion'), ('HY', 'Hip Adduction'), ('HZ', 'Hip Rotation'),
          ('KX', 'Knee Flexion'), ('KY', 'Knee Varus'), ('KZ', 'Knee Rotation'),
          ('AX', 'Ankle Dorsiflexion'), ('AY', 'Ankle Inversion'), ('AZ', 'Ankle Rotation'),
          ('FP', 'Foot Progression')]
TIER_RANK = {'A': 0, 'B': 1, 'C': 2}
MIN_CYCLES = 10


def stride_flags():
    """(subject, file, stride0) -> (tier, joint, value, is_jump); (subject, side, stride0) -> n variables (>= 3)."""
    f, multi = {}, {}
    for r in csv.DictReader(open(c.HERE / 'uob' / 'results' / 'qc_issues.csv')):
        if r['check'] != 'stride' or not r['stride']:
            continue
        t = int(r['stride']) - 1
        if 'files flagged' in r['metric']:
            multi[(r['subject'], r['side'], t)] = int(r['value'])
            continue
        jump = 'jump' in r['metric']
        tier = 'A' if (jump or float(r['value']) > 15) else ('B' if r['severity'] == 'major' else 'C')
        key = (r['subject'], r['file'], t)
        if key not in f or TIER_RANK[tier] < TIER_RANK[f[key][0]]:
            f[key] = (tier, r['joint'], float(r['value']), jump)
    return f, multi


def copied_strides():
    """subject -> set of 0-based UOB stride columns (L/R/pelvis files alike) identical to WU strides."""
    out = defaultdict(set)
    for r in csv.DictReader(open(c.HERE / 'uob' / 'results' / 'qc_issues.csv')):
        if r['check'] == 'duplicate' and 'across conditions' in r['metric']:
            for part in r['description'].split(' - ')[0].split(';'):
                for tok in part.split('='):
                    w = tok.split()
                    if len(w) >= 4 and w[0] == 'UOB':
                        out[w[1]].add(int(w[3]) - 1)
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cells, info = c.load()
    files = info['files']
    flags, multi = stride_flags()
    copied = copied_strides()
    group_means = defaultdict(list)
    index = dict(subjects=[], variables=[dict(code=k, title=t, pelvis=k.startswith('PE'), flat=k == 'KZ')
                                         for k, t in JOINTS], group={}, min_cycles=MIN_CYCLES)
    sugg_rows = []
    for subj in rt.subjects():
        raw = rt.load_subject(subj)
        for f in files:      # the raw export is the same data as the .mat import
            assert np.abs(raw[f].strides - cells[('UOB', subj, f)].strides).max() < 1e-4, (subj, f)
        _, trials, _, keep, notes = T.real_trial_map(raw, files)
        labels = [tr['label'] for tr in trials]

        # cycles per side: trial index, position within trial, V3D label, duplicate
        cyc = {}
        for side, f in (('L', 'LKXV'), ('R', 'RKXV'), ('P', 'PEXV')):
            r, pos, lst = raw[f], defaultdict(int), []
            for t in range(r.strides.shape[1]):
                k = labels.index(r.trial[t])
                pos[k] += 1
                lst.append(dict(k=k, o=pos[k], g=r.cycle[t], dup=int(t not in keep[side]), tier='', why=[]))
            cyc[side] = lst
        # pelvis column -> right column (same trial, same position)
        rpos = {(x['k'], x['o']): i for i, x in enumerate(cyc['R'])}
        p2r = [rpos[(x['k'], x['o'])] for x in cyc['P']]
        for i, x in enumerate(cyc['P']):     # label sequences agree: check it
            assert cyc['R'][p2r[i]]['g'] == x['g'], (subj, i)

        def flag(side, col, tier, text):
            x = cyc[side][col]
            x['why'].append(dict(tier=tier, text=text))
            if not x['tier'] or TIER_RANK[tier] < TIER_RANK[x['tier']]:
                x['tier'] = tier

        sub = dict(subject=subj, notes=notes, vars={},
                   trials=[dict(label=tr['label'], folder=tr['label'].split('/')[0], file=tr['label'].split('/')[1])
                           for tr in trials])
        for code, title in JOINTS:
            sides = {'P': code + 'V'} if code.startswith('PE') else {'L': 'L' + code + 'V', 'R': 'R' + code + 'V'}
            out = {}
            for side, f in sides.items():
                r = raw[f]
                fl = []
                for t in range(r.strides.shape[1]):
                    q = flags.get((subj, f, t))
                    fl.append(q[0] if q else '')
                    if q:
                        tier, joint, val, jump = q
                        txt = f'{title}: ' + (f'{val:.0f}°/% angle jump' if jump else f'{val:.1f}° RMSD from participant median')
                        if side == 'P':
                            flag('R', p2r[t], tier, txt + ' (pelvis)')
                        else:
                            flag(side, t, tier, txt)
                out[side] = dict(c=[[round(float(v), 1) for v in r.strides[:, t]] for t in range(r.strides.shape[1])],
                                 f=fl)
                if side == 'P':
                    out[side]['r'] = p2r
                group_means[f].append(r.strides[:, keep[side]].mean(1))
            sub['vars'][code] = out
        for (s_, side, t), n in multi.items():
            if s_ == subj and side in 'LR':
                flag(side, t, 'A', f'outlier in {n} variables')
        for t in copied.get(subj, ()):
            for side in 'LR':
                flag(side, t, 'A', 'identical to a WU cycle (warm-up trial copied into UOB)')
        for side in 'LR':
            for x in cyc[side]:
                x['why'].sort(key=lambda w: TIER_RANK[w['tier']])
        sub['cycles'] = {'L': cyc['L'], 'R': cyc['R']}
        (OUT / f'{subj}.json').write_text(json.dumps(sub, separators=(',', ':')))

        # index entry: unique cycle ids per side (what can be excluded / counted) and QC-suggested ids
        def cid(side, x):
            tr = trials[x['k']]['label']
            return f"{subj}_{side}_{tr.replace('/', '-')}_{x['o']}"
        entry = dict(subject=subj, trials=len(trials), L=[], R=[], sugg={'A': [], 'B': [], 'C': []})
        row = dict(subject=subj)
        for side in 'LR':
            for x in cyc[side]:
                if x['dup']:
                    continue
                entry[side].append(cid(side, x))
                if x['tier']:
                    entry['sugg'][x['tier']].append(cid(side, x))
            row[f'{side}_unique'] = len(entry[side])
        for tier, incl in (('A', 'A'), ('B', 'AB'), ('C', 'ABC')):
            for side in 'LR':
                row[f'{side}_after_{tier}'] = sum(1 for x in cyc[side] if not x['dup'] and not (x['tier'] and x['tier'] in incl))
            row[f'ok_{tier}'] = int(min(row[f'L_after_{tier}'], row[f'R_after_{tier}']) >= MIN_CYCLES)
        sugg_rows.append(row)
        index['subjects'].append(entry)

    for f, ms in group_means.items():
        M = np.array(ms)
        index['group'][f] = dict(m=[round(float(v), 2) for v in M.mean(0)], s=[round(float(v), 2) for v in M.std(0, ddof=1)])
    (OUT / 'index.json').write_text(json.dumps(index, separators=(',', ':')))
    with open(c.HERE / 'uob' / 'results' / 'cycles_suggested.csv', 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(sugg_rows[0]))
        w.writeheader()
        w.writerows(sugg_rows)
    for tier in 'ABC':
        low = [r['subject'] for r in sugg_rows if not r[f'ok_{tier}']]
        n = sum(r['L_unique'] - r[f'L_after_{tier}'] + r['R_unique'] - r[f'R_after_{tier}'] for r in sugg_rows)
        print(f'cycle-level {tier}: {n} L+R cycles removed; < {MIN_CYCLES}: {", ".join(low) or "none"}')
    sizes = [p.stat().st_size for p in OUT.glob('P*.json')]
    print(f'{len(sizes)} participant files, {min(sizes) // 1024}-{max(sizes) // 1024} KB')


if __name__ == '__main__':
    main()
