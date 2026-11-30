"""Recover trial membership of every stride (the V3D export concatenates the strides of all trials).

Strides from one trial are consecutive cycles: the last frame of stride k is the first frame of stride k+1 (identical in
every variable).  A jump between them marks a trial boundary.  Exact duplicate strides are dropped before segmenting.
Left and right strides cannot be linked by their values, so the L and R segment sequences (same trial order in the
export) are aligned by stride counts: the finest grouping in which every trial has a similar number of L and R strides.
Pelvis strides follow the right-side events and are aligned to the R segments the same way.
"""
from __future__ import annotations

import numpy as np

CONT_TOL = 0.05     # deg: max |end of k - start of k+1| over all variables for 'same trial'


def side_files(files, side):
    if side == 'P':
        return [f for f in files if f.startswith('PE')]
    return [f for f in files if f[0] == side]


def unique_strides(st_list, tol=4):
    """Indices (0-based) of the first occurrence of each distinct stride (identical in every variable)."""
    seen, keep = set(), []
    for t in range(st_list[0].shape[1]):
        key = b''.join(np.round(s[:, t], tol).tobytes() for s in st_list)
        if key not in seen:
            seen.add(key)
            keep.append(t)
    return keep


def segments(st_list, keep):
    """Split the kept strides into runs of continuous cycles. Returns list of lists of 0-based stride indices."""
    segs = [[keep[0]]]
    for a, b in zip(keep[:-1], keep[1:]):
        gap = max(np.abs(s[-1, a] - s[0, b]).max() for s in st_list)
        if gap < CONT_TOL:
            segs[-1].append(b)
        else:
            segs.append([b])
    return segs


def align(a, b, tol=1):
    """Group consecutive segments of two sequences (sizes a, b) into the most trials such that each trial has
    |sum a - sum b| <= tol and both sums >= 1.  Returns list of ((i0, i1), (j0, j1)) or None."""
    na, nb = len(a), len(b)
    ca, cb = np.concatenate([[0], np.cumsum(a)]), np.concatenate([[0], np.cumsum(b)])
    best = {(0, 0): (0, None)}
    for i in range(na + 1):
        for j in range(nb + 1):
            if (i, j) not in best:
                continue
            for i2 in range(i + 1, na + 1):
                for j2 in range(j + 1, nb + 1):
                    if abs((ca[i2] - ca[i]) - (cb[j2] - cb[j])) <= tol:
                        cand = (best[(i, j)][0] + 1, (i, j))
                        if (i2, j2) not in best or cand[0] > best[(i2, j2)][0]:
                            best[(i2, j2)] = cand
    if (na, nb) not in best:
        return None
    out, k = [], (na, nb)
    while best[k][1] is not None:
        p = best[k][1]
        out.append(((p[0], k[0]), (p[1], k[1])))
        k = p
    return out[::-1]


def trial_map(cells, cond, subj, files):
    """Return dict side -> {stride0: trial number (1-based)}, the trial table, and notes."""
    st = {s: [cells[(cond, subj, f)].strides for f in side_files(files, s)] for s in 'LRP'}
    keep = {s: unique_strides(st[s]) for s in 'LRP'}
    seg = {s: segments(st[s], keep[s]) for s in 'LRP'}
    notes = []
    lr = align([len(x) for x in seg['L']], [len(x) for x in seg['R']])
    if lr is None:
        lr = align([len(x) for x in seg['L']], [len(x) for x in seg['R']], tol=2)
        notes.append('L/R trial alignment needed tolerance 2')
    if lr is None:      # fall back: everything one block
        lr = [((0, len(seg['L'])), (0, len(seg['R'])))]
        notes.append('L/R trials could not be aligned - treated as one block')
    tmap = {s: {} for s in 'LRP'}
    trials = []
    for k, ((i0, i1), (j0, j1)) in enumerate(lr, 1):
        L = [t for sg in seg['L'][i0:i1] for t in sg]
        R = [t for sg in seg['R'][j0:j1] for t in sg]
        for t in L:
            tmap['L'][t] = k
        for t in R:
            tmap['R'][t] = k
        trials.append(dict(trial=k, L=L, R=R, P=[], n_L_segments=i1 - i0, n_R_segments=j1 - j0))
    # pelvis follows the right-side events: walk the R segments in order and give each the pelvis segments whose
    # sizes add up to it (a pelvis segment may be split); an R segment with no matching pelvis strides gets none
    rseg_trial = {}
    for k, (_, (j0, j1)) in enumerate(lr, 1):
        for j in range(j0, j1):
            rseg_trial[j] = k
    p = 0
    for j, rs in enumerate(seg['R']):
        acc, q = 0, p
        while q < len(seg['P']) and acc < len(rs):
            acc += len(seg['P'][q])
            q += 1
        if acc == len(rs):
            for sg in seg['P'][p:q]:
                for t in sg:
                    tmap['P'][t] = rseg_trial[j]
                    trials[rseg_trial[j] - 1]['P'].append(t)
            p = q
        else:
            notes.append(f'no pelvis strides matched to R segment {j + 1} (trial {rseg_trial[j]})')
    if p < len(seg['P']):
        notes.append(f'{sum(len(x) for x in seg["P"][p:])} pelvis strides not matched to a trial')
    return tmap, trials, seg, keep, notes


def real_trial_map(raw, files):
    """Same return shape as trial_map(), from the trial labels of the raw text export (rawtext.load_subject).
    Trials are numbered in export order; exact duplicate cycles are left out of the trial lists."""
    import numpy as _np
    tmap = {s: {} for s in 'LRP'}
    order = []
    for f in [side_files(files, 'L')[0], side_files(files, 'R')[0], side_files(files, 'P')[0]]:
        for t in raw[f].trial:
            if t not in order:
                order.append(t)
    trials = [dict(trial=k + 1, label=lab, L=[], R=[], P=[]) for k, lab in enumerate(order)]
    keep = {}
    for s in 'LRP':
        fl = side_files(files, s)
        keep[s] = unique_strides([raw[f].strides for f in fl])
        r = raw[fl[0]]
        for f in fl[1:]:
            assert raw[f].trial == r.trial and raw[f].cycle == r.cycle, (f, 'labels differ')
        for t, lab in enumerate(r.trial):
            k = order.index(lab) + 1
            tmap[s][t] = k
            if t in keep[s]:
                trials[k - 1][s].append(t)
    notes = [f'trial {tr["label"]} has no pelvis strides' for tr in trials if not tr['P']]
    return tmap, trials, None, keep, notes
