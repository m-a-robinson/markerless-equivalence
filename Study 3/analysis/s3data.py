"""Loader for the Study 3 Visual3D text exports (all conditions).

Folder layout (relative to ``Study 3/``)::

    Text UOB 3DOF/Pxxx/<FILE>V.txt              unobserved gait                       (UOB)
    Text WU 3DOF/Pxxx/<FILE>V.txt               unobserved warm-up                    (WU)
    Text Observe ML/Pxxx/<SPEED>/<FILE>.txt     observed, markerless only             (ML)
    Text MLMB Dec25/Pxxx/<SPEED>/ML/<FILE>.txt  observed, markerless with markers on  (MLMB, markerless model)
    Text MLMB Dec25/Pxxx/<SPEED>/MB/<FILE>.txt  same trials, marker-based model       (MB)

SPEED is one of NP, VS, S, N, F, VF (ALL = every speed pooled).  In the Observe ML folders NP holds the first trials
of the session (Gait 3-10) and VS/S/N/F/VF the later, speed-controlled blocks, so NP is the preferred-pace walk.

Each text file (Visual3D "export data to ASCII") has 5 header rows: trial path, variable name, type,
folder (ORIGINAL/PROCESSED), component (X; "0" in pelvis files).  Then 101 rows of: item number, V3D mean,
V3D SD, one column per stride.  Columns can have different lengths? No - every row is 101 nodes.  Empty cells are NaN.

``read_file`` returns the stride matrix (101 x n) with the V3D mean/SD columns removed, plus the stride labels
(trial name + gait-cycle index) and a check that the V3D mean reproduces the strides.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

STUDY3 = Path(__file__).resolve().parent.parent
N = 101

FILES = ['PEX', 'PEY', 'PEZ',
         'LHX', 'LHY', 'LHZ', 'LKX', 'LKY', 'LKZ', 'LAX', 'LAY', 'LAZ', 'LFP',
         'RHX', 'RHY', 'RHZ', 'RKX', 'RKY', 'RKZ', 'RAX', 'RAY', 'RAZ', 'RFP']
TITLES = {'PEX': 'Pelvis Anterior Tilt', 'PEY': 'Pelvis Obliquity', 'PEZ': 'Pelvis Rotation',
          'HX': 'Hip Flexion', 'HY': 'Hip Adduction', 'HZ': 'Hip Rotation',
          'KX': 'Knee Flexion', 'KY': 'Knee Varus', 'KZ': 'Knee Rotation',
          'AX': 'Ankle Dorsiflexion', 'AY': 'Ankle Inversion', 'AZ': 'Ankle Rotation', 'FP': 'Foot Progression'}

# condition -> (folder, path template).  {p}=participant, {s}=speed, {f}=file code
CONDITIONS = {
    'UOB':     ('Text UOB 3DOF',   '{p}/{f}V.txt'),
    'WU':      ('Text WU 3DOF',    '{p}/{f}V.txt'),
    'ML':      ('Text Observe ML', '{p}/{s}/{f}.txt'),
    'MLMB':    ('Text MLMB Dec25', '{p}/{s}/ML/{f}.txt'),
    'MLMB-MB': ('Text MLMB Dec25', '{p}/{s}/MB/{f}.txt'),
}
COND_LABEL = {'UOB': 'Unobserved (UOB)', 'WU': 'Unobserved warm-up (WU)', 'ML': 'Observed markerless (ML)',
              'MLMB': 'Observed markerless, markers on (MLMB)', 'MLMB-MB': 'Marker-based (MLMB trials)'}
SPEEDS = ['NP', 'VS', 'S', 'N', 'F', 'VF']

# The UOB/WU pelvis export (DERIVED PELVIS_ANGLE) has the opposite sign convention for tilt and obliquity to the
# ML/MLMB link-model pelvic angles (pelvis/lab frame rotated 180 deg about vertical).  These are multiplied by -1 on
# load so that all conditions share the ML/MLMB convention.  Pelvis rotation is unaffected.
SIGN_FLIP = {('UOB', 'PEX'), ('UOB', 'PEY'), ('WU', 'PEX'), ('WU', 'PEY')}


def sign(cond: str, code: str) -> float:
    return -1.0 if (cond, code) in SIGN_FLIP else 1.0


def title(code: str) -> str:
    if code.startswith('PE'):
        return TITLES[code]
    return f"{TITLES[code[1:]]} ({code[0]})"


def participants(cond: str) -> list[str]:
    folder = STUDY3 / CONDITIONS[cond][0]
    return sorted(p.name for p in folder.iterdir() if p.is_dir() and re.fullmatch(r'P\d{3}', p.name))


def path(cond: str, subject: str, code: str, speed: str = 'NP') -> Path:
    folder, tmpl = CONDITIONS[cond]
    return STUDY3 / folder / tmpl.format(p=subject, s=speed, f=code)


def _trial_label(raw: str) -> str:
    """Short stride label from the V3D header, e.g. 'UOB_c3d/0148 G2' or 'Gait 21' or 'Dynamic 22 _MB'."""
    s = raw.replace('\\', '/').strip()
    m = re.search(r'/(\w+_c3d/\d+)/[^/]*\.c3d(.*)$', s)          # UOB / WU: <cond>_c3d/<trial>/pose_filt_0.c3d G2
    if m:
        return (m.group(1) + m.group(2)).strip()
    return re.sub(r'\.c3d', '', s.split('/')[-1]).strip()


@dataclass
class Curves:
    strides: np.ndarray        # 101 x n
    labels: list               # n stride labels
    v3d_mean: np.ndarray
    mean_mismatch: float       # max |V3D mean - mean(strides)|


def read_file(p: Path) -> Curves:
    lines = p.read_text(errors='replace').splitlines()
    header = lines[0].split('\t')
    rows = []
    for ln in lines[5:]:
        parts = ln.split('\t')
        if not parts or not parts[0].strip().isdigit():
            continue
        rows.append([float(x) if x.strip() not in ('', 'NaN') else np.nan for x in parts[1:]])
    width = max(len(r) for r in rows)
    a = np.full((len(rows), width), np.nan)
    for i, r in enumerate(rows):
        a[i, :len(r)] = r
    if a.shape[0] != N:
        raise ValueError(f'{p}: {a.shape[0]} data rows, expected {N}')
    labels = [_trial_label(h) for h in header[3:3 + width - 2]]
    st = a[:, 2:]
    mm = float(np.nanmax(np.abs(a[:, 0] - np.nanmean(st, 1)))) if st.shape[1] else np.nan
    return Curves(st, labels, a[:, 0], mm)


def duplicate_mask(st: np.ndarray, tol: float = 1e-6) -> np.ndarray:
    """True for strides that exactly repeat an earlier stride of the same file."""
    dup = np.zeros(st.shape[1], bool)
    for j in range(st.shape[1]):
        for k in range(j):
            if not dup[k] and np.nanmax(np.abs(st[:, j] - st[:, k])) < tol:
                dup[j] = True
                break
    return dup
