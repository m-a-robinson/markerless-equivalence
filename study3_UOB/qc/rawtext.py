"""Read the raw Visual3D text exports of Study 3 UOB (``study3_UOB/Raw Text UOB/<subject>/ALL/<file>.txt``).

Each file: row 1 = source c3d path per column (cycle k>1 of a trial is suffixed ' G<k>'), rows 2-4 = variable info,
row 5 = 'ITEM' row, rows 6-106 = 101 nodes.  Column 1 = node index, 2 = mean, 3 = SD, 4.. = gait cycles.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

RAW_DIR = Path(__file__).resolve().parent.parent / 'Raw Text UOB'


@dataclass
class RawFile:
    subject: str
    file: str
    trial: list          # trial id per cycle, e.g. '0148/pose_filt_0'
    cycle: list          # cycle number within the trial (1 = no G suffix)
    path: list           # full source path per cycle
    mean: np.ndarray
    sd: np.ndarray
    strides: np.ndarray  # 101 x n


def parse(fn: Path, subject: str) -> RawFile:
    lines = fn.read_text(encoding='latin-1').splitlines()
    hdr = lines[0].split('\t')[1:]
    data = np.array([[float(x) for x in l.split('\t')[1:]] for l in lines[5:] if l.strip()])
    trial, cycle, path = [], [], []
    for h in hdr[2:]:
        m = re.match(r'(.*?)(?: G(\d+))?$', h.strip())
        p = m.group(1).replace('\\', '/')
        parts = p.split('/')
        trial.append(parts[-2] + '/' + parts[-1].replace('.c3d', ''))
        cycle.append(int(m.group(2) or 1))
        path.append(h.strip())
    return RawFile(subject, fn.stem, trial, cycle, path, data[:, 0], data[:, 1], data[:, 2:])


def load_subject(subject: str, raw_dir: Path = RAW_DIR):
    return {fn.stem: parse(fn, subject) for fn in sorted((raw_dir / subject / 'ALL').glob('*.txt'))}


def subjects(raw_dir: Path = RAW_DIR):
    return sorted(p.name for p in raw_dir.iterdir() if p.is_dir())
