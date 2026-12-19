"""Study 3 speed analyses: how markerless (ML) and marker-based (MB) kinematics respond to a
real, independently measured change in the movement (walking speed), with markers left in place.

Data: `Study 3/Text MLMB Dec25/Pxxx/<block>/{ML,MB}/<var>.txt` (Visual3D exports, one stride per
trial, right side, 12 variables as in Study 2) and `STUDY 3/Text Walking Speed/MLMB/Pxxx/<block>/speed.txt`.
Blocks VS, S, N, NP, F, VF (NP = normal pace, 8 trials; N and NP are the same instruction).
ML and MB strides are paired by trial name; the trial speed is the mean of that trial's step speeds.

Why speed helps.  With markers kept in place, MB placement error is a constant per-person offset
across all speeds; ML template error is also person-specific.  Speed is a known within-person change
in the true movement, so it acts as an independent reference for each system's *gain*:
    lambda_w = within-person slope of ML on speed / within-person slope of MB on speed.
If ML shrinks towards a template, lambda_w < 1 for speed-sensitive features; if ML only adds
noise, lambda_w ~ 1.  This is compared with the between-person ratio (SD_ML/SD_MB of person means)
and its Frisch bounds, which cannot separate shrinkage from MB error on their own.

Analyses (outputs in results/study3_speed/, figures in figures/study3_speed/):
  T1  ML-MB difference split into a static per-person offset, a speed-dependent part and residual;
      stability of the person offset across speed blocks (ICC).
  T2  within-person speed gains (features and whole waveforms) vs between-person ratios;
      do person-specific speed responses in ML track those in MB?
  T3  ML-MB event timing shift (knee/hip flexion) vs speed.
  T4  stride-to-stride (shared/specific) and between-person variance at each speed.
  Check: is Study 2 the NP block?

Usage:  python study3_speed.py     (~2 min)
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter1d

from load_data import TITLES, SHORT

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
KIN = ROOT / "Study 3" / "Text MLMB Dec25"
SPD = ROOT / "STUDY 3" / "Text Walking Speed" / "MLMB"
OUT_R = HERE / "results" / "study3_speed"
OUT_F = HERE / "figures" / "study3_speed"
FILES = ["PEX", "PEY", "PEZ", "RHX", "RHY", "RHZ", "RKX", "RKY", "RFP", "RAX", "RAY", "RAZ"]
BLOCKS = ["VS", "S", "N", "NP", "F", "VF"]
NBOOT = 1000
T = np.arange(101)
C_MB, C_ML = "#1f4fd8", "#d62728"
rng = np.random.default_rng(20261219)


# ------------------------------------------------------------------ loading
def _read_v3d(path):
    lines = path.read_text(errors="replace").replace("\r", "").split("\n")
    names = [n.strip() for n in lines[0].split("\t")]
    rows = [r.split("\t") for r in lines[5:] if r.strip()]
    data = np.array([[float(x) if x.strip() else np.nan for x in r[:len(names)]]
                     + [np.nan] * (len(names) - len(r)) for r in rows])
    return names, data


def _key(name):
    return name.replace(" _MB", "").replace("_MB", "").strip()


def read_block(pid, block):
    """Return dict trial -> (mb[12,101], ml[12,101])."""
    per_sys = {}
    for sysn in ("ML", "MB"):
        d = {}
        for v, f in enumerate(FILES):
            names, data = _read_v3d(KIN / pid / block / sysn / f"{f}.txt")
            for c in range(3, len(names)):
                if not names[c]:
                    continue
                k = _key(names[c])
                if k in d.get(v, {}):          # duplicate trial name: keep first, mark
                    continue
                d.setdefault(v, {})[k] = data[:101, c]
        common = set.intersection(*[set(d[v]) for v in range(len(FILES))])
        per_sys[sysn] = {k: np.stack([d[v][k] for v in range(len(FILES))]) for k in common}
    keys = sorted(set(per_sys["ML"]) & set(per_sys["MB"]))
    return {k: (per_sys["MB"][k], per_sys["ML"][k]) for k in keys}


def read_speed(pid, block):
    p = SPD / pid / block / "speed.txt"
    if not p.exists():
        return {}
    names, data = _read_v3d(p)
    out = {}
    for c in range(1, len(names)):
        if names[c]:
            out.setdefault(_key(names[c]), []).extend(data[:, c][~np.isnan(data[:, c])].tolist())
    return {k: np.mean(np.unique(np.round(v, 6))) for k, v in out.items() if v}


def load_study3():
    recs, MB, ML = [], [], []
    for pdir in sorted(KIN.glob("P*")):
        pid = pdir.name
        for b in BLOCKS:
            if not (pdir / b).exists():
                continue
            tr = read_block(pid, b)
            sp = read_speed(pid, b)
            for k, (mb, ml) in tr.items():
                recs.append(dict(pid=pid, block=b, trial=k, speed=sp.get(k, np.nan)))
                MB.append(mb); ML.append(ml)
    return pd.DataFrame(recs), np.array(MB), np.array(ML)


# ------------------------------------------------------------ gross errors
def flag_gross(X, meta, thr=8, absmin=10):
    """Same rule as Study 2: |deviation from the participant's median waveform within the block|
    > 8 robust SD (pooled per node) and > 10 deg for >= 3 consecutive nodes. X: (stride, var, 101)."""
    d = np.full_like(X, np.nan)
    for _, idx in meta.groupby(["pid", "block"]).groups.items():
        idx = np.asarray(idx)
        d[idx] = X[idx] - np.nanmedian(X[idx], 0, keepdims=True)
    sc = 1.4826 * np.nanmedian(np.abs(d), 0, keepdims=True)
    b = (np.abs(d) > thr * sc) & (np.abs(d) > absmin)
    run = uniform_filter1d(b.astype(float), 3, axis=2) >= 1 - 1e-9
    return run.any(2)                      # stride, var


# --------------------------------------------------------------- helpers
def within_centre(x, g):
    """Subtract group means (g = participant labels) along axis 0."""
    out = np.empty_like(x, dtype=float)
    for lab in np.unique(g):
        m = g == lab
        out[m] = x[m] - np.nanmean(x[m], 0, keepdims=True)
    return out


def best_shift(mbk, mlk, grid=np.arange(-6, 6.01, 0.05)):
    sl = slice(8, 93)
    sse = []
    for gg in grid:
        s = np.interp(T + gg, T, mlk)
        e = (s[sl] - s[sl].mean()) - (mbk[sl] - mbk[sl].mean())
        sse.append(np.sum(e ** 2))
    return grid[int(np.argmin(sse))]


def features(X):
    """Speed-sensitive scalar features per stride. X: (stride, var, 101). Returns DataFrame."""
    i = {s: SHORT.index(s) for s in SHORT}
    kf, hf, ad = X[:, i["KneeFlex"]], X[:, i["HipFlex"]], X[:, i["AnkDF"]]
    f = {
        "KneeFlex peak swing": kf[:, 60:90].max(1),
        "KneeFlex loading peak": kf[:, 0:30].max(1),
        "KneeFlex ROM": kf.max(1) - kf.min(1),
        "HipFlex ROM": hf.max(1) - hf.min(1),
        "HipFlex peak ext": hf[:, 30:70].min(1),
        "HipFlex at IC": hf[:, 0],
        "AnkDF peak PF (push-off)": ad[:, 55:75].min(1),
        "AnkDF peak DF stance": ad[:, 20:55].max(1),
        "PelRot ROM": np.ptp(X[:, i["PelRot"]], 1),
        "PelObl ROM": np.ptp(X[:, i["PelObl"]], 1),
        "PelTilt ROM": np.ptp(X[:, i["PelTilt"]], 1),
        "HipAdd ROM": np.ptp(X[:, i["HipAdd"]], 1),
        "HipRot ROM": np.ptp(X[:, i["HipRot"]], 1),
        "KneeVar ROM": np.ptp(X[:, i["KneeVar"]], 1),
        "AnkInv ROM": np.ptp(X[:, i["AnkInv"]], 1),
        "FootProg mean stance": X[:, i["FootProg"], 0:60].mean(1),
    }
    return pd.DataFrame(f)


def wslope(y, v, g):
    """Pooled within-participant slope of y on v (fixed effects). y may be 2-D (stride, k)."""
    yc, vc = within_centre(y, g), within_centre(v, g)
    if yc.ndim == 1:
        return np.nansum(yc * vc) / np.nansum(vc ** 2)
    return np.nansum(yc * vc[:, None], 0) / np.nansum(vc ** 2)


def boot_pids(pids):
    u = np.unique(pids)
    for _ in range(NBOOT):
        draw = rng.choice(u, len(u))
        idx = np.concatenate([np.where(pids == p)[0] for p in draw])
        # relabel so repeated participants are treated as distinct clusters
        lab = np.concatenate([np.full((pids == p).sum(), j) for j, p in enumerate(draw)])
        yield idx, lab


def ci(a):
    a = np.asarray(a)
    return np.nanpercentile(a, 2.5, 0), np.nanpercentile(a, 97.5, 0)


# =================================================================== main
def main():
    OUT_R.mkdir(parents=True, exist_ok=True)
    OUT_F.mkdir(parents=True, exist_ok=True)
    meta, MB, ML = load_study3()
    meta["ok_speed"] = ~meta.speed.isna()
    inv = meta.groupby(["pid", "block"]).size().unstack().reindex(columns=BLOCKS)
    inv.to_csv(OUT_R / "inventory_paired_strides.csv")
    print(f"loaded {len(meta)} paired strides, {meta.pid.nunique()} participants; "
          f"missing speed {int((~meta.ok_speed).sum())}; NaN in kinematics "
          f"{int(np.isnan(MB).any((1, 2)).sum())} MB / {int(np.isnan(ML).any((1, 2)).sum())} ML")

    # ---- gross errors -> drop strides (both systems), NaN strides, missing speed
    g_mb, g_ml = flag_gross(MB, meta), flag_gross(ML, meta)
    bad = g_mb.any(1) | g_ml.any(1) | np.isnan(MB).any((1, 2)) | np.isnan(ML).any((1, 2)) | ~meta.ok_speed.values
    log = meta[bad].copy()
    log["flag_MB"] = [";".join(SHORT[v] for v in np.where(g_mb[i])[0]) for i in np.where(bad)[0]]
    log["flag_ML"] = [";".join(SHORT[v] for v in np.where(g_ml[i])[0]) for i in np.where(bad)[0]]
    log["nan"] = np.isnan(MB).any((1, 2))[bad] | np.isnan(ML).any((1, 2))[bad]
    log.to_csv(OUT_R / "excluded_strides.csv", index=False)
    meta, MB, ML = meta[~bad].reset_index(drop=True), MB[~bad], ML[~bad]
    print(f"excluded {int(bad.sum())} strides (MB gross {int(g_mb.any(1).sum())}, ML gross {int(g_ml.any(1).sum())}); "
          f"analysed {len(meta)}")

    pid = meta.pid.values
    v = meta.speed.values
    D = ML - MB                                                            # stride, var, 101
    spd_tab = meta.groupby("block").speed.agg(["mean", "std", "count"]).reindex(BLOCKS)
    spd_tab.to_csv(OUT_R / "speed_by_block.csv")

    # ================================================================ T1
    # Per participant: D = a_i + c_i (v - vbar_i) + e. Mean-square of D over strides and nodes split
    # into static (a_i^2), speed-dependent (c_i^2 var_i(v)), residual. Plus group mean slope.
    rows, gslope = [], np.zeros((12, 101))
    vc = within_centre(v, pid)
    Dc = within_centre(D, pid)
    a = np.zeros_like(D)
    for p in np.unique(pid):
        m = pid == p
        a[m] = D[m].mean(0, keepdims=True)
    c_i = {}
    fit = np.zeros_like(D)
    for p in np.unique(pid):
        m = pid == p
        c = np.einsum("s,svt->vt", vc[m], Dc[m]) / np.sum(vc[m] ** 2)
        c_i[p] = c
        fit[m] = vc[m][:, None, None] * c[None]
    res = Dc - fit
    for j in range(12):
        ms = np.mean(D[:, j] ** 2)
        st, sp_, re = np.mean(a[:, j] ** 2), np.mean(fit[:, j] ** 2), np.mean(res[:, j] ** 2)
        gs = wslope(D[:, j], v, pid)                                       # deg per m/s, per node
        gslope[j] = gs
        # ICC of person offsets across blocks (cycle-averaged): block means of D per person
        bm = pd.DataFrame({"pid": pid, "block": meta.block.values, "d": D[:, j].mean(1)})
        bm = bm.groupby(["pid", "block"]).d.mean().unstack()
        bt = bm.mean(1).var(ddof=1)
        wt = bm.sub(bm.mean(1), axis=0).pow(2).sum().sum() / (bm.notna().sum().sum() - len(bm))
        k = bm.notna().sum(1).mean()
        icc = (bt - wt / k) / (bt - wt / k + wt)
        rows.append(dict(variable=TITLES[j], RMS_diff=np.sqrt(ms), pct_static=100 * st / ms,
                         pct_speed=100 * sp_ / ms, pct_residual=100 * re / ms,
                         RMS_static=np.sqrt(st), RMS_speed=np.sqrt(sp_), RMS_resid=np.sqrt(re),
                         group_bias_slope_RMS=np.sqrt(np.mean(gs ** 2)),
                         group_bias_slope_maxabs=np.abs(gs).max(),
                         ICC_offset_across_blocks=icc))
    t1 = pd.DataFrame(rows)
    t1.to_csv(OUT_R / "T1_difference_decomposition.csv", index=False, float_format="%.3f")

    # ================================================================ T2
    F_mb, F_ml = features(MB), features(ML)
    frows = []
    nmeans = meta.block.isin(["N", "NP"]).values
    for f in F_mb.columns:
        ymb, yml = F_mb[f].values, F_ml[f].values
        bmb, bml = wslope(ymb, v, pid), wslope(yml, v, pid)
        # between-person (normal speed, person means)
        pm = pd.DataFrame({"pid": pid[nmeans], "mb": ymb[nmeans], "ml": yml[nmeans]}).groupby("pid").mean()
        sdr = pm.ml.std() / pm.mb.std()
        cov = np.cov(pm.ml, pm.mb)[0, 1]
        lo_b, hi_b = cov / pm.mb.var(), pm.ml.var() / cov
        # person-specific speed slopes: does ML track individual responses?
        sl = pd.DataFrame([dict(pid=p, mb=np.polyfit(v[pid == p], ymb[pid == p], 1)[0],
                                ml=np.polyfit(v[pid == p], yml[pid == p], 1)[0]) for p in np.unique(pid)])
        r_sl = np.corrcoef(sl.mb, sl.ml)[0, 1]
        # within-person residual (after speed) agreement
        rmb = within_centre(ymb, pid) - bmb * within_centre(v, pid)
        rml = within_centre(yml, pid) - bml * within_centre(v, pid)
        r_res = np.corrcoef(rmb, rml)[0, 1]
        boots = []
        for idx, lab in boot_pids(pid):
            bb = wslope(yml[idx], v[idx], lab) / wslope(ymb[idx], v[idx], lab)
            nm = nmeans[idx]
            pmb = pd.DataFrame({"g": lab[nm], "mb": ymb[idx][nm], "ml": yml[idx][nm]}).groupby("g").mean()
            boots.append((bb, pmb.ml.std() / pmb.mb.std(),
                          np.cov(pmb.ml, pmb.mb)[0, 1] / pmb.mb.var(), pmb.ml.var() / np.cov(pmb.ml, pmb.mb)[0, 1]))
        boots = np.array(boots)
        l, h = ci(boots)
        frows.append(dict(feature=f, slope_MB=bmb, slope_ML=bml, lambda_w=bml / bmb,
                          lambda_w_lo=l[0], lambda_w_hi=h[0],
                          SDratio_between=sdr, SDratio_lo=l[1], SDratio_hi=h[1],
                          Frisch_lo=lo_b, Frisch_lo_lo=l[2], Frisch_hi=hi_b, Frisch_hi_hi=h[3],
                          r_between=np.corrcoef(pm.ml, pm.mb)[0, 1],
                          r_person_slopes=r_sl, SDratio_person_slopes=sl.ml.std() / sl.mb.std(),
                          r_within_resid=r_res,
                          SD_within_resid_MB=rmb.std(), SD_within_resid_ML=rml.std()))
    t2 = pd.DataFrame(frows)
    t2.to_csv(OUT_R / "T2_speed_gain_features.csv", index=False, float_format="%.3f")

    # whole-waveform speed gain: regress ML speed-response curve on MB curve (through origin)
    wrows = []
    beta_mb = np.stack([wslope(MB[:, j], v, pid) for j in range(12)])
    beta_ml = np.stack([wslope(ML[:, j], v, pid) for j in range(12)])
    for j in range(12):
        g = np.sum(beta_ml[j] * beta_mb[j]) / np.sum(beta_mb[j] ** 2)
        r = np.corrcoef(beta_ml[j], beta_mb[j])[0, 1]
        bs = []
        for idx, lab in boot_pids(pid):
            bm_, bl_ = wslope(MB[idx, j], v[idx], lab), wslope(ML[idx, j], v[idx], lab)
            bs.append(np.sum(bl_ * bm_) / np.sum(bm_ ** 2))
        lo, hi = ci(bs)
        # between-person SD ratio of person means at normal speed (cycle-averaged variances)
        pmb = pd.DataFrame(MB[nmeans, j]).groupby(pid[nmeans]).mean().values
        pml = pd.DataFrame(ML[nmeans, j]).groupby(pid[nmeans]).mean().values
        sdr_b = np.sqrt(np.mean(pml.var(0, ddof=1)) / np.mean(pmb.var(0, ddof=1)))
        wrows.append(dict(variable=TITLES[j], speed_response_RMS_MB=np.sqrt(np.mean(beta_mb[j] ** 2)),
                          speed_response_RMS_ML=np.sqrt(np.mean(beta_ml[j] ** 2)),
                          gain_w=g, gain_w_lo=lo, gain_w_hi=hi, shape_r=r, SDratio_between=sdr_b))
    t2w = pd.DataFrame(wrows)
    t2w.to_csv(OUT_R / "T2_speed_gain_waveforms.csv", index=False, float_format="%.3f")

    # ================================================================ T3
    kf, hf = SHORT.index("KneeFlex"), SHORT.index("HipFlex")
    meta["shift_knee"] = [best_shift(MB[s, kf], ML[s, kf]) for s in range(len(meta))]
    meta["shift_hip"] = [best_shift(MB[s, hf], ML[s, hf]) for s in range(len(meta))]
    t3 = []
    for col in ("shift_knee", "shift_hip"):
        y = meta[col].values
        ws = wslope(y, v, pid)
        bs = [wslope(y[idx], v[idx], lab) for idx, lab in boot_pids(pid)]
        lo, hi = ci(bs)
        bym = meta.groupby("block")[col].mean().reindex(BLOCKS)
        # person-level consistency of the shift across blocks
        pb = meta.groupby(["pid", "block"])[col].mean().unstack()
        t3.append(dict(measure=col, mean=y.mean(), sd=y.std(), within_slope_per_mps=ws, lo=lo, hi=hi,
                       **{f"mean_{b}": bym[b] for b in BLOCKS},
                       r_person_shift_VS_vs_VF=pb[["VS", "VF"]].dropna().corr().iloc[0, 1]))
    t3 = pd.DataFrame(t3)
    t3.to_csv(OUT_R / "T3_timing_shift.csv", index=False, float_format="%.3f")
    # how much of the knee-flexion bias waveform per block is explained by the block's mean shift
    t3b = []
    for b in BLOCKS:
        m = (meta.block == b).values
        bias = D[m, kf].mean(0)
        sh = meta.shift_knee[m].mean()
        mbm = MB[m, kf].mean(0)
        pred = np.interp(T - sh, T, mbm) - mbm   # ML(t+sh) ~ MB(t)  ->  ML(t) ~ MB(t - sh)
        sl = slice(8, 93)
        bb, pp = bias[sl] - bias[sl].mean(), pred[sl] - pred[sl].mean()
        k = np.sum(bb * pp) / np.sum(pp ** 2)
        t3b.append(dict(block=b, mean_shift=sh, var_explained=1 - np.sum((bb - pp) ** 2) / np.sum(bb ** 2),
                        fit_scale=k))
    pd.DataFrame(t3b).to_csv(OUT_R / "T3_knee_bias_explained_by_shift.csv", index=False, float_format="%.3f")

    # ================================================================ T4
    t4 = []
    blk = meta.block.values
    for j in range(12):
        for b in BLOCKS:
            m = blk == b
            p = pid[m]
            wmb, wml = within_centre(MB[m, j], p), within_centre(ML[m, j], p)
            n_i = pd.Series(p).value_counts().reindex(np.unique(p)).values
            dof = m.sum() - len(n_i)
            vmb, vml = np.sum(wmb ** 2, 0) / dof, np.sum(wml ** 2, 0) / dof
            cw = np.sum(wmb * wml, 0) / dof
            pmb = pd.DataFrame(MB[m, j]).groupby(p).mean().values
            pml = pd.DataFrame(ML[m, j]).groupby(p).mean().values
            nb = 1 / np.mean(1 / n_i)
            bmb = np.maximum(pmb.var(0, ddof=1) - vmb / nb, 0)
            bml = np.maximum(pml.var(0, ddof=1) - vml / nb, 0)
            t4.append(dict(variable=TITLES[j], block=b, n_part=len(n_i), n_strides=int(m.sum()),
                           speed=v[m].mean(),
                           SDw_MB=np.sqrt(vmb.mean()), SDw_ML=np.sqrt(vml.mean()),
                           shared_SD=np.sqrt(max(cw.mean(), 0)),
                           r_stride=cw.mean() / np.sqrt(vmb.mean() * vml.mean()),
                           spec_SD_MB=np.sqrt(max(vmb.mean() - cw.mean(), 0)),
                           spec_SD_ML=np.sqrt(max(vml.mean() - cw.mean(), 0)),
                           SDb_MB=np.sqrt(bmb.mean()), SDb_ML=np.sqrt(bml.mean())))
    t4 = pd.DataFrame(t4)
    t4["ratio_w"] = t4.SDw_ML / t4.SDw_MB
    t4["ratio_b"] = t4.SDb_ML / t4.SDb_MB
    t4.to_csv(OUT_R / "T4_variance_by_speed.csv", index=False, float_format="%.3f")

    # ================================================================ Study 2 = NP?
    check = study2_check(meta, MB)
    pd.DataFrame(check).to_csv(OUT_R / "check_study2_vs_NP.csv", index=False)

    figures(meta, MB, ML, D, t1, t2, t2w, t4, beta_mb, beta_ml, gslope)
    print(spd_tab.round(3).to_string())
    for name, t in [("T1", t1), ("T2 features", t2), ("T2 waveforms", t2w), ("T3", t3),
                    ("T3b", pd.DataFrame(t3b))]:
        print(f"\n== {name}\n" + t.round(2).to_string())
    print("\n== T4 (cycle-averaged; selected)")
    print(t4.pivot(index="variable", columns="block", values="r_stride").reindex(TITLES)[BLOCKS].round(2).to_string())
    print(t4.pivot(index="variable", columns="block", values="ratio_w").reindex(TITLES)[BLOCKS].round(2).to_string())
    print(t4.pivot(index="variable", columns="block", values="ratio_b").reindex(TITLES)[BLOCKS].round(2).to_string())
    print(t4.pivot(index="variable", columns="block", values="SDw_MB").reindex(TITLES)[BLOCKS].round(2).to_string())
    print(t4.pivot(index="variable", columns="block", values="SDw_ML").reindex(TITLES)[BLOCKS].round(2).to_string())
    print("\n== Study 2 vs NP\n", pd.DataFrame(check).to_string())


def study2_check(meta, MB):
    """Compare Study 2 MB knee flexion means per participant with Study 3 NP block means."""
    try:
        from load_data import load
        MB2, _, ids2, _, _ = load()
    except Exception as e:                      # noqa: BLE001
        return [dict(note=f"Study 2 file not loadable: {e}")]
    kf = SHORT.index("KneeFlex")
    out = []
    for i, sid in enumerate(ids2):
        sid = str(sid)
        pidn = "P" + "".join(ch for ch in sid if ch.isdigit()).zfill(3)
        m = ((meta.pid == pidn) & (meta.block == "NP")).values
        if not m.any():
            out.append(dict(study2=sid, study3=pidn, n_NP=0)); continue
        s2 = np.nanmean(MB2[i, kf], 1)
        s3 = MB[m, kf].mean(0)
        out.append(dict(study2=sid, study3=pidn, n_NP=int(m.sum()), n_s2=int((~np.isnan(MB2[i, kf, 0])).sum()),
                        max_abs_diff_mean_knee=float(np.abs(s2 - s3).max())))
    return out


# ================================================================== figures
def figures(meta, MB, ML, D, t1, t2, t2w, t4, beta_mb, beta_ml, gslope):
    # Fig A: speed-response curves (deg per m/s) MB vs ML for all 12 variables
    fig, ax = plt.subplots(3, 4, figsize=(15, 9), sharex=True)
    for j, a in enumerate(ax.flat):
        a.plot(T, beta_mb[j], color=C_MB, label="MB")
        a.plot(T, beta_ml[j], color=C_ML, label="ML")
        a.plot(T, gslope[j], color="k", lw=0.8, ls="--", label="ML-MB")
        a.axhline(0, color="grey", lw=0.5)
        r = t2w.iloc[j]
        a.set_title(f"{TITLES[j]}\ngain {r.gain_w:.2f} [{r.gain_w_lo:.2f},{r.gain_w_hi:.2f}]", fontsize=9)
    ax[0, 0].legend(fontsize=8)
    for a in ax[-1]:
        a.set_xlabel("% gait cycle")
    for a in ax[:, 0]:
        a.set_ylabel("deg per m/s (within-person)")
    fig.suptitle("Within-person speed response of each system (markers left in place)")
    fig.tight_layout(); fig.savefig(OUT_F / "figA_speed_response_curves.png", dpi=150); plt.close(fig)

    # Fig B: lambda_w vs between-person SD ratio for features
    fig, ax = plt.subplots(figsize=(8, 6))
    ok = (t2.lambda_w_hi - t2.lambda_w_lo) < 1.5          # MB speed slope too small for a stable ratio otherwise
    for _, r in t2[ok].iterrows():
        ax.errorbar(r.SDratio_between, r.lambda_w,
                    xerr=[[r.SDratio_between - r.SDratio_lo], [r.SDratio_hi - r.SDratio_between]],
                    yerr=[[r.lambda_w - r.lambda_w_lo], [r.lambda_w_hi - r.lambda_w]], fmt="o", ms=4, color="k",
                    alpha=0.7, lw=0.8)
        ax.annotate(r.feature, (r.SDratio_between, r.lambda_w), fontsize=7, xytext=(3, 3), textcoords="offset points")
    lim = [0, 1.6]
    ax.plot(lim, lim, "grey", lw=0.6); ax.axhline(1, color="grey", ls=":"); ax.axvline(1, color="grey", ls=":")
    ax.set_xlim(lim); ax.set_ylim(-0.3, 1.8)
    ax.text(0.02, 0.02, "not shown (MB speed slope ~0, ratio unstable): " + ", ".join(t2.feature[~ok]),
            transform=ax.transAxes, fontsize=7, color="grey")
    ax.set_xlabel("Between-person SD ratio ML/MB (normal speed)")
    ax.set_ylabel("Within-person speed gain ML/MB  (lambda_w)")
    ax.set_title("Does ML follow a real change?  Speed gain vs between-person compression")
    fig.tight_layout(); fig.savefig(OUT_F / "figB_gain_vs_between_ratio.png", dpi=150); plt.close(fig)

    # Fig C: T1 decomposition bars
    fig, ax = plt.subplots(figsize=(10, 4.5))
    x = np.arange(len(t1))
    b0 = np.zeros(len(t1))
    for col, lab, colr in [("pct_static", "static person offset", "#444444"),
                           ("pct_speed", "person x speed", "#e69f00"),
                           ("pct_residual", "stride residual", "#bbbbbb")]:
        ax.bar(x, t1[col], bottom=b0, label=lab, color=colr); b0 += t1[col].values
    for k, r in t1.iterrows():
        ax.text(k, 101, f"{r.RMS_diff:.1f}°", ha="center", fontsize=7)
    ax.set_xticks(x); ax.set_xticklabels(SHORT, rotation=45)
    ax.set_ylabel("% of mean-square ML-MB difference"); ax.set_ylim(0, 108); ax.legend(fontsize=8, loc="lower right")
    ax.set_title("ML-MB difference across five speeds: what is static, what changes with speed")
    fig.tight_layout(); fig.savefig(OUT_F / "figC_difference_decomposition.png", dpi=150); plt.close(fig)

    # Fig D: T4 within and between ratios by speed
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5), sharex=True)
    order = [b for b in BLOCKS if b != "NP"]
    for j, ti in enumerate(TITLES):
        s = t4[(t4.variable == ti)].set_index("block").reindex(order)
        ls = "-" if j < 9 else "--"
        ax[0].plot(s.speed, s.r_stride, ls, marker="o", ms=3, label=SHORT[j])
        ax[1].plot(s.speed, s.ratio_w, ls, marker="o", ms=3)
        ax[2].plot(s.speed, s.ratio_b, ls, marker="o", ms=3)
    ax[0].set_ylabel("shared stride correlation r"); ax[1].set_ylabel("stride SD ratio ML/MB")
    ax[2].set_ylabel("between-person SD ratio ML/MB")
    for a in ax:
        a.set_xlabel("mean block speed (m/s)")
    ax[1].axhline(1, color="grey", lw=0.5); ax[2].axhline(1, color="grey", lw=0.5)
    ax[0].legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig(OUT_F / "figD_variance_by_speed.png", dpi=150); plt.close(fig)

    # Fig E: knee flexion timing shift vs speed
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
    for p in np.unique(meta.pid):
        m = meta.pid == p
        ax[0].plot(meta.speed[m], meta.shift_knee[m], ".", ms=3, alpha=0.6)
        ax[1].plot(meta.speed[m], meta.shift_hip[m], ".", ms=3, alpha=0.6)
    ax[0].set_title("Knee flexion: ML-MB timing shift"); ax[1].set_title("Hip flexion: ML-MB timing shift")
    for a in ax:
        a.set_xlabel("trial speed (m/s)"); a.set_ylabel("shift (% gait cycle; + = ML later)")
    fig.tight_layout(); fig.savefig(OUT_F / "figE_timing_vs_speed.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
