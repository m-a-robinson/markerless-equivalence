"""Study 3: equivalence of ML and MB for absolute values vs within-person change (hypothesis H9).

For each participant and block, the stride-mean waveform is computed for each system. Then:
  * absolute equivalence: ML vs MB person means within a block (VS, NP, VF) -- the Study 2 analysis;
  * change-score equivalence: ML change vs MB change between blocks (VF-VS primary; NP-VS, VF-NP).
Both use the Study 2 method: spm1d paired-sample 90% CI of the mean difference (RFT), equivalent
where the CI lies within +/-MDC (Study 1 ML MDC; foot progression +/-5 deg).
The speed-induced change is smaller than the MDC over most of the cycle, so +/-MDC is a lenient
bound for change scores; fixed bounds of +/-2 deg and +/-1 deg are also reported.
Var(d) is split as in R6: (SD_ML - SD_MB)^2 (scale mismatch) + 2 SD_ML SD_MB (1 - r) (decorrelation).

Same strides as study3_speed.py (gross-error rule within participant x block; NaN/no-speed removed).
Participants need >= 2 clean strides in each block of a contrast.

Usage:  python study3_change_equivalence.py
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spm1d

from load_data import load, TITLES, SHORT
from study3_speed import load_study3, flag_gross, HERE

OUT_R = HERE / "results" / "study3_speed"
OUT_F = HERE / "figures" / "study3_speed"
T = np.arange(101)
ABS = ["VS", "NP", "VF"]
CHG = [("VF", "VS"), ("NP", "VS"), ("VF", "NP")]
MINSTR = 2


def person_means(meta, X, block):
    m = (meta.block == block).values
    g = meta.pid.values[m]
    df = {p: X[m][g == p].mean(0) for p in np.unique(g) if (g == p).sum() >= MINSTR}
    return df


def equiv(a, b, mdc):
    """a = MB, b = ML (n, 101). Returns summary dict and curves."""
    sa, sb = a.std(0, ddof=1), b.std(0, ddof=1)
    r = np.array([np.corrcoef(a[:, t], b[:, t])[0, 1] for t in T])
    vd = np.var(b - a, 0, ddof=1)
    scale, decor = (sb - sa) ** 2, 2 * sa * sb * (1 - r)
    ci = spm1d.stats.ci_pairedsample(b, a, 0.1, datum="difference", mu=0)   # ML - MB
    lo, hi = ci.ci
    hw = hi - ci.mean
    hw_cf = hw * np.sqrt(scale / vd)
    eq = (np.abs(lo) <= mdc) & (np.abs(hi) <= mdc)
    return dict(n=len(a), mean_abs_bias=np.mean(np.abs(ci.mean)), mean_halfwidth=hw.mean(),
                sd_diff=np.sqrt(vd.mean()), r_mean=np.nanmean(r),
                frac_decorrelation=decor.mean() / vd.mean(), frac_scale=scale.mean() / vd.mean(),
                pct_equiv=100 * eq.mean(),
                pct_equiv_2deg=100 * np.mean((np.abs(lo) <= 2) & (np.abs(hi) <= 2)),
                pct_equiv_1deg=100 * np.mean((np.abs(lo) <= 1) & (np.abs(hi) <= 1)),
                pct_equiv_if_r1=100 * np.mean(np.abs(ci.mean) + hw_cf <= mdc),
                pct_equiv_bias_only=100 * np.mean(np.abs(ci.mean) <= mdc)), \
        dict(bias=ci.mean, lo=lo, hi=hi, eq=eq)


def main():
    _, _, _, mdc, _ = load()
    mdc = mdc.copy()
    mdc[SHORT.index("FootProg")] = 5.0
    meta, MB, ML = load_study3()
    bad = flag_gross(MB, meta).any(1) | flag_gross(ML, meta).any(1) | np.isnan(MB).any((1, 2)) \
        | np.isnan(ML).any((1, 2)) | meta.speed.isna().values
    meta, MB, ML = meta[~bad].reset_index(drop=True), MB[~bad], ML[~bad]

    pm = {(b, s): person_means(meta, X, b) for b in ABS for s, X in (("MB", MB), ("ML", ML))}
    spd = meta.groupby(["pid", "block"]).speed.mean()

    rows, curves = [], {}
    for b in ABS:
        pids = sorted(pm[(b, "MB")])
        A = np.stack([pm[(b, "MB")][p] for p in pids]); B = np.stack([pm[(b, "ML")][p] for p in pids])
        for v in range(12):
            s, c = equiv(A[:, v], B[:, v], mdc[v])
            rows.append(dict(analysis="absolute", contrast=b, variable=TITLES[v], MDC=mdc[v], **s,
                             size_of_quantity=np.mean(np.abs(A[:, v].mean(0)))))
            curves[("absolute", b, v)] = c
    for hi_b, lo_b in CHG:
        pids = sorted(set(pm[(hi_b, "MB")]) & set(pm[(lo_b, "MB")]))
        dv = np.array([spd[(p, hi_b)] - spd[(p, lo_b)] for p in pids])
        A = np.stack([pm[(hi_b, "MB")][p] - pm[(lo_b, "MB")][p] for p in pids])
        B = np.stack([pm[(hi_b, "ML")][p] - pm[(lo_b, "ML")][p] for p in pids])
        for v in range(12):
            s, c = equiv(A[:, v], B[:, v], mdc[v])
            mchg = A[:, v].mean(0)
            rows.append(dict(analysis="change", contrast=f"{hi_b}-{lo_b}", variable=TITLES[v], MDC=mdc[v], **s,
                             size_of_quantity=np.mean(np.abs(mchg)),
                             pct_MB_change_exceeds_MDC=100 * np.mean(np.abs(mchg) > mdc[v]),
                             speed_change=dv.mean()))
            curves[("change", f"{hi_b}-{lo_b}", v)] = dict(c, mb=mchg, ml=B[:, v].mean(0))
    tab = pd.DataFrame(rows)
    tab.to_csv(OUT_R / "T5_change_score_equivalence.csv", index=False, float_format="%.3f")

    piv = tab.pivot_table(index="variable", columns=["analysis", "contrast"], values="pct_equiv").reindex(TITLES)
    piv = piv[[("absolute", b) for b in ABS] + [("change", f"{h}-{l}") for h, l in CHG]]
    print("n per analysis:", tab.groupby(["analysis", "contrast"]).n.first().to_dict())
    print("\n% of cycle equivalent (90% CI within +/-MDC)\n", piv.round(0).to_string())
    for col in ("pct_equiv_2deg", "pct_equiv_1deg"):
        pv = tab.pivot_table(index="variable", columns=["analysis", "contrast"], values=col).reindex(TITLES)[piv.columns]
        print(f"\n{col}\n", pv.round(0).to_string())
    key = tab[(tab.contrast.isin(["NP", "VF-VS"]))].set_index(["variable", "contrast"])[
        ["mean_abs_bias", "mean_halfwidth", "sd_diff", "r_mean", "frac_decorrelation", "pct_equiv",
         "pct_equiv_if_r1", "pct_equiv_bias_only", "size_of_quantity", "pct_MB_change_exceeds_MDC"]]
    print("\n", key.round(2).to_string())

    # ---------------------------------------------------------------- figures
    fig, ax = plt.subplots(figsize=(12, 4.8))
    x = np.arange(12); w = 0.13
    cols = ["#9ecae1", "#4292c6", "#08519c", "#fdae6b", "#e6550d", "#a63603"]
    for k, colname in enumerate(piv.columns):
        ax.bar(x + (k - 2.5) * w, piv[colname].values, w, color=cols[k],
               label=("abs " if colname[0] == "absolute" else "change ") + colname[1])
    ax.set_xticks(x); ax.set_xticklabels(SHORT, rotation=45)
    ax.set_ylabel("% of gait cycle equivalent (±MDC)"); ax.set_ylim(0, 105)
    ax.legend(ncol=6, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, 1.12))
    fig.tight_layout(); fig.savefig(OUT_F / "figF_change_vs_absolute_equivalence.png", dpi=150); plt.close(fig)

    fig, axs = plt.subplots(3, 4, figsize=(15, 9), sharex=True)
    for v, a in enumerate(axs.flat):
        ca, cc = curves[("absolute", "NP", v)], curves[("change", "VF-VS", v)]
        a.fill_between(T, ca["lo"], ca["hi"], color="grey", alpha=0.35, label="absolute (NP): ML−MB 90% CI")
        a.fill_between(T, cc["lo"], cc["hi"], color="#e6550d", alpha=0.45, label="change VF−VS: ΔML−ΔMB 90% CI")
        a.plot(T, cc["mb"], color="#1f4fd8", lw=0.9, label="ΔMB (VF−VS)")
        a.plot(T, cc["ml"], color="#d62728", lw=0.9, ls="--", label="ΔML (VF−VS)")
        a.axhline(mdc[v], color="g", ls=":"); a.axhline(-mdc[v], color="g", ls=":"); a.axhline(0, color="k", lw=0.4)
        a.set_title(TITLES[v], fontsize=9)
    axs[0, 0].legend(fontsize=6.5, loc="lower left")
    for a in axs[-1]:
        a.set_xlabel("% gait cycle")
    for a in axs[:, 0]:
        a.set_ylabel("deg")
    fig.suptitle("Absolute agreement vs agreement on within-person change (green: ±MDC)")
    fig.tight_layout(); fig.savefig(OUT_F / "figG_change_equivalence_curves.png", dpi=150); plt.close(fig)


if __name__ == "__main__":
    main()
