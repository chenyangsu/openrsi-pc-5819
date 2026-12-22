"""Negative controls NC1 (random splits) and NC2 (placebo offsets inside single instruments),
real data, per prespec. Free additive offset for an indicator set S, via the exact rank-1 update
chi2_S(g) = chi2(g) - (x^T P r_g)^2 / (x^T P x) of the M-profiled chi2.
Usage: python controls.py NAME   -> results/controls_NAME.json"""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats

import fitcore as F
import sndata as S
from variants import lowz_mask

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


class OffsetScan:
    def __init__(self, d):
        n = len(d["y"])
        self.mu = F.sn_model_grid(d["z"], d["zhel"])
        g = F.GridFit(self.mu, d["cov"], np.ones((n, 1)))
        self.P = g.P
        self.R = (g.P @ d["y"])[:, None] - g.PM            # P r_g, n x G
        self.c2 = g.chi2(d["y"])
        s = F.summarize_grid(self.c2)
        self.mean0 = float(s["mean"])

    def fit(self, mask):
        x = mask.astype(float)
        a = x @ self.R                                      # G
        b = x @ self.P @ x
        c2 = self.c2 - a ** 2 / b
        s = F.summarize_grid(c2)
        i = int(np.argmin(c2))
        w = s["w"][:, 0]
        dg = a / b                                          # conditional offset estimate per Om
        dm = float((w * dg).sum())
        dsd = float(np.sqrt(1.0 / b + (w * dg ** 2).sum() - dm ** 2))   # marginal over Om
        return dict(mean=float(s["mean"]), sd=float(s["sd"]), dchi2=float(self.c2.min() - c2.min()),
                    delta=float(a[i] / b), delta_sd_cond=float(1 / np.sqrt(b)),
                    delta_marg_mean=dm, delta_marg_sd=dsd,
                    shift=float(s["mean"] - self.mean0))


def main():
    name = sys.argv[1]
    d = S.LOADERS[name]()
    sc = OffsetScan(d)
    n = len(d["y"])
    low = lowz_mask(d)
    rng = np.random.default_rng(5819)
    obs = sc.fit(low)
    obs_v5 = sc.fit(d["z"] < 0.1)
    # NC1 random splits of size n_LOWZ
    R = [sc.fit(np.isin(np.arange(n), rng.choice(n, low.sum(), replace=False))) for _ in range(1000)]
    dch = np.array([r["dchi2"] for r in R])
    sh = np.array([r["shift"] for r in R])
    pv = stats.chi2.sf(dch, 1)
    k = int((pv < 0.05).sum())
    ci = stats.binomtest(k, len(pv)).proportion_ci(0.95)
    nc1 = dict(n_splits=len(R), size=int(low.sum()), ks_vs_chi2_1_p=float(stats.kstest(dch, "chi2", args=(1,)).pvalue),
               mean_dchi2=float(dch.mean()), rate_p_lt_0p05=k / len(pv), rate_ci95=[float(ci.low), float(ci.high)],
               shift_sd=float(sh.std()), shift_abs_q95=float(np.quantile(np.abs(sh), 0.95)),
               observed_V4=obs, observed_V5=obs_v5,
               rank_p_dchi2=float((1 + np.sum(dch >= obs["dchi2"])) / (len(R) + 1)),
               rank_p_abs_shift=float((1 + np.sum(np.abs(sh) >= abs(obs["shift"]))) / (len(R) + 1)),
               dchi2_random=dch.round(5).tolist())
    # NC2 placebo splits inside single instruments
    plc = []
    des = d["survey"] == 10
    for zs in [0.3, 0.5, 0.7]:
        m = des & (d["z"] < zs)
        if 5 <= m.sum() < des.sum() - 5:
            plc.append(("DES_z<%g" % zs, m))
    zl = np.median(d["z"][low])
    plc.append(("LOWZ_z<median(%.4f)" % zl, low & (d["z"] < zl)))
    if name == "PantheonPlus":
        for s, lab in [(1, "SDSS"), (15, "PS1MD"), (4, "SNLS")]:
            sel = d["survey"] == s
            zm = np.median(d["z"][sel])
            plc.append(("%s_z<median(%.3f)" % (lab, zm), sel & (d["z"] < zm)))
    nc2 = []
    for lab, m in plc:
        r = sc.fit(m)
        r.update(id=lab, n=int(m.sum()), p_LR=float(stats.chi2.sf(r["dchi2"], 1)))
        nc2.append(r)
        print("  placebo %-28s n=%4d delta %+.4f+-%.4f(marg) dchi2 %.2f p %.3f shift %+.4f" % (
            lab, m.sum(), r["delta_marg_mean"], r["delta_marg_sd"], r["dchi2"], r["p_LR"], r["shift"]))
    kk = sum(r["p_LR"] < 0.05 for r in nc2)
    out = dict(name=name, NC1=nc1, NC2=nc2, NC2_n_p_lt_0p05=int(kk), NC2_n=len(nc2),
               NC2_binom_p_ge_k=float(stats.binom.sf(kk - 1, len(nc2), 0.05)) if kk else 1.0)
    print(name, "V4 delta (marginal over Om) %+.4f +- %.4f (conditional sd %.4f); V5 %+.4f +- %.4f" % (
        obs["delta_marg_mean"], obs["delta_marg_sd"], obs["delta_sd_cond"], obs_v5["delta_marg_mean"], obs_v5["delta_marg_sd"]))
    print(name, "NC1: KS p %.3f mean dchi2 %.3f rate(p<.05) %.3f [%.3f,%.3f]; V4 dchi2 %.2f rank p %.4f, |shift| %.4f rank p %.4f" % (
        nc1["ks_vs_chi2_1_p"], nc1["mean_dchi2"], nc1["rate_p_lt_0p05"], *nc1["rate_ci95"], obs["dchi2"],
        nc1["rank_p_dchi2"], abs(obs["shift"]), nc1["rank_p_abs_shift"]))
    json.dump(out, open(os.path.join(OUT, "controls_%s.json" % name), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
