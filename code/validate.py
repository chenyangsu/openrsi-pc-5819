"""Validation: full-sample flat-LCDM Omega_m from each SN compilation alone and DESI DR2 BAO alone,
compared with published values. Also the full-sample SN-vs-BAO tension metrics.
Writes results/validation.json. No subsample or offset fits here."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats

import fitcore as F
import sndata as S

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")

PUBLISHED = {   # value, -err, +err, source (opened)
    "PantheonPlus": (0.334, 0.018, 0.018, "arXiv:2202.04077 abstract (Brout et al. 2022)"),
    "DESY5": (0.352, 0.017, 0.017, "arXiv:2401.02929 abstract (DES Collaboration 2024)"),
    "DESDovekie": (0.330, 0.015, 0.015, "arXiv:2511.07517 abstract, Table 10 (Popovic et al. 2025)"),
    "Union3": (0.356, 0.026, 0.028, "arXiv:2311.12098 Table 5 (Rubin et al. 2023)"),
    "DESI_DR2_BAO": (0.2975, 0.0086, 0.0086, "arXiv:2503.14738 Eq. 17 (DESI DR2)"),
}


def sn_full(name, orad=F.OR):
    d = S.LOADERS[name]()
    mu = F.sn_model_grid(d["z"], d["zhel"], orad=orad)
    g = F.GridFit(mu, d["cov"], np.ones((len(d["y"]), 1)))
    c2 = g.chi2(d["y"])
    s = F.summarize_grid(c2)
    xm, cm = F.refine_map(c2)
    return d, c2, s, xm, cm


def bao_full(orad=F.OR):
    b = S.load_desi_dr2()
    c2 = F.bao_chi2_grid(b, orad=orad)            # G x H
    cmin = c2.min()
    w = np.exp(-0.5 * (c2 - cmin))
    w /= w.sum()
    pom = w.sum(1)
    phr = w.sum(0)
    mean = (F.OM_GRID * pom).sum()
    sd = np.sqrt(((F.OM_GRID - mean) ** 2 * pom).sum())
    hm = (F.HRD_GRID * phr).sum()
    hs = np.sqrt(((F.HRD_GRID - hm) ** 2 * phr).sum())
    cov = (w * (F.OM_GRID[:, None] - mean) * (F.HRD_GRID[None, :] - hm)).sum()
    prof = c2.min(1)                               # profile over hrd
    return b, dict(mean=mean, sd=sd, hrd_mean=hm, hrd_sd=hs, corr=cov / (sd * hs),
                   chi2min=float(cmin), ndata=len(b["y"]), prof=prof, pom=pom)


def tension(sn_s, sn_c2, bao):
    """Three metrics: (1) Gaussian difference of posterior means; (2) exact parameter-shift
    probability from the 1-D posteriors; (3) goodness-of-fit loss Q_DMAP (shared Omega_m)."""
    d = sn_s["mean"] - bao["mean"]
    s = np.hypot(sn_s["sd"], bao["sd"])
    # (2) P(Omega_m^SN - Omega_m^BAO <= 0) by discrete convolution on the common grid
    psn = sn_s["w"][:, 0] if sn_s["w"].ndim == 2 else sn_s["w"]
    pb = bao["pom"]
    conv = np.convolve(psn, pb[::-1])               # distribution of index difference
    dgrid = (np.arange(len(conv)) - (len(pb) - 1)) * 0.0005
    p_le0 = conv[dgrid <= 1e-12].sum()
    p2 = 2 * min(p_le0, 1 - p_le0)
    # (3) Q_DMAP = min(chi2_SN + chi2_BAO) - min chi2_SN - min chi2_BAO
    q = (sn_c2 + bao["prof"]).min() - sn_c2.min() - bao["prof"].min()
    pq = stats.chi2.sf(q, 1)
    return dict(dOm=d, sigma_comb=s, n_sigma_gauss=d / s,
                p_shift_two_sided=p2, n_sigma_shift=stats.norm.isf(p2 / 2),
                Q_DMAP=q, p_QDMAP=pq, n_sigma_QDMAP=stats.norm.isf(pq / 2))


def main():
    res = {"published": {k: dict(value=v[0], err_lo=v[1], err_hi=v[2], source=v[3])
                         for k, v in PUBLISHED.items()}}
    b, bao = bao_full()
    b0, bao0 = bao_full(orad=0.0)
    res["DESI_DR2_BAO"] = dict(Om_mean=bao["mean"], Om_sd=bao["sd"], hrd_mean=bao["hrd_mean"],
                               hrd_sd=bao["hrd_sd"], corr_Om_hrd=bao["corr"],
                               chi2min=bao["chi2min"], ndata=bao["ndata"],
                               Om_mean_Or0=bao0["mean"],
                               published="0.2975 +- 0.0086; hrd 101.54 +- 0.73 Mpc; r=-0.92")
    print("DESI DR2 BAO: Om %.4f +- %.4f  hrd %.2f +- %.2f  r %.3f  chi2min %.2f  (Or=0: %.4f)" % (
        bao["mean"], bao["sd"], bao["hrd_mean"], bao["hrd_sd"], bao["corr"], bao["chi2min"], bao0["mean"]))
    for name in ["PantheonPlus", "DESY5", "DESDovekie", "Union3"]:
        d, c2, s, xm, cm = sn_full(name)
        _, _, s0, _, _ = sn_full(name, orad=0.0)
        t = tension(s, c2, bao)
        pub = PUBLISHED[name]
        res[name] = dict(N=int(len(d["y"])), Om_mean=s["mean"], Om_sd=s["sd"], Om_map=xm,
                         Om_q16=s["q16"], Om_q84=s["q84"], chi2min=cm, dof=int(len(d["y"]) - 2),
                         Om_mean_Or0=s0["mean"],
                         diff_from_published=s["mean"] - pub[0],
                         diff_in_published_sigma=(s["mean"] - pub[0]) / (0.5 * (pub[1] + pub[2])),
                         tension_vs_DESI_DR2=t)
        print("%-12s N=%4d Om mean %.4f sd %.4f map %.4f [%.4f,%.4f] chi2 %.1f/%d | pub %.3f | Or=0 %.4f | "
              "T_gauss %.2f  T_shift %.2f  Q_DMAP %.2f (%.2f sig)" % (
                  name, len(d["y"]), s["mean"], s["sd"], xm, s["q16"], s["q84"], cm, len(d["y"]) - 2,
                  pub[0], s0["mean"], t["n_sigma_gauss"], t["n_sigma_shift"], t["Q_DMAP"], t["n_sigma_QDMAP"]))
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(os.path.join(OUT, "validation.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
