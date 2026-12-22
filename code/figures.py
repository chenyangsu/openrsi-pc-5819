"""Figures from results/*.json -> results/figures/*.png|pdf (style follows ../PC-15120/code/figures.py)."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from scipy import stats

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
FIG = os.path.join(RES, "figures")
os.makedirs(FIG, exist_ok=True)
fams = {f.name for f in font_manager.fontManager.ttflist}
plt.rcParams.update({"font.family": "Arial" if "Arial" in fams else "DejaVu Sans",
                     "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7,
                     "legend.fontsize": 6, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.linewidth": 0.6, "pdf.fonttype": 42})
OI = {"black": "#000000", "orange": "#E69F00", "sky": "#56B4E9", "green": "#009E73",
      "yellow": "#F0E442", "blue": "#0072B2", "verm": "#D55E00", "purple": "#CC79A7"}
MM = 1 / 25.4
COMPS = ["PantheonPlus", "DESY5", "DESDovekie"]
NICE = {"PantheonPlus": "Pantheon+", "DESY5": "DES-SN5YR", "DESDovekie": "DES-Dovekie", "Union3": "Union3"}
CCOL = {"PantheonPlus": OI["blue"], "DESY5": OI["verm"], "DESDovekie": OI["green"], "Union3": OI["purple"]}
CMRK = {"PantheonPlus": "o", "DESY5": "s", "DESDovekie": "D", "Union3": "^"}


def L(n):
    return json.load(open(os.path.join(RES, n)))


def save(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, "%s.%s" % (name, ext)), dpi=400, bbox_inches="tight")
    plt.close(fig)


def bao_band(ax, b, horizontal=True):
    if horizontal:
        ax.axhspan(b["Om_mean"] - b["Om_sd"], b["Om_mean"] + b["Om_sd"], color="0.85", zorder=0, lw=0)
        ax.axhline(b["Om_mean"], color="0.45", lw=0.7, zorder=1)
    else:
        ax.axvspan(b["Om_mean"] - b["Om_sd"], b["Om_mean"] + b["Om_sd"], color="0.85", zorder=0, lw=0)
        ax.axvline(b["Om_mean"], color="0.45", lw=0.7, zorder=1)


def fig1_validation():
    v = L("validation.json")
    b = v["DESI_DR2_BAO"]
    fig, ax = plt.subplots(figsize=(88 * MM, 58 * MM))
    bao_band(ax, b, horizontal=False)
    names = COMPS + ["Union3"]
    for k, n in enumerate(names):
        y = len(names) - k
        r, p = v[n], v["published"][n]
        ax.errorbar(r["Om_mean"], y + 0.12, xerr=r["Om_sd"], fmt=CMRK[n], color=CCOL[n], ms=4, lw=1, capsize=2,
                    label="this work" if k == 0 else None)
        ax.errorbar(p["value"], y - 0.12, xerr=[[p["err_lo"]], [p["err_hi"]]], fmt=CMRK[n], mfc="white",
                    color=CCOL[n], ms=4, lw=1, capsize=2, label="published" if k == 0 else None)
        t = r["tension_vs_DESI_DR2"]
        ax.text(0.405, y, "%.2f$\\sigma$" % t["n_sigma_gauss"], va="center", fontsize=6)
    ax.set_yticks(range(len(names), 0, -1))
    ax.set_yticklabels(["%s\n(N=%d)" % (NICE[n], v[n]["N"]) for n in names])
    ax.set_xlim(0.27, 0.43)
    ax.set_xlabel(r"$\Omega_m$ (flat $\Lambda$CDM, SN alone, $M$ marginalised)")
    ax.set_title("SN-only $\\Omega_m$ vs DESI DR2 BAO (grey: %.4f $\\pm$ %.4f, 68%%)" % (b["Om_mean"], b["Om_sd"]))
    ax.text(0.405, len(names) + 0.55, "tension", fontsize=6)
    ax.legend(loc="lower left", frameon=False)
    ax.set_ylim(0.4, len(names) + 0.8)
    fig.text(0.0, -0.10, "Error bars: posterior 68% (sd). Union3 N = 22 spline nodes. Tension = "
             "$(\\Omega_m^{SN}-\\Omega_m^{BAO})/\\sqrt{\\sigma_{SN}^2+\\sigma_{BAO}^2}$.", fontsize=5.5)
    save(fig, "fig1_validation_tension")


def fig2_variants():
    R = L("results.json")
    v = L("validation.json")
    b = v["DESI_DR2_BAO"]
    keep = lambda i: i.startswith(("V1", "V2", "V3", "V4", "V5")) or i in (
        "V6_drop_DES", "V6_drop_FOUND", "V6_drop_HST", "V6_drop_SDSS", "V6_drop_PS1MD", "V6_drop_SNLS",
        "V7_off_STAT_ONLY", "V7_off_CALIBplusSALT3", "V7_off_CAL_SALT3", "V7_off_CALIB")
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 95 * MM), sharex=True)
    for ax, c in zip(axs, COMPS):
        rows = [r for r in R["variants"][c]["rows"] if r.get("computable", True) and keep(r["id"])]
        bao_band(ax, b, horizontal=False)
        full = R["variants"][c]
        ax.axvspan(full["full_Om"] - full["full_sd"], full["full_Om"] + full["full_sd"], color=CCOL[c], alpha=0.12, lw=0)
        ax.axvline(full["full_Om"], color=CCOL[c], lw=0.7, ls="--")
        for k, r in enumerate(rows):
            y = len(rows) - k
            sig = r["p_maxT"] < 0.05
            ax.errorbar(r["Om"], y, xerr=r["sd"], fmt="o", ms=3 if not sig else 4.5,
                        mfc=CCOL[c] if r["p_mock"] < 0.05 else "white", color=CCOL[c], lw=0.8, capsize=1.5)
            if sig:
                ax.text(r["Om"], y - 0.3, "FWER p=%.3f" % r["p_maxT"], va="top", ha="center", fontsize=5)
        ax.set_yticks(range(len(rows), 0, -1))
        ax.set_yticklabels(["%s (n=%d)" % (r["id"].replace("V7_off_", "V7 off ").replace("_", " "), r["n"]) for r in rows],
                           fontsize=5.2)
        ax.set_title("%s: full %.4f $\\pm$ %.4f" % (NICE[c], full["full_Om"], full["full_sd"]))
        ax.set_xlabel(r"$\Omega_m$ (SN alone)")
        ax.set_xlim(0.22, 0.52)
    fig.text(0.0, -0.03, "Points: posterior mean $\\pm$ sd for selected pre-specified variants (all variants in results.json). "
             "Filled: two-sided mock p < 0.05 (2000 null mocks); labelled: Westfall-Young FWER p < 0.05 within compilation. "
             "Dashed/coloured band: full sample; grey: DESI DR2 BAO 68%. 'drop DES' (low-z only) error bars are clipped.", fontsize=5.3, wrap=True)
    fig.tight_layout()
    save(fig, "fig2_variant_forest")


def fig3_standardized():
    R = L("results.json")
    fig, axs = plt.subplots(3, 1, figsize=(180 * MM, 120 * MM), sharex=False)
    famcol = {"V1": OI["blue"], "V2": OI["sky"], "V3": OI["orange"], "V4": OI["verm"], "V5": OI["verm"],
              "V6": OI["green"], "V7": OI["purple"]}
    for ax, c in zip(axs, COMPS):
        rows = [r for r in R["variants"][c]["rows"] if r.get("computable", True)]
        x = np.arange(len(rows))
        t = np.array([r["shift"] / r["null_shift_sd"] if r["null_shift_sd"] > 0 else 0 for r in rows])
        cols = [famcol[r["id"][:2]] for r in rows]
        ax.bar(x, t, color=cols, width=0.75)
        mocks = np.load(os.path.join(RES, "mocks_%s.npz" % c))
        q = np.quantile(mocks["std_shifts"].max(0), 0.95)
        ax.axhline(q, color="0.3", lw=0.6, ls="--"); ax.axhline(-q, color="0.3", lw=0.6, ls="--")
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_xticks(x)
        ax.set_xticklabels([r["id"].split("_", 1)[1] for r in rows], rotation=90, fontsize=4.6)
        ax.set_ylabel("shift / null sd")
        ax.set_title("%s (family of %d; dashed: 95%% FWER threshold of max |t| = %.2f; positive = away from BAO)" % (
            NICE[c], len(rows), q), fontsize=6.5)
        ax.set_xlim(-0.8, len(rows) - 0.2)
        ax.set_ylim(-4.2, 4.2)
    handles = [plt.Rectangle((0, 0), 1, 1, color=v) for v in famcol.values()]
    fig.legend(handles[:4] + handles[5:], ["V1 z_min", "V2 z_max", "V3 drop LOWZ", "V4/V5 offset", "V6 survey LOO",
                                          "V7 sys off"], ncol=6, frameon=False, loc="lower center",
               bbox_to_anchor=(0.5, 1.0), fontsize=5.5)
    fig.text(0.0, -0.01, "Bars: (Omega_m variant - Omega_m full)/sd of the same shift in 2000 null mocks drawn from the "
             "released total covariance.", fontsize=5.5)
    fig.tight_layout()
    save(fig, "fig3_standardized_shifts")


def fig4_matched():
    m = L("matched.json")["D4"]
    fig, axs = plt.subplots(1, 3, figsize=(180 * MM, 60 * MM), sharey=True)
    for ax, (k, lab) in zip(axs, [("PantheonPlus_minus_DESY5", "Pantheon+ $-$ DES-SN5YR"),
                                  ("PantheonPlus_minus_DESDovekie", "Pantheon+ $-$ DES-Dovekie"),
                                  ("DESY5_minus_DESDovekie", "DES-SN5YR $-$ DES-Dovekie")]):
        r = m[k]
        z, dr, low = np.array(r["z"]), np.array(r["dr"]), np.array(r["lowz"])
        ax.plot(z[low], dr[low], ".", ms=1.5, color=OI["orange"], alpha=0.5, label="LOWZ (n=%d)" % low.sum())
        ax.plot(z[~low], dr[~low], ".", ms=1.5, color=OI["blue"], alpha=0.35, label="DES (n=%d)" % (~low).sum())
        edges = np.array([0.01, 0.04, 0.07, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.2])
        for a, bb in zip(edges[:-1], edges[1:]):
            s = (z >= a) & (z < bb)
            if s.sum() >= 5:
                se = dr[s].std(ddof=1) / np.sqrt(s.sum())
                ax.errorbar(np.sqrt(a * bb), dr[s].mean(), yerr=se, fmt="o", color="k", ms=3, lw=0.8, capsize=1.5)
        ax.axhline(0, color="0.5", lw=0.5)
        ax.set_xscale("log")
        ax.set_xticks([0.02, 0.05, 0.1, 0.2, 0.5, 1.0])
        ax.set_xticklabels(["0.02", "0.05", "0.1", "0.2", "0.5", "1"])
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xlabel("$z_{HD}$ (log scale)")
        ax.set_title("%s\nstep (LOWZ$-$DES) = %+.3f [%+.3f, %+.3f] mag" % (lab, r["step_mean"], *r["step_ci95"]), fontsize=6)
        ax.set_ylim(-0.3, 0.3)
        ax.legend(frameon=False, loc="lower left", markerscale=4)
    axs[0].set_ylabel(r"$\Delta\mu$ same SN (mag; mean of DES rows set to 0)")
    fig.text(0.0, -0.04, "Black: bin means $\\pm$ standard error. Step CI: 10000 SN bootstrap resamples. "
             "Residuals relative to flat LCDM $\\Omega_m$=0.3 at each compilation's own $z_{HD}$. y axis clipped at $\\pm$0.3 mag.", fontsize=5.5)
    fig.tight_layout()
    save(fig, "fig4_matched_SNe")


def fig5_decomposition():
    R = L("results.json")["recalibration_decomposition_D5"]
    lab = ["DES-SN5YR\nfull (1829)", "common\nrows (1718)", "swap $\\mu$\nLOWZ (186)", "swap $\\mu$\nDES (1532)",
           "swap\ncovariance", "swap $z$", "Dovekie\nfull (1820)"]
    om = [p["Om"] for p in R["path_Om"]]
    sd = [p["sd"] for p in R["path_Om"]]
    fig, ax = plt.subplots(figsize=(110 * MM, 60 * MM))
    x = np.arange(len(om))
    ax.errorbar(x, om, yerr=sd, fmt="o-", color=OI["verm"], ms=4, lw=0.8, capsize=2)
    for i in range(1, len(om)):
        ax.text(x[i], om[i] + sd[i] + 0.002, "%+.4f" % (om[i] - om[i - 1]), ha="center", fontsize=5.5)
    ax.axhline(0.2975, color="0.45", lw=0.7)
    ax.axhspan(0.2975 - 0.0086, 0.2975 + 0.0086, color="0.85", lw=0, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=5.5)
    ax.set_ylabel(r"$\Omega_m$ (SN alone)")
    ax.set_ylim(0.285, 0.38)
    ax.set_title("DES-SN5YR $\\rightarrow$ DES-Dovekie by sequential substitution (total %+.4f)" % R["total_dOm"])
    fig.text(0.0, -0.06, "Error bars: posterior sd of each fit (not of the increments, which are deterministic). Zero point of the "
             "swapped $\\mu$ = mean change of common DES rows. Grey: DESI DR2 BAO 68%.", fontsize=5.3)
    save(fig, "fig5_recalibration_decomposition")


def fig6_controls_history():
    fig, axs = plt.subplots(1, 2, figsize=(180 * MM, 80 * MM))
    ax = axs[0]
    xx = np.linspace(0, 12, 300)
    ax.plot(xx, stats.chi2.sf(xx, 1), color="k", lw=0.8, label=r"$\chi^2_1$ survival")
    for c in COMPS:
        cc = L("controls_%s.json" % c)["NC1"]
        R = L("variants_%s.json" % c)
        v4 = [v for v in R["variants"] if v["fam"] == "V4"][0]
        dch = np.sort(np.array(cc["dchi2_random"]))
        ax.step(dch, 1 - np.arange(len(dch)) / len(dch), where="post", color=CCOL[c], lw=0.8,
                label="%s random splits (n=%d, KS p=%.2f)" % (NICE[c], len(dch), cc["ks_vs_chi2_1_p"]))
        ax.plot(v4["dchi2"], cc["rank_p_dchi2"], CMRK[c], color=CCOL[c], ms=5,
                label="%s LOWZ offset (V4): $\\Delta\\chi^2$=%.2f, rank p=%.3f" % (NICE[c], v4["dchi2"], cc["rank_p_dchi2"]))
    ax.set_yscale("log"); ax.set_ylim(5e-4, 1.2); ax.set_xlim(0, 12); ax.set_xlabel(r"$\Delta\chi^2$ for a free magnitude offset")
    ax.set_ylabel("P(random split $\\geq$ value)")
    ax.legend(frameon=False, fontsize=5, loc="upper right")
    ax.set_title("NC1: 1000 random splits of size $n_{LOWZ}$ per compilation")
    ax = axs[1]
    w = L("results.json")["common_history_D6"]
    names = COMPS + ["Union3"]
    x = np.arange(len(names))
    q1 = [w[n]["Q_DMAP_LCDM"] for n in names]
    q2 = [w[n]["Q_DMAP_w0wa"] for n in names]
    q3 = [w[n].get("Q_DMAP_LCDM_offset", np.nan) for n in names]
    ax.bar(x - 0.25, q1, 0.25, color=OI["sky"], label=r"$\Lambda$CDM")
    ax.bar(x, q2, 0.25, color=OI["orange"], label=r"$w_0w_a$CDM (common history)")
    ax.bar(x + 0.25, q3, 0.25, color=OI["green"], label=r"$\Lambda$CDM + LOWZ offset (V4)")
    ax.axhline(stats.chi2.isf(0.05, 1), color="0.3", ls="--", lw=0.6)
    ax.text(-0.45, stats.chi2.isf(0.05, 1) + 0.15, "p=0.05 (1 dof)", fontsize=5.5, ha="left")
    ax.text(len(names) - 1 + 0.25, 0.1, "n/a", fontsize=5, ha="center", rotation=90)
    ax.set_xticks(x); ax.set_xticklabels([NICE[n] for n in names])
    ax.set_ylabel(r"$Q_{DMAP}=\chi^2_{SN+BAO}-\chi^2_{SN}-\chi^2_{BAO}$")
    ax.set_title("SN$-$BAO goodness-of-fit loss (DESI DR2, no CMB)")
    for off, qq in [(-0.25, q1), (0, q2), (0.25, q3)]:
        for i, v in enumerate(qq):
            if np.isfinite(v):
                ax.text(x[i] + off, v + 0.12, "%.2f" % v, ha="center", fontsize=4.5)
    ax.set_ylim(0, 11)
    ax.legend(frameon=False, fontsize=5.5, loc="upper right")
    fig.tight_layout()
    fig.text(0.0, -0.03, "Left: survival of the offset $\\Delta\\chi^2$ over 1000 random SN subsets of the same size as LOWZ, "
             "with the observed LOWZ offset marked. Right: offset model not fitted for Union3 (22 compressed nodes, no per-SN "
             "survey label); $w_0w_a$CDM uses one ($w_0$, $w_a$) fitted to SN+BAO jointly.", fontsize=5.3, wrap=True)
    save(fig, "fig6_controls_and_common_history")


if __name__ == "__main__":
    fig1_validation()
    fig2_variants()
    fig3_standardized()
    fig4_matched()
    fig5_decomposition()
    fig6_controls_history()
    print("figures written")
