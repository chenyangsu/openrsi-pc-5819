"""Shared observations across compilations (prespec D4, D5, D7).
D4: matched-SN distance differences, LOWZ-vs-DES step, SN bootstrap, propagation to Omega_m.
D5: DES-SN5YR -> Dovekie sequential substitution on the 1718 common SNe.
D7: linearised-GLS correlation of Omega_m estimates between compilations from matched SNe.
Writes results/matched.json."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

import fitcore as F
import sndata as S
from match_sne import match
from variants import lowz_mask

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
OM_REF = 0.3


def fit_om(z, zhel, y, cov):
    mu = F.sn_model_grid(z, zhel)
    g = F.GridFit(mu, cov, np.ones((len(y), 1)))
    s = F.summarize_grid(g.chi2(y))
    return float(s["mean"]), float(s["sd"])


def resid(d):
    return d["y"] - F.sn_model(d["z"], d["zhel"], OM_REF)


def d4_pair(A, B, rng, nboot=10000):
    """Delta r = r_A - r_B per unique B SN (A duplicates averaged); step = mean(LOWZ) - mean(DES)."""
    p = match(A, B)
    rA, rB = resid(A), resid(B)
    byB = {}
    for i, j in p:
        byB.setdefault(j, []).append(rA[i] - rB[j])
    J = np.array(sorted(byB))
    dr = np.array([np.mean(byB[j]) for j in J])
    low = B["survey"][J] != 10
    dr = dr - np.mean(dr[~low])                  # zero point arbitrary (M free): DES rows mean = 0
    step = float(np.mean(dr[low]) - np.mean(dr[~low]))
    med = float(np.median(dr[low]) - np.median(dr[~low]))
    il, ih = np.where(low)[0], np.where(~low)[0]
    bs = np.empty(nboot)
    for k in range(nboot):
        a = rng.choice(il, len(il)); b = rng.choice(ih, len(ih))
        bs[k] = dr[a].mean() - dr[b].mean()
    # z dependence inside DES rows: slope of dr vs z
    zz = B["z"][J][~low]
    slope = np.polyfit(zz, dr[~low], 1)[0]
    bsl = np.empty(2000)
    for k in range(2000):
        b = rng.choice(len(zz), len(zz))
        bsl[k] = np.polyfit(zz[b], dr[~low][b], 1)[0]
    return dict(n_pairs=len(p), n_B_SNe=int(len(J)), n_lowz=int(low.sum()), n_des=int((~low).sum()),
                step_mean=step, step_ci95=[float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))],
                step_sd=float(bs.std()), step_median=med, rms_lowz=float(dr[low].std()),
                rms_des=float(dr[~low].std()), des_slope_per_z=float(slope),
                des_slope_ci95=[float(np.quantile(bsl, 0.025)), float(np.quantile(bsl, 0.975))],
                z=B["z"][J].tolist(), dr=dr.tolist(), lowz=low.tolist())


def propagate(d, step):
    """Omega_m of compilation d after adding `step` to all its LOWZ rows."""
    low = lowz_mask(d)
    y = d["y"] + step * low
    return fit_om(d["z"], d["zhel"], y, d["cov"])


def d5(A, B):
    """A = DES-SN5YR, B = Dovekie."""
    p = match(A, B)
    ia = np.array([i for i, j in p]); jb = np.array([j for i, j in p])
    rA, rB = resid(A), resid(B)
    low = A["survey"][ia] != 10
    dlt = rB[jb] - rA[ia]
    c_des = float(np.mean(dlt[~low]))
    c_all = float(np.mean(dlt))
    zA, hA = A["z"][ia], A["zhel"][ia]
    covA = A["cov"][np.ix_(ia, ia)]
    covB = B["cov"][np.ix_(jb, jb)]
    yA = A["y"][ia]
    steps = {}
    steps["a_DES5YR_full"] = fit_om(A["z"], A["zhel"], A["y"], A["cov"])
    steps["b_DES5YR_common"] = fit_om(zA, hA, yA, covA)
    out = {}
    for c, lab in [(c_des, "zero_point_DESrows"), (c_all, "zero_point_allrows")]:
        st = dict(steps)
        y1 = yA + np.where(low, dlt - c, 0.0)
        st["c_swap_mu_LOWZ"] = fit_om(zA, hA, y1, covA)
        y2 = yA + (dlt - c)
        st["d_swap_mu_DES_too"] = fit_om(zA, hA, y2, covA)
        st["e_swap_cov"] = fit_om(zA, hA, y2, covB)
        st["f_swap_z"] = fit_om(B["z"][jb], B["zhel"][jb], B["y"][jb], covB)
        st["g_Dovekie_full"] = fit_om(B["z"], B["zhel"], B["y"], B["cov"])
        # reversed order: DES rows first, then LOWZ
        y3 = yA + np.where(~low, dlt - c, 0.0)
        st["c'_swap_mu_DES_first"] = fit_om(zA, hA, y3, covA)
        out[lab] = {k: dict(mean=v[0], sd=v[1]) for k, v in st.items()}
    lowdelta = dlt[low] - c_des
    out["mu_change_LOWZ_minus_DES_mean"] = float(np.mean(lowdelta))
    out["mu_change_LOWZ_minus_DES_median"] = float(np.median(lowdelta))
    out["n_common"] = int(len(p)); out["n_common_lowz"] = int(low.sum())
    out["n_only_DES5YR"] = int(len(A["y"]) - len(p)); out["n_only_Dovekie"] = int(len(B["y"]) - len(p))
    out["zero_points"] = dict(c_des=c_des, c_all=c_all)
    return out


def gls_weights(d):
    """Linearised Omega_m estimator weights at the MAP: w = P J / (J^T P J)."""
    n = len(d["y"])
    mu = F.sn_model_grid(d["z"], d["zhel"])
    g = F.GridFit(mu, d["cov"], np.ones((n, 1)))
    i = int(np.argmin(g.chi2(d["y"])))
    J = (mu[:, i + 1] - mu[:, i - 1]) / (F.OM_GRID[i + 1] - F.OM_GRID[i - 1])
    PJ = g.P @ J
    return PJ / (J @ PJ), 1.0 / np.sqrt(J @ PJ)


def d7(A, B, wA, sA, wB, sB):
    p = match(A, B)
    ia = np.array([i for i, j in p]); jb = np.array([j for i, j in p])
    statA = np.diag(A["stat"]) if A["stat"] is not None else None
    sdA, sdB = np.sqrt(np.diag(A["stat"])[ia]), np.sqrt(np.diag(B["stat"])[jb])
    # stat part: same SN fully correlated (rho=1) for matched pairs, else 0
    cov_stat = np.sum(wA[ia] * wB[jb] * sdA * sdB)
    # sys part (upper model): average of the two sys blocks on matched rows, fully shared
    sysA = (A["cov"] - A["stat"])[np.ix_(ia, ia)]
    sysB = (B["cov"] - B["stat"])[np.ix_(jb, jb)]
    cov_sys = wA[ia] @ (0.5 * (sysA + sysB)) @ wB[jb]
    r_lo = cov_stat / (sA * sB)
    r_hi = (cov_stat + cov_sys) / (sA * sB)
    return dict(n_pairs=len(p), rho_stat_only=float(r_lo), rho_stat_plus_sys=float(r_hi))


def main():
    rng = np.random.default_rng(5819)
    D = {k: S.LOADERS[k]() for k in ["PantheonPlus", "DESY5", "DESDovekie"]}
    res = {"D4": {}, "D7": {}}
    for A, B in [("PantheonPlus", "DESY5"), ("PantheonPlus", "DESDovekie"), ("DESY5", "DESDovekie")]:
        r = d4_pair(D[A], D[B], rng)
        # propagate: make B look like A on its LOWZ rows (add +step), and A like B (add -step)
        r["Om_B_with_A_like_LOWZ"] = propagate(D[B], r["step_mean"])
        r["Om_A_with_B_like_LOWZ"] = propagate(D[A], -r["step_mean"])
        res["D4"]["%s_minus_%s" % (A, B)] = r
        print("D4 %s - %s: %d SNe (%d LOWZ, %d DES) step %+.4f [%+.4f,%+.4f] median-step %+.4f | DES slope %+.4f/z [%+.4f,%+.4f] | Om_B->%.4f  Om_A->%.4f" % (
            A, B, r["n_B_SNe"], r["n_lowz"], r["n_des"], r["step_mean"], *r["step_ci95"], r["step_median"],
            r["des_slope_per_z"], *r["des_slope_ci95"], r["Om_B_with_A_like_LOWZ"][0], r["Om_A_with_B_like_LOWZ"][0]))
    res["D5"] = d5(D["DESY5"], D["DESDovekie"])
    for lab in ["zero_point_DESrows", "zero_point_allrows"]:
        print("D5", lab, {k: round(v["mean"], 4) for k, v in res["D5"][lab].items()})
    print("D5 LOWZ mu change relative to DES rows: mean %+.4f median %+.4f" % (
        res["D5"]["mu_change_LOWZ_minus_DES_mean"], res["D5"]["mu_change_LOWZ_minus_DES_median"]))
    W = {k: gls_weights(D[k]) for k in D}
    for A, B in [("PantheonPlus", "DESY5"), ("PantheonPlus", "DESDovekie"), ("DESY5", "DESDovekie")]:
        r = d7(D[A], D[B], W[A][0], W[A][1], W[B][0], W[B][1])
        r["sd_lin_A"], r["sd_lin_B"] = float(W[A][1]), float(W[B][1])
        res["D7"]["%s__%s" % (A, B)] = r
        print("D7 %s x %s: rho %.3f (stat only) .. %.3f (stat+sys); linear sd %.4f %.4f" % (
            A, B, r["rho_stat_only"], r["rho_stat_plus_sys"], W[A][1], W[B][1]))
    json.dump(res, open(os.path.join(OUT, "matched.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
