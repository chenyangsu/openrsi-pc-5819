"""Post hoc diagnostics (NOT pre-specified; reported as such). Writes results/posthoc.json.
A. Triple-matched SNe (P+ & DES5YR & Dovekie): how the Dovekie mu change on the P+-matched DES
   subset compares with all DES rows (explains why the P+-vs-DES step is unchanged by Dovekie).
B. Union3 node-level z cuts (approximate; compressed likelihood).
C. Pantheon+ systematic groups with an estimated common stat' (removes the reference-group term).
D. Dovekie float32 round-trip check: Om with C_tot vs C_stat + sum_k sys_k.
E. Offset closure: V4 offsets (DES family minus P+) vs the matched-SN step.
F. Step uncertainty implied by each compilation's own covariance (sys part and total) for the
   matched LOWZ-minus-DES contrast used in D4.
G. D4/D5 robustness to the ~75-82 DES rows whose released stat error is >1 mag (deweighted likely
   non-Ia): step and LOWZ-swap recomputed on rows with stat error <1 mag in both compilations."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np

import fitcore as F
import sndata as S
from match_sne import match
from matched import fit_om, resid

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


def part_a(P, A, B):
    pa = dict(match(A, B))                      # DES5YR idx -> Dovekie idx (1-1)
    pp = match(P, A)
    inP = set(j for i, j in pp)
    rA, rB = resid(A), resid(B)
    ia = np.array(sorted(pa)); jb = np.array([pa[i] for i in ia])
    dlt = rB[jb] - rA[ia]
    des = A["survey"][ia] == 10
    sel = np.array([i in inP for i in ia])
    zp = dlt[des].mean()
    return dict(n_triple_lowz=int((sel & ~des).sum()), n_triple_des=int((sel & des).sum()),
                dov_minus_des5_LOWZ_triple=float(dlt[sel & ~des].mean() - zp),
                dov_minus_des5_DES_triple=float(dlt[sel & des].mean() - zp),
                dov_minus_des5_DES_notinP=float(dlt[~sel & des].mean() - zp),
                median_z_DES_triple=float(np.median(A["z"][ia][sel & des])),
                median_z_DES_all=float(np.median(A["z"][ia][des])),
                note="zero point = mean over all common DES rows")


def part_b():
    d = S.load_union3()
    out = []
    for lab, m in ([("zmin_%g" % z, d["z"] > z) for z in [0.05, 0.1, 0.15, 0.2, 0.3]] +
                   [("zmax_%g" % z, d["z"] <= z) for z in [0.4, 0.6, 0.8, 1.0]]):
        r = np.where(m)[0]
        om, sd = fit_om(d["z"][r], d["zhel"][r], d["y"][r], d["cov"][np.ix_(r, r)])
        out.append(dict(id=lab, n_nodes=int(len(r)), mean=om, sd=sd))
    return dict(node_z=d["z"].tolist(), cuts=out)


def part_c(bao_mean):
    d = S.load_pantheonplus(with_sys=True)
    g = d["sys"]
    ref = g["JLA_SALT2"]
    # common negative direction b: eigenvector of the most negative eigenvalue of (g_MASSSTEP - g_ref)
    e, v = np.linalg.eigh(g["MASSSTEP"] - ref)
    b = v[:, 0] * np.sqrt(-e[0])
    statp = ref - np.outer(b, b)
    full = fit_om(d["z"], d["zhel"], d["y"], d["cov"])
    res = dict(full=full, lambda_ref=float(e[0]), groups=[])
    for k, gk in g.items():
        sysk = gk - statp
        c = d["cov"] - sysk
        try:
            np.linalg.cholesky(c)
            om, sd = fit_om(d["z"], d["zhel"], d["y"], c)
            res["groups"].append(dict(id=k, mean=om, sd=sd, shift=om - full[0]))
        except np.linalg.LinAlgError:
            res["groups"].append(dict(id=k, computable=False))
    om, sd = fit_om(d["z"], d["zhel"], d["y"], statp)
    res["stat_prime_only"] = dict(mean=om, sd=sd)
    tot_sum = statp + sum(gk - statp for gk in g.values())
    res["sum_groups_vs_total_diag_ratio_median"] = float(np.median(np.diag(tot_sum - statp) / np.diag(d["cov"] - d["stat"])))
    return res


def part_d():
    d = S.load_dovekie(with_sys=True)
    acc = d["stat"].copy()
    for k, gk in d["sys"].items():
        c = np.linalg.inv(gk.astype(float)); c = 0.5 * (c + c.T)
        acc += c - d["stat"]
    a = fit_om(d["z"], d["zhel"], d["y"], d["cov"])
    b = fit_om(d["z"], d["zhel"], d["y"], acc)
    return dict(Om_Ctot=a, Om_stat_plus_sum_sys=b, diff=b[0] - a[0])


def part_e():
    out = {}
    for n in ["PantheonPlus", "DESY5", "DESDovekie"]:
        c = json.load(open(os.path.join(OUT, "controls_%s.json" % n)))["NC1"]["observed_V4"]
        out[n] = dict(delta=c["delta_marg_mean"], sd=c["delta_marg_sd"])
    m = json.load(open(os.path.join(OUT, "matched.json")))["D4"]
    for B in ["DESY5", "DESDovekie"]:
        dd = out[B]["delta"] - out["PantheonPlus"]["delta"]
        sd_ind = np.hypot(out[B]["sd"], out["PantheonPlus"]["sd"])
        step = -m["PantheonPlus_minus_%s" % B]["step_mean"]
        out["closure_%s_minus_PantheonPlus" % B] = dict(
            offset_difference=float(dd), sd_if_independent=float(sd_ind),
            matched_step_B_minus_P=float(step), matched_step_sd=m["PantheonPlus_minus_%s" % B]["step_sd"],
            difference=float(dd - step))
    return out


def contrast_sd(X, rows_by_sn, low_flags):
    """sd of mean(LOWZ) - mean(DES) over matched SNe under X's sys and total covariance.
    rows_by_sn: list of row-index lists in X (duplicates averaged)."""
    n = len(X["y"])
    c = np.zeros(n)
    nl, nd = sum(low_flags), len(low_flags) - sum(low_flags)
    for rows, lo in zip(rows_by_sn, low_flags):
        for i in rows:
            c[i] += (1.0 / nl if lo else -1.0 / nd) / len(rows)
    sysm = X["cov"] - X["stat"]
    return float(np.sqrt(c @ sysm @ c)), float(np.sqrt(c @ X["cov"] @ c))


def part_f(P, A, B):
    out = {}
    for X, Y, lab in [(P, A, "PantheonPlus_minus_DESY5"), (P, B, "PantheonPlus_minus_DESDovekie"),
                      (A, B, "DESY5_minus_DESDovekie")]:
        pr = match(X, Y)
        byY = {}
        for i, j in pr:
            byY.setdefault(j, []).append(i)
        J = sorted(byY)
        low = [Y["survey"][j] != 10 for j in J]
        sx = contrast_sd(X, [byY[j] for j in J], low)
        sy = contrast_sd(Y, [[j] for j in J], low)
        out[lab] = dict(sd_sys_A=sx[0], sd_tot_A=sx[1], sd_sys_B=sy[0], sd_tot_B=sy[1],
                        sd_sys_quadrature=float(np.hypot(sx[0], sy[0])))
    return out


def part_g(P, A, B, rng):
    out = {}
    good = {id(X): np.sqrt(np.diag(X["stat"])) < 1.0 for X in (P, A, B)}
    for X, Y, lab in [(P, A, "PantheonPlus_minus_DESY5"), (P, B, "PantheonPlus_minus_DESDovekie"),
                      (A, B, "DESY5_minus_DESDovekie")]:
        rX, rY = resid(X), resid(Y)
        byY = {}
        for i, j in match(X, Y):
            if good[id(X)][i] and good[id(Y)][j]:
                byY.setdefault(j, []).append(rX[i] - rY[j])
        J = np.array(sorted(byY))
        dr = np.array([np.mean(byY[j]) for j in J])
        low = Y["survey"][J] != 10
        step = float(dr[low].mean() - dr[~low].mean())
        il, ih = np.where(low)[0], np.where(~low)[0]
        bs = np.array([dr[rng.choice(il, len(il))].mean() - dr[rng.choice(ih, len(ih))].mean() for _ in range(10000)])
        out[lab] = dict(n_SNe=int(len(J)), n_lowz=int(low.sum()), n_des=int((~low).sum()), step_mean=step,
                        step_ci95=[float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975))])
    # D5 LOWZ swap with the zero point from good DES rows only
    pr = match(A, B)
    ia = np.array([i for i, j in pr]); jb = np.array([j for i, j in pr])
    low = A["survey"][ia] != 10
    dlt = resid(B)[jb] - resid(A)[ia]
    ok = good[id(A)][ia] & good[id(B)][jb]
    c = float(np.mean(dlt[~low & ok]))
    covA = A["cov"][np.ix_(ia, ia)]
    om_b = fit_om(A["z"][ia], A["zhel"][ia], A["y"][ia], covA)
    om_c = fit_om(A["z"][ia], A["zhel"][ia], A["y"][ia] + np.where(low, dlt - c, 0.0), covA)
    out["D5_LOWZ_swap_goodrows_zero_point"] = dict(c_des_good=c, n_des_good=int((~low & ok).sum()),
                                                   n_des_all=int((~low).sum()), Om_common=om_b[0], Om_after_LOWZ_swap=om_c[0],
                                                   dOm=om_c[0] - om_b[0], LOWZ_mu_change_vs_DES=float(np.mean(dlt[low] - c)))
    return out


def main():
    P, A, B = S.load_pantheonplus(), S.load_desy5(), S.load_dovekie()
    res = {"A_triple_matched": part_a(P, A, B)}
    print("A", res["A_triple_matched"])
    res["B_union3_node_cuts"] = part_b()
    for r in res["B_union3_node_cuts"]["cuts"]:
        print("B Union3 %-9s nodes %2d Om %.4f +- %.4f" % (r["id"], r["n_nodes"], r["mean"], r["sd"]))
    res["D_dovekie_float32"] = part_d()
    print("D", res["D_dovekie_float32"])
    res["E_offset_closure"] = part_e()
    print("E", res["E_offset_closure"])
    res["F_step_sd_from_covariances"] = part_f(P, A, B)
    print("F", res["F_step_sd_from_covariances"])
    res["G_goodrows_robustness"] = part_g(P, A, B, np.random.default_rng(5819))
    print("G", json.dumps(res["G_goodrows_robustness"]))
    res["C_pantheonplus_groups_statprime"] = part_c(0.2975)
    c = res["C_pantheonplus_groups_statprime"]
    print("C lambda_ref %.4f, stat' only %.4f+-%.4f, sum/total diag %.3f" % (c["lambda_ref"], c["stat_prime_only"]["mean"], c["stat_prime_only"]["sd"], c["sum_groups_vs_total_diag_ratio_median"]))
    for r in c["groups"]:
        print("   %-11s %s" % (r["id"], ("%.4f +- %.4f shift %+.4f" % (r["mean"], r["sd"], r["shift"])) if "mean" in r else "not PD"))
    json.dump(res, open(os.path.join(OUT, "posthoc.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
