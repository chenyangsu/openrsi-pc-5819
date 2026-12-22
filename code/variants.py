"""Pre-specified variant family V1-V7 (results/prespec.json) for one SN compilation:
real-data refits, 2000 null mocks, mock p-values, Westfall-Young maxT, Holm, BH.
Usage: python variants.py PantheonPlus|DESY5|DESDovekie [N_MOCK]
Writes results/variants_<name>.json and results/mocks_<name>.npz."""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import stats

import fitcore as F
import sndata as S
from validate import bao_full, tension

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
ZMIN = [0.023, 0.05, 0.1, 0.15, 0.2, 0.3]
ZMAX = [0.4, 0.6, 0.8, 1.0]


def lowz_mask(d):
    m = np.zeros(len(d["y"]), bool)
    for s in np.unique(d["survey"]):
        sel = d["survey"] == s
        if d["z"][sel].max() < 0.1:
            m |= sel
    return m


def sys_off_covs(name, d):
    """Return list of (label, cov) for V7, following prespec."""
    tot, out = d["cov"], []
    if name == "DESY5":
        for k, g in d["sys"].items():
            out.append((k, tot - g))
    elif name == "DESDovekie":
        for k, g in d["sys"].items():
            c = np.linalg.inv(g.astype(float))
            c = 0.5 * (c + c.T)
            out.append((k, tot - (c - d["stat"])))
    elif name == "PantheonPlus":
        ref = d["sys"]["JLA_SALT2"]
        for k, g in d["sys"].items():
            if k != "JLA_SALT2":
                out.append((k, tot - (g - ref)))
    out.append(("STAT_ONLY", d["stat"]))
    return out


def build_variants(name, d):
    n = len(d["y"])
    allr = np.arange(n)
    low = lowz_mask(d)
    V = []
    for zm in ZMIN:
        r = allr[d["z"] > zm]
        if len(r) < n:
            V.append(dict(id="V1_zmin_%g" % zm, fam="V1", rows=r, xcols=[], cov=None))
    for zx in ZMAX:
        r = allr[d["z"] <= zx]
        if len(r) < n:
            V.append(dict(id="V2_zmax_%g" % zx, fam="V2", rows=r, xcols=[], cov=None))
    V.append(dict(id="V3_drop_lowz", fam="V3", rows=allr[~low], xcols=[], cov=None))
    V.append(dict(id="V4_offset_instrument", fam="V4", rows=allr, xcols=[low.astype(float)], cov=None))
    V.append(dict(id="V5_offset_z<0.1", fam="V5", rows=allr, xcols=[(d["z"] < 0.1).astype(float)],
                  cov=None))
    for s in np.unique(d["survey"]):
        lab = d["survey_names"].get(int(s), str(s))
        V.append(dict(id="V6_drop_%s" % lab, fam="V6", rows=allr[d["survey"] != s], xcols=[],
                      cov=None))
    for k, c in sys_off_covs(name, d):
        V.append(dict(id="V7_off_%s" % k, fam="V7", rows=allr, xcols=[], cov=c))
    return V, low


def fit_variant(v, d, mu_full, Y):
    r = v["rows"]
    cov = (d["cov"] if v["cov"] is None else v["cov"])[np.ix_(r, r)]
    X = np.column_stack([np.ones(len(r))] + [x[r] for x in v["xcols"]])
    try:
        g = F.GridFit(mu_full[r], cov, X)
    except np.linalg.LinAlgError:
        return None
    c2 = g.chi2(d["y"][r])
    s = F.summarize_grid(c2)
    xm, cm = F.refine_map(c2)
    out = dict(n=int(len(r)), mean=float(s["mean"]), sd=float(s["sd"]), map=float(xm),
               q16=float(s["q16"]), q84=float(s["q84"]), chi2min=float(cm), at_edge=bool(s["at_edge"]),
               c2=c2, w=s["w"])
    if v["xcols"]:
        # offset estimate at the MAP Omega_m (GLS, M and offset jointly)
        i = int(np.argmin(c2))
        L = np.linalg.cholesky(cov)
        Wt = np.linalg.solve(L, np.column_stack([X, d["y"][r] - mu_full[r, i]]))
        A, b = Wt[:, :-1], Wt[:, -1]
        Fm = A.T @ A
        beta = np.linalg.solve(Fm, A.T @ b)
        cv = np.linalg.inv(Fm)
        out["delta"] = float(beta[1])
        out["delta_sd"] = float(np.sqrt(cv[1, 1]))
    cm_mock = g.chi2(Y[r])                                  # G x K
    sm = F.summarize_grid(cm_mock)
    out["mock_mean"] = sm["mean"]
    out["mock_chi2min"] = sm["chi2min"]
    return out


def bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    m = len(p)
    q = np.empty(m)
    prev = 1.0
    for rank in range(m, 0, -1):
        i = o[rank - 1]
        prev = min(prev, p[i] * m / rank)
        q[i] = prev
    return q


def holm(p):
    p = np.asarray(p)
    o = np.argsort(p)
    m = len(p)
    adj = np.empty(m)
    run = 0.0
    for k, i in enumerate(o):
        run = max(run, min(1.0, (m - k) * p[i]))
        adj[i] = run
    return adj


def main():
    name = sys.argv[1]
    nmock = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    t0 = time.time()
    d = S.LOADERS[name](with_sys=True)
    b, bao = bao_full()
    n = len(d["y"])
    mu_full = F.sn_model_grid(d["z"], d["zhel"])
    # full sample
    gfull = F.GridFit(mu_full, d["cov"], np.ones((n, 1)))
    c2 = gfull.chi2(d["y"])
    sfull = F.summarize_grid(c2)
    xm, cm = F.refine_map(c2)
    imap = int(np.argmin(c2))
    Ci1 = np.linalg.solve(d["cov"], np.ones(n))
    Mfid = float(Ci1 @ (d["y"] - mu_full[:, imap]) / Ci1.sum())
    full = dict(n=n, mean=float(sfull["mean"]), sd=float(sfull["sd"]), map=float(xm),
                chi2min=float(cm), Om_fid=float(F.OM_GRID[imap]), M_fid=Mfid,
                tension=tension(sfull, c2, bao))
    print("%s full: Om %.4f +- %.4f (fid %.4f, M %.4f)  %.0fs" % (name, full["mean"], full["sd"],
          full["Om_fid"], Mfid, time.time() - t0), flush=True)
    # mocks
    rng = np.random.default_rng(5819)
    L = np.linalg.cholesky(d["cov"])
    Y = (mu_full[:, imap] + Mfid)[:, None] + L @ rng.standard_normal((n, nmock))
    sm = F.summarize_grid(gfull.chi2(Y))
    full_mock_mean = sm["mean"]
    full_mock_chi2 = sm["chi2min"]
    gap = full["mean"] - bao["mean"]
    V, low = build_variants(name, d)
    res, D_mock, keep = [], [], []
    for v in V:
        o = fit_variant(v, d, mu_full, Y)
        if o is None:
            res.append(dict(id=v["id"], fam=v["fam"], computable=False))
            print("  %-26s not positive definite" % v["id"], flush=True)
            continue
        dm = o.pop("mock_mean") - full_mock_mean
        dchi_mock = full_mock_chi2 - o.pop("mock_chi2min")
        c2v, wv = o.pop("c2"), o.pop("w")
        shift = o["mean"] - full["mean"]
        med = float(np.median(dm))
        p = (1 + np.sum(np.abs(dm - med) >= abs(shift - med))) / (nmock + 1)
        hz = shift / np.sqrt(abs(o["sd"] ** 2 - full["sd"] ** 2)) if abs(o["sd"] - full["sd"]) > 1e-9 else np.nan
        sv = dict(mean=o["mean"], sd=o["sd"], w=wv)
        t = tension(sv, c2v, bao)
        o.update(id=v["id"], fam=v["fam"], computable=True, shift=shift, mock_shift_median=med,
                 mock_shift_sd=float(np.std(dm)), p_mock=float(p), hausman_z=float(hz),
                 p_hausman=float(2 * stats.norm.sf(abs(hz))) if np.isfinite(hz) else None,
                 gap_share_removed=float(-shift / gap), tension=t)
        if v["xcols"]:
            dchi = full["chi2min"] - o["chi2min"]
            o.update(dchi2=float(dchi), p_LR=float(stats.chi2.sf(dchi, 1)),
                     mock_dchi2_mean=float(np.mean(dchi_mock)),
                     p_LR_mock=float((1 + np.sum(dchi_mock >= dchi)) / (nmock + 1)))
        res.append(o)
        D_mock.append((dm - med) / np.std(dm))
        keep.append(len(res) - 1)
        print("  %-26s n=%4d Om %.4f+-%.4f shift %+.4f (mock sd %.4f) p %.4f  T %.2f  f %.2f%s" % (
            v["id"], o["n"], o["mean"], o["sd"], shift, np.std(dm), p, t["n_sigma_gauss"],
            o["gap_share_removed"],
            ("  delta %+.4f+-%.4f dchi2 %.2f" % (o["delta"], o["delta_sd"], o["dchi2"])) if v["xcols"] else ""),
            flush=True)
    # multiplicity
    D_mock = np.abs(np.array(D_mock))                        # V x K
    maxT = D_mock.max(0)
    for j, i in enumerate(keep):
        o = res[i]
        tobs = abs(o["shift"] - o["mock_shift_median"]) / o["mock_shift_sd"]
        o["t_std"] = float(tobs)
        o["p_maxT"] = float((1 + np.sum(maxT >= tobs)) / (nmock + 1))
    pr = np.array([res[i]["p_mock"] for i in keep])
    for i, h, q in zip(keep, holm(pr), bh(pr)):
        res[i]["p_holm"] = float(h)
        res[i]["q_bh"] = float(q)
    out = dict(name=name, nmock=nmock, n_lowz=int(low.sum()), full=full,
               bao=dict(mean=bao["mean"], sd=bao["sd"]), gap=float(gap), variants=res,
               family_size=len(keep), runtime_s=time.time() - t0)
    json.dump(out, open(os.path.join(OUT, "variants_%s.json" % name), "w"), indent=1, default=float)
    np.savez_compressed(os.path.join(OUT, "mocks_%s.npz" % name), full_mock_mean=full_mock_mean,
                        std_shifts=D_mock, ids=np.array([res[i]["id"] for i in keep]))
    print("done %.0fs; family size %d" % (time.time() - t0, len(keep)))


if __name__ == "__main__":
    main()
