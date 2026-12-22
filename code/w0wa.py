"""Prespec D6: can a common late-time history (flat w0waCDM) absorb the SN-BAO residual?
Per compilation: best fits of SN alone, DESI DR2 BAO alone, SN+BAO, in LCDM and w0waCDM
(w0 in [-3,1], wa in [-3,2], w0+wa<0, Om in [0.01,0.99]); Q_DMAP for both models;
Delta chi2 of the joint fit for w0wa and for LCDM + low-z instrument offset (V4).
Writes results/w0wa.json."""
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy import optimize, stats

import fitcore as F
import sndata as S
from variants import lowz_mask

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
BIG = 1e10


class SNChi2:
    def __init__(self, d, offset=False):
        n = len(d["y"])
        X = np.ones((n, 1)) if not offset else np.column_stack([np.ones(n), lowz_mask(d).astype(float)])
        self.P, _ = F.projected_precision(d["cov"], X)
        self.d = d

    def __call__(self, om, w0=-1.0, wa=0.0):
        r = self.d["y"] - F.sn_model(self.d["z"], self.d["zhel"], om, w0, wa)
        return float(r @ self.P @ r)


def ok(p):
    om, w0, wa = p
    return 0.01 <= om <= 0.99 and -3 <= w0 <= 1 and -3 <= wa <= 2 and w0 + wa < 0


def minimize3(fun, starts):
    best = None
    for s in starts:
        r = optimize.minimize(lambda p: fun(*p) if ok(p) else BIG, s, method="Nelder-Mead",
                              options=dict(xatol=1e-5, fatol=1e-6, maxiter=6000, maxfev=12000))
        if best is None or r.fun < best.fun:
            best = r
    return float(best.fun), [float(x) for x in best.x]


def minimize1(fun):
    r = optimize.minimize_scalar(fun, bounds=(0.05, 0.8), method="bounded", options=dict(xatol=1e-6))
    return float(r.fun), float(r.x)


STARTS = [(0.30, -1.0, 0.0), (0.35, -0.8, -0.8), (0.25, -1.2, 0.5), (0.40, -0.5, -2.0), (0.30, -0.9, -0.3)]


def main():
    bao = S.load_desi_dr2()
    fb = lambda om, w0=-1.0, wa=0.0: F.bao_profile_min(bao, om, w0, wa)[0]
    out = {}
    b_l = minimize1(lambda om: fb(om))
    b_w = minimize3(fb, STARTS)
    out["BAO"] = dict(LCDM=b_l, w0wa=b_w)
    print("BAO: LCDM chi2 %.3f Om %.4f | w0wa chi2 %.3f %s" % (b_l[0], b_l[1], b_w[0], np.round(b_w[1], 3)))
    for name in ["PantheonPlus", "DESY5", "DESDovekie", "Union3"]:
        d = S.LOADERS[name]()
        fs = SNChi2(d)
        s_l = minimize1(lambda om: fs(om))
        s_w = minimize3(fs, STARTS)
        j_l = minimize1(lambda om: fs(om) + fb(om))
        j_w = minimize3(lambda om, w0, wa: fs(om, w0, wa) + fb(om, w0, wa), STARTS)
        q_l = j_l[0] - s_l[0] - b_l[0]
        q_w = j_w[0] - s_w[0] - b_w[0]
        r = dict(SN_LCDM=s_l, SN_w0wa=s_w, joint_LCDM=j_l, joint_w0wa=j_w,
                 Q_DMAP_LCDM=q_l, p_Q_LCDM=float(stats.chi2.sf(q_l, 1)),
                 Q_DMAP_w0wa=q_w, p_Q_w0wa_dof1=float(stats.chi2.sf(max(q_w, 0), 1)),
                 p_Q_w0wa_dof3=float(stats.chi2.sf(max(q_w, 0), 3)),
                 dchi2_joint_LCDM_minus_w0wa=j_l[0] - j_w[0],
                 SNchi2_at_joint_w0wa=fs(*j_w[1]), BAOchi2_at_joint_w0wa=fb(*j_w[1]))
        if name != "Union3":
            fo = SNChi2(d, offset=True)
            j_o = minimize1(lambda om: fo(om) + fb(om))
            s_o = minimize1(lambda om: fo(om))
            r.update(joint_LCDM_offset=j_o, SN_LCDM_offset=s_o,
                     dchi2_joint_LCDM_minus_LCDMoffset=j_l[0] - j_o[0],
                     Q_DMAP_LCDM_offset=j_o[0] - s_o[0] - b_l[0])
        out[name] = r
        print("%-12s Q_LCDM %.2f (p %.3f) | Q_w0wa %.2f (p1 %.3f p3 %.3f) | joint w0wa %s dchi2 %.2f%s" % (
            name, q_l, r["p_Q_LCDM"], q_w, r["p_Q_w0wa_dof1"], r["p_Q_w0wa_dof3"], np.round(j_w[1], 3),
            r["dchi2_joint_LCDM_minus_w0wa"],
            (" | joint LCDM+offset dchi2 %.2f, Q %.2f" % (r["dchi2_joint_LCDM_minus_LCDMoffset"], r["Q_DMAP_LCDM_offset"])) if name != "Union3" else ""))
        print("              SN-only w0wa %s chi2 drop %.2f" % (np.round(s_w[1], 3), s_l[0] - s_w[0]))
    json.dump(out, open(os.path.join(OUT, "w0wa.json"), "w"), indent=1, default=float)


if __name__ == "__main__":
    main()
