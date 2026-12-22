"""Core fitting tools: flat LCDM / w0waCDM distances, SN and BAO likelihoods on an Omega_m grid.

Conventions
- E(z)^2 = Om (1+z)^3 + Or (1+z)^4 + (1-Om-Or) f_DE(z), Or = 7.88e-5 (photons + 2.03 massless
  neutrino species at h=0.6766; the 0.06 eV neutrino is counted in Om). Or=0 changes Omega_m by
  < 1e-4 (checked in validate.py).
- SN model: m = 5 log10[(1+z_hel) D_M(z_HD) H0/c] + nuisance; all linear nuisances (M, offsets)
  have flat priors and are profiled analytically = marginalised up to a constant (Gaussian).
- Omega_m posterior on a grid with flat prior on [0.01, 0.99].
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "4")

import numpy as np
from scipy.integrate import cumulative_trapezoid

C_KMS = 299792.458
OR = 7.88e-5
OM_GRID = np.round(np.arange(0.010, 0.99001, 0.0005), 6)
ZG = np.concatenate([np.linspace(0, 0.1, 2001)[:-1], np.linspace(0.1, 2.6, 5001)])


def efunc(z, om, w0=-1.0, wa=0.0, orad=OR):
    a = 1.0 / (1.0 + z)
    if w0 == -1.0 and wa == 0.0:
        fde = 1.0
    else:
        fde = a ** (-3.0 * (1.0 + w0 + wa)) * np.exp(-3.0 * wa * (1.0 - a))
    return np.sqrt(om * (1 + z) ** 3 + orad * (1 + z) ** 4 + (1.0 - om - orad) * fde)


def dm_table(om, w0=-1.0, wa=0.0, orad=OR):
    """Comoving distance in units of c/H0 on ZG."""
    return cumulative_trapezoid(1.0 / efunc(ZG, om, w0, wa, orad), ZG, initial=0.0)


def sn_model(z, zhel, om, w0=-1.0, wa=0.0, orad=OR):
    dm = np.interp(z, ZG, dm_table(om, w0, wa, orad))
    return 5.0 * np.log10((1.0 + zhel) * dm)


def sn_model_grid(z, zhel, grid=OM_GRID, orad=OR):
    return np.stack([sn_model(z, zhel, om, orad=orad) for om in grid], axis=1)   # n x G


# ----------------------------------------------------------------------------- SN likelihood
def projected_precision(cov, X):
    """P = C^-1 - C^-1 X (X^T C^-1 X)^-1 X^T C^-1 (profiles linear nuisances X)."""
    L = np.linalg.cholesky(cov)
    Ci = np.linalg.inv(L)
    Ci = Ci.T @ Ci
    CX = Ci @ X
    F = X.T @ CX
    P = Ci - CX @ np.linalg.solve(F, CX.T)
    return 0.5 * (P + P.T), F


class GridFit:
    """Profile chi2(Omega_m) on OM_GRID for data vector(s) y with covariance cov and nuisance X."""

    def __init__(self, mu_grid, cov, X):
        self.P, self.F = projected_precision(cov, X)
        self.mu = mu_grid
        self.PM = self.P @ mu_grid                         # n x G
        self.c = np.einsum("ig,ig->g", mu_grid, self.PM)   # mu^T P mu

    def chi2(self, Y):
        """Y: n or n x K -> chi2 G or G x K."""
        Y = np.asarray(Y)
        one = Y.ndim == 1
        Y2 = Y[:, None] if one else Y
        yPy = np.einsum("ik,ik->k", Y2, self.P @ Y2)
        out = yPy[None, :] - 2.0 * (self.PM.T @ Y2) + self.c[:, None]
        return out[:, 0] if one else out


def summarize_grid(chi2, grid=OM_GRID):
    """Posterior summaries from chi2 on grid (flat prior). chi2: G or G x K."""
    c = np.atleast_2d(chi2.T).T if chi2.ndim == 1 else chi2
    if c.ndim == 1:
        c = c[:, None]
    cmin = c.min(0)
    w = np.exp(-0.5 * (c - cmin))
    w /= w.sum(0)
    mean = (grid[:, None] * w).sum(0)
    sd = np.sqrt(((grid[:, None] - mean) ** 2 * w).sum(0))
    imap = np.argmin(c, 0)
    out = dict(mean=mean, sd=sd, map=grid[imap], chi2min=cmin)
    cdf = np.cumsum(w, 0)
    out["q16"] = np.array([np.interp(0.15865, cdf[:, k], grid) for k in range(c.shape[1])])
    out["q84"] = np.array([np.interp(0.84135, cdf[:, k], grid) for k in range(c.shape[1])])
    out["at_edge"] = (imap == 0) | (imap == len(grid) - 1)
    if chi2.ndim == 1:
        out = {k: (v[0] if np.ndim(v) else v) for k, v in out.items()}
    out["w"] = w
    return out


def refine_map(chi2, grid=OM_GRID):
    """Parabolic refinement of the chi2 minimum (1-D)."""
    i = int(np.argmin(chi2))
    if i == 0 or i == len(grid) - 1:
        return grid[i], chi2[i]
    x, y = grid[i - 1:i + 2], chi2[i - 1:i + 2]
    a = np.polyfit(x, y, 2)
    xm = -a[1] / (2 * a[0])
    return xm, np.polyval(a, xm)


# ---------------------------------------------------------------------------- BAO likelihood
HRD_GRID = np.linspace(80.0, 125.0, 901)      # Mpc; posterior support for DESI DR2 is ~[97,106]


def bao_theory_shape(bao, om, w0=-1.0, wa=0.0, orad=OR):
    """BAO observables times hrd/c*100: D/r_d = (c/(100 hrd)) * shape."""
    t = dm_table(om, w0, wa, orad)
    z = bao["z"]
    dm = np.interp(z, ZG, t)
    dh = 1.0 / efunc(z, om, w0, wa, orad)
    out = np.empty(len(z))
    for i, q in enumerate(bao["obs"]):
        if q == "DM":
            out[i] = dm[i]
        elif q == "DH":
            out[i] = dh[i]
        elif q == "DV":
            out[i] = (z[i] * dm[i] ** 2 * dh[i]) ** (1.0 / 3.0)
        else:
            raise ValueError(q)
    return out


def bao_chi2_grid(bao, grid=OM_GRID, hrd=HRD_GRID, orad=OR):
    Ci = np.linalg.inv(bao["cov"])
    out = np.empty((len(grid), len(hrd)))
    for g, om in enumerate(grid):
        s = bao_theory_shape(bao, om, orad=orad)
        th = (C_KMS / 100.0) * s[None, :] / hrd[:, None]
        r = bao["y"][None, :] - th
        out[g] = np.einsum("ki,ij,kj->k", r, Ci, r)
    return out


def bao_profile_min(bao, om, w0=-1.0, wa=0.0):
    """chi2 minimised over the amplitude A=c/(100 hrd) (linear) at fixed shape."""
    Ci = np.linalg.inv(bao["cov"])
    s = bao_theory_shape(bao, om, w0, wa)
    A = (s @ Ci @ bao["y"]) / (s @ Ci @ s)
    r = bao["y"] - A * s
    return r @ Ci @ r, C_KMS / 100.0 / A
