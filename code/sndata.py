"""Loaders for the official SN and BAO releases in ../data (see data/*/SOURCE.txt).

Adapted from ../PC-15120/code/data.py (same Cobaya-format parsing for Union3 and DESI DR2,
same upper-triangle unpacking for the DES-Dovekie inverse covariance).
Each SN loader returns a dict with
  cid, survey (IDSURVEY), z (zHD), zhel, y (magnitude-like data vector), cov (stat+sys),
  stat (stat-only covariance), sys (dict name -> single-systematic covariance, if available).
"""
import gzip
import os

import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data")

PP_SURVEYS = {1: "SDSS", 4: "SNLS", 5: "CSP", 10: "DES", 15: "PS1MD", 18: "CNIa0.02",
              50: "LOWZ/JRK07", 51: "LOSS1", 56: "SOUSA", 57: "LOSS2", 61: "CFA1", 62: "CFA2",
              63: "CFA3S", 64: "CFA3K", 65: "CFA4p2", 66: "CFA4p3", 100: "HST", 101: "SNAP",
              106: "CANDELS", 150: "FOUND"}
DES_SURVEYS = {10: "DES", 61: "CFA1", 62: "CFA2", 63: "CFA3S", 64: "CFA3K", 65: "CFA4p2",
               66: "CFA4p3", 150: "FOUND", 5: "CSP"}


def _read_cov_text(path, opener=open):
    with opener(path, "rt") as f:
        n = int(f.readline())
        a = np.loadtxt(f)
    return a.reshape(n, n)


def _read_upper_npz(path):
    d = np.load(path)
    n = int(d[d.files[0]][0])
    m = np.zeros((n, n))
    m[np.triu_indices(n)] = d[d.files[1]]
    il = np.tril_indices(n, -1)
    m[il] = m.T[il]
    return m


def load_pantheonplus(with_sys=False, zmin=0.01):
    d = os.path.join(DATA, "pantheonplus")
    rows = np.genfromtxt(os.path.join(d, "Pantheon+SH0ES.dat"), names=True, dtype=None,
                         encoding=None)
    cov = _read_cov_text(os.path.join(d, "Pantheon+SH0ES_STAT+SYS.cov"))
    stat = _read_cov_text(os.path.join(d, "Pantheon+SH0ES_STATONLY.cov"))
    m = rows["zHD"] > zmin
    ix = np.ix_(m, m)
    out = dict(name="PantheonPlus", cid=rows["CID"][m].astype(str), survey=rows["IDSURVEY"][m],
               z=rows["zHD"][m], zhel=rows["zHEL"][m], y=rows["m_b_corr"][m],
               cov=cov[ix], stat=stat[ix], survey_names=PP_SURVEYS, sys={})
    if with_sys:
        g = os.path.join(DATA, "pantheonplus_sysgroups")
        for f in sorted(os.listdir(g)):
            if f.endswith(".cov"):
                key = f.replace("Pantheon+SH0ES_122221_", "").replace(".cov", "")
                out["sys"][key] = _read_cov_text(os.path.join(g, f))[ix]   # raw file content
    return out


def _read_csv(path):
    import csv
    with open(path) as f:
        r = list(csv.DictReader(f))
    return {k: np.array([row[k] for row in r]) for k in r[0]}


def load_desy5(with_sys=False):
    d = os.path.join(DATA, "desy5")
    rows = _read_csv(os.path.join(d, "DES-SN5YR_HD.csv"))
    meta = _read_csv(os.path.join(d, "DES-SN5YR_HD+MetaData.csv"))
    assert np.all(meta["CID"] == rows["CID"])
    rows = {k: (v if k == "CID" else v.astype(float)) for k, v in rows.items()}
    rows["IDSURVEY"] = rows["IDSURVEY"].astype(int)
    covsys = _read_cov_text(os.path.join(d, "STAT+SYS.txt.gz"), opener=gzip.open)
    stat = np.diag(rows["MUERR_FINAL"] ** 2)
    out = dict(name="DESY5", cid=rows["CID"], meta=meta, survey=rows["IDSURVEY"], z=rows["zHD"],
               zhel=rows["zHEL"], y=rows["MU"], cov=covsys + stat, stat=stat,
               survey_names=DES_SURVEYS, sys={})
    if with_sys:
        g = os.path.join(DATA, "desy5_singlesys")
        for f in sorted(os.listdir(g)):
            if f.endswith(".txt.gz"):
                out["sys"][f.replace(".txt.gz", "")] = _read_cov_text(os.path.join(g, f), gzip.open)
    return out


def _read_dovekie_hd(path):
    cid, sv, z, zh, mu, err = [], [], [], [], [], []
    for line in open(path):
        if line.startswith("SN:"):
            a = line.split()
            cid.append(a[1]); sv.append(int(a[2])); z.append(float(a[3])); zh.append(float(a[4]))
            mu.append(float(a[5])); err.append(float(a[6]))
    return (np.array(cid), np.array(sv), np.array(z), np.array(zh), np.array(mu), np.array(err))


def load_dovekie(with_sys=False):
    d = os.path.join(DATA, "desdovekie")
    cid, sv, z, zh, mu, err = _read_dovekie_hd(os.path.join(d, "DES-Dovekie_HD.csv"))
    inv = _read_upper_npz(os.path.join(d, "STAT+SYS.npz"))
    cov = np.linalg.inv(inv)
    cov = 0.5 * (cov + cov.T)
    sinv = _read_upper_npz(os.path.join(d, "STATONLY.npz"))
    stat = np.linalg.inv(sinv)
    stat = 0.5 * (stat + stat.T)
    out = dict(name="DESDovekie", cid=cid, survey=sv, z=z, zhel=zh, y=mu, cov=cov, stat=stat,
               muerr=err, survey_names=DES_SURVEYS, sys={})
    if with_sys:
        g = os.path.join(DATA, "desdovekie_singlesys")
        for f in sorted(os.listdir(g)):
            if f.endswith(".npz"):
                out["sys"][f.replace(".npz", "")] = _read_upper_npz(os.path.join(g, f))  # raw
    return out


def load_union3():
    d = os.path.join(DATA, "union3")
    rows = np.loadtxt(os.path.join(d, "lcparam_full.txt"), usecols=(1, 4))
    cov = _read_cov_text(os.path.join(d, "mag_covmat.txt"))
    n = len(rows)
    return dict(name="Union3", cid=np.array(["node%02d" % i for i in range(n)]),
                survey=np.zeros(n, int), z=rows[:, 0], zhel=rows[:, 0], y=rows[:, 1], cov=cov,
                stat=None, survey_names={}, sys={})


def load_desi_dr2():
    d = os.path.join(DATA, "desi_dr2_bao")
    z, v, q = [], [], []
    for line in open(os.path.join(d, "desi_gaussian_bao_ALL_GCcomb_mean.txt")):
        if line.startswith("#") or not line.strip():
            continue
        a = line.split()
        z.append(float(a[0])); v.append(float(a[1])); q.append(a[2].replace("_over_rs", ""))
    cov = np.loadtxt(os.path.join(d, "desi_gaussian_bao_ALL_GCcomb_cov.txt"))
    return dict(z=np.array(z), y=np.array(v), obs=q, cov=cov)


LOADERS = dict(PantheonPlus=load_pantheonplus, DESY5=load_desy5, DESDovekie=load_dovekie,
               Union3=load_union3)
