"""Data inspection (no fitting): survey counts, redshift ranges, format of systematic covariances."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # code/ only
import numpy as np
import sndata as S

def summ(d):
    print("==", d["name"], "N =", len(d["y"]), "z range %.4f-%.4f" % (d["z"].min(), d["z"].max()))
    for s in np.unique(d["survey"]):
        m = d["survey"] == s
        print("  %4d %-10s n=%4d  z %.4f-%.4f  median %.3f" % (s, d["survey_names"].get(s, "?"), m.sum(),
              d["z"][m].min(), d["z"][m].max(), np.median(d["z"][m])))
    print("  unique CIDs", len(np.unique(d["cid"])), " duplicates rows", len(d["cid"]) - len(np.unique(d["cid"])))

which = sys.argv[1]
if which == "pp":
    d = S.load_pantheonplus(with_sys=True); summ(d)
    tot, st = d["cov"], d["stat"]
    sysall = tot - st
    acc = np.zeros_like(tot)
    for k, g in d["sys"].items():
        dd = g - st
        acc += dd
        ev = np.linalg.eigvalsh(dd)
        print("  %-11s diag(g-stat) median %.2e  min eig(g-stat) %.2e  max eig %.2e  |g-tot| max %.2e" % (
            k, np.median(np.diag(dd)), ev.min(), ev.max(), np.abs(g - tot).max()))
    print("  sum_k (g_k - stat) vs (tot - stat): rel frob diff %.3f" % (np.linalg.norm(acc - sysall) / np.linalg.norm(sysall)))
    print("  diag ratio median", np.median(np.diag(acc) / np.diag(sysall)))
elif which == "des5":
    d = S.load_desy5(with_sys=True); summ(d)
    sysall = d["cov"] - d["stat"]
    acc = np.zeros_like(sysall)
    for k, g in d["sys"].items():
        acc += g
        ev = np.linalg.eigvalsh(g)
        print("  %-14s diag median %.2e  min eig %.2e max eig %.2e" % (k, np.median(np.diag(g)), ev.min(), ev.max()))
    print("  sum_k g_k vs covsys: rel frob diff %.3f" % (np.linalg.norm(acc - sysall) / np.linalg.norm(sysall)))
    print("  diag ratio median", np.median(np.diag(acc) / np.diag(sysall)))
elif which == "dov":
    d = S.load_dovekie(with_sys=True); summ(d)
    print("  stat diag vs MUERR^2: median ratio", np.median(np.diag(d["stat"]) / d["muerr"] ** 2))
    sysall = d["cov"] - d["stat"]
    print("  sysall diag median %.2e, min eig %.2e" % (np.median(np.diag(sysall)), np.linalg.eigvalsh(sysall).min()))
    acc = np.zeros_like(sysall)
    for k, g in d["sys"].items():
        print("  %-13s raw diag median %.3e  max|.| %.3e" % (k, np.median(np.diag(g)), np.abs(g).max()), end="")
        if np.median(np.diag(g)) > 1.0:        # looks like an inverse covariance
            c = np.linalg.inv(g); c = 0.5 * (c + c.T); dd = c - d["stat"]
            print("  [inverse] diag(inv(g)-stat) median %.2e min eig %.2e" % (np.median(np.diag(dd)), np.linalg.eigvalsh(dd).min()))
        else:
            dd = g
            print("  [cov] min eig %.2e" % np.linalg.eigvalsh(g).min())
        acc += dd
    print("  sum_k sys_k vs sysall: rel frob diff %.3f" % (np.linalg.norm(acc - sysall) / np.linalg.norm(sysall)))
    print("  diag ratio median", np.median(np.diag(acc) / np.diag(sysall)))
elif which == "u3":
    d = S.load_union3(); print(d["z"]); print(np.sqrt(np.diag(d["cov"])))
