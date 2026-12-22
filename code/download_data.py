"""Fetch every input file from its official public source and check sha256.

Usage:
  python download_data.py TARGET_DIR            # download into TARGET_DIR/<subdir>/, verify
                                                # against ../data/<subdir>/SOURCE.txt
  python download_data.py TARGET_DIR --record   # download and (re)write SOURCE.txt in TARGET_DIR

Downloads use curl through subprocess (some servers have certificate chains Python rejects).
"""
import hashlib
import os
import subprocess
import sys
import time

PPLUS = "PantheonPlusSH0ES/DataRelease"
PPLUS_SHA = "82af1443540fa9e046c317545c9b93cbbad573f8"
DES = "des-science/DES-SN5YR"
DES_TAG13 = "e3493cb3b9505fc1f3f392d887364b50dae21439"     # tag 1.3 = original DES-SN5YR
DES_MAIN = "c9a4fcafc4cbd19bd750dee47fc76194a45c181f"      # main = DES-Dovekie
COBAYA_SN = "CobayaSampler/sn_data"
COBAYA_SN_SHA = "61d96434cafc2770928322c38e5a750e686368ae"
COBAYA_BAO = "CobayaSampler/bao_data"
COBAYA_BAO_SHA = "bb0c1c9009dc76d1391300e169e8df38fd1096db"

PP_GROUPS = ["BS21", "C11", "CALIB", "CSP_RECAL", "G10", "HSTCALSPEC", "JLA_SALT2", "MASSSTEP",
             "MWCOLORLAW", "MWEBV", "SCATTERMOD", "SPECEFF", "VPEC", "ZSHIFT"]
DES5_SYS = ["ALPHAEVOL", "BETAEVOL", "BS20", "CALIBplusSALT3", "CALSPEC", "CClikelihood", "FIXAB",
            "GAMMAEVOL", "HOSTEFFshift", "MASSLOC", "MWCOLORLAW", "MWEBV", "P21SYS1", "P21SYS2",
            "P21SYS3", "P21_HOSTCOLOR", "SCONE", "SNIRF", "SNNtraining", "SVAHOSTLIB", "VPEC",
            "W22_AGE", "ZSHIFT"]
DOV_SYS = ["ALPHAEVOL", "BETAEVOL", "BS21", "CALSPEC", "CAL_SALT3", "CCPRIOR_H11", "COLORLAW",
           "EFF_ZSPEC", "FIXED_AB", "GAMMAEVOL", "INTRSC_COLOR", "MASSLOC", "MWEBV", "P24a", "P24b",
           "P24c", "SCONE", "SIGINT_MODEL", "SNIRF", "SNN", "SVAHOST", "VPEC", "W22", "ZSHIFT"]


def raw(repo, sha, path):
    return "https://raw.githubusercontent.com/%s/%s/%s" % (repo, sha, path.replace("+", "%2B"))


def manifest():
    m = {}
    pp = "Pantheon+_Data/4_DISTANCES_AND_COVAR/"
    m["pantheonplus"] = (PPLUS, PPLUS_SHA, [
        (raw(PPLUS, PPLUS_SHA, pp + f), f) for f in
        ["Pantheon+SH0ES.dat", "Pantheon+SH0ES_STAT+SYS.cov", "Pantheon+SH0ES_STATONLY.cov", "README"]])
    m["pantheonplus_sysgroups"] = (PPLUS, PPLUS_SHA, [
        (raw(PPLUS, PPLUS_SHA, pp + "sytematic_groupings/Pantheon+SH0ES_122221_%s.cov" % g),
         "Pantheon+SH0ES_122221_%s.cov" % g) for g in PP_GROUPS])
    d = "4_DISTANCES_COVMAT/"
    m["desy5"] = (DES + " (tag 1.3)", DES_TAG13, [
        (raw(DES, DES_TAG13, d + f), f) for f in
        ["DES-SN5YR_HD.csv", "DES-SN5YR_HD+MetaData.csv", "STAT+SYS.txt.gz", "README.md"]])
    m["desy5_singlesys"] = (DES + " (tag 1.3)", DES_TAG13, [
        (raw(DES, DES_TAG13, d + "SingleSYS_CovMatrix/%s.txt.gz" % s), "%s.txt.gz" % s) for s in DES5_SYS])
    m["desdovekie"] = (DES + " (main, DES-Dovekie)", DES_MAIN, [
        (raw(DES, DES_MAIN, d + f), f) for f in
        ["DES-Dovekie_HD.csv", "DES-Dovekie_Metadata.csv", "STAT+SYS.npz", "STATONLY.npz",
         "README.md", "DES-Dovekie-SN_Likelihood.py"]])
    m["desdovekie_singlesys"] = (DES + " (main, DES-Dovekie)", DES_MAIN, [
        (raw(DES, DES_MAIN, d + "SingleSYS_CovMatrix/%s.npz" % s), "%s.npz" % s) for s in DOV_SYS])
    m["union3"] = (COBAYA_SN, COBAYA_SN_SHA, [
        (raw(COBAYA_SN, COBAYA_SN_SHA, "Union3/" + f), f) for f in
        ["lcparam_full.txt", "mag_covmat.txt", "full_long.dataset"]])
    m["desi_dr2_bao"] = (COBAYA_BAO, COBAYA_BAO_SHA, [
        (raw(COBAYA_BAO, COBAYA_BAO_SHA, "desi_bao_dr2/" + f), f) for f in
        ["desi_gaussian_bao_ALL_GCcomb_mean.txt", "desi_gaussian_bao_ALL_GCcomb_cov.txt"]])
    return m


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_source(path):
    out = {}
    for line in open(path):
        a = line.split()
        if len(a) == 2 and len(a[0]) == 64:
            out[a[1]] = a[0]
    return out


def main():
    target = os.path.abspath(sys.argv[1])
    record = "--record" in sys.argv
    here = os.path.dirname(os.path.abspath(__file__))
    ref_root = os.path.join(here, "..", "data")
    bad = 0
    for sub, (repo, sha, files) in manifest().items():
        os.makedirs(os.path.join(target, sub), exist_ok=True)
        lines = ["source: https://github.com/%s @ %s" % (repo, sha),
                 "downloaded: %s" % time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())]
        ref = {} if record else read_source(os.path.join(ref_root, sub, "SOURCE.txt"))
        for url, fname in files:
            out = os.path.join(target, sub, fname)
            subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", out, url], check=True)
            h = sha256(out)
            lines.append("url: %s" % url)
            lines.append("%s  %s" % (h, fname))
            if not record:
                ok = ref.get(fname) == h
                bad += (not ok)
                print("%-4s %s/%s" % ("OK" if ok else "BAD", sub, fname))
        if record:
            open(os.path.join(target, sub, "SOURCE.txt"), "w").write("\n".join(lines) + "\n")
            print("recorded", sub, len(files), "files")
    if not record:
        print("all sha256 match" if bad == 0 else "%d MISMATCHES" % bad)
        sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
