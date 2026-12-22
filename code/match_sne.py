"""Match SNe across compilations by name (no fitting). Writes results/matches.json (index pairs)."""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sndata as S

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")

def norm(c):
    c = c.strip().lower()
    c = re.sub(r"^(sn|at)", "", c)
    return c

def match(a, b, dz=0.005):
    """Return list of (i, j) with same normalised name and |z_a - z_b| < dz. For Pantheon+
    duplicates (same SN, several surveys) all rows are kept."""
    nb = {}
    for j, c in enumerate(b["cid"]):
        nb.setdefault(norm(c), []).append(j)
    pairs = []
    for i, c in enumerate(a["cid"]):
        for j in nb.get(norm(c), []):
            if abs(a["z"][i] - b["z"][j]) < dz:
                pairs.append((i, j))
    return pairs

if __name__ == "__main__":
    D = {k: S.LOADERS[k]() for k in ["PantheonPlus", "DESY5", "DESDovekie"]}
    out = {}
    for A, B in [("PantheonPlus", "DESY5"), ("PantheonPlus", "DESDovekie"), ("DESY5", "DESDovekie")]:
        p = match(D[A], D[B])
        ia = np.array([i for i, j in p]); jb = np.array([j for i, j in p])
        lowB = D[B]["survey"][jb] != 10
        print("%s x %s: %d pairs (%d unique in A, %d unique in B); B low-z %d, B DES %d" % (
            A, B, len(p), len(set(ia)), len(set(jb)), lowB.sum(), (~lowB).sum()))
        if A == "PantheonPlus":
            sv, n = np.unique(D[A]["survey"][ia], return_counts=True)
            print("   P+ surveys of matched rows:", dict(zip([D[A]["survey_names"][s] for s in sv], n.tolist())))
        out["%s__%s" % (A, B)] = [[int(i), int(j)] for i, j in p]
    # unmatched DES-SN5YR <-> Dovekie
    os.makedirs(OUT, exist_ok=True)
    json.dump(out, open(os.path.join(OUT, "matches.json"), "w"))
