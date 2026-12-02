# NL344-1: compare two solution files (sets of U matrices) exactly; optional Aut(B)-orbit closure of solution set.
# usage: python3 -I compare_sols.py <solsA.npz> <solsB.npz or -> [aut_npz key]
import sys
import numpy as np
def load(f):
    z = np.load(f); return {z[k].astype(np.int8).tobytes(): z[k].astype(np.int8) for k in z.files}
A = load(sys.argv[1]); print("A:", len(A))
if sys.argv[2] != "-":
    Bs = load(sys.argv[2]); print("B:", len(Bs), "equal sets:", set(A) == set(Bs))
if len(sys.argv) > 4:
    az = np.load(sys.argv[3]); gens = az[sys.argv[4] + "_gens"]
    seen = set(); orbits = []
    for key, M in A.items():
        if key in seen: continue
        orb = {key: M}; fr = [M]
        while fr:
            nf = []
            for X in fr:
                for g in gens:
                    inv = np.argsort(g); Y = X[np.ix_(inv, inv)]
                    kk = Y.tobytes()
                    if kk not in orb: orb[kk] = Y; nf.append(Y)
            fr = nf
        seen |= set(orb); orbits.append(len(orb))
        print("orbit of size", len(orb), "inside solution set:", set(orb) <= set(A))
    print("orbit sizes:", orbits, "sum", sum(orbits), "= count", len(A))
