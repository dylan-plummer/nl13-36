# SPLIT445-1: is the known object among the CSP solutions? Also orbit count of the solutions under Aut(B).
# usage: python3 -I refind.py <hosts_npz> <known key expr> <sols_npz> <aut_npz> <autkey>
import sys
import numpy as np
hz, kexpr, sf, af, ak = sys.argv[1:6]
d = np.load(hz); K = sum(d[k].astype(np.int64) for k in kexpr.split("+"))
S = np.load(sf); sols = [S[f].astype(np.int64) for f in S.files]
print("solutions:", len(sols), " known", kexpr, "found:", any((s == K).all() for s in sols))
gens = np.load(af)[ak + "_gens"]
key = lambda M: np.packbits(M.astype(np.uint8)).tobytes()
idx = {key(s): i for i, s in enumerate(sols)}
par = list(range(len(sols)))
def fd(a):
    while par[a] != a: par[a] = par[par[a]]; a = par[a]
    return a
closed = True
for i, s in enumerate(sols):
    for g in gens:
        t = np.zeros_like(s); t[np.ix_(g, g)] = s
        j = idx.get(key(t))
        if j is None: closed = False; continue
        par[fd(i)] = fd(j)
orbs = {}
for i in range(len(sols)): orbs.setdefault(fd(i), []).append(i)
print("solution set closed under Aut(B):", closed, " orbits:", sorted(len(v) for v in orbs.values()))
