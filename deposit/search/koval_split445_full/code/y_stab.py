# SPLIT445-1: orbits of Stab_{Aut(Y)}(y0) on the 220 candidate columns at y0 (all group elements by closure).
# usage: python3 -I y_stab.py <aut_npz> <cand_rep_npz>
import sys
import numpy as np
af, cf = sys.argv[1:3]
A = np.load(af); gens = [tuple(int(v) for v in g) for g in A["Y_gens"]]
idt = tuple(range(144)); G = {idt}; frontier = [idt]
while frontier:
    nf = []
    for h in frontier:
        for g in gens:
            k = tuple(g[h[i]] for i in range(144))
            if k not in G: G.add(k); nf.append(k)
    frontier = nf
print("|Aut(Y)| by closure:", len(G))
C = np.load(cf)
for y0 in [int(r) for r in A["Y_reps"]]:
    St = [g for g in G if g[y0] == y0]
    S = C["y%d" % y0]
    key = {np.packbits(s).tobytes(): i for i, s in enumerate(S)}
    seen = [-1] * len(S); orbs = []
    for i in range(len(S)):
        if seen[i] >= 0: continue
        o = set()
        for g in St:
            t = np.zeros_like(S[i]); t[list(g)] = S[i]
            j = key[np.packbits(t).tobytes()]; o.add(j)
        for j in o: seen[j] = len(orbs)
        orbs.append(sorted(o))
    print("y0=%d |Stab|=%d orbits on candidates: %s" % (y0, len(St), sorted(len(o) for o in orbs)))
