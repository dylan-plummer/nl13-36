# SPLIT445-1: describe the 220 (5,4,4) candidate columns of Y at the representatives.
# Vertex 12 i + x = cell (i, x), symbols 0..10 = F11, 11 = infinity (our rebuild's labelling).
# usage: python3 -I y_desc.py <hosts_npz> <aut_npz> <cand_rep_npz>
import sys, itertools
from collections import Counter
import numpy as np
hz, af, cf = sys.argv[1:4]
d = np.load(hz); Y = d["Y"].astype(np.int64)
A = np.load(af); reps = [int(r) for r in A["Y_reps"]]; gens = A["Y_gens"]
C = np.load(cf)
# orbits of Aut(Y)
par = list(range(144))
def fd(a):
    while par[a] != a: par[a] = par[par[a]]; a = par[a]
    return a
for g in gens:
    for a in range(144): par[fd(a)] = fd(int(g[a]))
orb = {}
for a in range(144): orb.setdefault(fd(a), []).append(a)
O = sorted(orb.values(), key=len)
print("orbit sizes", [len(o) for o in O], "; 12-orbit cells (i,x):", [divmod(v, 12) for v in O[0]])
diag = set(O[0])
for y0 in reps:
    S = C["y%d" % y0]
    print("== y0 = %d = cell %s, %d candidates" % (y0, divmod(y0, 12), len(S)))
    sets = [frozenset(np.nonzero(s)[0].tolist()) for s in S]
    print(" |s & 12-orbit| distribution:", Counter(len(s & diag) for s in sets))
    # pairwise intersections
    inter = Counter(len(a & b) for a, b in itertools.combinations(sets, 2))
    print(" pairwise |s & s'| distribution:", sorted(inter.items()))
    # rows / columns met
    rowc = Counter(tuple(sorted(Counter(v // 12 for v in s).values())) for s in sets)
    print(" row-count profiles (sorted multiplicities of row symbols):", rowc.most_common(4))
    # complement closure inside the 88 non-neighbours
    nb = set(z for z in range(144) if z != y0 and Y[y0, z] == 0)
    print(" closed under complement in N-bar(y0):", all(frozenset(nb - s) in set(sets) for s in sets))
    # does s & diag determine s? which subsets of the diagonal occur?
    dd = Counter(s & diag for s in sets)
    print(" distinct s & 12-orbit sets:", len(dd), " max multiplicity", max(dd.values()))
    # union / common structure
    cnt = Counter(v for s in sets for v in s)
    print(" each non-neighbour lies in how many candidates:", sorted(Counter(cnt[v] for v in nb).items()))
