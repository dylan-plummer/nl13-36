# Erratum check (30 Nov 2026): Aut(Z4)-orbit sizes of the two candidate representatives 0 and 7.
# Orbits by union-find over the verified generators stored in aut.npz (written by aut_hosts.py from dreadnaut).
# usage: python3 -I z4_orbits.py <aut_npz>
import sys
from collections import Counter
import numpy as np
a = np.load(sys.argv[1]); G = a["Z4_gens"]; m = G.shape[1]
par = list(range(m))
def fd(x):
    while par[x] != x:
        par[x] = par[par[x]]; x = par[x]
    return x
for g in G:
    for x in range(m):
        par[fd(x)] = fd(int(g[x]))
c = Counter(fd(x) for x in range(m))
print("Z4 reps", a["Z4_reps"].tolist(), "orbit sizes", sorted(c.values()))
for y in (0, 7):
    print("vertex %d lies in the orbit of size %d" % (y, c[fd(y)]))
