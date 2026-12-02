"""Y host of the (4,4,5) split: candidate columns at every vertex (enumerated at orbit reps, transported by all
automorphisms, spot-checked by direct enumeration), then pairwise compatibility as bit matrices, arc consistency
(numpy, independent of check445.arc_consistency) and a complete MAC backtracking search.
Writes cands_Y.npz.  usage: ycsp.py [direct_checks]"""
import sys, time, os
import numpy as np, igraph as ig
sys.argv += []
import check445 as c

B = c.host('Y'); n = 144
assert (B @ B == 55 * np.eye(n, dtype=int) + 22 * B + 20 * (1 - B - np.eye(n, dtype=int))).all(), 'Y not srg(144,55,22,20)'
g = ig.Graph.Adjacency(B.tolist(), mode='undirected')
auts = g.get_isomorphisms_vf2(g)
print('|Aut(Y)| =', len(auts), flush=True)
orbs = c.orbits(B); reps = [o[0] for o in orbs]
base = {}
for r in reps:
    t = time.time(); sols, st = c.candidates(B, r); base[r] = sols
    print('rep', r, len(sols), st, f'{time.time()-t:.0f}s', flush=True)
D = {}
for r in reps:
    for p in auts:                     # p[i] = image of i
        y = p[r]
        if y in D: continue
        D[y] = sorted({frozenset(p[i] for i in s) for s in base[r]}, key=sorted)
assert sorted(D) == list(range(n))
# spot check transport against direct enumeration
nchk = int(sys.argv[1]) if len(sys.argv) > 1 else 3
rng = np.random.default_rng(1)
for y in rng.choice(n, nchk, replace=False):
    sols, st = c.candidates(B, int(y))
    assert set(sols) == set(D[int(y)]), ('transport mismatch at', y)
print('transport agrees with direct enumeration at', nchk, 'random vertices', flush=True)
S = np.zeros((n, 220, n), np.int8)
for y in range(n):
    assert len(D[y]) == 220
    for i, s in enumerate(D[y]): S[y, i, list(s)] = 1
np.savez_compressed('cands_Y.npz', S=S)

# compat[y][x] : bool 220x220, value i at y compatible with value j at x
t = time.time()
compat = {}
for y in range(n):
    for x in range(y + 1, n):
        inter = S[y].astype(np.int32) @ S[x].T.astype(np.int32)
        a = S[y][:, x].astype(bool); b = S[x][:, y].astype(bool)
        need = np.where(a, 16, 12)[:, None]
        M = (a[:, None] == b[None, :]) & (inter == need)
        compat[y, x] = M; compat[x, y] = M.T
dens = np.mean([compat[y, x].mean() for (y, x) in compat if y < x])
print(f'compat built {time.time()-t:.0f}s, mean density {dens:.4f}', flush=True)

def ac(dom):
    """dom: list of bool arrays. returns False on wipe-out."""
    queue = True
    while queue:
        queue = False
        for y in range(n):
            if not dom[y].any(): return False
            for x in range(n):
                if x == y: continue
                sup = (compat[y, x][:, dom[x]]).any(1)
                new = dom[y] & sup
                if new.sum() < dom[y].sum():
                    dom[y] = new; queue = True
                    if not new.any(): return False
    return True

dom = [np.ones(220, bool) for _ in range(n)]
ok = ac(dom); sizes = [int(d.sum()) for d in dom]
print('AC:', 'survives' if ok else 'WIPE-OUT', 'domain sizes min/max', min(sizes), max(sizes), flush=True)
if not ok: sys.exit()

nodes = 0
def mac(dom):
    global nodes
    nodes += 1
    if nodes % 1000 == 0: print('  nodes', nodes, flush=True)
    free = [y for y in range(n) if dom[y].sum() > 1]
    if not free: return dom
    y = min(free, key=lambda z: dom[z].sum())
    for i in np.nonzero(dom[y])[0]:
        d2 = [d.copy() for d in dom]; d2[y][:] = False; d2[y][i] = True
        if ac(d2):
            r = mac(d2)
            if r is not None: return r
    return None

t = time.time(); sol = mac(dom)
print('MAC search:', 'SOLUTION' if sol is not None else 'NO SOLUTION (complete)', 'nodes', nodes, f'{time.time()-t:.0f}s', flush=True)
if sol is not None:
    U = np.zeros((n, n), int)
    for y in range(n): U[y] = S[y, int(np.nonzero(sol[y])[0][0])]
    I = np.eye(n, dtype=int); J = np.ones((n, n), int)
    print('U symmetric', (U == U.T).all(), 'srg', (U @ U == 44 * I + 16 * U + 12 * (J - I - U)).all(),
          'identity', ((B + 5 * I) @ (U + 4 * I) == 20 * J).all(), flush=True)
    np.save('U_Y.npy', U)
