"""Positive control for ycsp's MAC search: X host, U = LS_5(12) (weights mu=5), lambda_U=22, mu_U=20.
Candidates at vertex 0 transported to every vertex by a Schreier tree of Aut(X) generators; complete MAC search
must find a split (Y's columns are candidates)."""
import sys, time
import numpy as np, igraph as ig
import check445 as c
c.MU = 5
B = c.host('X'); Yh = c.host('Y'); n = 144
gens = ig.Graph.Adjacency(B.tolist(), mode='undirected').automorphism_group()
tree = {0: list(range(n))}; frontier = [0]
while frontier:
    nxt = []
    for y in frontier:
        for g in gens:
            z = g[tree[y][0]] if False else g[y]
            if z not in tree:
                tree[z] = [g[tree[y][i]] for i in range(n)]; nxt.append(z)
    frontier = nxt
assert len(tree) == n
base, st = c.candidates(B, 0); print('candidates at 0:', len(base), st, flush=True)
K = len(base)
S = np.zeros((n, K, n), np.int8)
for y in range(n):
    p = tree[y]; assert p[0] == y
    for i, s in enumerate(sorted({frozenset(p[j] for j in s) for s in base}, key=sorted)): S[y, i, list(s)] = 1
for y in (5, 77):
    sols, _ = c.candidates(B, y); assert {frozenset(np.nonzero(S[y, i])[0].tolist()) for i in range(K)} == set(sols)
print('transport ok', flush=True)
compat = {}
for y in range(n):
    for x in range(n):
        if x == y: continue
        inter = S[y].astype(np.int32) @ S[x].T.astype(np.int32)
        a = S[y][:, x].astype(bool); b = S[x][:, y].astype(bool)
        compat[y, x] = (a[:, None] == b[None, :]) & (inter == np.where(a, 22, 20)[:, None])
def ac(dom):
    q = True
    while q:
        q = False
        for y in range(n):
            for x in range(n):
                if x == y: continue
                new = dom[y] & compat[y, x][:, dom[x]].any(1)
                if new.sum() < dom[y].sum():
                    dom[y] = new; q = True
                    if not new.any(): return False
    return True
nodes = 0; sols = []
def mac(dom):
    global nodes; nodes += 1
    free = [y for y in range(n) if dom[y].sum() > 1]
    if not free: sols.append([int(np.nonzero(d)[0][0]) for d in dom]); return
    y = min(free, key=lambda z: dom[z].sum())
    for i in np.nonzero(dom[y])[0]:
        d2 = [d.copy() for d in dom]; d2[y][:] = False; d2[y][i] = True
        if ac(d2): mac(d2)
dom = [np.ones(K, bool) for _ in range(n)]
print('AC', ac(dom), flush=True); t = time.time(); mac(dom)
I = np.eye(n, dtype=int); J = np.ones((n, n), int)
good = 0; hasY = False
for sol in sols:
    U = np.array([S[y, sol[y]] for y in range(n)], int)
    ok = (U == U.T).all() and (U @ U == 55 * I + 22 * U + 20 * (J - I - U)).all() and ((B + 5 * I) @ (U + 5 * I) == 25 * J).all()
    good += ok; hasY |= (U == Yh).all()
print(f'all solutions: {len(sols)} (verified {good}), Y among them: {hasY}, nodes {nodes}, {time.time()-t:.0f}s', flush=True)
