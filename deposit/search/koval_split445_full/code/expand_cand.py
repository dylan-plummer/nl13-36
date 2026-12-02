# SPLIT445-1: transport candidate sets from orbit representatives to all vertices along verified automorphisms.
# Cand(sigma y) = sigma(Cand(y)) for sigma in Aut(B) (bijection, so completeness is preserved). Every transported
# candidate is re-checked against the column identity; generators are re-checked as automorphisms of B.
# usage: python3 -I expand_cand.py <hosts_npz> <B expr> <n> <mB> <mU> <aut_npz> <autkey> <rep_cand_npz> <out_npz>
import sys
import numpy as np

hz, bexpr, n, mB, mU, autf, ak, repf, outp = sys.argv[1:10]
n, mB, mU = int(n), int(mB), int(mU)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n; kU = mU * (n - 1)
A = np.load(autf); gens = A[ak + "_gens"]; reps = [int(r) for r in A[ak + "_reps"]]
for g in gens: assert (B[np.ix_(g, g)] == B).all()
rc = np.load(repf)
# BFS: for each vertex v, a permutation pi_v with pi_v(rep) = v
perm_to = {}
for r in reps:
    perm_to[r] = np.arange(N)
    frontier = [r]
    while frontier:
        nf = []
        for v in frontier:
            for g in gens:
                w = int(g[v])
                if w not in perm_to:
                    perm_to[w] = g[perm_to[v]]   # (g o pi_v)(r) = g(v) = w
                    nf.append(w)
        frontier = nf
assert len(perm_to) == N, len(perm_to)
out = {}
I = np.eye(N, dtype=np.int64)
M = B + mB * I
for v in range(N):
    pi = perm_to[v]
    rr = [q for q in reps if int(pi[q]) == v]   # the representative of v's orbit
    assert len(rr) == 1
    S = rc["y%d" % rr[0]]
    T = np.zeros_like(S)
    T[:, pi] = S                      # T[a, pi(x)] = S[a, x]
    if len(T): T = T[np.lexsort(T.T[::-1])]
    # exact re-check
    for s in T.astype(np.int64):
        u = s.copy(); u[v] += mU
        assert (M @ u == mB * mU).all() and s.sum() == kU and s[v] == 0 and (s * B[v]).sum() == 0
    out["y%d" % v] = T
np.savez_compressed(outp, **out)
print("expanded from reps", reps, "sizes", sorted(set(len(out["y%d" % v]) for v in range(N))), "all candidates re-checked")
