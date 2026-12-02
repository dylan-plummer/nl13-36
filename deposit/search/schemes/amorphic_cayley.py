"""Search for amorphic Latin-square-type Cayley schemes: G of order n^2 is partitioned as {e} u D_1 u ... u D_s, with
D_i inverse-closed and Cay(G, D_i) of type LS_{m_i}(n), sum m_i = n+1. The eigenspaces are pairwise orthogonal, so
for all i, j

    D_i D_j = c0(i,j) e + sum_k c_k(i,j) D_k        (group ring),

with the c's fixed by the eigenvalues. Each D_i is a union of orbits of a cyclic subgroup A <= Aut(G), merged with
their inverses. The coefficient identities are quadratic in the orbit-colour variables; CP-SAT solves them.

usage: amorphic_cayley.py GROUPFILE n m1,m2,...,ms [time_limit] [workers] [max_classes]
"""
import sys, ast, time, itertools
import numpy as np
from ortools.sat.python import cp_model

def load(path):
    d = {'A': []}
    for line in open(path):
        tag, rest = line.split(' ', 1)
        if tag == 'A':
            o, orbs = rest.split(' ', 1); d['A'].append((int(o), ast.literal_eval(orbs)))
        elif tag in ('MT', 'INV'): d[tag] = np.array(ast.literal_eval(rest))
        else: d[tag] = rest.strip()
    return d

def coefficients(n, ms, kind=None):
    """kind 'LS': class of weight m has degree m(n-1), eigenvalue n-m on its own space and -m elsewhere (sum m = n+1).
    kind 'NL': degree m(n+1), eigenvalue m-n on its own space and m elsewhere (sum m = n-1)."""
    import os
    kind = kind or os.environ.get('AMORPHIC_KIND', 'LS')
    s = len(ms)
    lam = np.zeros((s + 1, s + 1))       # lam[k][a]: eigenvalue of basis matrix k (k=0: I) on eigenspace a
    lam[0, :] = 1
    for k, m in enumerate(ms, 1):
        if kind == 'NL':
            lam[k, 0] = m * (n + 1)
            for a in range(1, s + 1): lam[k, a] = (m - n) if a == k else m
        else:
            lam[k, 0] = m * (n - 1)
            for a in range(1, s + 1): lam[k, a] = (n - m) if a == k else -m
    C = {}
    for i in range(1, s + 1):
        for j in range(1, s + 1):
            prod = lam[i] * lam[j]
            c = np.linalg.solve(lam.T, prod)
            ci = np.rint(c).astype(int); assert np.allclose(c, ci)
            C[i, j] = ci
    return C

def classes_from(orbs, inv):
    cls, seen = [], set()
    where = {}
    for o in orbs:
        for x in o: where[x] = tuple(sorted(o))
    for o in orbs:
        if 0 in o: continue
        key = tuple(sorted(o))
        if key in seen: continue
        io = where[int(inv[o[0]])]
        members = sorted(set(key) | set(io)); seen.add(key); seen.add(io)
        cls.append(members)
    return cls

def solve(d, n, ms, A_orbs, limit, workers):
    MT, INV = d['MT'], d['INV']; N = len(INV); assert N == n * n
    C = coefficients(n, ms); s = len(ms)
    cls = classes_from(A_orbs, INV)
    cid = np.full(N, -1);
    for t, c in enumerate(cls): cid[c] = t
    nc = len(cls)
    md = cp_model.CpModel()
    y = [[md.NewBoolVar('') for _ in range(s)] for _ in range(nc)]
    for t in range(nc): md.AddExactlyOne(y[t])
    sizes = [len(c) for c in cls]
    deg = (lambda m: m * (n + 1)) if __import__('os').environ.get('AMORPHIC_KIND') == 'NL' else (lambda m: m * (n - 1))
    for i in range(s): md.Add(sum(sizes[t] * y[t][i] for t in range(nc)) == deg(ms[i]))
    # symmetry breaking among classes of equal weight: first class using colour j+1 comes after first using j
    for i in range(s - 1):
        if ms[i] == ms[i + 1]:
            for t in range(nc):
                md.Add(y[t][i + 1] <= sum(y[u][i] for u in range(t)))
    prod = {}
    def P(t, i, u, j):
        if t == u: return y[t][i] if i == j else 0
        key = (t, i, u, j) if (t, i) <= (u, j) else (u, j, t, i)
        if key not in prod:
            b = md.NewBoolVar(''); md.AddMultiplicationEquality(b, [y[t][i], y[u][j]]); prod[key] = b
        return prod[key]
    # count table: for representative g of each class, cnt[(t,u)] = #{x in class t : x^-1 g in class u}
    for tg, cg in enumerate(cls):
        g = cg[0]
        xs = np.arange(1, N); xs = xs[xs != g]
        other = MT[INV[xs], g]                    # x^-1 g
        pairs = {}
        for a, b in zip(cid[xs], cid[other]): pairs[(a, b)] = pairs.get((a, b), 0) + 1
        for i in range(s):
            for j in range(s):
                lhs = sum(cnt * P(a, i, b, j) for (a, b), cnt in pairs.items())
                c = C[i + 1, j + 1]
                rhs = sum(int(c[k + 1]) * y[tg][k] for k in range(s))
                md.Add(lhs == rhs)
    sol = cp_model.CpSolver(); sol.parameters.num_workers = workers; sol.parameters.max_time_in_seconds = limit
    st = sol.Solve(md); name = sol.StatusName(st)
    D = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        D = [sorted(x for t in range(nc) if sol.Value(y[t][i]) for x in cls[t]) for i in range(s)]
    return name, nc, len(prod), D

def verify(d, n, ms, D):
    """Independent check: build the Cayley adjacency matrices and test SRG parameters and the amorphic products."""
    MT, INV = d['MT'], d['INV']; N = len(INV)
    mats = []
    for Di in D:
        S = np.zeros(N, bool); S[Di] = True
        A = np.zeros((N, N), np.int64)
        for x in range(N): A[x, MT[x][S]] = 1            # x ~ x*s
        assert (A == A.T).all()
        mats.append(A)
    I = np.eye(N, dtype=np.int64); J = np.ones((N, N), np.int64)
    if not (I + sum(mats) == J).all(): return False
    C = coefficients(n, ms)
    for a in range(len(ms)):
        for b in range(len(ms)):
            c = C[a + 1, b + 1]
            if not (mats[a] @ mats[b] == c[0] * I + sum(int(c[k + 1]) * mats[k] for k in range(len(ms)))).all(): return False
    return True

if __name__ == '__main__':
    path, n, ms = sys.argv[1], int(sys.argv[2]), [int(x) for x in sys.argv[3].split(',')]
    limit = float(sys.argv[4]) if len(sys.argv) > 4 else 60
    workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    maxc = int(sys.argv[6]) if len(sys.argv) > 6 else 80
    d = load(path)
    for o, orbs in sorted(d['A'], key=lambda t: -t[0]):
        nc = len(classes_from(orbs, d['INV']))
        if nc > maxc: continue
        t0 = time.time(); name, nc, npd, D = solve(d, n, ms, orbs, limit, workers)
        line = f"{d['ID']} {d['STRUCT']} |A|={o} classes={nc} products={npd}: {name} ({time.time()-t0:.0f}s)"
        if D is not None: line += f" verify={verify(d, n, ms, D)}"
        print(line, flush=True)
        if D is not None: print('SOLUTION', d['ID'], o, D, flush=True); break
