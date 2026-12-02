"""Amorphic Latin-square-type schemes invariant under a prescribed permutation group H on n^2 points.

The classes are unions of symmetrized orbitals of H. For classes i, j and every orbital T with representative pair
(x, z):

    #{y : (x,y) in D_i, (y,z) in D_j} = sum_k c_k(i,j) [T in D_k] + c0(i,j) [x = z],

with the c's from amorphic_cayley.coefficients. The identities are quadratic in the orbital-colour variables (CP-SAT).
usage: amorphic_orbital.py GENS.json n m1,..,ms [time] [workers]   (GENS.json: list of 0-based permutations)
"""
import sys, json, time
import numpy as np
from ortools.sat.python import cp_model
from amorphic_cayley import coefficients

def orbitals(gens, N):
    """Label every ordered pair by its symmetrized orbital (union-find over the H-action and transposition)."""
    parent = np.arange(N * N)
    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]; a = parent[a]
        return a
    idx = np.arange(N * N).reshape(N, N)
    for g in gens:
        g = np.asarray(g); img = idx[g][:, g]
        for a, b in zip(idx.ravel(), img.ravel()):
            ra, rb = find(a), find(b)
            if ra != rb: parent[ra] = rb
    for a, b in zip(idx.ravel(), idx.T.ravel()):
        ra, rb = find(a), find(b)
        if ra != rb: parent[ra] = rb
    lab = np.array([find(a) for a in range(N * N)]).reshape(N, N)
    _, lab = np.unique(lab, return_inverse=True)
    return lab.reshape(N, N)

def solve(gens, n, ms, limit, workers, extra=None):
    N = n * n; s = len(ms); C = coefficients(n, ms)
    lab = orbitals(gens, N)
    diag = set(np.unique(lab[np.arange(N), np.arange(N)]).tolist())
    offd = sorted(set(np.unique(lab).tolist()) - diag)
    md = cp_model.CpModel()
    y = {T: [md.NewBoolVar('') for _ in range(s)] for T in offd}
    for T in offd: md.AddExactlyOne(y[T])
    for i in range(s - 1):
        if ms[i] == ms[i + 1]:
            for a, T in enumerate(offd): md.Add(y[T][i + 1] <= sum(y[U][i] for U in offd[:a]))
    prod = {}
    def P(a, i, b, j):
        if a == b: return y[a][i] if i == j else 0
        key = (a, i, b, j) if (a, i) <= (b, j) else (b, j, a, i)
        if key not in prod:
            v = md.NewBoolVar(''); md.AddMultiplicationEquality(v, [y[a][i], y[b][j]]); prod[key] = v
        return prod[key]
    reps = {}
    for x in range(N):
        for z in range(N):
            T = int(lab[x, z])
            if T not in reps: reps[T] = (x, z)
    for T, (x, z) in reps.items():
        row, col = lab[x], lab[:, z]
        mask = np.ones(N, bool); mask[x] = False; mask[z] = False
        pairs = {}
        for a, b in zip(row[mask], col[mask]): pairs[(int(a), int(b))] = pairs.get((int(a), int(b)), 0) + 1
        for i in range(s):
            for j in range(s):
                lhs = sum(c * P(a, i, b, j) for (a, b), c in pairs.items())
                cc = C[i + 1, j + 1]
                if T in diag: rhs = int(cc[0])
                else: rhs = sum(int(cc[k + 1]) * y[T][k] for k in range(s))
                md.Add(lhs == rhs)
    if extra: extra(md, y, lab)
    sol = cp_model.CpSolver(); sol.parameters.num_workers = workers; sol.parameters.max_time_in_seconds = limit
    st = sol.Solve(md); name = sol.StatusName(st)
    mats = None
    if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        col = {T: next(k for k in range(s) if sol.Value(y[T][k])) for T in offd}
        mats = [np.vectorize(lambda t: 1 if (t in col and col[t] == k) else 0)(lab) for k in range(s)]
    return name, len(offd), len(prod), mats

def verify(mats, n, ms):
    """Independent check: every product A_i A_j equals the predicted combination of I, A_1..A_s."""
    N = n * n; I = np.eye(N, dtype=np.int64)
    mats = [A.astype(np.int64) for A in mats]
    if not (I + sum(mats) == np.ones((N, N), np.int64)).all(): return False
    C = coefficients(n, ms)
    for i in range(len(ms)):
        for j in range(len(ms)):
            c = C[i + 1, j + 1]
            if not (mats[i] @ mats[j] == c[0] * I + sum(int(c[k + 1]) * mats[k] for k in range(len(ms)))).all(): return False
    return True

if __name__ == '__main__':
    gens = json.load(open(sys.argv[1])); n = int(sys.argv[2]); ms = [int(x) for x in sys.argv[3].split(',')]
    limit = float(sys.argv[4]) if len(sys.argv) > 4 else 120; workers = int(sys.argv[5]) if len(sys.argv) > 5 else 2
    t0 = time.time(); name, no, npd, mats = solve(gens, n, ms, limit, workers)
    line = f'{sys.argv[1]} type {ms}: orbitals={no} products={npd}: {name} ({time.time()-t0:.0f}s)'
    if mats is not None: line += f' verify={verify(mats, n, ms)}'
    print(line, flush=True)
    if mats is not None: np.save(sys.argv[1].replace('.json', f'_{"-".join(map(str, ms))}.npy'), np.array(mats, dtype=np.int8))
