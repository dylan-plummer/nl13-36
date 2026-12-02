# NL344-1 near-miss report: for one subgroup class, enumerate the H-invariant LINEAR solutions (identity only, no srg)
# and describe how far each U is from srg(144,kU,lam,mu): distinct (A^2) values on edges / non-edges, eigenvalues.
# usage: python3 -I nearmiss.py <hosts_npz> <B> <n> <mB> <mU> <subgroups_file> <class index>
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from collections import Counter
from ortools.sat.python import cp_model
from splitcore import params
hz, bexpr, n, a, b, subf, ci = sys.argv[1:8]; n, a, b, ci = int(n), int(a), int(b), int(ci)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+")); N = B.shape[0]; p = params(n, a, b)
subs = []
for line in open(subf):
    if line.startswith("SUB"): subs.append([line.strip(), []])
    elif line.strip(): subs[-1][1].append(np.array([int(t) for t in line.split()]))
head, gens = subs[ci - 1]
lab = np.arange(N * N)
def fd(x):
    while lab[x] != x: lab[x] = lab[lab[x]]; x = lab[x]
    return x
for g in gens:
    for x in range(N):
        for y in range(N):
            r1, r2 = fd(x * N + y), fd(int(g[x]) * N + int(g[y]))
            if r1 != r2: lab[r1] = r2
L = np.array([fd(t) for t in range(N * N)]).reshape(N, N)
keys = sorted({min(L[x, y], L[y, x]) for x in range(N) for y in range(N) if x != y and not B[x, y]}); vid = {r: i for i, r in enumerate(keys)}
sym = np.full((N, N), -1); nv = len(keys)
for x in range(N):
    for y in range(N):
        if x != y and not B[x, y]: sym[x, y] = vid[min(L[x, y], L[y, x])]
m = cp_model.CpModel(); u = [m.NewBoolVar("") for _ in range(nv)]
for x in range(N):
    c = np.bincount(sym[x][sym[x] >= 0], minlength=nv); m.Add(sum(int(c[i]) * u[i] for i in range(nv) if c[i]) == p['kU'])
seen = set()
for x in range(N):
    for y in range(N):
        if x == y or L[x, y] in seen: continue
        seen.add(L[x, y]); col = sym[np.nonzero(B[x])[0], y]; col = col[col >= 0]; c = np.bincount(col, minlength=nv)
        e = sum(int(c[i]) * u[i] for i in range(nv) if c[i])
        if sym[x, y] >= 0: e = e + a * u[sym[x, y]]
        m.Add(e == a * b - b * int(B[x, y]))
sols = []
class CB(cp_model.CpSolverSolutionCallback):
    def on_solution_callback(self): sols.append([self.Value(v) for v in u])
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1; sv.parameters.max_time_in_seconds = 600
print(head, "status", sv.StatusName(sv.Solve(m, CB())), "linear solutions", len(sols))
for k, s in enumerate(sols):
    on = np.array(s, dtype=bool); U = np.zeros((N, N), dtype=np.int64); U[sym >= 0] = on[sym[sym >= 0]]
    A2 = U @ U; E = (U == 1); NE = (U == 0) & ~np.eye(N, dtype=bool)
    ev = np.round(np.linalg.eigvalsh(U.astype(float)), 6)
    ec = Counter(ev.tolist())
    print(" sol %d: lam values %s | mu values %s | eigenvalues %s" % (k, dict(Counter(A2[E].tolist())), dict(Counter(A2[NE].tolist())),
          sorted(((round(v, 3), c) for v, c in ec.items()), key=lambda t: -t[1])[:6]))
