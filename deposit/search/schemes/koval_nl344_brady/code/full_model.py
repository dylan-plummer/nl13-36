# NL344-1 independent count for small controls (own code, does NOT use the linear identity or the column model):
# variables u_e for the edges e of the complement of B; U and V = J-I-B-U both strongly regular with the given
# parameters (A^2 = k I + lam A + mu (J-I-A), written with product literals). Enumerates ALL solutions.
# usage: python3 -I full_model.py <npz> <B expr> <kU lamU muU> <kV lamV muV> <tlimit> <out_npz>
import sys, time, itertools
import numpy as np
from ortools.sat.python import cp_model
npz, bexpr = sys.argv[1], sys.argv[2]
kU, lU, mU, kV, lV, mV = map(int, sys.argv[3:9]); tl = float(sys.argv[9]); outp = sys.argv[10]
d = np.load(npz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+")); N = B.shape[0]
m = cp_model.CpModel()
u = {}
for x in range(N):
    for y in range(x + 1, N):
        if B[x, y] == 0: u[(x, y)] = u[(y, x)] = m.NewBoolVar("u%d_%d" % (x, y))
def U(x, y): return u.get((x, y))
def V(x, y): return None if (x, y) not in u else u[(x, y)].Not()
for x in range(N):
    m.Add(sum(u[(x, y)] for y in range(N) if (x, y) in u) == kU)
for x, y in itertools.combinations(range(N), 2):
    for (G, k, lam, mu) in ((U, kU, lU, mU), (V, kV, lV, mV)):
        prods = []
        for z in range(N):
            if z in (x, y): continue
            a, b = G(x, z), G(z, y)
            if a is None or b is None: continue
            p = m.NewBoolVar(""); m.AddBoolAnd([a, b]).OnlyEnforceIf(p); m.AddBoolOr([a.Not(), b.Not()]).OnlyEnforceIf(p.Not())
            prods.append(p)
        e = G(x, y)
        if e is None: m.Add(sum(prods) == mu)
        else:
            m.Add(sum(prods) == lam).OnlyEnforceIf(e); m.Add(sum(prods) == mu).OnlyEnforceIf(e.Not())
sols = []
class CB(cp_model.CpSolverSolutionCallback):
    def on_solution_callback(self):
        A = np.zeros((N, N), dtype=np.int8)
        for (x, y), v in u.items():
            if self.Value(v): A[x, y] = 1
        sols.append(A)
sv = cp_model.CpSolver(); sv.parameters.enumerate_all_solutions = True; sv.parameters.num_workers = 1
sv.parameters.max_time_in_seconds = tl
t0 = time.time(); st = sv.StatusName(sv.Solve(m, CB()))
print("STATUS", st, "solutions", len(sols), "complete", st in ("OPTIMAL", "INFEASIBLE"), "%.1fs" % (time.time() - t0), flush=True)
np.savez_compressed(outp, *sols)
