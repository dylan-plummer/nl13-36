# SPLIT445-1: independent MIP decision of a column system with SCIP (via OR-Tools pywraplp; SCIP is a separate
# code base from CP-SAT). Model built here from the definition: binaries s_z (z a B-non-neighbour of y),
# sum s = kU, and row x of (B + mB I)(s + mU e_y) = mB mU for all x. Integer data, feasibility problem.
# Optional "nogood" mode for a positive control: count solutions by repeatedly adding no-good cuts.
# usage: python3 -I mip_col.py <npz> <B> <n> <mB> <mU> <ys: i,j|reps:aut:key> <tlimit_s> [count]
import sys, time
import numpy as np
from ortools.linear_solver import pywraplp
hz, bexpr, n, mB, mU, ys, tl = sys.argv[1:8]
count = len(sys.argv) > 8 and sys.argv[8] == "count"
n, mB, mU, tl = int(n), int(mB), int(mU), float(tl)
d = np.load(hz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+"))
N = n * n; kU = mU * (n - 1)
if ys.startswith("reps:"):
    _, af, ak = ys.split(":"); ylist = [int(r) for r in np.load(af)[ak + "_reps"]]
else: ylist = [int(t) for t in ys.split(",")]
for y in ylist:
    var = [z for z in range(N) if z != y and B[y, z] == 0]
    sv = pywraplp.Solver.CreateSolver("SCIP")
    assert sv is not None, "SCIP not available"
    sv.SetTimeLimit(int(tl * 1000))
    s = {z: sv.BoolVar("s%d" % z) for z in var}
    sv.Add(sum(s.values()) == kU)
    for x in range(N):
        terms = [int(B[x, z] + (mB if x == z else 0)) * s[z] for z in var if B[x, z] + (mB if x == z else 0)]
        rhs = mB * mU - mU * (int(B[x, y]) + (mB if x == y else 0))
        if terms: sv.Add(sum(terms) == rhs)
        elif rhs != 0: sv.Add(sum(s.values()) <= -1)
    t0 = time.time(); found = 0; status_name = None
    while True:
        st = sv.Solve()
        status_name = {pywraplp.Solver.OPTIMAL: "FEASIBLE", pywraplp.Solver.FEASIBLE: "FEASIBLE",
                       pywraplp.Solver.INFEASIBLE: "INFEASIBLE", pywraplp.Solver.NOT_SOLVED: "NOT_SOLVED"}.get(st, "OTHER(%d)" % st)
        if status_name != "FEASIBLE": break
        sol = [z for z in var if s[z].solution_value() > 0.5]
        vec = np.zeros(N, dtype=np.int64); vec[sol] = 1; u = vec.copy(); u[y] += mU
        assert ((B + mB * np.eye(N, dtype=np.int64)) @ u == mB * mU).all() and vec.sum() == kU, "SCIP solution fails exact check"
        found += 1
        if not count: break
        sv.Add(sum(s[z] for z in sol) <= kU - 1)       # no-good
    print("y=%d vars=%d SCIP=%s solutions=%d (exact-checked) %.1fs" % (y, len(var), status_name, found, time.time() - t0), flush=True)
