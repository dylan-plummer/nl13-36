# NL344-1 whole-matrix engine (own code, no column candidates): CP-SAT over the edge variables u_e of the
# complement of B. Constraints: row sums kU; every entry of the linear identity (B + a I)(U + b I) = ab J
# (signed convention, a = mB, b = mU); and U strongly regular (lamU / muU) through product literals.
# V is then automatic (projection argument). Optional: fix column 0 to a given 0/1 vector (symmetry breaking by
# Stab(0)-orbit representatives is the caller's job). Every returned U is exact-checked with splitcore.check_split.
# usage: python3 -I full_target.py <npz> <B expr> <n> <mB> <mU> <tlimit> <workers> <out_prefix> [srg|nosrg] [fix_npz key row]
import sys, os, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ortools.sat.python import cp_model
from splitcore import params, check_split
npz, bexpr, n, a, b, tl, workers, outp = sys.argv[1:9]
n, a, b, tl, workers = int(n), int(a), int(b), float(tl), int(workers)
mode = sys.argv[9] if len(sys.argv) > 9 else "srg"
d = np.load(npz); B = sum(d[k].astype(np.int64) for k in bexpr.split("+")); N = B.shape[0]
p = params(n, a, b)
m = cp_model.CpModel()
u = {}
for x in range(N):
    for y in range(x + 1, N):
        if B[x, y] == 0: u[(x, y)] = u[(y, x)] = m.NewBoolVar("")
nb = [[y for y in range(N) if (x, y) in u] for x in range(N)]
for x in range(N): m.Add(sum(u[(x, y)] for y in nb[x]) == p['kU'])
# linear identity, entry (x, y), x != y:  sum_{z ~_B x} U_zy + a U_xy = ab - b B_xy
neq = 0
for x in range(N):
    Nx = np.nonzero(B[x])[0]
    for y in range(N):
        if x == y: continue
        terms = [u[(z, y)] for z in Nx if (z, y) in u]
        e = sum(terms)
        if (x, y) in u: e = e + a * u[(x, y)]
        m.Add(e == a * b - b * int(B[x, y])); neq += 1
nprod = 0
if mode == "srg":
    for x, y in itertools.combinations(range(N), 2):
        prods = []
        for z in set(nb[x]) & set(nb[y]):
            q = m.NewBoolVar(""); m.AddBoolAnd([u[(x, z)], u[(z, y)]]).OnlyEnforceIf(q)
            m.AddBoolOr([u[(x, z)].Not(), u[(z, y)].Not()]).OnlyEnforceIf(q.Not()); prods.append(q)
        nprod += len(prods)
        if (x, y) in u:
            m.Add(sum(prods) == p['lamU']).OnlyEnforceIf(u[(x, y)]); m.Add(sum(prods) == p['muU']).OnlyEnforceIf(u[(x, y)].Not())
        else:
            m.Add(sum(prods) == p['muU'])
if len(sys.argv) > 12:
    col = np.load(sys.argv[10])[sys.argv[11]][int(sys.argv[12])]
    for y in nb[0]: m.Add(u[(0, y)] == int(col[y]))
    print("column 0 fixed to %s[%s][%s]" % tuple(sys.argv[10:13]), flush=True)
print("model: %d edge vars, %d identity eqs, %d product literals (%s)" % (len(u) // 2, neq, nprod, mode), flush=True)
sv = cp_model.CpSolver(); sv.parameters.max_time_in_seconds = tl; sv.parameters.num_workers = workers
t0 = time.time(); st = sv.StatusName(sv.Solve(m))
print("STATUS", st, "wall %.1fs" % (time.time() - t0), flush=True)
if st in ("FEASIBLE", "OPTIMAL"):
    U = np.zeros((N, N), dtype=np.int64)
    for (x, y), v in u.items():
        if sv.Value(v): U[x, y] = 1
    np.save(outp + "_sol.npy", U.astype(np.int8))
    bad = check_split(B, U, n, a, b)
    print("exact check failures:", bad, flush=True)
    if N == 144 and not bad: print("!!! TARGET SPLIT FOUND", flush=True)
print("VERDICT", {"INFEASIBLE": "COMPLETE INFEASIBLE", "OPTIMAL": "FOUND", "FEASIBLE": "FOUND"}.get(st, "UNKNOWN (%s)" % st), flush=True)
