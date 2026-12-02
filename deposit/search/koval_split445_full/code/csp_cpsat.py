# SPLIT445-1 CSP solver 2 (own code, independent of csp_mac.py): CP-SAT over selection literals.
# z[y][a] = column y takes candidate a; ExactlyOne per y; support clauses z[x][a] -> OR_{b compatible} z[y][b].
# Compatibility is recomputed here from the definition (not shared with csp_mac.py):
#   U_xy := s_y[x] must equal s_x[y];  <s_x, s_y> = lamU if U_xy else muU.
# usage: python3 -I csp_cpsat.py <cand_npz> <n> <mB> <mU> <time_limit_s> <workers> <out_prefix> [hosts_npz Bexpr]
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from ortools.sat.python import cp_model
from splitcore import params, check_split

cf, n, mB, mU, tlim, workers, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
p = params(n, mB, mU); N = n * n
cz = np.load(cf)
C = [cz["y%d" % y].astype(np.int64) for y in range(N)]
if sum(len(c) for c in C) > 200000:
    print("VERDICT UNKNOWN (model too large: %d literals)" % sum(len(c) for c in C), flush=True); sys.exit(0)
m = cp_model.CpModel()
z =[[m.NewBoolVar("z%d_%d" % (y, a)) for a in range(len(C[y]))] for y in range(N)]
for y in range(N):
    m.AddExactlyOne(z[y]) if z[y] else m.AddBoolOr([])
nclause = 0
for x in range(N):
    for y in range(N):
        if x == y or not len(C[x]) or not len(C[y]): continue
        G = C[x] @ C[y].T
        ux = C[y][:, x]          # U_xy as read from column y
        uy = C[x][:, y]          # U_yx as read from column x
        for a in range(len(C[x])):
            ok = np.nonzero((ux == uy[a]) & (G[a] == np.where(uy[a] == 1, p['lamU'], p['muU'])))[0]
            m.AddBoolOr([z[x][a].Not()] + [z[y][b] for b in ok]); nclause += 1
print("model: %d literals, %d support clauses" % (sum(len(c) for c in C), nclause), flush=True)
sv = cp_model.CpSolver()
sv.parameters.max_time_in_seconds = tlim
sv.parameters.num_workers = workers
t0 = time.time()
st = sv.Solve(m)
name = sv.StatusName(st)
print("STATUS", name, "wall %.1fs" % (time.time() - t0), flush=True)
if name in ("FEASIBLE", "OPTIMAL"):
    U = np.zeros((N, N), dtype=np.int64)
    for y in range(N):
        a = [i for i in range(len(C[y])) if sv.Value(z[y][i])]
        assert len(a) == 1; U[:, y] = C[y][a[0]]
    np.save(outp + "_sol.npy", U.astype(np.int8))
    if len(sys.argv) > 8:
        hz = np.load(sys.argv[8]); B = sum(hz[k].astype(np.int64) for k in sys.argv[9].split("+"))
        print("exact check failures:", check_split(B, U, n, mB, mU), flush=True)
print("VERDICT", {"INFEASIBLE": "COMPLETE INFEASIBLE", "OPTIMAL": "FOUND", "FEASIBLE": "FOUND"}.get(name, "UNKNOWN (%s)" % name), flush=True)
